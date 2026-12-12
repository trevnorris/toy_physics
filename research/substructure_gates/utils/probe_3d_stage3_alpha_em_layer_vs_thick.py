#!/usr/bin/env python3
"""
Probe 29 (Stage 3, Mystery #3, Part 2 — Question 2, v3): Origin of alpha_EM ~ 1/137
— Head-to-Head Comparison of Path A (Single-Medium Planck-Thin 5D Compact U(1)
Layer-Phase Brane) vs. Path B (Two-Scale 10 TeV Thick Emergent 3C Brane).

Scope note: Conditional EFT, renormalization-group (1-loop & 2-loop), lattice
mean-field, Villain/Guth 4D monopole-loop & finite-slab kernel diagnostics, and
5D NDA stress-tests importing Hybrid 1C's exact grain scale Lam_grain =
sqrt(6)*pi*M_Pl_red = 1.873805e19 GeV and self-consistent gap equation
N_chi W(v_*^2) = 8 (Probe 26), and Probe 28's Candidate 3C sharp-wall residue
H_eff = H_s + 2/M_b and finite-width Ryutov threshold extrapolation
(m_in H_s >= 147.13, fitted at m_in/M_b = 1 and extrapolated when combined with
M_b H_s = 1).

Explicit limitations & open items:
  - Lattice slab profiles in P29B use the product mean-field ansatz (uniform
    coexistence beta_4c^{MF} = 1.2156, beta_5c^{MF} = 0.9117, vs. isotropic 5D
    Wilson Monte Carlo ~0.74 [arXiv:0801.3722] and 4D Wilson MC ~1.011). The
    exact u_bulk_edge == 0 cutoff and L=32 vs L=48 invariance are exact
    properties of the mean-field fixed point (h_t = 8 beta_t u_w u_{w+1} v_w),
    NOT a proof of zero non-perturbative bulk penetration or global optimality.
  - Monopole diagnostics evaluate the exact homogeneous-4D 4-link dual-plaquette
    action (j, G_4 j) = 1/2, the rigorous spectral lower bound (j, G_4 j) >=
    L(j)/16, Guth's (1980) homogeneous 4D Villain theorem (e^2 < 0.168), and the
    finite-N slab mean-field stiffness & infinite-5D N-averaged kernel G5_avg(N).
    Non-perturbative embedded-slab photon masslessness (with dynamical bulk
    monopole condensate, interface screening, and Wilson-loop / helicity-modulus
    measurements) remains OPEN and requires full 5D compact U(1) Monte Carlo.
  - Path A accommodates 1/alpha_bare(Lam_grain) by fitting O(1) lattice coupling
    beta_in ~ 1.02..1.10 and layer count N_lay ~ 5..11; it does NOT predict
    1/137 from zero free parameters, and raw vs. mean-field-u^4 prescriptions are
    heuristic stiffness estimates rather than rigorous bounds on the physical
    helicity modulus. Compact charge quantization (q_min = e/3 vs. SM Z_6
    quotient), non-Abelian SU(2)_L x U(1)_Y localization, and Probe 27 radion
    screening at N_lay = 6..9 (Probe 27 used Lam H_0 = 32) remain OPEN.
  - Path B's NDA ceiling and flat-interval KK bounds are conditional on flat zero
    modes without brane kinetic terms, warping, noncompact localization, or
    non-minimal composite/electroweak towers.
  - Bimetallic asymmetric-Z static bending W(x), electric-charge WEP beta_alpha,
    dynamical Volovik q (Mystery #4), microscopic SO(3,1) link origin, absolute G,
    and 0PN free fall of two draining mouths remain OPEN for later steps.

Modules and paired PASS / MUST-FAIL controls:

  P29A — SM 2-Loop QED / Electroweak RG, Probe 26 Self-Consistent Induced-QED
         Exclusion, and 5D Charged-KK Tower (k=1 vs k=2 Chiral Completion):
    1. SymPy algebraic identities: QED 2-loop beta(e) -> d(alpha^-1)/d(ln mu)
       chain rule, EW GUT-normalized matching 1/alpha_EM = (5/3)(1/alpha_1) +
       1/alpha_2, 5D KK continuum integral int_0^mu 2 ln(mu/k) dk = 2 mu, and
       Probe 26 monotone ratio theorem d/dx[E_1(x)/W(x)] = -Var(t) < 0 identity
       in differential form.
    2. Live 1-loop & 2-loop RG ODEs (DOP853, rtol=1e-13 vs 1e-10, plus exact
       1-loop analytic cross-check):
       - Pure QED across 9 SM charged-fermion effective thresholds (step
         Delta_alpha_had^(5)(M_Z) = 0.027858 vs Keshavarzi-Nomura-Teubner
         dispersive 0.027609; 0.90% hadronic step difference): 1/alpha_bare(10 TeV)
         = 120.57, 1/alpha_bare(Lam_grain) = 60.77 (2-loop shift 0.120; 1-loop
         pure-QED Landau pole at 10^34.85 GeV). Path A brackets use these 4D RG
         targets directly without adding thin-brane KK shifts.
       - Full SM 2-loop Machacek-Vaughn gauge + 1-loop y_t RG with y_t(m_t =
         172.76 GeV) = 0.935 matched via root-finding (giving y_t(M_Z) = 0.9675):
         1/alpha_EM(10 TeV) = 125.05, 1/alpha_EM(Lam_grain) = 103.98.
    3. Pure 100%-Induced QED MUST-FAIL (self-consistent Probe 26 family):
       solves Probe 26's exact gap equation N_chi W(x) = 8 (x = v_*^2, single
       constituent Dirac mass m_chi = v_* Lam_grain) for N_chi in {9, 10, 12,
       20, 50}. Total unit-charge Dirac contribution N_chi E_1(x)/(3 pi) =
       (8/(3 pi)) E_1(x)/W(x) decreases monotonically with N_chi and peaks at
       2.9033 (N_chi = 9) — a 20.9x shortfall below 60.77 (for fixed-coupling,
       unit-charge Dirac grains under sharp proper-time regularization).
    4. 5D Slab-Trapped Charged-Fermion KK Tower (k=1 single-tower vs k=2 chiral
       completion): for 1/H_0 = 10 TeV, formal 1-loop breakdown scale is
       215.76 / H_0 = 2.158e6 GeV (1.466x Ryutov) at k=1, and drops to
       112.65 / H_0 = 1.126e6 GeV (0.766x Ryutov — CLOSED!) at k=2. Thin-brane
       shifts at x = 6, 9, 10 are modest (1.10..2.86 for k=1; 2.20..5.71 for k=2).

  P29B — Path A (5D Compact U(1) Mean-Field Slab & Homogeneous-4D / Finite-Slab
         Villain Monopole Diagnostics):
    1. SymPy algebraic identities: all 6 stationarity derivatives of the 2-layer
       mean-field free energy (dF/du_0, dF/du_1, dF/du_t, dF/dh_0, dF/dh_1,
       dF/dh_t), exact uniform ratio beta_5c^{MF}/beta_4c^{MF} = 3/4, exact
       transverse stability limit beta_{perp,max}^{MF} = 1/(4 u_par^2), and exact
       4D spectral lower bound (j, G_4 j) >= ||j||_2^2 / 16.
    2. Live uniform 5D anisotropic MF phase diagram with strict convergence
       (resid < 1e-13): exact beta_perp_max(1.4) = 0.2953504308410502 verified on
       both sides (0.99x -> u_perp == 0; 1.01x -> u_perp > 0), plus Confined
       MUST-FAIL (0.4, 0.4), Layer Phase PASS (1.4, 0.25), and 5D Deconfined
       MUST-FAIL (1.4, 0.6).
    3. Live inhomogeneous 1D-w finite-N_lay MF slab (L=32 vs L=48, comparing
       all_hot, slab, bulk_only, and confined starts without artificial filtering):
       - beta_in = 1.02, beta_bulk = 0.40: N = 1, 2 confined (F_ord > 0) ->
         N >= 3 ordered slab (u_bulk_edge == 0.0 in MF ansatz); full-slab tadpole
         sum brackets QED 60.77 between discrete integer layers N=6 (52.83) and
         N=7 (61.88); raw sum is 76.91 at N=6.
       - beta_in = 1.10, beta_bulk = 0.40: full-slab tadpole sum brackets SM EW
         103.98 between discrete integer layers N=10 (99.94) and N=11 (110.07);
         raw sum is 124.41 at N=9.
       - TWO paired bulk-deconfined MUST-FAIL controls: (a) beta_in=1.10,
         beta_bulk=1.00 (bulk deconfines to u_far=0.895); (b) Codex minimizer
         control beta_in=0.01, beta_bulk=1.00 (correctly picks F = -12.6589 < 0
         with slab_ordered=False, bulk_confined=False).
    4. Exact 4D Plaquette / Spectral-Bound / Guth-1980 & Finite-N Slab Kernel
       Diagnostics:
       - Exact lattice Green constants G_3(0), G_4(0), G_5(0) and nearest-neighbor
         G_4(e_hat) verifying 4[G_4(0) - G_4(e_hat)] = 0.500 vs naive diagonal
         4 G_4(0) = 0.619734 (+23.95% overestimate!) vs rigorous spectral lower
         bound 4/16 = 0.250.
       - Exact infinite-5D N-averaged kernel G5_avg(N) at N=1 (0.115631), N=6
         (0.146243, -5.61% vs G_4(0)), and N=9 (0.149060, -3.79% vs G_4(0)).
       - Slab-connected 4-link plaquette action S_plaq(N) = pi^2 beta_eff^{tad}(N)
         gives 0.0 for confined N=1, 2 vs 41.50 (N=6 QED) and 70.54 (N=9 EW).
       - Honest Guth (1980) homogeneous 4D bound check (e^2 < 0.168): SM EW
         (e^2 = 0.1209) is INSIDE; pure QED (e^2 = 0.2068) is OUTSIDE Guth's
         1980 sufficient bound (though 4.78x inside 4D MC Coulomb phase).
       - Illustrative 2+1D dilute-gas Polyakov mass (with sqrt(8 pi^2 beta)
         prefactor) and illustrative smooth-wall N=10 exp(-5) benchmark, clearly
         labeled as illustrative controls.

  P29C — Path B (10 TeV Thick Brane) Stress-Test & Side-by-Side Scorecard:
    1. SymPy 5D NDA identity: Lam_5D = 24 pi^3 / g_5^2 = 6 pi^2 / (alpha H_eff).
    2. Path B natural-grain coupling MUST-FAIL (1/alpha = 2.355e16, 1.95e14x
       overshoot), flat-zero-mode NDA ceiling (7.14e7 GeV QED / 7.41e7 GeV EW =
       3.81e-12 Lam_grain; 48.5x Ryutov), Probe 28 sharp-wall residue H_eff =
       H_s + 2/M_b = 3 H_s at M_b = 1/H_s (2.38e7 GeV; 16.2x Ryutov!), and 5D
       KK Landau-pole ratios (1.47x at k=1; 0.77x CLOSED at k=2!).
    3. Path A conditional assessment: NDA scale ratio Lam_5D/Lam_grain = 599.7
       (N=6 QED) / 684.2 (N=9 EW); exact downward 2-loop QED RG IR benchmarks
       starting from BMK (7.996 -> 84.49), 4D Wilson MC (12.705 -> 89.14), and
       Guth 1980 (74.80 -> 151.05); discrete integer slab-layer brackets; zero
       hardcoded verdict booleans.
"""

from __future__ import annotations

import hashlib
import json
import math
import pathlib
import re
import time
import warnings
from typing import Any, Dict, List, Tuple

import numpy as np
import scipy.integrate as spi
import scipy.optimize as spo
import scipy.special as spsp
import sympy as sp

PROBE_VERSION = "probe29_v3"
REPO_ROOT = pathlib.Path(__file__).resolve().parents[3]
RESULTS_DIR = REPO_ROOT / "research" / "substructure_gates" / "results"
RESULTS_JSON = RESULTS_DIR / "probe29_3d_stage3_alpha_em_layer_vs_thick_results.json"
STDOUT_TXT = RESULTS_DIR / "probe29_3d_stage3_alpha_em_layer_vs_thick_stdout.txt"

# =============================================================================
# SHARED PHYSICAL INPUTS (PDG 2024 + IMPORTED HYBRID 1C / PROBE 26 / PROBE 28)
# =============================================================================
P29_ALPHA_EM_INV_0 = 137.035999084
P29_ALPHA_EM_INV_MZ = 127.951
P29_SIN2_TW_MZ = 0.23122
P29_ALPHA_S_MZ = 0.1180
P29_MZ_GEV = 91.1876
P29_MT_GEV = 172.76
P29_YT_AT_MT = 0.935
P29_DELTA_ALPHA_HAD5_DISPERSIVE_REF = 0.027609  # Keshavarzi, Nomura & Teubner, PRD 101 (2020) 014029 [arXiv:1911.00367]

# Hybrid 1C grain scale (Probe 25/26/27/28): Lam_grain = sqrt(6) * pi * M_Pl_red
P29_MPL_RED_GEV = 2.435e18
P29_LAM_GRAIN_OVER_MPL = math.sqrt(6.0) * math.pi
P29_LAM_GRAIN_GEV = P29_LAM_GRAIN_OVER_MPL * P29_MPL_RED_GEV  # 1.8738053018664833e19 GeV

# Probe 26 fixed-coupling gap equation constant: N_chi * W(v_*^2) = 8 (g_4 = pi^2/2)
P29_PROBE26_GAP_RHS = 8.0
P29_PROBE26_NCHI_SCAN = (9, 10, 12, 20, 50)

# Probe 28 smooth-wall Ryutov monopole-tunneling threshold extrapolation
P29_RYUTOV_MIN_X = 147.12989185400727
P29_THICK_INV_H0_GEV = 1.0e4  # 10 TeV Path B benchmark

# Homogeneous 4D lattice benchmarks
P29_GUTH_1980_MAX_E2 = 0.168   # Guth (1980) Phys. Rev. D 21, 2291 sufficient bound (homogeneous 4D Villain)
P29_MC_4D_WILSON_BETA_C = 1.011  # Standard 4D Wilson U(1) MC transition benchmark

# 9 SM charged Dirac fermions: (name, effective threshold mass GeV, N_c, electric charge Q)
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

# P29B lattice mean-field parameters
P29B_L_BASE = 32
P29B_L_WIDE = 48
P29B_BETA_IN_QED = 1.02
P29B_BETA_IN_EW = 1.10
P29B_BETA_BULK_CONF = 0.40
P29B_BETA_BULK_DECONF = 1.00
P29B_NLAY_QED_SCAN = (1, 2, 3, 4, 5, 6, 7, 8, 9, 10)
P29B_NLAY_EW_SCAN = (8, 9, 10, 11)


# =============================================================================
# UTILITY HELPERS
# =============================================================================

def compute_script_sha256() -> str:
    return hashlib.sha256(pathlib.Path(__file__).read_bytes()).hexdigest()


def _is_finite_real(val: Any) -> bool:
    if not isinstance(val, (int, float)) or isinstance(val, bool):
        return False
    try:
        return math.isfinite(float(val))
    except OverflowError:
        return False


def _is_bool(val: Any, expected: bool) -> bool:
    return isinstance(val, bool) and val is expected


def _in_range(val: Any, lo: float, hi: float) -> bool:
    return _is_finite_real(val) and lo <= float(val) <= hi


def _close_exact(val: Any, ref: float, atol: float = 1.0e-12, rtol: float = 1.0e-9) -> bool:
    return _is_finite_real(val) and abs(float(val) - ref) <= atol + rtol * abs(ref)


# =============================================================================
# MODULE P29A: SM 2-LOOP RG, PROBE 26 SELF-CONSISTENT INDUCED QED, 5D KK TOWER
# =============================================================================

def _run_qed_1loop_analytic(mu_end: float) -> float:
    inv_a = P29_ALPHA_EM_INV_0
    for _, m_f, nc, q in P29_SM_FERMIONS:
        if mu_end > m_f:
            inv_a -= (2.0 * nc * (q ** 2) / (3.0 * math.pi)) * math.log(mu_end / m_f)
    return float(inv_a)


def _run_qed_rg(mu_end: float, include_2loop: bool = True, rtol: float = 1.0e-13) -> float:
    """Integrate 1-loop or 2-loop pure-QED RG upward from m_e to mu_end across all 9 SM fermion thresholds."""
    thresholds = sorted(set([m for _, m, _, _ in P29_SM_FERMIONS if m < mu_end] + [mu_end]))
    inv_a = P29_ALPHA_EM_INV_0
    for i in range(len(thresholds) - 1):
        m_lo, m_hi = thresholds[i], thresholds[i + 1]
        if m_hi <= m_lo:
            continue
        s2 = sum(nc * (q ** 2) for _, m, nc, q in P29_SM_FERMIONS if m <= m_lo + 1.0e-12)
        s4 = sum(nc * (q ** 4) for _, m, nc, q in P29_SM_FERMIONS if m <= m_lo + 1.0e-12)
        c1 = 2.0 * s2 / (3.0 * math.pi)
        c2 = (s4 / (2.0 * (math.pi ** 2))) if include_2loop else 0.0

        def rhs(_t: float, y: np.ndarray) -> List[float]:
            return [-c1 - c2 / y[0]]

        sol = spi.solve_ivp(
            rhs, [math.log(m_lo), math.log(m_hi)], [inv_a],
            method="DOP853", rtol=rtol, atol=1.0e-15,
        )
        if not sol.success:
            raise RuntimeError(f"QED RG ODE failed on [{m_lo}, {m_hi}]")
        inv_a = float(sol.y[0, -1])
    return float(inv_a)


def _run_qed_rg_downward(inv_a_uv: float, mu_start: float = P29_LAM_GRAIN_GEV, rtol: float = 1.0e-13) -> float:
    """Exact downward 2-loop QED RG integration from mu_start to m_e across all 9 SM fermion thresholds."""
    thresholds = sorted(set([m for _, m, _, _ in P29_SM_FERMIONS if m < mu_start] + [mu_start]), reverse=True)
    inv_a = float(inv_a_uv)
    for i in range(len(thresholds) - 1):
        m_hi, m_lo = thresholds[i], thresholds[i + 1]
        if m_hi <= m_lo:
            continue
        s2 = sum(nc * (q ** 2) for _, m, nc, q in P29_SM_FERMIONS if m <= m_lo + 1.0e-12)
        s4 = sum(nc * (q ** 4) for _, m, nc, q in P29_SM_FERMIONS if m <= m_lo + 1.0e-12)
        c1 = 2.0 * s2 / (3.0 * math.pi)
        c2 = s4 / (2.0 * (math.pi ** 2))

        def rhs(_t: float, y: np.ndarray) -> List[float]:
            return [-c1 - c2 / y[0]]

        sol = spi.solve_ivp(
            rhs, [math.log(m_hi), math.log(m_lo)], [inv_a],
            method="DOP853", rtol=rtol, atol=1.0e-15,
        )
        if not sol.success:
            raise RuntimeError(f"Downward QED RG ODE failed on [{m_hi}, {m_lo}]")
        inv_a = float(sol.y[0, -1])
    return float(inv_a)


def _run_sm_ew_rg_raw(yt_at_mz: float, mu_end: float, two_loop: bool = True, rtol: float = 1.0e-13) -> Tuple[float, float, float, float, float]:
    """
    Coupled 2-loop SM gauge + 1-loop top-Yukawa RG (Machacek-Vaughn, n_g = 3, n_H = 1)
    from M_Z to mu_end with given y_t(M_Z). Returns (1/a_Y, 1/a_2, 1/a_3, 1/a_EM, y_t).
    """
    inv_a2_0 = P29_ALPHA_EM_INV_MZ * P29_SIN2_TW_MZ
    inv_ay_0 = P29_ALPHA_EM_INV_MZ * (1.0 - P29_SIN2_TW_MZ)
    inv_a1_0 = (3.0 / 5.0) * inv_ay_0
    g1_0 = math.sqrt(4.0 * math.pi / inv_a1_0)
    g2_0 = math.sqrt(4.0 * math.pi / inv_a2_0)
    g3_0 = math.sqrt(4.0 * math.pi * P29_ALPHA_S_MZ)

    b1 = (41.0 / 10.0, -19.0 / 6.0, -7.0)
    b2 = (
        (199.0 / 50.0, 27.0 / 10.0, 44.0 / 5.0),
        (9.0 / 10.0, 35.0 / 6.0, 12.0),
        (11.0 / 10.0, 9.0 / 2.0, -26.0),
    )
    c_top = (17.0 / 10.0, 3.0 / 2.0, 2.0)
    k16 = 1.0 / (16.0 * (math.pi ** 2))

    def rhs(_t: float, y: np.ndarray) -> List[float]:
        g1, g2, g3, yt = float(y[0]), float(y[1]), float(y[2]), float(y[3])
        gs = (g1, g2, g3)
        dg: List[float] = []
        for i in range(3):
            term = b1[i] * (gs[i] ** 3) * k16
            if two_loop:
                s_ij = b2[i][0] * (g1 ** 2) + b2[i][1] * (g2 ** 2) + b2[i][2] * (g3 ** 2)
                term += (gs[i] ** 3) * (k16 ** 2) * (s_ij - c_top[i] * (yt ** 2))
            dg.append(term)
        dyt = yt * k16 * (4.5 * (yt ** 2) - 8.0 * (g3 ** 2) - 2.25 * (g2 ** 2) - (17.0 / 20.0) * (g1 ** 2))
        return [dg[0], dg[1], dg[2], dyt]

    sol = spi.solve_ivp(
        rhs, [math.log(P29_MZ_GEV), math.log(mu_end)], [g1_0, g2_0, g3_0, float(yt_at_mz)],
        method="DOP853", rtol=rtol, atol=1.0e-15,
    )
    if not sol.success:
        raise RuntimeError(f"SM EW RG ODE failed to mu={mu_end}")
    g1_f, g2_f, g3_f, yt_f = [float(v) for v in sol.y[:, -1]]
    inv_a1_f = 4.0 * math.pi / (g1_f ** 2)
    inv_a2_f = 4.0 * math.pi / (g2_f ** 2)
    inv_a3_f = 4.0 * math.pi / (g3_f ** 2)
    inv_ay_f = (5.0 / 3.0) * inv_a1_f
    inv_aem_f = inv_ay_f + inv_a2_f
    return inv_ay_f, inv_a2_f, inv_a3_f, inv_aem_f, yt_f


def _match_yt_mz_for_mt(two_loop: bool = True, rtol: float = 1.0e-13) -> float:
    """Solve y_t(M_Z) so that y_t(m_t = 172.76 GeV) = P29_YT_AT_MT = 0.935 exactly."""
    return float(spo.brentq(
        lambda y0: _run_sm_ew_rg_raw(y0, P29_MT_GEV, two_loop=two_loop, rtol=rtol)[4] - P29_YT_AT_MT,
        0.80, 1.15, xtol=1.0e-14, rtol=1.0e-14,
    ))


def _probe26_w_gap(x: float) -> float:
    return float(math.exp(-x) - x * spsp.exp1(x))


def _solve_probe26_self_consistent_n(n_chi: int) -> Dict[str, Any]:
    """Solve Probe 26 gap equation N_chi * W(x) = 8 (x = v_*^2) and compute total induced 1/alpha_EM."""
    x = float(spo.brentq(lambda xv: float(n_chi) * _probe26_w_gap(xv) - P29_PROBE26_GAP_RHS, 1.0e-12, 50.0, xtol=1.0e-14, rtol=1.0e-14))
    resid = abs(float(n_chi) * _probe26_w_gap(x) - P29_PROBE26_GAP_RHS)
    v_star = math.sqrt(x)
    d_per_dirac = float(spsp.exp1(x) / (3.0 * math.pi))
    d_total = float(n_chi) * d_per_dirac
    return {
        "n_chi": int(n_chi),
        "v_star": float(v_star),
        "gap_resid": float(resid),
        "d_inva_per_dirac_constituent": d_per_dirac,
        "d_inva_total_self_consistent": d_total,
    }


def _kk_tower_delta_inv_alpha(x_max: float, sum_nc_q2: float, multiplicity_k: int = 1) -> float:
    """
    1-loop QED screening from flat-interval 5D slab-trapped charged-fermion KK modes
    m_n = n * pi / H_0 (n >= 1, m_n < mu = x_max / H_0), with excited-tower multiplicity k
    (k=1: single Dirac tower per SM Dirac fermion; k=2: standard orbifold chiral completion).
    """
    n_max = int(math.floor(x_max / math.pi))
    if n_max <= 0:
        return 0.0
    total = 0.0
    for n in range(1, n_max + 1):
        total += (2.0 * multiplicity_k * sum_nc_q2 / (3.0 * math.pi)) * math.log(x_max / (n * math.pi))
    return float(total)


def _compute_p29a_rg_and_kills() -> Dict[str, Any]:
    # --- 1. SymPy Algebraic Identities (chain rule, EW matching, KK integral, W(x) derivative) ---
    e_s, a_s, s2_s, s4_s = sp.symbols("e_s a_s s2_s s4_s", positive=True)
    beta_e = (s2_s / (12 * (sp.pi ** 2))) * (e_s ** 3) + (s4_s / (64 * (sp.pi ** 4))) * (e_s ** 5)
    d_inva_dt = sp.simplify((-8 * sp.pi / (e_s ** 3) * beta_e).subs(e_s ** 2, 4 * sp.pi * a_s))
    d_inva_expected = -(2 * s2_s / (3 * sp.pi)) - (s4_s / (2 * (sp.pi ** 2))) * a_s
    sympy_qed_2l_exact = bool(sp.simplify(d_inva_dt - d_inva_expected) == 0)

    g1_s, g2_s, gy_s = sp.symbols("g1_s g2_s gy_s", positive=True)
    inv_aem_from_gy = sp.simplify(4 * sp.pi / (gy_s ** 2 * g2_s ** 2 / (gy_s ** 2 + g2_s ** 2)))
    inv_aem_from_g1 = sp.simplify(sp.Rational(5, 3) * (4 * sp.pi / g1_s ** 2) + 4 * sp.pi / g2_s ** 2)
    sympy_ew_match_exact = bool(sp.simplify(inv_aem_from_gy - inv_aem_from_g1.subs(g1_s, sp.sqrt(sp.Rational(5, 3)) * gy_s)) == 0)

    k_s, mu_s = sp.symbols("k_s mu_s", positive=True)
    kk_int = sp.integrate(2 * sp.log(mu_s / k_s), (k_s, 0, mu_s))
    sympy_kk_int_exact = bool(sp.simplify(kk_int - 2 * mu_s) == 0)

    # Probe 26 W(x) = exp(-x) - x E_1(x) differential identity: dW/dx = -E_1(x), dE_1/dx = -exp(-x)/x
    # => d/dx [E_1(x)/W(x)] = (E_1^2 - exp(-x)*W/x) / W^2 < 0 (Cauchy-Schwarz / -Var(t) identity!)
    x_s, E1_s = sp.symbols("x_s E1_s", positive=True)
    W_expr = sp.exp(-x_s) - x_s * E1_s
    dW_dx = sp.simplify(sp.diff(W_expr, x_s) + sp.diff(W_expr, E1_s) * (-sp.exp(-x_s) / x_s))
    d_ratio_num = sp.simplify((-sp.exp(-x_s) / x_s) * W_expr - E1_s * dW_dx)
    # Using exact integral moments M_k = int_1^oo t^k e^{-xt} t^{-2} dt: M_0 = W, M_1 = E_1, M_2 = e^{-x}/x:
    # d(M_1/M_0)/dx = -(M_2 M_0 - M_1^2)/M_0^2 = -Var(t) < 0!
    sympy_p26_monotone_exact = bool(
        sp.simplify(dW_dx + E1_s) == 0
        and sp.simplify(d_ratio_num + ((sp.exp(-x_s) / x_s) * W_expr - E1_s ** 2)) == 0
    )

    # --- 2. Pure QED 1-Loop & 2-Loop RG ---
    sum_nc_q2 = float(sum(nc * (q ** 2) for _, _, nc, q in P29_SM_FERMIONS))
    sum_nc_q4 = float(sum(nc * (q ** 4) for _, _, nc, q in P29_SM_FERMIONS))
    delta_alpha_had5_step = float(sum(
        (2.0 * nc * (q ** 2) / (3.0 * math.pi)) * math.log(P29_MZ_GEV / m_f) / P29_ALPHA_EM_INV_0
        for name, m_f, nc, q in P29_SM_FERMIONS if name in ("u", "d", "s", "c", "b")
    ))

    qed_mz_1l_an = _run_qed_1loop_analytic(P29_MZ_GEV)
    qed_mz_1l_ode = _run_qed_rg(P29_MZ_GEV, include_2loop=False, rtol=1.0e-13)
    qed_10t_1l = _run_qed_1loop_analytic(P29_THICK_INV_H0_GEV)
    qed_10t_2l = _run_qed_rg(P29_THICK_INV_H0_GEV, include_2loop=True, rtol=1.0e-13)
    qed_lg_1l_an = _run_qed_1loop_analytic(P29_LAM_GRAIN_GEV)
    qed_lg_1l_ode = _run_qed_rg(P29_LAM_GRAIN_GEV, include_2loop=False, rtol=1.0e-13)
    qed_lg_2l_fine = _run_qed_rg(P29_LAM_GRAIN_GEV, include_2loop=True, rtol=1.0e-13)
    qed_lg_2l_coarse = _run_qed_rg(P29_LAM_GRAIN_GEV, include_2loop=True, rtol=1.0e-10)
    qed_lg_2l_conv = abs(qed_lg_2l_fine - qed_lg_2l_coarse) / abs(qed_lg_2l_fine)

    sum_w_lnm = sum(nc * (q ** 2) * math.log(m_f) for _, m_f, nc, q in P29_SM_FERMIONS)
    log10_lp_1l_gev = ((P29_ALPHA_EM_INV_0 * 3.0 * math.pi / 2.0 + sum_w_lnm) / sum_nc_q2) / math.log(10.0)

    # --- 3. Full SM 2-Loop EW + QCD + y_t RG (with y_t(m_t = 172.76) = 0.935 matched!) ---
    yt_mz_2l = _match_yt_mz_for_mt(two_loop=True, rtol=1.0e-13)
    yt_mz_2l_c = _match_yt_mz_for_mt(two_loop=True, rtol=1.0e-10)
    yt_mz_1l = _match_yt_mz_for_mt(two_loop=False, rtol=1.0e-13)
    yt_mt_check = _run_sm_ew_rg_raw(yt_mz_2l, P29_MT_GEV, two_loop=True, rtol=1.0e-13)[4]
    sm_10t_1l = _run_sm_ew_rg_raw(yt_mz_1l, P29_THICK_INV_H0_GEV, two_loop=False, rtol=1.0e-13)
    sm_10t_2l = _run_sm_ew_rg_raw(yt_mz_2l, P29_THICK_INV_H0_GEV, two_loop=True, rtol=1.0e-13)
    sm_lg_1l = _run_sm_ew_rg_raw(yt_mz_1l, P29_LAM_GRAIN_GEV, two_loop=False, rtol=1.0e-13)
    sm_lg_2l_fine = _run_sm_ew_rg_raw(yt_mz_2l, P29_LAM_GRAIN_GEV, two_loop=True, rtol=1.0e-13)
    sm_lg_2l_coarse = _run_sm_ew_rg_raw(yt_mz_2l_c, P29_LAM_GRAIN_GEV, two_loop=True, rtol=1.0e-10)
    sm_lg_2l_conv = abs(sm_lg_2l_fine[3] - sm_lg_2l_coarse[3]) / abs(sm_lg_2l_fine[3])

    # --- 4. Pure-Induced QED MUST-FAIL (Self-Consistent Probe 26 Family N_chi W(v_*^2) = 8) ---
    p26_scan: Dict[str, Dict[str, Any]] = {}
    for nc_val in P29_PROBE26_NCHI_SCAN:
        p26_scan[f"N_{nc_val}"] = _solve_probe26_self_consistent_n(nc_val)
    max_total_p26 = float(p26_scan["N_9"]["d_inva_total_self_consistent"])
    shortfall_factor_p26 = qed_lg_2l_fine / max_total_p26
    n_needed_fixed_n9 = qed_lg_2l_fine / float(p26_scan["N_9"]["d_inva_per_dirac_constituent"])
    n_needed_fixed_n12 = qed_lg_2l_fine / float(p26_scan["N_12"]["d_inva_per_dirac_constituent"])

    # --- 5. 5D Slab-Trapped Charged-Fermion KK Tower (k=1 single-tower vs k=2 chiral completion) ---
    def _solve_kk_lp(mult_k: int) -> float:
        return float(spo.brentq(
            lambda x: qed_10t_2l - (sum_nc_q2 / (3.0 * math.pi)) * 2.0 * math.log(max(x, 1.0))
                      - _kk_tower_delta_inv_alpha(x, sum_nc_q2, multiplicity_k=mult_k),
            10.0, 500.0, xtol=1.0e-12, rtol=1.0e-12,
        ))

    x_lp_k1 = _solve_kk_lp(1)
    x_lp_k2 = _solve_kk_lp(2)
    kk_disc_200 = _kk_tower_delta_inv_alpha(200.0, sum_nc_q2, multiplicity_k=1)
    kk_cont_200 = (2.0 * sum_nc_q2 / (3.0 * (math.pi ** 2))) * 200.0

    return {
        "sympy_rg_identities": {
            "qed_2loop_conversion_exact": sympy_qed_2l_exact,
            "ew_matching_exact": sympy_ew_match_exact,
            "kk_5d_continuum_integral_exact": sympy_kk_int_exact,
            "p26_monotone_ratio_exact": sympy_p26_monotone_exact,
        },
        "sm_fermion_sums": {
            "sum_nc_q2": sum_nc_q2,
            "sum_nc_q4": sum_nc_q4,
            "delta_alpha_had5_step_mz": delta_alpha_had5_step,
            "delta_alpha_had5_dispersive_ref": P29_DELTA_ALPHA_HAD5_DISPERSIVE_REF,
        },
        "pure_qed_running": {
            "inv_a_mz_1l_analytic": qed_mz_1l_an,
            "inv_a_mz_1l_ode_err": float(abs(qed_mz_1l_ode - qed_mz_1l_an)),
            "inv_a_10tev_1l": qed_10t_1l,
            "inv_a_10tev_2l": qed_10t_2l,
            "inv_a_lamg_1l_analytic": qed_lg_1l_an,
            "inv_a_lamg_1l_ode_err": float(abs(qed_lg_1l_ode - qed_lg_1l_an)),
            "inv_a_lamg_2l": qed_lg_2l_fine,
            "inv_a_lamg_2l_ode_conv_rel": float(qed_lg_2l_conv),
            "delta_1loop_to_lamg": float(P29_ALPHA_EM_INV_0 - qed_lg_1l_an),
            "two_loop_shift_at_lamg": float(qed_lg_1l_an - qed_lg_2l_fine),
            "log10_landau_pole_1l_gev": float(log10_lp_1l_gev),
        },
        "sm_ew_running": {
            "yt_at_mz_matched": yt_mz_2l,
            "yt_at_mt_check": yt_mt_check,
            "inv_a_em_10tev_1l": sm_10t_1l[3],
            "inv_a_em_10tev_2l": sm_10t_2l[3],
            "inv_a_y_lamg_2l": sm_lg_2l_fine[0],
            "inv_a_2_lamg_2l": sm_lg_2l_fine[1],
            "inv_a_3_lamg_2l": sm_lg_2l_fine[2],
            "inv_a_em_lamg_1l": sm_lg_1l[3],
            "inv_a_em_lamg_2l": sm_lg_2l_fine[3],
            "inv_a_em_lamg_2l_ode_conv_rel": float(sm_lg_2l_conv),
        },
        "pure_induced_p26_mustfail": {
            "self_consistent_scan": p26_scan,
            "monotone_decreasing": bool(
                p26_scan["N_9"]["d_inva_total_self_consistent"]
                > p26_scan["N_10"]["d_inva_total_self_consistent"]
                > p26_scan["N_12"]["d_inva_total_self_consistent"]
                > p26_scan["N_20"]["d_inva_total_self_consistent"]
                > p26_scan["N_50"]["d_inva_total_self_consistent"]
            ),
            "max_total_inva_at_n9": max_total_p26,
            "shortfall_factor_vs_qed": float(shortfall_factor_p26),
            "n_fixed_mass_needed_n9": float(n_needed_fixed_n9),
            "n_fixed_mass_needed_n12": float(n_needed_fixed_n12),
        },
        "kk_tower_5d_test": {
            "thick_10tev_k1_x_lp_h0": x_lp_k1,
            "thick_10tev_k1_mu_lp_gev": float(x_lp_k1 * P29_THICK_INV_H0_GEV),
            "thick_10tev_k2_chiral_x_lp_h0": x_lp_k2,
            "thick_10tev_k2_chiral_mu_lp_gev": float(x_lp_k2 * P29_THICK_INV_H0_GEV),
            "kk_disc_k1_at_x200": kk_disc_200,
            "kk_cont_k1_at_x200": kk_cont_200,
            "thin_x6_k1_delta": _kk_tower_delta_inv_alpha(6.0, sum_nc_q2, multiplicity_k=1),
            "thin_x9_k1_delta": _kk_tower_delta_inv_alpha(9.0, sum_nc_q2, multiplicity_k=1),
            "thin_x10_k1_delta": _kk_tower_delta_inv_alpha(10.0, sum_nc_q2, multiplicity_k=1),
            "thin_x6_k2_delta": _kk_tower_delta_inv_alpha(6.0, sum_nc_q2, multiplicity_k=2),
            "thin_x9_k2_delta": _kk_tower_delta_inv_alpha(9.0, sum_nc_q2, multiplicity_k=2),
            "thin_x10_k2_delta": _kk_tower_delta_inv_alpha(10.0, sum_nc_q2, multiplicity_k=2),
        },
    }


def _check_p29a(a: Dict[str, Any]) -> bool:
    exp_top = {
        "sympy_rg_identities", "sm_fermion_sums", "pure_qed_running",
        "sm_ew_running", "pure_induced_p26_mustfail", "kk_tower_5d_test", "passed",
    }
    if not isinstance(a, dict) or set(a.keys()) != exp_top:
        return False
    sy, sf, pq, ew, pi, kk = (
        a["sympy_rg_identities"], a["sm_fermion_sums"], a["pure_qed_running"],
        a["sm_ew_running"], a["pure_induced_p26_mustfail"], a["kk_tower_5d_test"],
    )
    if not all(isinstance(x, dict) for x in (sy, sf, pq, ew, pi, kk)):
        return False

    exp_sy = {"qed_2loop_conversion_exact", "ew_matching_exact", "kk_5d_continuum_integral_exact", "p26_monotone_ratio_exact"}
    if set(sy.keys()) != exp_sy or not all(_is_bool(sy[k], True) for k in exp_sy):
        return False

    s2_e = float(sum(nc * (q ** 2) for _, _, nc, q in P29_SM_FERMIONS))
    s4_e = float(sum(nc * (q ** 4) for _, _, nc, q in P29_SM_FERMIONS))
    dah_e = float(sum(
        (2.0 * nc * (q ** 2) / (3.0 * math.pi)) * math.log(P29_MZ_GEV / m_f) / P29_ALPHA_EM_INV_0
        for name, m_f, nc, q in P29_SM_FERMIONS if name in ("u", "d", "s", "c", "b")
    ))
    exp_sf = {"sum_nc_q2", "sum_nc_q4", "delta_alpha_had5_step_mz", "delta_alpha_had5_dispersive_ref"}
    if set(sf.keys()) != exp_sf or not all(_is_finite_real(sf[k]) for k in exp_sf):
        return False
    if not (_close_exact(sf["sum_nc_q2"], s2_e, 1.0e-12, 1.0e-12)
            and _close_exact(sf["sum_nc_q4"], s4_e, 1.0e-12, 1.0e-12)
            and _close_exact(sf["delta_alpha_had5_step_mz"], dah_e, 1.0e-12, 1.0e-12)
            and _close_exact(sf["delta_alpha_had5_dispersive_ref"], P29_DELTA_ALPHA_HAD5_DISPERSIVE_REF, 1.0e-12, 1.0e-12)):
        return False

    exp_pq = {
        "inv_a_mz_1l_analytic", "inv_a_mz_1l_ode_err", "inv_a_10tev_1l", "inv_a_10tev_2l",
        "inv_a_lamg_1l_analytic", "inv_a_lamg_1l_ode_err", "inv_a_lamg_2l",
        "inv_a_lamg_2l_ode_conv_rel", "delta_1loop_to_lamg", "two_loop_shift_at_lamg",
        "log10_landau_pole_1l_gev",
    }
    if set(pq.keys()) != exp_pq or not all(_is_finite_real(pq[k]) for k in exp_pq):
        return False
    mz_an_e = _run_qed_1loop_analytic(P29_MZ_GEV)
    mz_ode_e = _run_qed_rg(P29_MZ_GEV, include_2loop=False, rtol=1.0e-13)
    mz_err_e = abs(mz_ode_e - mz_an_e)
    t10_an_e = _run_qed_1loop_analytic(P29_THICK_INV_H0_GEV)
    t10_2l_e = _run_qed_rg(P29_THICK_INV_H0_GEV, include_2loop=True, rtol=1.0e-13)
    lg_an_e = _run_qed_1loop_analytic(P29_LAM_GRAIN_GEV)
    lg_ode_e = _run_qed_rg(P29_LAM_GRAIN_GEV, include_2loop=False, rtol=1.0e-13)
    lg_err_e = abs(lg_ode_e - lg_an_e)
    lg_2l_e = _run_qed_rg(P29_LAM_GRAIN_GEV, include_2loop=True, rtol=1.0e-13)
    lg_2l_c_e = _run_qed_rg(P29_LAM_GRAIN_GEV, include_2loop=True, rtol=1.0e-10)
    lg_conv_e = abs(lg_2l_e - lg_2l_c_e) / abs(lg_2l_e)
    sum_w_lnm = sum(nc * (q ** 2) * math.log(m_f) for _, m_f, nc, q in P29_SM_FERMIONS)
    lp_1l_e = ((P29_ALPHA_EM_INV_0 * 3.0 * math.pi / 2.0 + sum_w_lnm) / s2_e) / math.log(10.0)
    if not (_close_exact(pq["inv_a_mz_1l_analytic"], mz_an_e, 1.0e-10, 1.0e-12)
            and _in_range(pq["inv_a_mz_1l_ode_err"], 0.0, 1.0e-9)
            and _close_exact(pq["inv_a_mz_1l_ode_err"], mz_err_e, 1.0e-14, 1.0e-6)
            and _close_exact(pq["inv_a_10tev_1l"], t10_an_e, 1.0e-10, 1.0e-12)
            and _close_exact(pq["inv_a_10tev_2l"], t10_2l_e, 1.0e-9, 1.0e-11)
            and float(pq["inv_a_10tev_2l"]) < float(pq["inv_a_10tev_1l"])
            and _close_exact(pq["inv_a_lamg_1l_analytic"], lg_an_e, 1.0e-10, 1.0e-12)
            and _in_range(pq["inv_a_lamg_1l_ode_err"], 0.0, 1.0e-9)
            and _close_exact(pq["inv_a_lamg_1l_ode_err"], lg_err_e, 1.0e-14, 1.0e-6)
            and _close_exact(pq["inv_a_lamg_2l"], lg_2l_e, 1.0e-9, 1.0e-11)
            and float(pq["inv_a_lamg_2l"]) < float(pq["inv_a_lamg_1l_analytic"])
            and _in_range(pq["inv_a_lamg_2l_ode_conv_rel"], 0.0, 1.0e-8)
            and _close_exact(pq["inv_a_lamg_2l_ode_conv_rel"], lg_conv_e, 1.0e-14, 1.0e-6)
            and _close_exact(pq["delta_1loop_to_lamg"], P29_ALPHA_EM_INV_0 - lg_an_e, 1.0e-10, 1.0e-12)
            and _close_exact(pq["two_loop_shift_at_lamg"], lg_an_e - lg_2l_e, 1.0e-10, 1.0e-10)
            and _close_exact(pq["log10_landau_pole_1l_gev"], lp_1l_e, 1.0e-10, 1.0e-12)
            and float(pq["log10_landau_pole_1l_gev"]) > 30.0):
        return False

    exp_ew = {
        "yt_at_mz_matched", "yt_at_mt_check",
        "inv_a_em_10tev_1l", "inv_a_em_10tev_2l", "inv_a_y_lamg_2l",
        "inv_a_2_lamg_2l", "inv_a_3_lamg_2l", "inv_a_em_lamg_1l",
        "inv_a_em_lamg_2l", "inv_a_em_lamg_2l_ode_conv_rel",
    }
    if set(ew.keys()) != exp_ew or not all(_is_finite_real(ew[k]) for k in exp_ew):
        return False
    yt_mz_e = _match_yt_mz_for_mt(two_loop=True, rtol=1.0e-13)
    yt_mz_ce = _match_yt_mz_for_mt(two_loop=True, rtol=1.0e-10)
    yt_mz_1e = _match_yt_mz_for_mt(two_loop=False, rtol=1.0e-13)
    yt_mt_e = _run_sm_ew_rg_raw(yt_mz_e, P29_MT_GEV, two_loop=True, rtol=1.0e-13)[4]
    ew1_10t_e = _run_sm_ew_rg_raw(yt_mz_1e, P29_THICK_INV_H0_GEV, two_loop=False, rtol=1.0e-13)
    ew2_10t_e = _run_sm_ew_rg_raw(yt_mz_e, P29_THICK_INV_H0_GEV, two_loop=True, rtol=1.0e-13)
    ew1_lg_e = _run_sm_ew_rg_raw(yt_mz_1e, P29_LAM_GRAIN_GEV, two_loop=False, rtol=1.0e-13)
    ew2_lg_e = _run_sm_ew_rg_raw(yt_mz_e, P29_LAM_GRAIN_GEV, two_loop=True, rtol=1.0e-13)
    ew2_lg_ce = _run_sm_ew_rg_raw(yt_mz_ce, P29_LAM_GRAIN_GEV, two_loop=True, rtol=1.0e-10)
    ew_conv_e = abs(ew2_lg_e[3] - ew2_lg_ce[3]) / abs(ew2_lg_e[3])
    if not (_close_exact(ew["yt_at_mz_matched"], yt_mz_e, 1.0e-10, 1.0e-10)
            and _close_exact(ew["yt_at_mt_check"], P29_YT_AT_MT, 1.0e-11, 1.0e-11)
            and _close_exact(ew["yt_at_mt_check"], yt_mt_e, 1.0e-12, 1.0e-12)
            and _close_exact(ew["inv_a_em_10tev_1l"], ew1_10t_e[3], 1.0e-9, 1.0e-11)
            and _close_exact(ew["inv_a_em_10tev_2l"], ew2_10t_e[3], 1.0e-9, 1.0e-11)
            and _close_exact(ew["inv_a_y_lamg_2l"], ew2_lg_e[0], 1.0e-9, 1.0e-11)
            and _close_exact(ew["inv_a_2_lamg_2l"], ew2_lg_e[1], 1.0e-9, 1.0e-11)
            and _close_exact(ew["inv_a_3_lamg_2l"], ew2_lg_e[2], 1.0e-9, 1.0e-11)
            and _close_exact(ew["inv_a_em_lamg_1l"], ew1_lg_e[3], 1.0e-9, 1.0e-11)
            and _close_exact(ew["inv_a_em_lamg_2l"], ew2_lg_e[3], 1.0e-9, 1.0e-11)
            and abs(float(ew["inv_a_em_lamg_2l"]) - (float(ew["inv_a_y_lamg_2l"]) + float(ew["inv_a_2_lamg_2l"]))) < 1.0e-11
            and _in_range(ew["inv_a_em_lamg_2l_ode_conv_rel"], 0.0, 1.0e-8)
            and _close_exact(ew["inv_a_em_lamg_2l_ode_conv_rel"], ew_conv_e, 1.0e-14, 1.0e-6)):
        return False

    exp_pi = {
        "self_consistent_scan", "monotone_decreasing", "max_total_inva_at_n9",
        "shortfall_factor_vs_qed", "n_fixed_mass_needed_n9", "n_fixed_mass_needed_n12",
    }
    if set(pi.keys()) != exp_pi:
        return False
    if not (_is_bool(pi["monotone_decreasing"], True) and isinstance(pi["self_consistent_scan"], dict)):
        return False
    if not all(_is_finite_real(pi[k]) for k in ("max_total_inva_at_n9", "shortfall_factor_vs_qed", "n_fixed_mass_needed_n9", "n_fixed_mass_needed_n12")):
        return False
    scan = pi["self_consistent_scan"]
    if set(scan.keys()) != {f"N_{n}" for n in P29_PROBE26_NCHI_SCAN}:
        return False
    exp_prow = {"n_chi", "v_star", "gap_resid", "d_inva_per_dirac_constituent", "d_inva_total_self_consistent"}
    refs_p26: Dict[int, Dict[str, Any]] = {}
    for nc_val in P29_PROBE26_NCHI_SCAN:
        row = scan[f"N_{nc_val}"]
        if not isinstance(row, dict) or set(row.keys()) != exp_prow:
            return False
        if not (type(row["n_chi"]) is int and row["n_chi"] == nc_val):
            return False
        if not all(_is_finite_real(row[k]) for k in exp_prow if k != "n_chi"):
            return False
        ref = _solve_probe26_self_consistent_n(nc_val)
        refs_p26[nc_val] = ref
        if not _close_exact(row["v_star"], ref["v_star"], 1.0e-11, 1.0e-11):
            return False
        actual_resid = abs(float(nc_val) * _probe26_w_gap(float(row["v_star"]) ** 2) - P29_PROBE26_GAP_RHS)
        resid_ok = (
            (float(row["gap_resid"]) == 0.0)
            if actual_resid == 0.0
            else (float(row["gap_resid"]) > 0.0 and _close_exact(row["gap_resid"], actual_resid, 3.0e-15, 1.0e-6))
        )
        if not (_in_range(row["gap_resid"], 0.0, 1.0e-12)
                and resid_ok
                and _close_exact(row["d_inva_per_dirac_constituent"], ref["d_inva_per_dirac_constituent"], 1.0e-11, 1.0e-11)
                and _close_exact(row["d_inva_total_self_consistent"], ref["d_inva_total_self_consistent"], 1.0e-11, 1.0e-11)):
            return False
    max_t_e = refs_p26[9]["d_inva_total_self_consistent"]
    sf_e = lg_2l_e / max_t_e
    nf9_e = lg_2l_e / refs_p26[9]["d_inva_per_dirac_constituent"]
    nf12_e = lg_2l_e / refs_p26[12]["d_inva_per_dirac_constituent"]
    if not (_close_exact(pi["max_total_inva_at_n9"], max_t_e, 1.0e-11, 1.0e-11)
            and float(pi["max_total_inva_at_n9"]) < 5.0
            and _close_exact(pi["shortfall_factor_vs_qed"], sf_e, 1.0e-9, 1.0e-9)
            and float(pi["shortfall_factor_vs_qed"]) > 15.0
            and _close_exact(pi["n_fixed_mass_needed_n9"], nf9_e, 1.0e-9, 1.0e-9)
            and _close_exact(pi["n_fixed_mass_needed_n12"], nf12_e, 1.0e-9, 1.0e-9)):
        return False

    exp_kk = {
        "thick_10tev_k1_x_lp_h0", "thick_10tev_k1_mu_lp_gev",
        "thick_10tev_k2_chiral_x_lp_h0", "thick_10tev_k2_chiral_mu_lp_gev",
        "kk_disc_k1_at_x200", "kk_cont_k1_at_x200",
        "thin_x6_k1_delta", "thin_x9_k1_delta", "thin_x10_k1_delta",
        "thin_x6_k2_delta", "thin_x9_k2_delta", "thin_x10_k2_delta",
    }
    if set(kk.keys()) != exp_kk or not all(_is_finite_real(kk[k]) for k in exp_kk):
        return False
    x1_e = float(spo.brentq(lambda x: t10_2l_e - (s2_e / (3.0 * math.pi)) * 2.0 * math.log(max(x, 1.0)) - _kk_tower_delta_inv_alpha(x, s2_e, 1), 10.0, 500.0, xtol=1.0e-12, rtol=1.0e-12))
    x2_e = float(spo.brentq(lambda x: t10_2l_e - (s2_e / (3.0 * math.pi)) * 2.0 * math.log(max(x, 1.0)) - _kk_tower_delta_inv_alpha(x, s2_e, 2), 10.0, 500.0, xtol=1.0e-12, rtol=1.0e-12))
    kk200_d = _kk_tower_delta_inv_alpha(200.0, s2_e, 1)
    kk200_c = (2.0 * s2_e / (3.0 * (math.pi ** 2))) * 200.0
    if not (_close_exact(kk["thick_10tev_k1_x_lp_h0"], x1_e, 1.0e-8, 1.0e-9)
            and _close_exact(kk["thick_10tev_k1_mu_lp_gev"], x1_e * P29_THICK_INV_H0_GEV, 1.0e-4, 1.0e-9)
            and _close_exact(kk["thick_10tev_k2_chiral_x_lp_h0"], x2_e, 1.0e-8, 1.0e-9)
            and _close_exact(kk["thick_10tev_k2_chiral_mu_lp_gev"], x2_e * P29_THICK_INV_H0_GEV, 1.0e-4, 1.0e-9)
            and float(kk["thick_10tev_k2_chiral_x_lp_h0"]) < P29_RYUTOV_MIN_X < float(kk["thick_10tev_k1_x_lp_h0"])
            and _close_exact(kk["kk_disc_k1_at_x200"], kk200_d, 1.0e-10, 1.0e-11)
            and _close_exact(kk["kk_cont_k1_at_x200"], kk200_c, 1.0e-10, 1.0e-11)
            and float(kk["kk_disc_k1_at_x200"]) < float(kk["kk_cont_k1_at_x200"])
            and _close_exact(kk["thin_x6_k1_delta"], _kk_tower_delta_inv_alpha(6.0, s2_e, 1), 1.0e-11, 1.0e-11)
            and _close_exact(kk["thin_x9_k1_delta"], _kk_tower_delta_inv_alpha(9.0, s2_e, 1), 1.0e-11, 1.0e-11)
            and _close_exact(kk["thin_x10_k1_delta"], _kk_tower_delta_inv_alpha(10.0, s2_e, 1), 1.0e-11, 1.0e-11)
            and _close_exact(kk["thin_x6_k2_delta"], _kk_tower_delta_inv_alpha(6.0, s2_e, 2), 1.0e-11, 1.0e-11)
            and _close_exact(kk["thin_x9_k2_delta"], _kk_tower_delta_inv_alpha(9.0, s2_e, 2), 1.0e-11, 1.0e-11)
            and _close_exact(kk["thin_x10_k2_delta"], _kk_tower_delta_inv_alpha(10.0, s2_e, 2), 1.0e-11, 1.0e-11)):
        return False
    return True


def run_p29a() -> Dict[str, Any]:
    res = _compute_p29a_rg_and_kills()
    res["passed"] = False
    res["passed"] = _check_p29a(res)
    return res


# =============================================================================
# MODULE P29B: PATH A — 5D COMPACT U(1) MF SLAB & MONOPOLE KERNEL DIAGNOSTICS
# =============================================================================

def _lattice_green_origin(dim: int) -> float:
    """Exact d-dimensional hypercubic lattice Green constant G_d(0) = int_0^oo [e^{-2t} I_0(2t)]^d dt."""
    val, _ = spi.quad(lambda t: float(spsp.i0e(2.0 * t)) ** dim, 0.0, np.inf, limit=400, epsabs=1.0e-13, epsrel=1.0e-13)
    return float(val)


def _lattice_green_origin_compact(dim: int) -> float:
    """Independent compact-interval quadrature of G_d(0) via t = u / (1 - u) on u in [0, 1)."""
    def _integrand(u: float) -> float:
        om = 1.0 - u
        if om <= 1.0e-15:
            return 0.0
        return (float(spsp.i0e(2.0 * u / om)) ** dim) / (om * om)
    val, _ = spi.quad(_integrand, 0.0, 1.0, limit=400, epsabs=1.0e-13, epsrel=1.0e-13)
    return float(val)


def _lattice_green_nearest_neighbor(dim: int) -> float:
    """Exact nearest-neighbor lattice Green value G_d(e_hat) = int_0^oo [e^{-2t} I_0(2t)]^{d-1} [e^{-2t} I_1(2t)] dt."""
    val, _ = spi.quad(
        lambda t: (float(spsp.i0e(2.0 * t)) ** (dim - 1)) * float(spsp.i1e(2.0 * t)),
        0.0, np.inf, limit=400, epsabs=1.0e-13, epsrel=1.0e-13,
    )
    return float(val)


def _lattice_green_5d_w_sep(dw: int) -> float:
    """Exact homogeneous 5D lattice Green value G_5(dw * w_hat) = int_0^oo [e^{-2t} I_0(2t)]^4 [e^{-2t} I_{dw}(2t)] dt."""
    val, _ = spi.quad(
        lambda t: (float(spsp.i0e(2.0 * t)) ** 4) * float(spsp.ive(dw, 2.0 * t)),
        0.0, np.inf, limit=400, epsabs=1.0e-13, epsrel=1.0e-13,
    )
    return float(val)


def _lattice_green_5d_slab_avg(n_lay: int) -> float:
    """Exact infinite-5D N-layer averaged kernel (1/N) sum_{i,j=1}^N G_5((i-j) w_hat)."""
    total = _lattice_green_5d_w_sep(0)
    for d in range(1, n_lay):
        total += 2.0 * (1.0 - float(d) / float(n_lay)) * _lattice_green_5d_w_sep(d)
    return float(total)


def _mf_uniform_free_energy(bp: float, bt: float, up: float, ut: float) -> float:
    hp = 6.0 * bp * (up ** 3) + 2.0 * bt * up * (ut ** 2)
    ht = 8.0 * bt * (up ** 2) * ut
    ln_i0p = math.log(float(spsp.i0e(hp))) + abs(hp)
    ln_i0t = math.log(float(spsp.i0e(ht))) + abs(ht)
    return float(-6.0 * bp * (up ** 4) - 4.0 * bt * (up ** 2) * (ut ** 2) + 4.0 * (hp * up - ln_i0p) + (ht * ut - ln_i0t))


def _solve_uniform_5d_mf(bp: float, bt: float) -> Tuple[float, float, float, float]:
    """
    Lowest converged stationary free energy among tested branches of uniform anisotropic 5D compact U(1) MF.
    Uses Picard iteration followed by Powell-hybrid root polishing (hybr) plus an analytical near-pitchfork
    seed when 4 * bt * u_par^2 > 1 so slowly converging transverse bifurcations (e.g. 1.001x beta_perp_max)
    converge cleanly to machine precision.
    """
    best = (0.0, 0.0, 0.0, 0.0)

    def _eval_resid(up_v: float, ut_v: float) -> Tuple[float, float]:
        if not (abs(up_v) < 1.0e4 and abs(ut_v) < 1.0e4):
            return 1.0e6, 1.0e6
        hp = 6.0 * bp * (up_v ** 3) + 2.0 * bt * up_v * (ut_v ** 2)
        ht = 8.0 * bt * (up_v ** 2) * ut_v
        return float(spsp.i1e(hp) / spsp.i0e(hp)) - up_v, float(spsp.i1e(ht) / spsp.i0e(ht)) - ut_v

    def _consider(up_c: float, ut_c: float) -> None:
        nonlocal best
        up_a, ut_a = abs(float(up_c)), abs(float(ut_c))
        if up_a < 1.0e-12:
            up_a = 0.0
        if ut_a < 1.0e-12:
            ut_a = 0.0
        if (up_a == 0.0 and ut_a == 0.0) or not (0.0 <= up_a <= 1.0 and 0.0 <= ut_a <= 1.0):
            return
        r1, r2 = _eval_resid(up_a, ut_a)
        res = max(abs(r1), abs(r2))
        if res >= 1.0e-12:
            return
        f_val = _mf_uniform_free_energy(bp, bt, up_a, ut_a)
        if f_val < best[2]:
            best = (up_a, ut_a, f_val, res)

    # First solve pure 4D layer branch (ut = 0) accurately to seed any transverse bifurcation
    u_par_layer = 0.0
    for up0 in (0.92, 0.55):
        up = up0
        for _ in range(500):
            hp = 6.0 * bp * (up ** 3)
            up_n = float(spsp.i1e(hp) / spsp.i0e(hp))
            if abs(up_n - up) < 1.0e-14:
                up = up_n
                break
            up = up_n
        sol_1d = spo.root(lambda z: float(spsp.i1e(6.0 * bp * (z[0] ** 3)) / spsp.i0e(6.0 * bp * (z[0] ** 3))) - z[0], [up], method="hybr", tol=1.0e-14)
        if sol_1d.success:
            u_cand = abs(float(sol_1d.x[0]))
            _consider(u_cand, 0.0)
            if u_cand > u_par_layer:
                u_par_layer = u_cand
        _consider(up, 0.0)

    # Now search 2D (u_par, u_perp) branches with Picard + hybr root polishing
    seeds: List[Tuple[float, float]] = [(0.92, 0.92), (0.55, 0.55)]
    if u_par_layer > 0.1 and bt > 0.0:
        excess = 4.0 * bt * (u_par_layer ** 2) - 1.0
        if excess > 0.0:
            ut_bif = min(0.95, max(1.0e-4, math.sqrt(2.0 * excess)))
            seeds.append((u_par_layer, ut_bif))
            seeds.append((u_par_layer, 0.5 * ut_bif))

    for up0, ut0 in seeds:
        up, ut = up0, ut0
        for _ in range(2000):
            r1, r2 = _eval_resid(up, ut)
            up += r1
            ut += r2
            if max(abs(r1), abs(r2)) < 1.0e-14:
                break
        _consider(up, ut)
        # Always polish with Newton/Powell hybr from Picard endpoint AND initial seed
        for s_up, s_ut in ((up, ut), (up0, ut0)):
            sol = spo.root(lambda z: _eval_resid(float(z[0]), float(z[1])), [s_up, s_ut], method="hybr", tol=1.0e-14)
            if sol.success:
                _consider(float(sol.x[0]), float(sol.x[1]))

    return best


def _solve_inhom_slab_mf(l_sites: int, n_lay: int, beta_in: float, beta_bulk: float) -> Dict[str, Any]:
    """
    Inhomogeneous 1D-w 5D compact U(1) mean-field solver comparing all_hot, slab_only,
    bulk_only, and confined (u=0) branches, selecting the true lowest converged free energy
    among tested stationary branches (no artificial slab-center filtering!).
    """
    i0 = (l_sites - n_lay) // 2
    i1 = i0 + n_lay
    bp = np.full(l_sites, beta_bulk, dtype=np.float64)
    bp[i0:i1] = beta_in
    bt = np.full(l_sites - 1, beta_bulk, dtype=np.float64)
    if n_lay > 1:
        bt[i0:i1 - 1] = beta_in

    def _run_branch(up0: np.ndarray, ut0: np.ndarray) -> Tuple[np.ndarray, np.ndarray, float, float]:
        up, ut = up0.copy(), ut0.copy()
        resid = 1.0
        for _ in range(6000):
            hp = 6.0 * bp * (up ** 3)
            hp[:-1] += bt * up[1:] * (ut ** 2)
            hp[1:] += bt * up[:-1] * (ut ** 2)
            ht = 8.0 * bt * up[:-1] * up[1:] * ut
            up_n = spsp.i1e(hp) / spsp.i0e(hp)
            ut_n = spsp.i1e(ht) / spsp.i0e(ht)
            resid = max(float(np.max(np.abs(up_n - up))), float(np.max(np.abs(ut_n - ut))))
            up, ut = up_n, ut_n
            if resid < 1.0e-13:
                break
        hp = 6.0 * bp * (up ** 3)
        hp[:-1] += bt * up[1:] * (ut ** 2)
        hp[1:] += bt * up[:-1] * (ut ** 2)
        ht = 8.0 * bt * up[:-1] * up[1:] * ut
        f_tot = float(
            -np.sum(6.0 * bp * (up ** 4))
            - np.sum(4.0 * bt * up[:-1] * up[1:] * (ut ** 2))
            + np.sum(4.0 * (hp * up - (np.log(spsp.i0e(hp)) + np.abs(hp))))
            + np.sum(ht * ut - (np.log(spsp.i0e(ht)) + np.abs(ht)))
        )
        return up, ut, f_tot, resid

    starts: List[Tuple[np.ndarray, np.ndarray]] = []
    # 1. all_hot
    starts.append((np.full(l_sites, 0.92), np.full(l_sites - 1, 0.92)))
    # 2. slab_only
    up_s0 = np.zeros(l_sites)
    up_s0[i0:i1] = 0.92
    ut_s0 = np.zeros(l_sites - 1)
    if n_lay > 1:
        ut_s0[i0:i1 - 1] = 0.92
    starts.append((up_s0, ut_s0))
    # 3. bulk_only (catches slab-confined / bulk-ordered regimes like Codex's counterexample!)
    up_b0 = np.full(l_sites, 0.92)
    up_b0[i0:i1] = 0.0
    ut_b0 = np.full(l_sites - 1, 0.92)
    ut_b0[max(0, i0 - 1):min(l_sites - 1, i1)] = 0.0
    starts.append((up_b0, ut_b0))

    best_ord: Tuple[np.ndarray, np.ndarray, float, float] | None = None
    for u0, v0 in starts:
        cand = _run_branch(u0, v0)
        if cand[3] < 1.0e-12 and float(np.max(cand[0])) > 0.1:
            if best_ord is None or cand[2] < best_ord[2]:
                best_ord = cand
    if best_ord is None:
        up_ord = np.zeros(l_sites)
        ut_ord = np.zeros(l_sites - 1)
        f_ord = 0.0
        r_ord = 0.0
    else:
        up_ord, ut_ord, f_ord, r_ord = best_ord
    # Literal lowest converged free energy among tested branches vs confined F = 0
    if f_ord < 0.0:
        up_gl, ut_gl, f_gl, r_gl = up_ord, ut_ord, f_ord, r_ord
        ordered_wins = True
    else:
        up_gl = np.zeros(l_sites)
        ut_gl = np.zeros(l_sites - 1)
        f_gl = 0.0
        r_gl = 0.0
        ordered_wins = False

    slab_ordered = bool(float(np.max(up_gl[i0:i1])) > 0.5)
    bulk_confined = bool(
        float(np.max(np.abs(up_gl[:i0]))) == 0.0
        and float(np.max(np.abs(up_gl[i1:]))) == 0.0
    )
    inv_a_raw = float(4.0 * math.pi * n_lay * beta_in) if slab_ordered else 0.0
    inv_a_tad_slab = float(4.0 * math.pi * np.sum(bp[i0:i1] * (up_gl[i0:i1] ** 4))) if slab_ordered else 0.0
    inv_a_tad_all = float(4.0 * math.pi * np.sum(bp * (up_gl ** 4))) if ordered_wins else 0.0

    return {
        "n_lay": int(n_lay),
        "f_ordered_branch": float(f_ord),
        "f_global_min": float(f_gl),
        "ordered_wins": ordered_wins,
        "slab_ordered": slab_ordered,
        "bulk_confined": bulk_confined,
        "mf_resid": float(r_gl),
        "u_par_slab_center": float(up_gl[(i0 + i1) // 2]),
        "u_perp_slab_internal": float(ut_gl[i0]) if n_lay > 1 else 0.0,
        "u_par_bulk_edge": float(up_gl[i0 - 1]),
        "u_perp_bulk_edge": float(ut_gl[i0 - 1]),
        "u_par_bulk_far": float(up_gl[0]),
        "inv_alpha_bare_raw": inv_a_raw,
        "inv_alpha_tadpole_slab": inv_a_tad_slab,
        "inv_alpha_tadpole_total_box": inv_a_tad_all,
    }


def _compute_p29b_path_a_layer_phase(inv_a_qed_lg: float, inv_a_ew_lg: float) -> Dict[str, Any]:
    # --- 1. SymPy Mean-Field Stationarity (ALL 6 vars), 3/4 Ratio, Transverse Limit, Spectral Bound ---
    bp0, bp1, bt0, up0, up1, ut0, hp0, hp1, ht0 = sp.symbols("bp0 bp1 bt0 up0 up1 ut0 hp0 hp1 ht0", positive=True)
    lnI0 = sp.Function("lnI0")
    F_2lay = (
        -6 * bp0 * (up0 ** 4) - 6 * bp1 * (up1 ** 4)
        - 4 * bt0 * up0 * up1 * (ut0 ** 2)
        + 4 * (hp0 * up0 - lnI0(hp0)) + 4 * (hp1 * up1 - lnI0(hp1))
        + (ht0 * ut0 - lnI0(ht0))
    )
    el_up0 = sp.simplify(sp.diff(F_2lay, up0) / 4 - (hp0 - (6 * bp0 * (up0 ** 3) + bt0 * up1 * (ut0 ** 2))))
    el_up1 = sp.simplify(sp.diff(F_2lay, up1) / 4 - (hp1 - (6 * bp1 * (up1 ** 3) + bt0 * up0 * (ut0 ** 2))))
    el_ut0 = sp.simplify(sp.diff(F_2lay, ut0) - (ht0 - 8 * bt0 * up0 * up1 * ut0))
    el_hp0 = sp.simplify(sp.diff(F_2lay, hp0) / 4 - (up0 - sp.diff(lnI0(hp0), hp0)))
    el_hp1 = sp.simplify(sp.diff(F_2lay, hp1) / 4 - (up1 - sp.diff(lnI0(hp1), hp1)))
    el_ht0 = sp.simplify(sp.diff(F_2lay, ht0) - (ut0 - sp.diff(lnI0(ht0), ht0)))
    sympy_mf_all6_exact = bool(all(expr == 0 for expr in (el_up0, el_up1, el_ut0, el_hp0, el_hp1, el_ht0)))

    b_s, u_s = sp.symbols("b_s u_s", positive=True)
    F_4d_u = -6 * b_s * (u_s ** 4) + 4 * ((6 * b_s * (u_s ** 3)) * u_s - lnI0(6 * b_s * (u_s ** 3)))
    F_5d_u = -10 * b_s * (u_s ** 4) + 5 * ((8 * b_s * (u_s ** 3)) * u_s - lnI0(8 * b_s * (u_s ** 3)))
    sympy_ratio_3_4_exact = bool(sp.simplify(F_5d_u - sp.Rational(5, 4) * F_4d_u.subs(b_s, sp.Rational(4, 3) * b_s)) == 0)

    # Exact transverse stability limit from linearizing I_1(h_t)/I_0(h_t) = h_t/2 + O(h_t^3) with h_t = 8 bt u_par^2 u_t:
    bt_s, up_s, ut_s = sp.symbols("bt_s up_s ut_s", positive=True)
    lin_ut = sp.simplify(sp.Rational(1, 2) * (8 * bt_s * (up_s ** 2) * ut_s) - ut_s)
    bt_crit_sym = sp.solve(lin_ut, bt_s)[0]
    sympy_transverse_limit_exact = bool(sp.simplify(bt_crit_sym - 1 / (4 * (up_s ** 2))) == 0)

    # Exact 4D lattice Laplacian upper bound max_{k in [-pi,pi]^4} sum_{mu=1}^4 4 sin^2(k_mu/2) = 16 -> G_4 >= 1/16:
    k1, k2, k3, k4 = sp.symbols("k1 k2 k3 k4", real=True)
    lam_4d = sum(4 * sp.sin(km / 2) ** 2 for km in (k1, k2, k3, k4))
    sympy_spectral_bound_exact = bool(sp.simplify(lam_4d.subs({k1: sp.pi, k2: sp.pi, k3: sp.pi, k4: sp.pi}) - 16) == 0)

    # --- 2. Live Uniform 5D Anisotropic Mean-Field Phase Diagram ---
    beta_4c_mf = float(spo.brentq(lambda b: _solve_uniform_5d_mf(b, 0.0)[2] + 1.0e-12, 0.6, 1.8, xtol=1.0e-13, rtol=1.0e-13))
    beta_5c_mf = float(spo.brentq(lambda b: _solve_uniform_5d_mf(b, b)[2] + 1.0e-12, 0.5, 1.5, xtol=1.0e-13, rtol=1.0e-13))
    bp_layer_test = 1.40
    p_conf = _solve_uniform_5d_mf(0.40, 0.40)
    p_layer = _solve_uniform_5d_mf(bp_layer_test, 0.25)
    p_deconf5 = _solve_uniform_5d_mf(bp_layer_test, 0.60)
    # Exact analytical stability limit beta_perp_max = 1 / (4 u_par^2) verified at 0.99x, 1.001x, and 1.01x!
    beta_perp_max_exact = 1.0 / (4.0 * (p_layer[0] ** 2))
    p_below_crit = _solve_uniform_5d_mf(bp_layer_test, 0.99 * beta_perp_max_exact)
    p_near_above_crit = _solve_uniform_5d_mf(bp_layer_test, 1.001 * beta_perp_max_exact)
    p_above_crit = _solve_uniform_5d_mf(bp_layer_test, 1.01 * beta_perp_max_exact)

    # --- 3. Live Inhomogeneous 1D-w Finite-N_lay Crystal Slab in Confining Bulk ---
    scan_qed: Dict[str, Dict[str, Any]] = {}
    for nl in P29B_NLAY_QED_SCAN:
        scan_qed[f"N_{nl}"] = _solve_inhom_slab_mf(P29B_L_BASE, nl, P29B_BETA_IN_QED, P29B_BETA_BULK_CONF)
    n6_wide = _solve_inhom_slab_mf(P29B_L_WIDE, 6, P29B_BETA_IN_QED, P29B_BETA_BULK_CONF)
    n6_box_conv = abs(scan_qed["N_6"]["f_global_min"] - n6_wide["f_global_min"]) / abs(scan_qed["N_6"]["f_global_min"])

    scan_ew: Dict[str, Dict[str, Any]] = {}
    for nl in P29B_NLAY_EW_SCAN:
        scan_ew[f"N_{nl}"] = _solve_inhom_slab_mf(P29B_L_BASE, nl, P29B_BETA_IN_EW, P29B_BETA_BULK_CONF)

    bulk_deconf_mf = _solve_inhom_slab_mf(P29B_L_BASE, 8, P29B_BETA_IN_EW, P29B_BETA_BULK_DECONF)
    # Codex minimizer control: slab confined (0.01) inside ordered bulk (1.00) -> MUST pick F < 0!
    slab_conf_bulk_ord_mf = _solve_inhom_slab_mf(P29B_L_BASE, 6, 0.01, P29B_BETA_BULK_DECONF)

    # --- 4. Exact 4D Plaquette / Spectral-Bound / Guth-1980 & Finite-N Slab Kernel Diagnostics ---
    g3d_0 = _lattice_green_origin(3)
    g4d_0 = _lattice_green_origin(4)
    g5d_0 = _lattice_green_origin(5)
    g4d_comp = _lattice_green_origin_compact(4)
    g4d_quad_conv = abs(g4d_0 - g4d_comp) / g4d_0
    g4d_nn = _lattice_green_nearest_neighbor(4)
    plaq4_exact_qform = 4.0 * (g4d_0 - g4d_nn)   # Exact 4[G_4(0) - G_4(e_hat)] = 0.500
    plaq4_naive_diag = 4.0 * g4d_0               # Overestimates exact 4-link action by +23.95%!
    plaq4_spectral_lb = 4.0 / 16.0               # Rigorous spectral lower bound L/16 = 0.250 <= 0.500

    # Exact infinite-5D N-layer averaged kernel G5_avg(N)
    g5_avg_n1 = _lattice_green_5d_slab_avg(1)
    g5_avg_n6 = _lattice_green_5d_slab_avg(6)
    g5_avg_n9 = _lattice_green_5d_slab_avg(9)

    # Homogeneous 4D Villain comparison vs Guth (1980) rigorous bound (e^2 < 0.168) and rigorous spectral bound
    ln7 = math.log(7.0)
    beta_4c_bmk_est = ln7 / (2.0 * (math.pi ** 2) * g4d_0)
    inv_a_bmk_est = 4.0 * math.pi * beta_4c_bmk_est
    inv_a_guth_1980 = 4.0 * math.pi / P29_GUTH_1980_MAX_E2
    inv_a_mc4d_wilson = 4.0 * math.pi * P29_MC_4D_WILSON_BETA_C

    e2_qed = 4.0 * math.pi / inv_a_qed_lg
    e2_ew = 4.0 * math.pi / inv_a_ew_lg
    mu_spec_qed = (math.pi / 32.0) * inv_a_qed_lg
    mu_spec_ew = (math.pi / 32.0) * inv_a_ew_lg
    spec_peierls_qed = 7.0 * math.exp(-mu_spec_qed)
    spec_peierls_ew = 7.0 * math.exp(-mu_spec_ew)

    # Finite-N slab-connected rigid-sheet 4-link plaquette action S_plaq(N) = 2 pi^2 beta_eff^{tad}(N) * 0.5
    s_plaq_slab_n1 = math.pi * scan_qed["N_1"]["inv_alpha_tadpole_slab"] / 4.0
    s_plaq_slab_n2 = math.pi * scan_qed["N_2"]["inv_alpha_tadpole_slab"] / 4.0
    s_plaq_slab_n6_qed = math.pi * scan_qed["N_6"]["inv_alpha_tadpole_slab"] / 4.0
    s_plaq_slab_n9_ew = math.pi * scan_ew["N_9"]["inv_alpha_tadpole_slab"] / 4.0

    # Illustrative controls:
    #   (a) 2+1D dilute-gas Polyakov mass WITH exact prefactor sqrt(8 pi^2 beta_3D) * exp(-S_inst/2)
    beta_3d_qed = inv_a_qed_lg / (4.0 * math.pi)
    s_inst_3d_qed = 2.0 * (math.pi ** 2) * beta_3d_qed * g3d_0
    m_gamma_3d_polyakov_illust = P29_LAM_GRAIN_GEV * math.sqrt(8.0 * (math.pi ** 2) * beta_3d_qed) * math.exp(-0.5 * s_inst_3d_qed)
    #   (b) Illustrative smooth continuum 0-form exp(-m_in H / 2) at m_in H = 10
    m_gamma_smooth_exp5_illust = P29_LAM_GRAIN_GEV * math.exp(-5.0)

    return {
        "sympy_5d_u1_mf": {
            "inhom_all6_stationarity_exact": sympy_mf_all6_exact,
            "uniform_5d_vs_4d_ratio_3_4_exact": sympy_ratio_3_4_exact,
            "transverse_stability_limit_exact": sympy_transverse_limit_exact,
            "spectral_4d_lower_bound_exact": sympy_spectral_bound_exact,
        },
        "uniform_phase_diagram": {
            "beta_4c_mf": beta_4c_mf,
            "beta_5c_mf": beta_5c_mf,
            "ratio_beta_5c_over_4c": float(beta_5c_mf / beta_4c_mf),
            "beta_perp_max_exact_at_bp1p4": float(beta_perp_max_exact),
            "u_perp_at_0p99_beta_perp_max": float(p_below_crit[1]),
            "u_perp_at_1p001_beta_perp_max": float(p_near_above_crit[1]),
            "u_perp_at_1p01_beta_perp_max": float(p_above_crit[1]),
            "confined_mustfail": {"u_par": p_conf[0], "u_perp": p_conf[1], "F": p_conf[2], "resid": p_conf[3]},
            "layer_phase_pass": {"u_par": p_layer[0], "u_perp": p_layer[1], "F": p_layer[2], "resid": p_layer[3]},
            "deconfined_5d_mustfail": {"u_par": p_deconf5[0], "u_perp": p_deconf5[1], "F": p_deconf5[2], "resid": p_deconf5[3]},
        },
        "inhom_slab_qed_beta1p02": scan_qed,
        "n6_wide_l48": n6_wide,
        "n6_box_conv_rel": float(n6_box_conv),
        "inhom_slab_ew_beta1p10": scan_ew,
        "bulk_deconfined_mustfail": bulk_deconf_mf,
        "slab_confined_bulk_ordered_control": slab_conf_bulk_ord_mf,
        "monopole_and_finite_slab_diagnostics": {
            "g3d_origin": g3d_0,
            "g4d_origin": g4d_0,
            "g5d_origin": g5d_0,
            "g4d_quad_conv_rel": float(g4d_quad_conv),
            "g4d_nearest_neighbor": g4d_nn,
            "plaq4_exact_qform": float(plaq4_exact_qform),
            "plaq4_naive_diag_overestimate": float(plaq4_naive_diag),
            "plaq4_spectral_lower_bound": float(plaq4_spectral_lb),
            "g5_slab_avg_n1": g5_avg_n1,
            "g5_slab_avg_n6": g5_avg_n6,
            "g5_slab_avg_n9": g5_avg_n9,
            "inv_alpha_bmk_diag_estimate": float(inv_a_bmk_est),
            "inv_alpha_mc4d_wilson_ref": float(inv_a_mc4d_wilson),
            "inv_alpha_guth_1980_4d_bound": float(inv_a_guth_1980),
            "e2_qed_lamg": float(e2_qed),
            "e2_ew_lamg": float(e2_ew),
            "qed_inside_guth_1980_4d_bound": bool(e2_qed < P29_GUTH_1980_MAX_E2),
            "ew_inside_guth_1980_4d_bound": bool(e2_ew < P29_GUTH_1980_MAX_E2),
            "spectral_peierls_factor_qed": float(spec_peierls_qed),
            "spectral_peierls_factor_ew": float(spec_peierls_ew),
            "s_plaq_slab_n1_confined": float(s_plaq_slab_n1),
            "s_plaq_slab_n2_confined": float(s_plaq_slab_n2),
            "s_plaq_slab_n6_qed": float(s_plaq_slab_n6_qed),
            "s_plaq_slab_n9_ew": float(s_plaq_slab_n9_ew),
            "embedded_slab_mgamma_zero_proven": False,
            "s_inst_3d_brane_illustrative": float(s_inst_3d_qed),
            "m_gamma_3d_polyakov_gev_illustrative": float(m_gamma_3d_polyakov_illust),
            "m_gamma_smooth_exp5_gev_illustrative": float(m_gamma_smooth_exp5_illust),
        },
    }


def _check_p29b(b: Dict[str, Any], inv_a_qed_lg: float, inv_a_ew_lg: float) -> bool:
    exp_top = {
        "sympy_5d_u1_mf", "uniform_phase_diagram", "inhom_slab_qed_beta1p02",
        "n6_wide_l48", "n6_box_conv_rel", "inhom_slab_ew_beta1p10",
        "bulk_deconfined_mustfail", "slab_confined_bulk_ordered_control",
        "monopole_and_finite_slab_diagnostics", "passed",
    }
    if not isinstance(b, dict) or set(b.keys()) != exp_top:
        return False
    sy, up, sq, n6w, sew, bd, scbo, md = (
        b["sympy_5d_u1_mf"], b["uniform_phase_diagram"], b["inhom_slab_qed_beta1p02"],
        b["n6_wide_l48"], b["inhom_slab_ew_beta1p10"], b["bulk_deconfined_mustfail"],
        b["slab_confined_bulk_ordered_control"], b["monopole_and_finite_slab_diagnostics"],
    )
    if not all(isinstance(x, dict) for x in (sy, up, sq, n6w, sew, bd, scbo, md)):
        return False

    exp_sy = {
        "inhom_all6_stationarity_exact", "uniform_5d_vs_4d_ratio_3_4_exact",
        "transverse_stability_limit_exact", "spectral_4d_lower_bound_exact",
    }
    if set(sy.keys()) != exp_sy or not all(_is_bool(sy[k], True) for k in exp_sy):
        return False

    # Uniform phase diagram checks
    exp_up = {
        "beta_4c_mf", "beta_5c_mf", "ratio_beta_5c_over_4c",
        "beta_perp_max_exact_at_bp1p4", "u_perp_at_0p99_beta_perp_max",
        "u_perp_at_1p001_beta_perp_max", "u_perp_at_1p01_beta_perp_max",
        "confined_mustfail", "layer_phase_pass", "deconfined_5d_mustfail",
    }
    if set(up.keys()) != exp_up:
        return False
    if not all(_is_finite_real(up[k]) for k in (
        "beta_4c_mf", "beta_5c_mf", "ratio_beta_5c_over_4c",
        "beta_perp_max_exact_at_bp1p4", "u_perp_at_0p99_beta_perp_max",
        "u_perp_at_1p001_beta_perp_max", "u_perp_at_1p01_beta_perp_max",
    )):
        return False
    b4c_e = float(spo.brentq(lambda bv: _solve_uniform_5d_mf(bv, 0.0)[2] + 1.0e-12, 0.6, 1.8, xtol=1.0e-13, rtol=1.0e-13))
    b5c_e = 0.75 * b4c_e
    ref_uniform = {
        "confined_mustfail": _solve_uniform_5d_mf(0.40, 0.40),
        "layer_phase_pass": _solve_uniform_5d_mf(1.40, 0.25),
        "deconfined_5d_mustfail": _solve_uniform_5d_mf(1.40, 0.60),
    }
    btmax_e = 1.0 / (4.0 * (ref_uniform["layer_phase_pass"][0] ** 2))
    ub_e = _solve_uniform_5d_mf(1.40, 0.99 * btmax_e)[1]
    un_e = _solve_uniform_5d_mf(1.40, 1.001 * btmax_e)[1]
    ua_e = _solve_uniform_5d_mf(1.40, 1.01 * btmax_e)[1]
    if not (_close_exact(up["beta_4c_mf"], b4c_e, 1.0e-9, 1.0e-9)
            and _close_exact(up["beta_5c_mf"], b5c_e, 1.0e-9, 1.0e-9)
            and _close_exact(up["ratio_beta_5c_over_4c"], float(up["beta_5c_mf"]) / float(up["beta_4c_mf"]), 1.0e-12, 1.0e-12)
            and _close_exact(up["ratio_beta_5c_over_4c"], 0.75, 1.0e-9, 1.0e-9)
            and _close_exact(up["beta_perp_max_exact_at_bp1p4"], btmax_e, 1.0e-11, 1.0e-11)
            and float(up["u_perp_at_0p99_beta_perp_max"]) == 0.0 and ub_e == 0.0
            and _close_exact(up["u_perp_at_1p001_beta_perp_max"], un_e, 1.0e-10, 1.0e-10)
            and float(up["u_perp_at_1p001_beta_perp_max"]) > 0.04
            and _close_exact(up["u_perp_at_1p01_beta_perp_max"], ua_e, 1.0e-10, 1.0e-10)
            and float(up["u_perp_at_1p01_beta_perp_max"]) > 0.1):
        return False

    for pk, (u_p_e, u_t_e, f_e, r_e) in ref_uniform.items():
        row = up[pk]
        if not isinstance(row, dict) or set(row.keys()) != {"u_par", "u_perp", "F", "resid"}:
            return False
        if not all(_is_finite_real(row[k]) for k in row) or not _in_range(row["resid"], 0.0, 1.0e-12):
            return False
        if not (_close_exact(row["u_par"], u_p_e, 1.0e-11, 1.0e-11)
                and _close_exact(row["u_perp"], u_t_e, 1.0e-11, 1.0e-11)
                and _close_exact(row["F"], f_e, 1.0e-11, 1.0e-11)
                and ((float(row["resid"]) > 0.0 and _close_exact(row["resid"], r_e, 1.0e-15, 1.0e-6)) if r_e > 0.0 else float(row["resid"]) == 0.0)):
            return False
    pc, pl, pd = up["confined_mustfail"], up["layer_phase_pass"], up["deconfined_5d_mustfail"]
    if not (float(pc["u_par"]) == 0.0 and float(pc["u_perp"]) == 0.0 and float(pc["F"]) == 0.0
            and _in_range(pl["u_par"], 0.85, 0.99) and float(pl["u_perp"]) == 0.0 and float(pl["F"]) < -0.5
            and _in_range(pd["u_par"], 0.85, 0.99) and _in_range(pd["u_perp"], 0.75, 0.99) and float(pd["F"]) < float(pl["F"])):
        return False

    # Inhomogeneous slab checks
    exp_srow = {
        "n_lay", "f_ordered_branch", "f_global_min", "ordered_wins", "slab_ordered", "bulk_confined",
        "mf_resid", "u_par_slab_center", "u_perp_slab_internal", "u_par_bulk_edge",
        "u_perp_bulk_edge", "u_par_bulk_far", "inv_alpha_bare_raw",
        "inv_alpha_tadpole_slab", "inv_alpha_tadpole_total_box",
    }

    def _check_srow(
        row: Dict[str, Any], l_sites: int, nl_exp: int, beta_in: float, beta_bulk: float,
        exp_ord_wins: bool, exp_slab_ord: bool, exp_bulk_conf: bool,
    ) -> bool:
        if not isinstance(row, dict) or set(row.keys()) != exp_srow:
            return False
        if not (type(row["n_lay"]) is int and row["n_lay"] == nl_exp
                and _is_bool(row["ordered_wins"], exp_ord_wins)
                and _is_bool(row["slab_ordered"], exp_slab_ord)
                and _is_bool(row["bulk_confined"], exp_bulk_conf)):
            return False
        float_keys = [k for k in exp_srow if k not in ("n_lay", "ordered_wins", "slab_ordered", "bulk_confined")]
        if not all(_is_finite_real(row[k]) for k in float_keys):
            return False
        ref = _solve_inhom_slab_mf(l_sites, nl_exp, beta_in, beta_bulk)
        if not _in_range(row["mf_resid"], 0.0, 1.0e-12):
            return False
        if ref["mf_resid"] == 0.0:
            if float(row["mf_resid"]) != 0.0:
                return False
        elif not _close_exact(row["mf_resid"], ref["mf_resid"], 1.0e-15, 1.0e-6):
            return False
        for fk in float_keys:
            if fk == "mf_resid":
                continue
            if ref[fk] == 0.0:
                if float(row[fk]) != 0.0:
                    return False
            elif not _close_exact(row[fk], ref[fk], 1.0e-10, 1.0e-10):
                return False
        if exp_ord_wins:
            if not (float(row["f_global_min"]) == float(row["f_ordered_branch"]) and float(row["f_global_min"]) < 0.0):
                return False
        else:
            if not (float(row["f_global_min"]) == 0.0 and float(row["f_ordered_branch"]) >= 0.0):
                return False
        if exp_bulk_conf:
            if not (float(row["u_par_bulk_edge"]) == 0.0
                    and float(row["u_perp_bulk_edge"]) == 0.0
                    and float(row["u_par_bulk_far"]) == 0.0):
                return False
        return True

    if set(sq.keys()) != {f"N_{nl}" for nl in P29B_NLAY_QED_SCAN}:
        return False
    for nl in P29B_NLAY_QED_SCAN:
        deconf = nl >= 3
        if not _check_srow(sq[f"N_{nl}"], P29B_L_BASE, nl, P29B_BETA_IN_QED, P29B_BETA_BULK_CONF, deconf, deconf, True):
            return False
    if not _check_srow(n6w, P29B_L_WIDE, 6, P29B_BETA_IN_QED, P29B_BETA_BULK_CONF, True, True, True):
        return False
    n6b_rec = abs(float(sq["N_6"]["f_global_min"]) - float(n6w["f_global_min"])) / abs(float(sq["N_6"]["f_global_min"]))
    if not _is_finite_real(b["n6_box_conv_rel"]):
        return False
    if not (float(b["n6_box_conv_rel"]) == 0.0 if n6b_rec == 0.0 else (_in_range(b["n6_box_conv_rel"], 0.0, 1.0e-12) and _close_exact(b["n6_box_conv_rel"], n6b_rec, 1.0e-15, 1.0e-6))):
        return False
    # Exact full-slab tadpole sum brackets pure QED 60.77 between discrete integer layers N=6 and N=7!
    if not (float(sq["N_6"]["inv_alpha_tadpole_slab"]) < inv_a_qed_lg < float(sq["N_7"]["inv_alpha_tadpole_slab"])):
        return False

    if set(sew.keys()) != {f"N_{nl}" for nl in P29B_NLAY_EW_SCAN}:
        return False
    for nl in P29B_NLAY_EW_SCAN:
        if not _check_srow(sew[f"N_{nl}"], P29B_L_BASE, nl, P29B_BETA_IN_EW, P29B_BETA_BULK_CONF, True, True, True):
            return False
    # Exact full-slab tadpole sum brackets SM EW 103.98 between discrete integer layers N=10 and N=11!
    if not (float(sew["N_10"]["inv_alpha_tadpole_slab"]) < inv_a_ew_lg < float(sew["N_11"]["inv_alpha_tadpole_slab"])):
        return False
    if not _check_srow(bd, P29B_L_BASE, 8, P29B_BETA_IN_EW, P29B_BETA_BULK_DECONF, True, True, False):
        return False
    if not _check_srow(scbo, P29B_L_BASE, 6, 0.01, P29B_BETA_BULK_DECONF, True, False, False):
        return False

    # Monopole & finite-slab kernel diagnostic checks
    exp_md = {
        "g3d_origin", "g4d_origin", "g5d_origin", "g4d_quad_conv_rel", "g4d_nearest_neighbor",
        "plaq4_exact_qform", "plaq4_naive_diag_overestimate", "plaq4_spectral_lower_bound",
        "g5_slab_avg_n1", "g5_slab_avg_n6", "g5_slab_avg_n9",
        "inv_alpha_bmk_diag_estimate", "inv_alpha_mc4d_wilson_ref", "inv_alpha_guth_1980_4d_bound",
        "e2_qed_lamg", "e2_ew_lamg",
        "qed_inside_guth_1980_4d_bound", "ew_inside_guth_1980_4d_bound",
        "spectral_peierls_factor_qed", "spectral_peierls_factor_ew",
        "s_plaq_slab_n1_confined", "s_plaq_slab_n2_confined", "s_plaq_slab_n6_qed", "s_plaq_slab_n9_ew",
        "embedded_slab_mgamma_zero_proven",
        "s_inst_3d_brane_illustrative", "m_gamma_3d_polyakov_gev_illustrative", "m_gamma_smooth_exp5_gev_illustrative",
    }
    if set(md.keys()) != exp_md:
        return False
    bool_md = ("qed_inside_guth_1980_4d_bound", "ew_inside_guth_1980_4d_bound", "embedded_slab_mgamma_zero_proven")
    if not (_is_bool(md["qed_inside_guth_1980_4d_bound"], False)
            and _is_bool(md["ew_inside_guth_1980_4d_bound"], True)
            and _is_bool(md["embedded_slab_mgamma_zero_proven"], False)):
        return False
    if not all(_is_finite_real(md[k]) for k in exp_md if k not in bool_md):
        return False

    g3_e = _lattice_green_origin(3)
    g4_e = _lattice_green_origin(4)
    g5_e = _lattice_green_origin(5)
    g4_c_e = _lattice_green_origin_compact(4)
    g4_conv_e = abs(g4_e - g4_c_e) / g4_e
    g4_nn_e = _lattice_green_nearest_neighbor(4)
    g5a1_e = _lattice_green_5d_slab_avg(1)
    g5a6_e = _lattice_green_5d_slab_avg(6)
    g5a9_e = _lattice_green_5d_slab_avg(9)
    bmk_e = 4.0 * math.pi * (math.log(7.0) / (2.0 * (math.pi ** 2) * g4_e))
    mc4_e = 4.0 * math.pi * P29_MC_4D_WILSON_BETA_C
    guth_e = 4.0 * math.pi / P29_GUTH_1980_MAX_E2
    e2q_e = 4.0 * math.pi / inv_a_qed_lg
    e2e_e = 4.0 * math.pi / inv_a_ew_lg
    spq_e = 7.0 * math.exp(-(math.pi / 32.0) * inv_a_qed_lg)
    spe_e = 7.0 * math.exp(-(math.pi / 32.0) * inv_a_ew_lg)
    sp6_e = math.pi * float(sq["N_6"]["inv_alpha_tadpole_slab"]) / 4.0
    sp9_e = math.pi * float(sew["N_9"]["inv_alpha_tadpole_slab"]) / 4.0
    b3_e = inv_a_qed_lg / (4.0 * math.pi)
    s3_e = 2.0 * (math.pi ** 2) * b3_e * g3_e
    m3_e = P29_LAM_GRAIN_GEV * math.sqrt(8.0 * (math.pi ** 2) * b3_e) * math.exp(-0.5 * s3_e)
    ms_e = P29_LAM_GRAIN_GEV * math.exp(-5.0)

    if not (_close_exact(md["g3d_origin"], g3_e, 1.0e-12, 1.0e-12)
            and _close_exact(md["g4d_origin"], g4_e, 1.0e-12, 1.0e-12)
            and _close_exact(md["g5d_origin"], g5_e, 1.0e-12, 1.0e-12)
            and _in_range(md["g4d_quad_conv_rel"], 0.0, 1.0e-11)
            and ((float(md["g4d_quad_conv_rel"]) == 0.0) if g4_conv_e == 0.0 else (float(md["g4d_quad_conv_rel"]) > 0.0 and _close_exact(md["g4d_quad_conv_rel"], g4_conv_e, 1.0e-15, 1.0e-6)))
            and _close_exact(md["g4d_nearest_neighbor"], g4_nn_e, 1.0e-12, 1.0e-12)
            and _close_exact(md["plaq4_exact_qform"], 0.5, 1.0e-11, 1.0e-11)
            and _close_exact(md["plaq4_naive_diag_overestimate"], 4.0 * g4_e, 1.0e-12, 1.0e-12)
            and _close_exact(md["plaq4_spectral_lower_bound"], 0.25, 1.0e-14, 1.0e-14)
            and float(md["plaq4_spectral_lower_bound"]) < float(md["plaq4_exact_qform"]) < float(md["plaq4_naive_diag_overestimate"])
            and _close_exact(md["g5_slab_avg_n1"], g5a1_e, 1.0e-12, 1.0e-12)
            and _close_exact(md["g5_slab_avg_n6"], g5a6_e, 1.0e-12, 1.0e-12)
            and _close_exact(md["g5_slab_avg_n9"], g5a9_e, 1.0e-12, 1.0e-12)
            and float(md["g5_slab_avg_n1"]) < float(md["g5_slab_avg_n6"]) < float(md["g5_slab_avg_n9"]) < float(md["g4d_origin"])
            and _close_exact(md["inv_alpha_bmk_diag_estimate"], bmk_e, 1.0e-10, 1.0e-11)
            and _close_exact(md["inv_alpha_mc4d_wilson_ref"], mc4_e, 1.0e-10, 1.0e-11)
            and _close_exact(md["inv_alpha_guth_1980_4d_bound"], guth_e, 1.0e-10, 1.0e-11)
            and _close_exact(md["e2_qed_lamg"], e2q_e, 1.0e-10, 1.0e-10)
            and _close_exact(md["e2_ew_lamg"], e2e_e, 1.0e-10, 1.0e-10)
            and _close_exact(md["spectral_peierls_factor_qed"], spq_e, 1.0e-10, 1.0e-8)
            and _close_exact(md["spectral_peierls_factor_ew"], spe_e, 1.0e-12, 1.0e-8)
            and float(md["s_plaq_slab_n1_confined"]) == 0.0
            and float(md["s_plaq_slab_n2_confined"]) == 0.0
            and _close_exact(md["s_plaq_slab_n6_qed"], sp6_e, 1.0e-10, 1.0e-10)
            and _close_exact(md["s_plaq_slab_n9_ew"], sp9_e, 1.0e-10, 1.0e-10)
            and _close_exact(md["s_inst_3d_brane_illustrative"], s3_e, 1.0e-9, 1.0e-9)
            and _close_exact(md["m_gamma_3d_polyakov_gev_illustrative"], m3_e, 1.0e-5, 1.0e-8)
            and _close_exact(md["m_gamma_smooth_exp5_gev_illustrative"], ms_e, 1.0e-3, 1.0e-12)):
        return False
    return True


def run_p29b(p29a: Dict[str, Any]) -> Dict[str, Any]:
    inv_a_qed_lg = float(p29a["pure_qed_running"]["inv_a_lamg_2l"])
    inv_a_ew_lg = float(p29a["sm_ew_running"]["inv_a_em_lamg_2l"])
    res = _compute_p29b_path_a_layer_phase(inv_a_qed_lg, inv_a_ew_lg)
    res["passed"] = False
    res["passed"] = _check_p29b(res, inv_a_qed_lg, inv_a_ew_lg)
    return res


# =============================================================================
# MODULE P29C: PATH B (10 TeV THICK BRANE) STRESS-TEST & SIDE-BY-SIDE SCORECARD
# =============================================================================

def _compute_p29c_path_b_and_scorecard(p29a: Dict[str, Any], p29b: Dict[str, Any]) -> Dict[str, Any]:
    inv_a_qed_10t = float(p29a["pure_qed_running"]["inv_a_10tev_2l"])
    inv_a_ew_10t = float(p29a["sm_ew_running"]["inv_a_em_10tev_2l"])
    inv_a_qed_lg = float(p29a["pure_qed_running"]["inv_a_lamg_2l"])
    inv_a_ew_lg = float(p29a["sm_ew_running"]["inv_a_em_lamg_2l"])
    mu_lp_k1 = float(p29a["kk_tower_5d_test"]["thick_10tev_k1_mu_lp_gev"])
    mu_lp_k2 = float(p29a["kk_tower_5d_test"]["thick_10tev_k2_chiral_mu_lp_gev"])

    # --- 1. SymPy 5D NDA Substitution Identity ---
    a_b, h_s, g5_sq = sp.symbols("a_b h_s g5_sq", positive=True)
    lam_5d_expr = (24 * (sp.pi ** 3) / g5_sq).subs(g5_sq, 4 * sp.pi * h_s * a_b)
    sympy_nda_exact = bool(sp.simplify(lam_5d_expr - (6 * (sp.pi ** 2)) / (a_b * h_s)) == 0)

    # --- 2. Path B (1/H_s = 10 TeV) Kill Walls & Composite PeV Windows ---
    inv_a_natural_grain_10t = 4.0 * math.pi * (P29_LAM_GRAIN_GEV / P29_THICK_INV_H0_GEV)
    dilution_overshoot = inv_a_natural_grain_10t / inv_a_qed_10t

    # (a) Flat zero-mode H_eff = H_s = (10 TeV)^-1:
    lam_5d_flat_qed = 6.0 * (math.pi ** 2) * inv_a_qed_10t * P29_THICK_INV_H0_GEV
    lam_5d_flat_ew = 6.0 * (math.pi ** 2) * inv_a_ew_10t * P29_THICK_INV_H0_GEV
    lam_5d_flat_over_lamg = lam_5d_flat_qed / P29_LAM_GRAIN_GEV

    # (b) Probe 28 sharp-wall residue H_eff = H_s + 2/M_b = 3 H_s at M_b = 1/H_s = 10 TeV:
    lam_5d_sharp3h_qed = lam_5d_flat_qed / 3.0
    m_in_ryutov_10t = P29_RYUTOV_MIN_X * P29_THICK_INV_H0_GEV

    window_nda_flat_over_ryutov = lam_5d_flat_qed / m_in_ryutov_10t
    window_nda_sharp3h_over_ryutov = lam_5d_sharp3h_qed / m_in_ryutov_10t
    window_kklp_k1_over_ryutov = mu_lp_k1 / m_in_ryutov_10t
    window_kklp_k2_over_ryutov = mu_lp_k2 / m_in_ryutov_10t

    # --- 3. Path A (Planck-Thin Slab) Conditional Metrics & Exact Downward 2-Loop IR Floors ---
    n_qed_a = 6
    n_ew_a = 9
    lam_5d_over_lamg_pa_qed = 6.0 * (math.pi ** 2) * inv_a_qed_lg / float(n_qed_a)
    lam_5d_over_lamg_pa_ew = 6.0 * (math.pi ** 2) * inv_a_ew_lg / float(n_ew_a)

    md = p29b["monopole_and_finite_slab_diagnostics"]
    inv_a0_from_bmk_2l = _run_qed_rg_downward(float(md["inv_alpha_bmk_diag_estimate"]))
    inv_a0_from_mc4d_2l = _run_qed_rg_downward(float(md["inv_alpha_mc4d_wilson_ref"]))
    inv_a0_from_guth_2l = _run_qed_rg_downward(float(md["inv_alpha_guth_1980_4d_bound"]))
    inv_a0_qed_roundtrip_err = abs(_run_qed_rg_downward(inv_a_qed_lg) - P29_ALPHA_EM_INV_0)

    # Exact discrete full-slab tadpole brackets from solved inhomogeneous MF rows
    sq = p29b["inhom_slab_qed_beta1p02"]
    sew = p29b["inhom_slab_ew_beta1p10"]
    qed_tad_n6 = float(sq["N_6"]["inv_alpha_tadpole_slab"])
    qed_tad_n7 = float(sq["N_7"]["inv_alpha_tadpole_slab"])
    ew_tad_n10 = float(sew["N_10"]["inv_alpha_tadpole_slab"])
    ew_tad_n11 = float(sew["N_11"]["inv_alpha_tadpole_slab"])

    return {
        "sympy_5d_nda_exact": sympy_nda_exact,
        "path_b_thick_10tev": {
            "inv_a_natural_grain_mustfail": float(inv_a_natural_grain_10t),
            "natural_grain_overshoot_factor": float(dilution_overshoot),
            "lam_5d_nda_flat_qed_gev": float(lam_5d_flat_qed),
            "lam_5d_nda_flat_ew_gev": float(lam_5d_flat_ew),
            "lam_5d_nda_sharp3h_qed_gev": float(lam_5d_sharp3h_qed),
            "lam_5d_flat_over_lamg_mustfail": float(lam_5d_flat_over_lamg),
            "m_in_ryutov_10tev_gev": float(m_in_ryutov_10t),
            "window_nda_flat_over_ryutov": float(window_nda_flat_over_ryutov),
            "window_nda_sharp3h_over_ryutov": float(window_nda_sharp3h_over_ryutov),
            "window_kklp_k1_over_ryutov": float(window_kklp_k1_over_ryutov),
            "window_kklp_k2_chiral_over_ryutov": float(window_kklp_k2_over_ryutov),
        },
        "path_a_thin_layer_phase": {
            "n_lay_qed_bench": int(n_qed_a),
            "n_lay_ew_bench": int(n_ew_a),
            "lam_5d_over_lamg_qed_bench": float(lam_5d_over_lamg_pa_qed),
            "lam_5d_over_lamg_ew_bench": float(lam_5d_over_lamg_pa_ew),
            "qed_full_slab_tadpole_n6": qed_tad_n6,
            "qed_full_slab_tadpole_n7": qed_tad_n7,
            "ew_full_slab_tadpole_n10": ew_tad_n10,
            "ew_full_slab_tadpole_n11": ew_tad_n11,
            "inv_a0_2l_downward_from_bmk": float(inv_a0_from_bmk_2l),
            "inv_a0_2l_downward_from_mc4d": float(inv_a0_from_mc4d_2l),
            "inv_a0_2l_downward_from_guth1980": float(inv_a0_from_guth_2l),
            "qed_downward_roundtrip_err": float(inv_a0_qed_roundtrip_err),
        },
        "side_by_side_verdict": {
            "path_a_nda_above_lamg": bool(lam_5d_over_lamg_pa_qed > 100.0 and lam_5d_over_lamg_pa_ew > 100.0),
            "path_a_discrete_tadpole_brackets_targets": bool(
                qed_tad_n6 < inv_a_qed_lg < qed_tad_n7 and ew_tad_n10 < inv_a_ew_lg < ew_tad_n11
            ),
            "path_a_ew_inside_guth_4d_bound": bool(md["ew_inside_guth_1980_4d_bound"]),
            "path_a_embedded_slab_mgamma_still_open": bool(not md["embedded_slab_mgamma_zero_proven"]),
            "path_b_single_scale_killed": bool(lam_5d_flat_over_lamg < 1.0e-10 and dilution_overshoot > 1.0e13),
            "path_b_composite_window_under_50x": bool(10.0 < window_nda_sharp3h_over_ryutov < window_nda_flat_over_ryutov < 50.0),
            "path_b_chiral_kk_tower_closed": bool(window_kklp_k2_over_ryutov < 1.0 < window_kklp_k1_over_ryutov < 2.0),
        },
    }


def _check_p29c(c: Dict[str, Any], p29a: Dict[str, Any], p29b: Dict[str, Any]) -> bool:
    exp_top = {"sympy_5d_nda_exact", "path_b_thick_10tev", "path_a_thin_layer_phase", "side_by_side_verdict", "passed"}
    if not isinstance(c, dict) or set(c.keys()) != exp_top:
        return False
    if not _is_bool(c["sympy_5d_nda_exact"], True):
        return False
    pb, pa, sv = c["path_b_thick_10tev"], c["path_a_thin_layer_phase"], c["side_by_side_verdict"]
    if not all(isinstance(x, dict) for x in (pb, pa, sv)):
        return False

    inv_a_qed_10t = float(p29a["pure_qed_running"]["inv_a_10tev_2l"])
    inv_a_ew_10t = float(p29a["sm_ew_running"]["inv_a_em_10tev_2l"])
    inv_a_qed_lg = float(p29a["pure_qed_running"]["inv_a_lamg_2l"])
    inv_a_ew_lg = float(p29a["sm_ew_running"]["inv_a_em_lamg_2l"])
    mu_lp_k1 = float(p29a["kk_tower_5d_test"]["thick_10tev_k1_mu_lp_gev"])
    mu_lp_k2 = float(p29a["kk_tower_5d_test"]["thick_10tev_k2_chiral_mu_lp_gev"])

    exp_pb = {
        "inv_a_natural_grain_mustfail", "natural_grain_overshoot_factor",
        "lam_5d_nda_flat_qed_gev", "lam_5d_nda_flat_ew_gev", "lam_5d_nda_sharp3h_qed_gev",
        "lam_5d_flat_over_lamg_mustfail", "m_in_ryutov_10tev_gev",
        "window_nda_flat_over_ryutov", "window_nda_sharp3h_over_ryutov",
        "window_kklp_k1_over_ryutov", "window_kklp_k2_chiral_over_ryutov",
    }
    if set(pb.keys()) != exp_pb or not all(_is_finite_real(pb[k]) for k in exp_pb):
        return False
    nat_e = 4.0 * math.pi * (P29_LAM_GRAIN_GEV / P29_THICK_INV_H0_GEV)
    ov_e = nat_e / inv_a_qed_10t
    l5q_e = 6.0 * (math.pi ** 2) * inv_a_qed_10t * P29_THICK_INV_H0_GEV
    l5e_e = 6.0 * (math.pi ** 2) * inv_a_ew_10t * P29_THICK_INV_H0_GEV
    l5s_e = l5q_e / 3.0
    rat_e = l5q_e / P29_LAM_GRAIN_GEV
    ry_e = P29_RYUTOV_MIN_X * P29_THICK_INV_H0_GEV
    wf_e = l5q_e / ry_e
    ws_e = l5s_e / ry_e
    wk1_e = mu_lp_k1 / ry_e
    wk2_e = mu_lp_k2 / ry_e
    if not (_close_exact(pb["inv_a_natural_grain_mustfail"], nat_e, 1.0, 1.0e-12)
            and _close_exact(pb["natural_grain_overshoot_factor"], ov_e, 1.0, 1.0e-12)
            and _close_exact(pb["lam_5d_nda_flat_qed_gev"], l5q_e, 1.0e-4, 1.0e-12)
            and _close_exact(pb["lam_5d_nda_flat_ew_gev"], l5e_e, 1.0e-4, 1.0e-12)
            and _close_exact(pb["lam_5d_nda_sharp3h_qed_gev"], l5s_e, 1.0e-4, 1.0e-12)
            and _close_exact(pb["lam_5d_flat_over_lamg_mustfail"], rat_e, 1.0e-22, 1.0e-12)
            and _close_exact(pb["m_in_ryutov_10tev_gev"], ry_e, 1.0e-5, 1.0e-12)
            and _close_exact(pb["window_nda_flat_over_ryutov"], wf_e, 1.0e-10, 1.0e-11)
            and _close_exact(pb["window_nda_sharp3h_over_ryutov"], ws_e, 1.0e-10, 1.0e-11)
            and _close_exact(pb["window_kklp_k1_over_ryutov"], wk1_e, 1.0e-10, 1.0e-10)
            and _close_exact(pb["window_kklp_k2_chiral_over_ryutov"], wk2_e, 1.0e-10, 1.0e-10)
            and float(pb["lam_5d_flat_over_lamg_mustfail"]) < 1.0e-10
            and _in_range(pb["window_nda_sharp3h_over_ryutov"], 10.0, 25.0)
            and _in_range(pb["window_nda_flat_over_ryutov"], 30.0, 55.0)
            and _in_range(pb["window_kklp_k2_chiral_over_ryutov"], 0.5, 1.0)
            and _in_range(pb["window_kklp_k1_over_ryutov"], 1.0, 2.0)):
        return False

    exp_pa = {
        "n_lay_qed_bench", "n_lay_ew_bench",
        "lam_5d_over_lamg_qed_bench", "lam_5d_over_lamg_ew_bench",
        "qed_full_slab_tadpole_n6", "qed_full_slab_tadpole_n7",
        "ew_full_slab_tadpole_n10", "ew_full_slab_tadpole_n11",
        "inv_a0_2l_downward_from_bmk", "inv_a0_2l_downward_from_mc4d",
        "inv_a0_2l_downward_from_guth1980", "qed_downward_roundtrip_err",
    }
    if set(pa.keys()) != exp_pa:
        return False
    if not (type(pa["n_lay_qed_bench"]) is int and pa["n_lay_qed_bench"] == 6
            and type(pa["n_lay_ew_bench"]) is int and pa["n_lay_ew_bench"] == 9):
        return False
    if not all(_is_finite_real(pa[k]) for k in exp_pa if k not in ("n_lay_qed_bench", "n_lay_ew_bench")):
        return False
    lq_a_e = 6.0 * (math.pi ** 2) * inv_a_qed_lg / 6.0
    le_a_e = 6.0 * (math.pi ** 2) * inv_a_ew_lg / 9.0
    md = p29b["monopole_and_finite_slab_diagnostics"]
    sq = p29b["inhom_slab_qed_beta1p02"]
    sew = p29b["inhom_slab_ew_beta1p10"]
    bmk_ir_e = _run_qed_rg_downward(float(md["inv_alpha_bmk_diag_estimate"]))
    mc4_ir_e = _run_qed_rg_downward(float(md["inv_alpha_mc4d_wilson_ref"]))
    gth_ir_e = _run_qed_rg_downward(float(md["inv_alpha_guth_1980_4d_bound"]))
    rt_err_e = abs(_run_qed_rg_downward(inv_a_qed_lg) - P29_ALPHA_EM_INV_0)
    if not (_close_exact(pa["lam_5d_over_lamg_qed_bench"], lq_a_e, 1.0e-9, 1.0e-11)
            and _close_exact(pa["lam_5d_over_lamg_ew_bench"], le_a_e, 1.0e-9, 1.0e-11)
            and float(pa["lam_5d_over_lamg_qed_bench"]) > 400.0
            and float(pa["lam_5d_over_lamg_ew_bench"]) > 400.0
            and _close_exact(pa["qed_full_slab_tadpole_n6"], float(sq["N_6"]["inv_alpha_tadpole_slab"]), 1.0e-11, 1.0e-11)
            and _close_exact(pa["qed_full_slab_tadpole_n7"], float(sq["N_7"]["inv_alpha_tadpole_slab"]), 1.0e-11, 1.0e-11)
            and _close_exact(pa["ew_full_slab_tadpole_n10"], float(sew["N_10"]["inv_alpha_tadpole_slab"]), 1.0e-11, 1.0e-11)
            and _close_exact(pa["ew_full_slab_tadpole_n11"], float(sew["N_11"]["inv_alpha_tadpole_slab"]), 1.0e-11, 1.0e-11)
            and _close_exact(pa["inv_a0_2l_downward_from_bmk"], bmk_ir_e, 1.0e-8, 1.0e-10)
            and _close_exact(pa["inv_a0_2l_downward_from_mc4d"], mc4_ir_e, 1.0e-8, 1.0e-10)
            and _close_exact(pa["inv_a0_2l_downward_from_guth1980"], gth_ir_e, 1.0e-8, 1.0e-10)
            and _in_range(pa["qed_downward_roundtrip_err"], 0.0, 1.0e-9)
            and _close_exact(pa["qed_downward_roundtrip_err"], rt_err_e, 1.0e-14, 1.0e-6)):
        return False

    exp_sv = {
        "path_a_nda_above_lamg", "path_a_discrete_tadpole_brackets_targets",
        "path_a_ew_inside_guth_4d_bound", "path_a_embedded_slab_mgamma_still_open",
        "path_b_single_scale_killed", "path_b_composite_window_under_50x",
        "path_b_chiral_kk_tower_closed",
    }
    if set(sv.keys()) != exp_sv or not all(_is_bool(sv[k], True) for k in exp_sv):
        return False
    return True


def run_p29c(p29a: Dict[str, Any], p29b: Dict[str, Any]) -> Dict[str, Any]:
    res = _compute_p29c_path_b_and_scorecard(p29a, p29b)
    res["passed"] = False
    res["passed"] = _check_p29c(res, p29a, p29b)
    return res


# =============================================================================
# SHARED OFFLINE VALIDATOR & RECORD EVALUATION
# =============================================================================

def validate_results(p29a: Dict[str, Any], p29b: Dict[str, Any], p29c: Dict[str, Any]) -> bool:
    if not _check_p29a(p29a):
        return False
    inv_a_qed_lg = float(p29a["pure_qed_running"]["inv_a_lamg_2l"])
    inv_a_ew_lg = float(p29a["sm_ew_running"]["inv_a_em_lamg_2l"])
    if not _check_p29b(p29b, inv_a_qed_lg, inv_a_ew_lg):
        return False
    if not _check_p29c(p29c, p29a, p29b):
        return False
    if not (_is_bool(p29a.get("passed"), True) and _is_bool(p29b.get("passed"), True) and _is_bool(p29c.get("passed"), True)):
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
    if not isinstance(mods, dict) or set(mods.keys()) != {"P29A", "P29B", "P29C"}:
        return False
    return validate_results(mods["P29A"], mods["P29B"], mods["P29C"])


def format_stdout_summary(record: Dict[str, Any]) -> str:
    a = record["modules"]["P29A"]
    b = record["modules"]["P29B"]
    c = record["modules"]["P29C"]

    sf = a["sm_fermion_sums"]
    pq = a["pure_qed_running"]
    ew = a["sm_ew_running"]
    pi = a["pure_induced_p26_mustfail"]
    kk = a["kk_tower_5d_test"]

    up = b["uniform_phase_diagram"]
    sq = b["inhom_slab_qed_beta1p02"]
    sew = b["inhom_slab_ew_beta1p10"]
    bd = b["bulk_deconfined_mustfail"]
    scbo = b["slab_confined_bulk_ordered_control"]
    md = b["monopole_and_finite_slab_diagnostics"]

    pb = c["path_b_thick_10tev"]
    pa = c["path_a_thin_layer_phase"]

    lines: List[str] = [
        "=== PROBE 29 (STAGE 3, MYSTERY #3 PART 2 — QUESTION 2, v3): ORIGIN OF alpha_EM ~ 1/137 (PATH A vs PATH B) ===",
        f"version={record['probe_version']} | sha256={record['script_sha256'][:16]} | warnings={record['warnings_count']} | "
        f"passed={record['n_passed']}/{record['n_total']} | all_exec_ok={record['all_modules_executed_ok']} | run_valid={record['run_valid']}",
        "Scope: conditional EFT/RG/lattice-MF/4D-Villain/5D-NDA comparison of Path A (Planck-thin 5D compact U(1) layer phase; brackets use 4D RG targets without thin KK shifts) vs Path B (two-scale 10 TeV emergent 3C sector; sharp-3H window extrapolates Probe 28's m_in/M_b=1 fit). Open: non-perturbative 5D MC embedded-slab m_gamma=0 & helicity modulus, SU(2)_LxU(1)_Y localization, compact Z_6 charge quotient, Probe 27 radion at N=6..9, warped/BKT Path B loopholes, bimetallic W(x), beta_alpha WEP, Volovik q, link origin, G, & 0PN free fall.",
        "",
        f"[P29A] PASS={a['passed']} | SM 2-Loop RG (SymPy={all(a['sympy_rg_identities'].values())}): Pure-QED 1/a(10TeV, Lam_g)=({pq['inv_a_10tev_2l']:.2f}, {pq['inv_a_lamg_2l']:.2f}) [2L={pq['two_loop_shift_at_lamg']:.3f}, 1L-LP=10^{pq['log10_landau_pole_1l_gev']:.2f} GeV, dAlpha_had5={sf['delta_alpha_had5_step_mz']:.5f} vs {sf['delta_alpha_had5_dispersive_ref']:.5f}] | SM EW (yt(mt)={ew['yt_at_mt_check']:.3f}) 1/a_EM(10TeV, Lam_g)=({ew['inv_a_em_10tev_2l']:.2f}, {ew['inv_a_em_lamg_2l']:.2f})",
        f"  Pure-Induced Probe 26 MUST-FAIL (N W(v_*^2)=8, constituent m=v_* Lam_g): monotone max at N=9 is TOTAL={pi['max_total_inva_at_n9']:.4f} vs {pq['inv_a_lamg_2l']:.2f} ({pi['shortfall_factor_vs_qed']:.1f}x shortfall; fixed-mass needs N>={math.ceil(pi['n_fixed_mass_needed_n9'])}..{math.ceil(pi['n_fixed_mass_needed_n12'])})",
        f"  5D Charged-KK Tower (10 TeV): k=1 pole={kk['thick_10tev_k1_mu_lp_gev']:.3e} GeV ({kk['thick_10tev_k1_x_lp_h0']:.1f}/H0) | k=2 chiral pole={kk['thick_10tev_k2_chiral_mu_lp_gev']:.3e} GeV ({kk['thick_10tev_k2_chiral_x_lp_h0']:.1f}/H0 < Ryutov 147.1!) | Thin N=(6,9,10) k=1 shifts=({kk['thin_x6_k1_delta']:.2f}, {kk['thin_x9_k1_delta']:.2f}, {kk['thin_x10_k1_delta']:.2f})",
        "",
        f"[P29B] PASS={b['passed']} | Path A 5D Compact U(1) MF (SymPy={all(b['sympy_5d_u1_mf'].values())}): b4c={up['beta_4c_mf']:.4f}, b5c={up['beta_5c_mf']:.4f} (ratio={up['ratio_beta_5c_over_4c']:.6f}) | exact b_perp_max(1.4)={up['beta_perp_max_exact_at_bp1p4']:.6f} (0.99x u_t={up['u_perp_at_0p99_beta_perp_max']:.1f}, 1.001x u_t={up['u_perp_at_1p001_beta_perp_max']:.4f}, 1.01x u_t={up['u_perp_at_1p01_beta_perp_max']:.3f})",
        f"  Inhom MF Slab (b_bulk=0.40, L32->48 conv={b['n6_box_conv_rel']:.1e}, MF ansatz u_edge=0.0): b_in=1.02 N=1,2 CONFINED -> N>=3 ORDERED | QED full-slab tadpole N=(6,7)=({sq['N_6']['inv_alpha_tadpole_slab']:.2f}, {sq['N_7']['inv_alpha_tadpole_slab']:.2f}) | b_in=1.10 EW tadpole N=(10,11)=({sew['N_10']['inv_alpha_tadpole_slab']:.2f}, {sew['N_11']['inv_alpha_tadpole_slab']:.2f}) | MUST-FAILs: bulk-deconf u_far={bd['u_par_bulk_far']:.3f}, slab-conf/bulk-ord F={scbo['f_global_min']:.2f}",
        f"  Monopole & Finite-Slab Diagnostics (embedded m_gam=0 OPEN={not md['embedded_slab_mgamma_zero_proven']}): 4-link plaq exact={md['plaq4_exact_qform']:.3f} vs spectral LB={md['plaq4_spectral_lower_bound']:.3f} < naive diag={md['plaq4_naive_diag_overestimate']:.4f} | G5_avg(1,6,9)=({md['g5_slab_avg_n1']:.4f},{md['g5_slab_avg_n6']:.4f},{md['g5_slab_avg_n9']:.4f}) vs G4={md['g4d_origin']:.4f} | S_plaq(N=1,2,6,9)=({md['s_plaq_slab_n1_confined']:.1f},{md['s_plaq_slab_n2_confined']:.1f},{md['s_plaq_slab_n6_qed']:.1f},{md['s_plaq_slab_n9_ew']:.1f}) | Guth-1980 4D bound (e^2<0.168): EW={md['ew_inside_guth_1980_4d_bound']} (e^2={md['e2_ew_lamg']:.4f}), QED={md['qed_inside_guth_1980_4d_bound']} (e^2={md['e2_qed_lamg']:.4f}, 4.8x inside 4D MC)",
        "",
        f"[P29C] PASS={c['passed']} | Path B (10 TeV Thick) Walls (NDA SymPy={c['sympy_5d_nda_exact']}): grain-g5 MUST-FAIL 1/a={pb['inv_a_natural_grain_mustfail']:.2e} ({pb['natural_grain_overshoot_factor']:.2e}x overshoot) | NDA Lam_5D flat={pb['lam_5d_nda_flat_qed_gev']:.2e} GeV ({pb['lam_5d_flat_over_lamg_mustfail']:.2e}*Lam_g) / sharp-3H={pb['lam_5d_nda_sharp3h_qed_gev']:.2e} GeV | composite window vs Ryutov ({pb['m_in_ryutov_10tev_gev']:.2e} GeV): {pb['window_nda_flat_over_ryutov']:.1f}x (flat) / {pb['window_nda_sharp3h_over_ryutov']:.1f}x (sharp-3H) | 5D KK: {pb['window_kklp_k1_over_ryutov']:.2f}x (k=1) / {pb['window_kklp_k2_chiral_over_ryutov']:.2f}x (k=2 CLOSED!)",
        f"  Path A (Planck-Thin Layer Phase) Conditional Fit: Lam_5D/Lam_g=({pa['lam_5d_over_lamg_qed_bench']:.1f} N=6 QED, {pa['lam_5d_over_lamg_ew_bench']:.1f} N=9 EW) | Exact 2L downward IR benchmarks: BMK->{pa['inv_a0_2l_downward_from_bmk']:.2f}, 4D-MC->{pa['inv_a0_2l_downward_from_mc4d']:.2f}, Guth-1980->{pa['inv_a0_2l_downward_from_guth1980']:.2f} (roundtrip err={pa['qed_downward_roundtrip_err']:.1e})",
    ]
    return "\n".join(lines) + "\n"


def main() -> int:
    t0 = time.perf_counter()
    with warnings.catch_warnings(record=True) as caught_warnings:
        warnings.simplefilter("always")
        p29a = run_p29a()
        p29b = run_p29b(p29a)
        p29c = run_p29c(p29a, p29b)
        valid_modules = bool(validate_results(p29a, p29b, p29c))
        elapsed = time.perf_counter() - t0
        n_passed = sum(1 for m in (p29a, p29b, p29c) if m.get("passed") is True)
        record: Dict[str, Any] = {
            "probe_version": PROBE_VERSION,
            "script_sha256": compute_script_sha256(),
            "elapsed_seconds": float(elapsed),
            "warnings_count": int(len(caught_warnings)),
            "all_modules_executed_ok": True,
            "n_passed": int(n_passed),
            "n_total": 3,
            "run_valid": False,
            "modules": {
                "P29A": p29a,
                "P29B": p29b,
                "P29C": p29c,
            },
        }
        record["run_valid"] = bool(valid_modules and len(caught_warnings) == 0)
        if not evaluate_record_valid(record):
            record["run_valid"] = False
        if len(caught_warnings) != record["warnings_count"]:
            record["warnings_count"] = int(len(caught_warnings))
            record["run_valid"] = False

    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    RESULTS_JSON.write_text(json.dumps(record, indent=2) + "\n", encoding="utf-8")
    summary = format_stdout_summary(record)
    STDOUT_TXT.write_text(summary, encoding="utf-8")
    print(summary, end="")
    return 0 if record["run_valid"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
