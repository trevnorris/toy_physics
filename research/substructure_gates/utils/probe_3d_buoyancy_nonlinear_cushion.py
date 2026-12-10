#!/usr/bin/env python3
"""
Probe 18: Phase Buoyancy, Nonlinear DBI Ceiling vs. Quiver Wind, and Geometry-3 Slab Cushions
==============================================================================================

Tests the three physical mechanisms proposed after Probe 17 (Section 80) to (i) pin the
Geometry-3 brane slab (`Bulk_A | Slab | Bulk_B`) statically flat along w while eliminating
slow flexural Cherenkov drag, and (ii) physically realize a 3+1D Lorentz-covariant UV cushion
(R_core >> a) shielding both trapped-light particles and the resting brane medium from a
bottom grain scale a:

  P18A: Phase Buoyancy (Bulk_A vs. Bulk_B Restoring Spring mu_pin) + Bogoliubov Bending Stiffness:
        (1) Exact 4+1D acoustic dispersion for identical acoustic half-spaces, restoring spring
            U_pin = (1/2) mu_pin^2 W^2, and flexural bending stiffness sigma * a^2 k^4:
              (rho_b + 2 rho_bulk / sqrt(k^2 - w^2 / c_bulk^2)) w^2 = sigma k^2 (1 + a^2 k^2) + mu_pin^2.
        (2) Static compliance (w = 0): full static denominator is mu_pin^2 + sigma k^2 + sigma a^2 k^4,
            giving finite W_0 = p_0 / mu_pin^2 as k -> 0; in the long-wave (a = 0) limit, a point w-load
            yields short-range Yukawa decay W(r) = (F_w / (4 pi sigma r)) exp(-r / l_pin), l_pin = sqrt(sigma) / mu_pin.
        (3) Hidden synergy for flexural Cherenkov:
            - Buoyancy ALONE (a = 0, incompressible c_bulk -> oo): v_ph^2(k)/c^2 - 1 = (k_pin^2 - k_bulk k) / (k^2 + k_bulk k)
              ALWAYS dips strictly below c for k > k_pin^2 / k_bulk, with exact minimum
              v_min^2/c^2 = (u_*^2 + eta)/(u_*^2 + u_*) < 1 (u_* = eta + sqrt(eta^2 + eta)), which
              approaches 1 from below while lying above 1 - 1/(4 eta) (next term +1/(8 eta^2)).
            - Buoyancy + Bogoliubov bending stiffness (a > 0): in the incompressible limit, v_ph(k) > c
              for ALL k in (0, oo) iff k_pin > k_pin_crit_inc = (sqrt(3) / 2^(4/3)) * (k_bulk^2 / a)^(1/3).
              At finite bulk sound speed c_bulk > c, exact monotonicity of the LHS in w yields the
              finite-bulk all-k threshold k_pin_crit(c_bulk) = k_pin_crit_inc * (1 - c^2 / c_bulk^2)^(-1/3)
              (1.003356x at c_bulk = 10 c; verified that 1.001 * k_pin_crit_inc dips below c at c_bulk = 10 c!).
        (4) Finite stiff bulk (c_bulk = 10 c > c) bound flexural branch: whereas the incompressible limit
            would predict v_ph > c_bulk at very small k, finite compressibility caps the bound flexural
            root smoothly below the bulk sound cone (c < v_ph(k) < c_bulk, kappa > 0, strictly evanescent
            for all k > 0 above k_pin_crit(c_bulk); external finite-k forcing above c_bulk * k can still
            radiate into the propagating bulk acoustic continuum).

  P18B: Candidate 2 -- Nonlinear Born-Infeld / DBI Ceiling (b = E_max) & Quartic Quiver-Wind Benchmark:
        (1) Classical Born-Infeld particle core in Heaviside-Lorentz natural units (e = sqrt(4 pi alpha)):
            E(r) = e / (4 pi sqrt(r^4 + r_0^4)), r_0 = (alpha / (4 pi))^(1/4) / sqrt(b), finite
            electrostatic self-energy U_BI = (alpha / r_0) * Gamma(1/4)^2 / (6 sqrt(pi)) = 1.23605 alpha / r_0.
        (2) Exact comparison with resting-medium omega^3 ground-state quiver saturation length
            R_sat where u_ZPF(1/R_sat) = 1/(8 pi^2 R_sat^4) = (1/2) b^2:
              R_sat = (4 pi^2)^(-1/4) / sqrt(b),  r_0 / R_sat = (pi alpha)^(1/4) = 0.389116 (same scale!).
        (3) Exact second variation of quartic BI term L_4 = (1/(8 b^2))[(E^2 - B^2)^2 + 4 (E.B)^2]:
            - Around an isotropic 3D rest-frame quiver <E_i E_j> = <B_i B_j> = (E_sq / 3) delta_ij, <E_i B_j> = 0:
              <delta^(2) L_4> = +(E_sq / (3 b^2)) (e^2 + b^2) [PLUS sign -> slows probe light to u^2 = (1-2xi)/(1+2xi)].
            - Around the formal/renormalized Lorentz-invariant correlator <E_i E_j> = -<B_i B_j> = (E_sq/3) delta_ij:
              <delta^(2) L_4> = +(E_sq / (2 b^2)) (e^2 - b^2) (pure Lorentz-invariant wavefunction renormalization, c_eff = 1).
        (4) Boosted two-way round-trip Michelson-Morley ray speeds (transverse ray with zero lab longitudinal drift):
              c_RT_par = (u^2 - beta^2) / (u (1 - beta^2)),   c_RT_perp = sqrt((u^2 - beta^2) / (1 - beta^2)).
            Through first order in xi = E_sq / (3 b^2) (exact in beta): c_RT_perp - c_RT_par = +2 xi beta^2 / (1 - beta^2).
            Quartic effective-model (L_4) saturation benchmark (xi = 1/6, u^2 = 1/2, Earth CMB beta = 1.234e-3):
            exact ray arm-speed difference = 5.385e-7 c (O(xi) = 5.077e-7 c); higher-order BI terms also
            contribute at O(b^2), and a physical cavity exclusion requires the full BI response and cavity observable.

  P18C: Candidate 3 & Hidden Option -- Pure-Tension Phase Seam (P = -rho), Bopp-Podolsky Ghost Check,
        and Geometry-3 Compact Slab Propagator (Cross-Face Exponential Cushion vs. Same-Face Enhancement):
        (1) Exact Lorentz boost of pure-tension seam T^{mu nu} = rho diag(1, -1, -1, -1):
            T'^{mu nu} == T^{mu nu} (zero mean momentum wind T'^{0x} == 0 for all beta), contrasted with
            rest-frame radiation/quiver fluid P = +rho/3 (T'^{0x} = -(4/3) gamma^2 rho beta != 0 under boost +beta).
        (2) Bopp-Podolsky covariant higher-derivative photon propagator:
            1 / (K^2 (1 + K^2 R^2)) = 1 / K^2 - 1 / (K^2 + 1 / R^2) gives finite self-energy alpha / (2 R)
            and covariant damping, but carries an explicit negative-residue ghost pole (-1).
        (3) Geometry-3 Neumann compact slab [0, L] bulk-mediated 4+1D propagator G_slab(K_E; w_1, w_2):
            - Exact low-momentum 4D limit (K_E L << 1): G_slab -> 1 / (L K_E^2) (exact 4D 1/r potential!).
            - Unitary, ghost-free positive-norm KK decomposition:
                G_slab(K_E; w_1, w_2) = 1/(L K_E^2) + (2/L) sum_{n>=1} cos(n pi w_1/L) cos(n pi w_2/L) / (K_E^2 + (n pi/L)^2).
            - Cross-face (+w at w_1 = 0 to -w at w_2 = L): alternating signs (-1)^n cancel exponentially,
              giving F_cross(x) = x / sinh(x) ~ 2 x exp(-x) (ghost-free 3+1D covariant cushion!).
              Conditional on the Probe 17B massless 1-loop Bogoliubov fermion vertices and this Neumann
              cross-face propagator, F_cross suppresses speed splitting quadratically as
              +(35 zeta(3) / (384 pi^2)) (a / L)^2 = +1.1101e-2 (a / L)^2 (verified at a/L in {1e-1, 1e-2, 1e-3}).
            - Same-face (w_1 = w_2 = 0): constructive +1 KK sum gives F_same(x) = x coth(x) ~ x (5D UV
              enhancement, NOT suppression!) -- leaving the same-face UV softening mechanism open (while
              mean-stress boost invariance motivates P = -rho for the seam's resting stress tensor).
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
import scipy.optimize as spo
import sympy as sp

SCRIPT_PATH = pathlib.Path(__file__).resolve()
RESULTS_DIR = SCRIPT_PATH.parent.parent / "results"
JSON_OUT = RESULTS_DIR / "probe18_3d_buoyancy_nonlinear_cushion_results.json"
STDOUT_OUT = RESULTS_DIR / "probe18_3d_buoyancy_nonlinear_cushion_stdout.txt"

ALPHA_EM = 1.0 / 137.035999084
V_EARTH_CMB_OVER_C = 370.0 / 299792.458
ZETA_3 = 1.2020569031595942  # Apery's constant zeta(3)


def compute_script_sha256(path: pathlib.Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def is_strict_int(val: Any) -> bool:
    return isinstance(val, int) and not isinstance(val, bool)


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


def _gl_quad(fn: Any, a: float, b: float, n_pts: int = 64, panels: int = 4) -> float:
    """Deterministic warning-free composite Gauss-Legendre quadrature on [a, b]."""
    xg, wg = np.polynomial.legendre.leggauss(n_pts)
    edges = np.linspace(a, b, panels + 1)
    tot = 0.0
    for i in range(panels):
        mid = 0.5 * (float(edges[i]) + float(edges[i + 1]))
        half = 0.5 * (float(edges[i + 1]) - float(edges[i]))
        for xk, wk in zip(xg, wg):
            tot += half * float(wk) * float(fn(mid + half * float(xk)))
    return float(tot)


# =============================================================================
# MODULE P18A: Phase Buoyancy + Bogoliubov Bending Stiffness on Geometry-3 Slab
# =============================================================================

def run_p18a_phase_buoyancy() -> Dict[str, Any]:
    w_s, x_s, t_s, k_s, om_s, cb_s, rhob_s, rhok_s, sig_s, mup_s, a_s, W0_s, pk_s = sp.symbols(
        "w_s x_s t_s k_s om_s cb_s rhob_s rhok_s sig_s mup_s a_s W0_s pk_s", positive=True
    )
    kappa = sp.sqrt(k_s ** 2 - om_s ** 2 / cb_s ** 2)
    W_wave = W0_s * sp.exp(sp.I * (k_s * x_s - om_s * t_s))
    phi_p = (sp.I * om_s * W0_s / kappa) * sp.exp(-kappa * w_s) * sp.exp(sp.I * (k_s * x_s - om_s * t_s))
    phi_m = -(sp.I * om_s * W0_s / kappa) * sp.exp(kappa * w_s) * sp.exp(sp.I * (k_s * x_s - om_s * t_s))
    P_p0 = sp.simplify((-rhok_s * sp.diff(phi_p, t_s)).subs(w_s, 0))
    P_m0 = sp.simplify((-rhok_s * sp.diff(phi_m, t_s)).subs(w_s, 0))

    # Brane Newton's 2nd law with tension sigma, bending stiffness sigma*a^2*d_x^4, and buoyancy -mup^2*W:
    # rho_b d_t^2 W = sigma d_x^2 W - sigma a^2 d_x^4 W - mup^2 W + P_m0 - P_p0
    newton_res = sp.simplify(
        (
            rhob_s * sp.diff(W_wave, t_s, 2)
            - (sig_s * sp.diff(W_wave, x_s, 2) - sig_s * (a_s ** 2) * sp.diff(W_wave, x_s, 4) - (mup_s ** 2) * W_wave + P_m0 - P_p0)
        ) / W_wave
    )
    disp_expected = sig_s * (k_s ** 2) * (1 + (a_s ** 2) * (k_s ** 2)) + (mup_s ** 2) - (rhob_s + 2 * rhok_s / kappa) * (om_s ** 2)
    buoy_disp_exact = bool(sp.simplify(newton_res - disp_expected) == 0)

    # Static response (om = 0, a = 0): W_k = p_k / (sigma k^2 + mu_pin^2), finite at k = 0!
    W_stat_sol = sp.solve(sp.Eq(disp_expected.subs({om_s: 0, a_s: 0}) * W0_s, pk_s), W0_s)
    W_k0_finite = sp.simplify(W_stat_sol[0].subs(k_s, 0))
    # Yukawa Green's function verification in 3D: (-nabla^2 + k_pin^2) (exp(-k_pin r)/(4 pi r)) == 0 for r > 0
    r_s, kp_s = sp.symbols("r_s kp_s", positive=True)
    G_yuk = sp.exp(-kp_s * r_s) / (4 * sp.pi * r_s)
    yuk_res = sp.simplify(-(sp.diff(G_yuk, r_s, 2) + (2 / r_s) * sp.diff(G_yuk, r_s)) + (kp_s ** 2) * G_yuk)
    static_pinning_exact = bool(
        len(W_stat_sol) == 1
        and sp.simplify(W_stat_sol[0] - pk_s / (sig_s * k_s ** 2 + mup_s ** 2)) == 0
        and sp.simplify(W_k0_finite - pk_s / (mup_s ** 2)) == 0
        and yuk_res == 0
    )

    # Buoyancy ALONE (a = 0, incompressible c_bulk -> oo):
    # v_ph^2 / c^2 = (u^2 + eta) / (u^2 + u), u = k / k_bulk, eta = (k_pin / k_bulk)^2
    u_s, eta_s = sp.symbols("u_s eta_s", positive=True)
    f_v2 = (u_s ** 2 + eta_s) / (u_s ** 2 + u_s)
    diff_below_1 = sp.simplify(f_v2 - 1 - (eta_s - u_s) / (u_s ** 2 + u_s))
    u_star_sym = eta_s + sp.sqrt(eta_s ** 2 + eta_s)
    df_at_ustar = sp.simplify(sp.diff(f_v2, u_s).subs(u_s, u_star_sym))
    f_min_sym = sp.simplify(f_v2.subs(u_s, u_star_sym))
    # Large-eta asymptotic: 1 - 1 / (4 eta) + O(eta^-2)
    inv_eta = sp.Symbol("inv_eta", positive=True)
    f_min_asymp = sp.series(f_min_sym.subs(eta_s, 1 / inv_eta), inv_eta, 0, 3).removeO()
    buoy_alone_sub_c_exact = bool(
        diff_below_1 == 0
        and df_at_ustar == 0
        and sp.simplify(f_min_asymp - (1 - inv_eta / 4 + (inv_eta ** 2) / 8)) == 0
    )

    # Exact scan of buoyancy-alone v_min / c (always < 1!):
    buoy_alone_scan: List[Dict[str, float]] = []
    for eta_v in (0.1, 1.0, 10.0, 100.0):
        u_st = eta_v + math.sqrt(eta_v * eta_v + eta_v)
        v2_min = (u_st * u_st + eta_v) / (u_st * u_st + u_st)
        buoy_alone_scan.append({
            "eta_kpin_over_kbulk_sq": float(eta_v),
            "u_min_k_over_kbulk": float(u_st),
            "v_min_over_c": float(math.sqrt(v2_min)),
            "one_minus_vmin_sq_over_c2": float(1.0 - v2_min),
        })
    buoy_alone_all_below_c = all(r["v_min_over_c"] < 1.0 for r in buoy_alone_scan)

    # Hidden Synergy: Buoyancy (k_pin) + Bogoliubov bending stiffness (a^2 k^4):
    # v_ph^2/c^2 - 1 = (a^2 k^4 - k_bulk k + k_pin^2) / (k^2 + k_bulk k)
    kb_s = sp.Symbol("kb_s", positive=True)
    N_quart = (a_s ** 2) * (k_s ** 4) - kb_s * k_s + (kp_s ** 2)
    k0_sol = sp.solve(sp.Eq(sp.diff(N_quart, k_s), 0), k_s)
    k0_pos = [sol for sol in k0_sol if sol.is_real and sol.is_positive][0]
    N_min_sym = sp.simplify(N_quart.subs(k_s, k0_pos))
    kp_crit_sym = sp.simplify(sp.solve(sp.Eq(N_min_sym, 0), kp_s)[0])
    kp_crit_expected = (sp.sqrt(3) / (2 ** sp.Rational(4, 3))) * (kb_s ** sp.Rational(2, 3)) / (a_s ** sp.Rational(1, 3))
    synergy_threshold_exact = bool(sp.simplify(kp_crit_sym - kp_crit_expected) == 0)
    kp_crit_coeff = float(sp.sqrt(3) / (2 ** sp.Rational(4, 3)))

    # Exact continuous minimum of v_ph(k)/c over k > 0 (units k_bulk = 1, a = 0.01) below, at, and above k_pin_crit_inc:
    a_test = 0.01
    kp_crit_val = kp_crit_coeff * (1.0 / (a_test ** (1.0 / 3.0)))
    k0_val = (1.0 / (4.0 * a_test * a_test)) ** (1.0 / 3.0)
    synergy_scan: List[Dict[str, Any]] = []
    for mult, lbl in ((0.8, "below_threshold"), (1.0, "at_threshold"), (1.2, "above_threshold")):
        kp_v = mult * kp_crit_val
        opt_res = spo.minimize_scalar(
            lambda lnk: (math.exp(2.0 * lnk) * (1.0 + a_test * a_test * math.exp(2.0 * lnk)) + kp_v * kp_v) / (math.exp(2.0 * lnk) + math.exp(lnk)),
            bounds=(-10.0, 10.0), method="bounded", options={"xatol": 1.0e-13},
        )
        v2_at_k0 = (k0_val * k0_val * (1.0 + a_test * a_test * k0_val * k0_val) + kp_v * kp_v) / (k0_val * k0_val + k0_val)
        v_min_num = math.sqrt(min(float(opt_res.fun), v2_at_k0))
        synergy_scan.append({
            "case": lbl,
            "k_pin_over_k_pin_crit": float(mult),
            "k_pin": float(kp_v),
            "min_v_ph_over_c": float(v_min_num),
            "strictly_above_c_everywhere": bool(v_min_num > 1.0 + 1.0e-12),
        })

    # Exact finite-c_bulk (c_bulk = 10 c, k_bulk = 1) synergy threshold & bound evanescent roots:
    # At v_ph = c, kappa = k * sqrt(1 - c^2/c_b^2), rescaling k_bulk -> k_bulk / sqrt(1 - c^2/c_b^2),
    # so k_pin_crit(c_b) = k_pin_crit_inc * (1 - c^2/c_b^2)^(-1/3)!
    cb_ratio = 10.0
    cb_mult_exact = (1.0 - 1.0 / (cb_ratio * cb_ratio)) ** (-1.0 / 3.0)
    kp_crit_cb10 = kp_crit_val * cb_mult_exact
    k0_cb10 = (1.0 / (4.0 * a_test * a_test * math.sqrt(1.0 - 1.0 / (cb_ratio * cb_ratio)))) ** (1.0 / 3.0)

    def _solve_bound_v_cb10(k_v: float, kp_arg: float) -> Tuple[float, float]:
        rhs_v = k_v * k_v * (1.0 + a_test * a_test * k_v * k_v) + kp_arg * kp_arg
        om_v = float(spo.brentq(
            lambda w: (1.0 + 1.0 / math.sqrt(k_v * k_v - (w / cb_ratio) ** 2)) * (w * w) - rhs_v,
            0.0, cb_ratio * k_v * (1.0 - 1.0e-14), xtol=1.0e-15, rtol=1.0e-14,
        ))
        return om_v / k_v, math.sqrt(1.0 - (om_v / (cb_ratio * k_v)) ** 2)

    # Verify finite-c_bulk threshold shift directly: 1.001 * kp_crit_inc dips < c at c_b = 10 c,
    # whereas 1.001 * kp_crit_cb10 stays strictly > c at k0_cb10!
    v_dip_between, _ = _solve_bound_v_cb10(k0_cb10, 1.001 * kp_crit_val)
    v_above_cb10, _ = _solve_bound_v_cb10(k0_cb10, 1.001 * kp_crit_cb10)
    finite_cb_threshold_verified = bool(v_dip_between < 1.0 and v_above_cb10 > 1.0)

    kp_fin = 1.2 * kp_crit_val
    finite_cb_checks: List[Dict[str, float]] = []
    for k_chk in (0.01, float(k0_val)):
        rhs_chk = k_chk * k_chk * (1.0 + a_test * a_test * k_chk * k_chk) + kp_fin * kp_fin
        v_inc_chk = math.sqrt(rhs_chk / (1.0 + 1.0 / k_chk)) / k_chk
        v_cb_chk, kap_r_chk = _solve_bound_v_cb10(k_chk, kp_fin)
        finite_cb_checks.append({
            "k": float(k_chk),
            "v_ph_incomp_over_c": float(v_inc_chk),
            "v_ph_cb10_over_c": float(v_cb_chk),
            "kappa_over_k": float(kap_r_chk),
        })
    finite_cb_capped_and_super_c = bool(
        finite_cb_threshold_verified
        and finite_cb_checks[0]["v_ph_incomp_over_c"] > cb_ratio
        and 1.0 < finite_cb_checks[0]["v_ph_cb10_over_c"] < cb_ratio
        and finite_cb_checks[0]["kappa_over_k"] > 0.0
        and 1.0 < finite_cb_checks[1]["v_ph_cb10_over_c"] < cb_ratio
        and finite_cb_checks[1]["kappa_over_k"] > 0.0
    )

    synergy_scan_ok = bool(
        (not synergy_scan[0]["strictly_above_c_everywhere"])
        and synergy_scan[0]["min_v_ph_over_c"] < 1.0
        and abs(synergy_scan[1]["min_v_ph_over_c"] - 1.0) < 1.0e-12
        and synergy_scan[2]["strictly_above_c_everywhere"]
    )
    all_fin = all_numeric_leaves_finite({
        "buoy": buoy_alone_scan, "syn": synergy_scan, "fin": finite_cb_checks,
        "kp_crit": kp_crit_coeff, "cb_mult": cb_mult_exact, "v_dip": v_dip_between, "v_abv": v_above_cb10,
    })
    passed = bool(
        all_fin
        and buoy_disp_exact
        and static_pinning_exact
        and buoy_alone_sub_c_exact
        and buoy_alone_all_below_c
        and synergy_threshold_exact
        and synergy_scan_ok
        and finite_cb_capped_and_super_c
    )
    return {
        "module": "P18A",
        "executed_ok": True,
        "passed": passed,
        "static_pinning": {
            "buoyancy_bending_dispersion_exact": buoy_disp_exact,
            "static_W_k_finite_and_yukawa_exact": static_pinning_exact,
        },
        "buoyancy_alone_sub_c_dip": {
            "exact_minimum_and_large_eta_asymp_verified": buoy_alone_sub_c_exact,
            "all_scan_minima_strictly_below_c": buoy_alone_all_below_c,
            "scan": buoy_alone_scan,
        },
        "buoyancy_plus_bending_synergy": {
            "exact_threshold_formula": "(sqrt(3) / 2^(4/3)) * (k_bulk^2 / a)^(1/3)",
            "finite_cb_threshold_formula": "k_pin_crit_inc * (1 - c^2 / c_bulk^2)^(-1/3)",
            "threshold_formula_exact": synergy_threshold_exact,
            "threshold_numeric_coeff": kp_crit_coeff,
            "a_test": a_test,
            "k_pin_crit_at_a_test": float(kp_crit_val),
            "cb10_threshold_multiplier": float(cb_mult_exact),
            "cb10_v_ph_at_1p001_inc_thresh": float(v_dip_between),
            "cb10_v_ph_at_1p001_cb10_thresh": float(v_above_cb10),
            "finite_cb10_threshold_shift_verified": finite_cb_threshold_verified,
            "scan": synergy_scan,
            "finite_cb10_capped_evanescent_and_super_c": finite_cb_capped_and_super_c,
            "finite_cb10_checks": finite_cb_checks,
        },
        "diagnostics": {"all_finite": all_fin},
    }


# =============================================================================
# MODULE P18B: Candidate 2 -- Born-Infeld Ceiling & Quiver-Wind Anisotropy Trap
# =============================================================================

def run_p18b_dbi_ceiling_and_quiver_wind() -> Dict[str, Any]:
    # 1. Exact Born-Infeld classical core radius, finite self-energy, and ratio to omega^3 quiver saturation
    b_s, alpha_s, r_s, r0_s = sp.symbols("b_s alpha_s r_s r0_s", positive=True)
    e_s = sp.sqrt(4 * sp.pi * alpha_s)
    r0_expr = sp.sqrt(e_s / (4 * sp.pi * b_s))
    r0_expected = (alpha_s / (4 * sp.pi)) ** sp.Rational(1, 4) / sp.sqrt(b_s)
    r0_exact = bool(sp.simplify(r0_expr - r0_expected) == 0)

    # Dimensionless BI electrostatic self-energy integral: int_0^oo x^2 (sqrt(1 + 1/x^4) - 1) dx = Gamma(1/4)^2 / (6 sqrt(pi))
    # Change variable t = 1/x^4 -> exact numeric verification against closed form:
    u_bi_coeff_exact = (math.gamma(0.25) ** 2) / (6.0 * math.sqrt(math.pi))
    # Continuous endpoint-safe integrand via x = tan(th) on [0, pi/2]:
    # sec^2(th) / (sqrt(tan^4(th) + 1) + tan^2(th)) = 1 / (sqrt(sin^4(th) + cos^4(th)) + sin^2(th))
    # (limits: 1 at th = 0, 1/2 at th = pi/2).
    def bi_energy_th(th: float) -> float:
        s = math.sin(th)
        c = math.cos(th)
        s2 = s * s
        c2 = c * c
        return 1.0 / (math.sqrt(s2 * s2 + c2 * c2) + s2)

    u_bi_coeff_num = _gl_quad(bi_energy_th, 0.0, 0.5 * math.pi, n_pts=64, panels=8)
    u_bi_coeff_rel_err = abs(u_bi_coeff_num - u_bi_coeff_exact) / u_bi_coeff_exact

    # omega^3 ZPF energy density (2 transverse polarizations): u_ZPF = int_0^{k_max} k^2 dk / (2 pi^2) * k = k_max^4 / (8 pi^2)
    # Saturation u_ZPF(1/R_sat) = (1/2) b^2 => R_sat = (4 pi^2)^(-1/4) / sqrt(b)
    R_sat_expr = (4 * sp.pi ** 2) ** (-sp.Rational(1, 4)) / sp.sqrt(b_s)
    ratio_r0_over_Rsat_sym = sp.simplify(r0_expected / R_sat_expr)
    ratio_exact = bool(sp.simplify(ratio_r0_over_Rsat_sym - (sp.pi * alpha_s) ** sp.Rational(1, 4)) == 0)
    ratio_r0_over_Rsat_val = float((math.pi * ALPHA_EM) ** 0.25)

    # 2. Exact symbolic second variation of Born-Infeld quartic term L_4 around isotropic rest-frame quiver:
    E1, E2, E3, B1, B2, B3 = sp.symbols("E1 E2 E3 B1 B2 B3", real=True)
    e1, e2, e3, b1, b2, b3 = sp.symbols("e1 e2 e3 b1 b2 b3", real=True)
    eps_s = sp.Symbol("eps_s", real=True)
    E_sq = sp.Symbol("E_sq", positive=True)
    Et = sp.Matrix([E1 + eps_s * e1, E2 + eps_s * e2, E3 + eps_s * e3])
    Bt = sp.Matrix([B1 + eps_s * b1, B2 + eps_s * b2, B3 + eps_s * b3])
    L4 = ((Et.dot(Et) - Bt.dot(Bt)) ** 2 + 4 * (Et.dot(Bt)) ** 2) / (8 * b_s ** 2)
    d2L4 = sp.expand(sp.diff(L4, eps_s, 2).subs(eps_s, 0) / 2)

    subs_iso: Dict[Any, Any] = {}
    for i, Ei in enumerate((E1, E2, E3)):
        for j, Ej in enumerate((E1, E2, E3)):
            subs_iso[Ei * Ej] = E_sq / 3 if i == j else 0
    for i, Bi in enumerate((B1, B2, B3)):
        for j, Bj in enumerate((B1, B2, B3)):
            subs_iso[Bi * Bj] = E_sq / 3 if i == j else 0
    for Ei in (E1, E2, E3):
        for Bj in (B1, B2, B3):
            subs_iso[Ei * Bj] = 0
    avg_d2L4 = sp.simplify(d2L4.subs(subs_iso))
    expected_d2L4 = (E_sq / (3 * b_s ** 2)) * (e1 ** 2 + e2 ** 2 + e3 ** 2 + b1 ** 2 + b2 ** 2 + b3 ** 2)
    iso_plus_sign_exact = bool(sp.simplify(avg_d2L4 - expected_d2L4) == 0)

    # Covariant Lorentz-invariant correlator (<E_i E_j> = +(E_sq/3) delta_ij, <B_i B_j> = -(E_sq/3) delta_ij):
    # gives +(E_sq / (2 b^2)) * (e^2 - b^2) -- pure Lorentz-invariant wavefunction renormalization, exact c_eff == 1!
    subs_cov = dict(subs_iso)
    for i, Bi in enumerate((B1, B2, B3)):
        subs_cov[Bi * Bi] = -E_sq / 3
    avg_d2L4_cov = sp.simplify(d2L4.subs(subs_cov))
    expected_cov_renorm = (E_sq / (2 * b_s ** 2)) * (e1 ** 2 + e2 ** 2 + e3 ** 2 - b1 ** 2 - b2 ** 2 - b3 ** 2)
    cov_zero_shift_exact = bool(sp.simplify(avg_d2L4_cov - expected_cov_renorm) == 0)

    # 3. Exact boosted two-way round-trip Michelson-Morley RAY speeds (transverse ray with zero lab longitudinal drift):
    # For isotropic rest-frame light speed u = sqrt((1 - 2 xi)/(1 + 2 xi)):
    #   c_RT_par  = (u^2 - beta^2) / (u * (1 - beta^2))
    #   c_RT_perp = sqrt((u^2 - beta^2) / (1 - beta^2))
    w_s, kx_s, kz_s, beta_s, xi_s = sp.symbols("w_s kx_s kz_s beta_s xi_s", real=True)
    gam2 = 1 / (1 - beta_s ** 2)
    L_disp = sp.expand((w_s ** 2 - kx_s ** 2 - kz_s ** 2) / 2 + xi_s * (gam2 * (w_s - beta_s * kx_s) ** 2 + kz_s ** 2 + gam2 * (kx_s - beta_s * w_s) ** 2))

    # Rest-frame speed (beta = 0, kx = 1, kz = 0): u^2 = (1 - 2 xi) / (1 + 2 xi)
    c_rest_sq_sol = sp.solve(sp.Eq(L_disp.subs({beta_s: 0, kx_s: 1, kz_s: 0}), 0), w_s ** 2)
    c_rest_sq_exact = bool(len(c_rest_sq_sol) == 1 and sp.simplify(c_rest_sq_sol[0] - (1 - 2 * xi_s) / (1 + 2 * xi_s)) == 0)

    u2_sym = (1 - 2 * xi_s) / (1 + 2 * xi_s)
    u_sym = sp.sqrt(u2_sym)
    c_fwd_ray = (u_sym + beta_s) / (1 + beta_s * u_sym)
    c_bwd_ray = (u_sym - beta_s) / (1 - beta_s * u_sym)
    c_rt_par_ray = sp.simplify(2 / (1 / c_fwd_ray + 1 / c_bwd_ray))
    c_rt_perp_ray = sp.sqrt((u2_sym - beta_s ** 2) / (1 - beta_s ** 2))
    ray_par_identity_ok = bool(sp.simplify(c_rt_par_ray - (u2_sym - beta_s ** 2) / (u_sym * (1 - beta_s ** 2))) == 0)

    # First-order in xi (exact in beta) round-trip ray anisotropy:
    mm_aniso_o1_sym = sp.simplify(sp.series(c_rt_perp_ray - c_rt_par_ray, xi_s, 0, 2).removeO())
    mm_aniso_expected = 2 * xi_s * (beta_s ** 2) / (1 - beta_s ** 2)
    mm_aniso_o1_exact = bool(ray_par_identity_ok and sp.simplify(mm_aniso_o1_sym - mm_aniso_expected) == 0)

    # Quartic effective-model (L_4) benchmark at xi = 1/6 (u^2 = 1/2) and Earth CMB speed (beta = 370 km/s / c):
    # Cancellation-free exact algebraic difference:
    #   c_RT_perp - c_RT_par = (u^2 - beta^2) * (1 - u^2) * beta^2 / (u^2 * (1 - beta^2)^2 * (c_RT_perp + c_RT_par))
    xi_sat = 1.0 / 6.0
    b_cmb = V_EARTH_CMB_OVER_C
    b2_cmb = b_cmb * b_cmb
    u2_sat = (1.0 - 2.0 * xi_sat) / (1.0 + 2.0 * xi_sat)
    c_rest_sat = math.sqrt(u2_sat)
    c_rt_par_sat = (u2_sat - b2_cmb) / (c_rest_sat * (1.0 - b2_cmb))
    c_rt_perp_sat = math.sqrt((u2_sat - b2_cmb) / (1.0 - b2_cmb))
    mm_aniso_exact_sat = ((u2_sat - b2_cmb) * (1.0 - u2_sat) * b2_cmb) / (u2_sat * ((1.0 - b2_cmb) ** 2) * (c_rt_perp_sat + c_rt_par_sat))
    mm_aniso_o1_sat = 2.0 * xi_sat * b2_cmb / (1.0 - b2_cmb)
    mm_bench_exceeds_1e7 = bool(mm_aniso_exact_sat > 5.0e-7)

    all_fin = all_numeric_leaves_finite({
        "u_bi": u_bi_coeff_exact, "u_bi_num": u_bi_coeff_num, "ratio": ratio_r0_over_Rsat_val,
        "mm_exact": mm_aniso_exact_sat, "mm_o1": mm_aniso_o1_sat, "c_rest_sat": c_rest_sat,
    })
    passed = bool(
        all_fin
        and r0_exact
        and u_bi_coeff_rel_err < 1.0e-12
        and ratio_exact
        and iso_plus_sign_exact
        and cov_zero_shift_exact
        and c_rest_sq_exact
        and mm_aniso_o1_exact
        and mm_bench_exceeds_1e7
    )
    return {
        "module": "P18B",
        "executed_ok": True,
        "passed": passed,
        "born_infeld_core_and_saturation": {
            "core_radius_formula_exact": r0_exact,
            "self_energy_coeff_exact": float(u_bi_coeff_exact),
            "self_energy_coeff_num": float(u_bi_coeff_num),
            "self_energy_coeff_rel_err": float(u_bi_coeff_rel_err),
            "ratio_r0_over_Rsat_formula": "(pi * alpha)^(1/4)",
            "ratio_r0_over_Rsat_exact": ratio_exact,
            "ratio_r0_over_Rsat_val": ratio_r0_over_Rsat_val,
        },
        "quiver_wind_anisotropy_trap": {
            "isotropic_rest_frame_plus_sign_exact": iso_plus_sign_exact,
            "covariant_correlator_pure_renorm_c_eff_1_exact": cov_zero_shift_exact,
            "rest_frame_c_eff_sq_formula_exact": c_rest_sq_exact,
            "boosted_mm_ray_anisotropy_O1_formula": "+2 * xi * beta^2 / (1 - beta^2)",
            "boosted_mm_ray_anisotropy_O1_exact": mm_aniso_o1_exact,
            "quartic_benchmark_xi": xi_sat,
            "quartic_benchmark_c_rest_over_c": float(c_rest_sat),
            "earth_cmb_ray_mm_aniso_quartic_model": float(mm_aniso_exact_sat),
            "earth_cmb_ray_mm_aniso_O1_xi": float(mm_aniso_o1_sat),
            "quartic_model_benchmark_exceeds_5e_7": mm_bench_exceeds_1e7,
        },
        "diagnostics": {"all_finite": all_fin},
    }


# =============================================================================
# MODULE P18C: Pure-Tension Seam (P = -rho), Bopp-Podolsky Ghost, & Slab Cushion
# =============================================================================

def run_p18c_seam_and_slab_cushion() -> Dict[str, Any]:
    # 1. Exact Lorentz boost of pure-tension phase seam (P = -rho) vs radiation/quiver fluid (P = +rho/3)
    beta_s, rho_s = sp.symbols("beta_s rho_s", real=True)
    gam = 1 / sp.sqrt(1 - beta_s ** 2)
    Lam = sp.Matrix([[gam, -gam * beta_s, 0, 0], [-gam * beta_s, gam, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1]])
    T_seam = sp.diag(rho_s, -rho_s, -rho_s, -rho_s)
    T_rad = sp.diag(rho_s, rho_s / 3, rho_s / 3, rho_s / 3)
    T_seam_boost = sp.simplify(Lam * T_seam * Lam.T)
    T_rad_boost = sp.simplify(Lam * T_rad * Lam.T)
    seam_invariant_zero_wind = bool(sp.simplify(T_seam_boost - T_seam) == sp.zeros(4) and T_seam_boost[0, 1] == 0)
    rad_wind_exact = bool(sp.simplify(T_rad_boost[0, 1] + sp.Rational(4, 3) * (gam ** 2) * rho_s * beta_s) == 0)

    # 2. Bopp-Podolsky covariant higher-derivative propagator partial fractions (explicit ghost residue -1!)
    K2_s, R_s = sp.symbols("K2_s R_s", positive=True)
    bp_prop = 1 / (K2_s * (1 + K2_s * (R_s ** 2)))
    bp_pf = sp.apart(bp_prop, K2_s)
    bp_expected = 1 / K2_s - 1 / (K2_s + 1 / (R_s ** 2))
    bp_ghost_residue_exact = bool(sp.simplify(bp_pf - bp_expected) == 0)

    # 3. Geometry-3 Neumann compact slab [0, L] exact Green's function (cross-face vs same-face)
    K_s, L_s, w_s = sp.symbols("K_s L_s w_s", positive=True)
    # Cross-face G_slab(0, L) = 1 / (K sinh(K L)) -> normalized to 4D 1/(L K^2): F_cross(x) = x / sinh(x)
    # Same-face  G_slab(0, 0) = coth(K L) / K     -> normalized to 4D 1/(L K^2): F_same(x) = x coth(x)
    x_s = sp.Symbol("x_s", positive=True)
    F_cross_sym = x_s / sp.sinh(x_s)
    F_same_sym = x_s * sp.coth(x_s)
    # Verify ODE (-d_w^2 + K^2) G = 0, Neumann BC d_w G(L) = 0, jump -d_w G(0+) = 1 for source at w_0 = 0:
    G_w = sp.cosh(K_s * (L_s - w_s)) / (K_s * sp.sinh(K_s * L_s))
    slab_ode_ok = bool(
        sp.simplify(-sp.diff(G_w, w_s, 2) + (K_s ** 2) * G_w) == 0
        and sp.simplify(sp.diff(G_w, w_s).subs(w_s, L_s)) == 0
        and sp.simplify((-sp.diff(G_w, w_s)).subs(w_s, 0) - 1) == 0
        and sp.simplify(G_w.subs(w_s, L_s) * L_s * (K_s ** 2) - F_cross_sym.subs(x_s, K_s * L_s)) == 0
        and sp.simplify(G_w.subs(w_s, 0) * L_s * (K_s ** 2) - F_same_sym.subs(x_s, K_s * L_s)) == 0
    )
    low_k_4d_limit_exact = bool(
        sp.limit(F_cross_sym, x_s, 0) == 1
        and sp.limit(F_same_sym, x_s, 0) == 1
    )
    high_k_behavior_exact = bool(
        sp.limit(F_cross_sym / (2 * x_s * sp.exp(-x_s)), x_s, sp.oo) == 1
        and sp.limit(F_same_sym / x_s, x_s, sp.oo) == 1
    )

    # Verify unitary KK sum identity numerically at x = 2.0:
    x_kk = 2.0
    kk_cross_sum = 1.0 + 2.0 * sum(((-1) ** n) * (x_kk ** 2) / (x_kk ** 2 + (n * math.pi) ** 2) for n in range(1, 20001))
    kk_cross_exact = x_kk / math.sinh(x_kk)
    kk_cross_err = abs(kk_cross_sum - kk_cross_exact)

    # Exact leading coefficient in Probe 17B massless 1-loop Bogoliubov fermion integral with F_cross(x) = x / sinh(x):
    #   (dc_f / g^2)_cross = -(1/pi^3) int_0^{pi/2} dphi (cos^2 - 1/3 sin^2) sin^2 * int_0^oo (c x^2) / (sinh(x) * (1 + c x^2)) dx
    # Leading O((a/L)^2) coefficient = (5 / (192 pi^2)) * int_0^oo (x^2 / sinh(x)) dx = (5 / (192 pi^2)) * (7/2) zeta(3) = 35 zeta(3) / (384 pi^2)
    phi_s = sp.Symbol("phi_s", real=True)
    ang_int_sym = sp.simplify(-sp.integrate((sp.cos(phi_s) ** 2 - sp.Rational(1, 3) * sp.sin(phi_s) ** 2) * (sp.sin(phi_s) ** 6), (phi_s, 0, sp.pi / 2)) / (sp.pi ** 3))
    ang_int_exact = bool(ang_int_sym == sp.Rational(5, 192) / (sp.pi ** 2))
    # Verify int_0^oo x^2 / sinh(x) dx = (7/2) zeta(3) numerically via composite Gauss-Legendre on [0, 60]:
    rad_num = _gl_quad(lambda xv: (xv * xv / math.sinh(xv)) if xv > 1.0e-9 else xv, 0.0, 60.0, n_pts=64, panels=6)
    rad_exact = 3.5 * ZETA_3
    rad_rel_err = abs(rad_num - rad_exact) / rad_exact
    slab_cross_coeff_exact = (35.0 * ZETA_3) / (384.0 * (math.pi ** 2))

    # Numerical scan of F_cross(x) = x / sinh(x) inside the 1-loop Bogoliubov integral for a/L in {1e-1, 1e-2, 1e-3}:
    cross_scan: List[Dict[str, float]] = []
    for ratio in (1.0e-1, 1.0e-2, 1.0e-3):
        a2 = ratio * ratio

        def f_phi(phi: float) -> float:
            s = math.sin(phi)
            cp = math.cos(phi)
            c = a2 * (s ** 4)
            # Split [0, 60] at 6 panels with 64-pt GL (exp(-60) < 1e-26):
            rad_c = _gl_quad(
                lambda xv: (c * xv * xv / (math.sinh(xv) * (1.0 + c * xv * xv))) if xv > 1.0e-9 else (c * xv),
                0.0, 60.0, n_pts=64, panels=6,
            )
            return -(1.0 / (math.pi ** 3)) * (cp * cp - (1.0 / 3.0) * s * s) * (s * s) * rad_c

        val_dc = _gl_quad(f_phi, 0.0, 0.5 * math.pi, n_pts=32, panels=2)
        pred_dc = slab_cross_coeff_exact * a2
        cross_scan.append({
            "a_over_L": float(ratio),
            "Delta_c_f_over_g2": float(val_dc),
            "leading_35zeta3_over_384pi2_a_over_L_sq": float(pred_dc),
            "ratio_to_leading": float(val_dc / pred_dc),
        })

    drop_1e2_to_1e3 = cross_scan[1]["Delta_c_f_over_g2"] / cross_scan[2]["Delta_c_f_over_g2"]
    cross_quadratic_ok = bool(98.0 < drop_1e2_to_1e3 < 102.0 and abs(cross_scan[-1]["ratio_to_leading"] - 1.0) < 1.0e-3)
    planck_cross_benchmark = slab_cross_coeff_exact * ((1.0e-35 / 1.0e-20) ** 2)

    all_fin = all_numeric_leaves_finite({
        "kk_err": kk_cross_err, "rad_err": rad_rel_err, "scan": cross_scan, "bench": planck_cross_benchmark,
    })
    passed = bool(
        all_fin
        and seam_invariant_zero_wind
        and rad_wind_exact
        and bp_ghost_residue_exact
        and slab_ode_ok
        and low_k_4d_limit_exact
        and high_k_behavior_exact
        and kk_cross_err < 1.0e-7
        and ang_int_exact
        and rad_rel_err < 1.0e-12
        and cross_quadratic_ok
    )
    return {
        "module": "P18C",
        "executed_ok": True,
        "passed": passed,
        "pure_tension_seam_vs_radiation": {
            "seam_P_eq_minus_rho_boost_invariant_zero_wind": seam_invariant_zero_wind,
            "radiation_P_eq_plus_rho_over_3_momentum_wind_exact": rad_wind_exact,
        },
        "bopp_podolsky_ghost_check": {
            "partial_fraction_negative_residue_ghost_exact": bp_ghost_residue_exact,
        },
        "geometry3_neumann_slab_propagator": {
            "ode_neumann_bc_and_face_identities_exact": slab_ode_ok,
            "low_k_4d_coulomb_limit_exact": low_k_4d_limit_exact,
            "high_k_cross_exp_and_same_5d_enhancement_exact": high_k_behavior_exact,
            "unitary_kk_cross_sum_err_at_x2": float(kk_cross_err),
            "angular_integral_5_over_192pi2_exact": ang_int_exact,
            "radial_integral_7_over_2_zeta3_rel_err": float(rad_rel_err),
            "cross_face_leading_coeff_formula": "+35 * zeta(3) / (384 * pi^2)",
            "cross_face_leading_coeff": float(slab_cross_coeff_exact),
            "cross_face_drop_1e2_to_1e3": float(drop_1e2_to_1e3),
            "cross_face_benchmark_a_1e_35m_L_1e_20m": float(planck_cross_benchmark),
            "cross_face_cps_scan": cross_scan,
        },
        "diagnostics": {"all_finite": all_fin},
    }


# =============================================================================
# Validation, Formatting, & Main Entrypoint
# =============================================================================

def evaluate_run_valid(modules: Dict[str, Any]) -> Tuple[bool, bool, bool, int, int]:
    expected = ("P18A", "P18B", "P18C")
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

    p18a, p18b, p18c = modules["P18A"], modules["P18B"], modules["P18C"]

    # --- P18A validation ---
    if not has_exact_keys(p18a, ("module", "executed_ok", "passed", "static_pinning", "buoyancy_alone_sub_c_dip", "buoyancy_plus_bending_synergy", "diagnostics")):
        return all_exec_ok, all_passed, False, passed_count, len(expected)
    a_st, a_al, a_sy, a_dg = p18a["static_pinning"], p18a["buoyancy_alone_sub_c_dip"], p18a["buoyancy_plus_bending_synergy"], p18a["diagnostics"]
    if not (
        has_exact_keys(a_st, ("buoyancy_bending_dispersion_exact", "static_W_k_finite_and_yukawa_exact"))
        and has_exact_keys(a_al, ("exact_minimum_and_large_eta_asymp_verified", "all_scan_minima_strictly_below_c", "scan"))
        and has_exact_keys(a_sy, (
            "exact_threshold_formula", "finite_cb_threshold_formula", "threshold_formula_exact",
            "threshold_numeric_coeff", "a_test", "k_pin_crit_at_a_test", "cb10_threshold_multiplier",
            "cb10_v_ph_at_1p001_inc_thresh", "cb10_v_ph_at_1p001_cb10_thresh",
            "finite_cb10_threshold_shift_verified", "scan", "finite_cb10_capped_evanescent_and_super_c",
            "finite_cb10_checks",
        ))
        and has_exact_keys(a_dg, ("all_finite",))
    ):
        return all_exec_ok, all_passed, False, passed_count, len(expected)

    exp_etas = (0.1, 1.0, 10.0, 100.0)
    a_al_scan = a_al["scan"]
    a_al_ok = isinstance(a_al_scan, list) and len(a_al_scan) == len(exp_etas)
    if a_al_ok:
        req_al = ("eta_kpin_over_kbulk_sq", "u_min_k_over_kbulk", "v_min_over_c", "one_minus_vmin_sq_over_c2")
        for row, ee in zip(a_al_scan, exp_etas):
            if not has_exact_keys(row, req_al) or not all(is_finite_real(row[k]) for k in req_al):
                a_al_ok = False
                break
            eu = ee + math.sqrt(ee * ee + ee)
            ev2 = (eu * eu + ee) / (eu * eu + eu)
            if not (
                float(row["eta_kpin_over_kbulk_sq"]) == ee
                and abs(float(row["u_min_k_over_kbulk"]) - eu) <= 1.0e-12 * eu
                and abs(float(row["v_min_over_c"]) - math.sqrt(ev2)) < 1.0e-12
                and float(row["v_min_over_c"]) < 1.0
                and abs(float(row["one_minus_vmin_sq_over_c2"]) - (1.0 - ev2)) < 1.0e-12
            ):
                a_al_ok = False
                break

    exp_kp_coeff = math.sqrt(3.0) / (2.0 ** (4.0 / 3.0))
    exp_kp_val = exp_kp_coeff / (0.01 ** (1.0 / 3.0))
    exp_cb10_mult = (1.0 - 0.01) ** (-1.0 / 3.0)
    exp_kp_cb10 = exp_kp_val * exp_cb10_mult
    exp_k0_v = (1.0 / (4.0 * 0.01 * 0.01)) ** (1.0 / 3.0)
    exp_k0_cb10 = (1.0 / (4.0 * 0.01 * 0.01 * math.sqrt(1.0 - 0.01))) ** (1.0 / 3.0)

    a_sy_scan = a_sy["scan"]
    exp_cases = ((0.8, "below_threshold", False), (1.0, "at_threshold", False), (1.2, "above_threshold", True))
    a_sy_ok = isinstance(a_sy_scan, list) and len(a_sy_scan) == len(exp_cases)
    if a_sy_ok:
        req_sy = ("case", "k_pin_over_k_pin_crit", "k_pin", "min_v_ph_over_c", "strictly_above_c_everywhere")
        for row, (em, elbl, eflag) in zip(a_sy_scan, exp_cases):
            if (
                not has_exact_keys(row, req_sy)
                or row["case"] != elbl
                or row["strictly_above_c_everywhere"] is not eflag
                or not all(is_finite_real(row[k]) for k in ("k_pin_over_k_pin_crit", "k_pin", "min_v_ph_over_c"))
            ):
                a_sy_ok = False
                break
            kp_e = em * exp_kp_val
            # Independent exact continuous minimum via root of d/dk [(k^2(1+a^2 k^2)+kp^2)/(k^2+k)] = 0:
            # 2 a^2 k^5 + 3 a^2 k^4 + k^2 - 2 kp^2 k - kp^2 = 0 (unique positive root by Descartes' rule of signs!)
            k_min_ind = float(spo.brentq(
                lambda kv: 2.0e-4 * (kv ** 5) + 3.0e-4 * (kv ** 4) + kv * kv - 2.0 * (kp_e ** 2) * kv - (kp_e ** 2),
                1.0e-4, 1.0e4, xtol=1.0e-15, rtol=1.0e-14,
            ))
            ev_min_ind = math.sqrt((k_min_ind * k_min_ind * (1.0 + 1.0e-4 * k_min_ind * k_min_ind) + kp_e * kp_e) / (k_min_ind * k_min_ind + k_min_ind))
            if not (
                float(row["k_pin_over_k_pin_crit"]) == em
                and abs(float(row["k_pin"]) - kp_e) <= 1.0e-12 * exp_kp_val
                and abs(float(row["min_v_ph_over_c"]) - ev_min_ind) < 1.0e-11
            ):
                a_sy_ok = False
                break

    a_fin_checks = a_sy["finite_cb10_checks"]
    a_fin_ok = isinstance(a_fin_checks, list) and len(a_fin_checks) == 2
    if a_fin_ok:
        req_fc = ("k", "v_ph_incomp_over_c", "v_ph_cb10_over_c", "kappa_over_k")
        kp_f_val = 1.2 * exp_kp_val
        for row, ek in zip(a_fin_checks, (0.01, exp_k0_v)):
            if not has_exact_keys(row, req_fc) or not all(is_finite_real(row[k]) for k in req_fc):
                a_fin_ok = False
                break
            rhs_e = ek * ek * (1.0 + 0.0001 * ek * ek) + kp_f_val * kp_f_val
            v_c = float(row["v_ph_cb10_over_c"])
            om_c = v_c * ek
            kap_r = float(row["kappa_over_k"])
            if not (
                abs(float(row["k"]) - ek) <= 1.0e-12 * ek
                and abs(float(row["v_ph_incomp_over_c"]) - math.sqrt(rhs_e / (1.0 + 1.0 / ek)) / ek) <= 1.0e-12 * float(row["v_ph_incomp_over_c"])
                and 1.0 < v_c < 10.0
                and abs(kap_r - math.sqrt(1.0 - (v_c / 10.0) ** 2)) < 1.0e-12
                and abs((1.0 + 1.0 / (kap_r * ek)) * om_c * om_c - rhs_e) <= 1.0e-11 * rhs_e
            ):
                a_fin_ok = False
                break

    def _ind_v_cb10(k_v: float, kp_arg: float) -> float:
        rhs_v = k_v * k_v * (1.0 + 1.0e-4 * k_v * k_v) + kp_arg * kp_arg
        om_v = float(spo.brentq(
            lambda w: (1.0 + 1.0 / math.sqrt(k_v * k_v - (w / 10.0) ** 2)) * (w * w) - rhs_v,
            0.0, 10.0 * k_v * (1.0 - 1.0e-14), xtol=1.0e-15, rtol=1.0e-14,
        ))
        return om_v / k_v

    exp_v_dip = _ind_v_cb10(exp_k0_cb10, 1.001 * exp_kp_val)
    exp_v_abv = _ind_v_cb10(exp_k0_cb10, 1.001 * exp_kp_cb10)

    a_ok = bool(
        a_al_ok and a_sy_ok and a_fin_ok
        and a_st["buoyancy_bending_dispersion_exact"] is True
        and a_st["static_W_k_finite_and_yukawa_exact"] is True
        and a_al["exact_minimum_and_large_eta_asymp_verified"] is True
        and a_al["all_scan_minima_strictly_below_c"] is True
        and a_sy["exact_threshold_formula"] == "(sqrt(3) / 2^(4/3)) * (k_bulk^2 / a)^(1/3)"
        and a_sy["finite_cb_threshold_formula"] == "k_pin_crit_inc * (1 - c^2 / c_bulk^2)^(-1/3)"
        and a_sy["threshold_formula_exact"] is True
        and is_finite_real(a_sy["threshold_numeric_coeff"]) and abs(float(a_sy["threshold_numeric_coeff"]) - exp_kp_coeff) < 1.0e-14
        and is_finite_real(a_sy["a_test"]) and float(a_sy["a_test"]) == 0.01
        and is_finite_real(a_sy["k_pin_crit_at_a_test"]) and abs(float(a_sy["k_pin_crit_at_a_test"]) - exp_kp_val) <= 1.0e-12 * exp_kp_val
        and is_finite_real(a_sy["cb10_threshold_multiplier"]) and abs(float(a_sy["cb10_threshold_multiplier"]) - exp_cb10_mult) < 1.0e-14
        and is_finite_real(a_sy["cb10_v_ph_at_1p001_inc_thresh"]) and abs(float(a_sy["cb10_v_ph_at_1p001_inc_thresh"]) - exp_v_dip) < 1.0e-12
        and float(a_sy["cb10_v_ph_at_1p001_inc_thresh"]) < 1.0
        and is_finite_real(a_sy["cb10_v_ph_at_1p001_cb10_thresh"]) and abs(float(a_sy["cb10_v_ph_at_1p001_cb10_thresh"]) - exp_v_abv) < 1.0e-12
        and float(a_sy["cb10_v_ph_at_1p001_cb10_thresh"]) > 1.0
        and a_sy["finite_cb10_threshold_shift_verified"] is True
        and a_sy["finite_cb10_capped_evanescent_and_super_c"] is True
        and a_dg["all_finite"] is True
    )

    # --- P18B validation ---
    if not has_exact_keys(p18b, ("module", "executed_ok", "passed", "born_infeld_core_and_saturation", "quiver_wind_anisotropy_trap", "diagnostics")):
        return all_exec_ok, all_passed, False, passed_count, len(expected)
    b_bi, b_qw, b_dg = p18b["born_infeld_core_and_saturation"], p18b["quiver_wind_anisotropy_trap"], p18b["diagnostics"]
    if not (
        has_exact_keys(b_bi, (
            "core_radius_formula_exact", "self_energy_coeff_exact", "self_energy_coeff_num",
            "self_energy_coeff_rel_err", "ratio_r0_over_Rsat_formula", "ratio_r0_over_Rsat_exact",
            "ratio_r0_over_Rsat_val",
        ))
        and has_exact_keys(b_qw, (
            "isotropic_rest_frame_plus_sign_exact", "covariant_correlator_pure_renorm_c_eff_1_exact",
            "rest_frame_c_eff_sq_formula_exact", "boosted_mm_ray_anisotropy_O1_formula",
            "boosted_mm_ray_anisotropy_O1_exact", "quartic_benchmark_xi", "quartic_benchmark_c_rest_over_c",
            "earth_cmb_ray_mm_aniso_quartic_model", "earth_cmb_ray_mm_aniso_O1_xi",
            "quartic_model_benchmark_exceeds_5e_7",
        ))
        and has_exact_keys(b_dg, ("all_finite",))
    ):
        return all_exec_ok, all_passed, False, passed_count, len(expected)

    exp_u_bi = (math.gamma(0.25) ** 2) / (6.0 * math.sqrt(math.pi))
    exp_rat = (math.pi * ALPHA_EM) ** 0.25
    exp_c_sat = math.sqrt(0.5)
    b_cmb = V_EARTH_CMB_OVER_C
    b2_cmb = b_cmb * b_cmb
    exp_mm_o1 = (1.0 / 3.0) * b2_cmb / (1.0 - b2_cmb)
    c_par_ind = (0.5 - b2_cmb) / (exp_c_sat * (1.0 - b2_cmb))
    c_perp_ind = math.sqrt((0.5 - b2_cmb) / (1.0 - b2_cmb))
    # Cancellation-free independent transverse-ray difference:
    exp_mm_ex = ((0.5 - b2_cmb) * 0.5 * b2_cmb) / (0.5 * ((1.0 - b2_cmb) ** 2) * (c_perp_ind + c_par_ind))

    b_bi_nums_ok = all(is_finite_real(b_bi[k]) for k in ("self_energy_coeff_exact", "self_energy_coeff_num", "self_energy_coeff_rel_err", "ratio_r0_over_Rsat_val"))
    b_qw_nums_ok = all(is_finite_real(b_qw[k]) for k in ("quartic_benchmark_xi", "quartic_benchmark_c_rest_over_c", "earth_cmb_ray_mm_aniso_quartic_model", "earth_cmb_ray_mm_aniso_O1_xi"))
    b_ok = bool(
        b_bi_nums_ok and b_qw_nums_ok
        and b_bi["core_radius_formula_exact"] is True
        and abs(float(b_bi["self_energy_coeff_exact"]) - exp_u_bi) < 1.0e-14
        and abs(float(b_bi["self_energy_coeff_num"]) - exp_u_bi) < 1.0e-12
        and float(b_bi["self_energy_coeff_rel_err"]) >= 0.0
        and float(b_bi["self_energy_coeff_rel_err"]) == abs(float(b_bi["self_energy_coeff_num"]) - float(b_bi["self_energy_coeff_exact"])) / float(b_bi["self_energy_coeff_exact"])
        and b_bi["ratio_r0_over_Rsat_formula"] == "(pi * alpha)^(1/4)"
        and b_bi["ratio_r0_over_Rsat_exact"] is True
        and abs(float(b_bi["ratio_r0_over_Rsat_val"]) - exp_rat) < 1.0e-14
        and b_qw["isotropic_rest_frame_plus_sign_exact"] is True
        and b_qw["covariant_correlator_pure_renorm_c_eff_1_exact"] is True
        and b_qw["rest_frame_c_eff_sq_formula_exact"] is True
        and b_qw["boosted_mm_ray_anisotropy_O1_formula"] == "+2 * xi * beta^2 / (1 - beta^2)"
        and b_qw["boosted_mm_ray_anisotropy_O1_exact"] is True
        and abs(float(b_qw["quartic_benchmark_xi"]) - 1.0 / 6.0) < 1.0e-15
        and abs(float(b_qw["quartic_benchmark_c_rest_over_c"]) - exp_c_sat) < 1.0e-14
        and abs(float(b_qw["earth_cmb_ray_mm_aniso_quartic_model"]) - exp_mm_ex) <= 1.0e-13 * exp_mm_ex
        and abs(float(b_qw["earth_cmb_ray_mm_aniso_O1_xi"]) - exp_mm_o1) <= 1.0e-13 * exp_mm_o1
        and b_qw["quartic_model_benchmark_exceeds_5e_7"] is True
        and b_dg["all_finite"] is True
    )

    # --- P18C validation ---
    if not has_exact_keys(p18c, ("module", "executed_ok", "passed", "pure_tension_seam_vs_radiation", "bopp_podolsky_ghost_check", "geometry3_neumann_slab_propagator", "diagnostics")):
        return all_exec_ok, all_passed, False, passed_count, len(expected)
    c_sm, c_bp, c_sl, c_dg = p18c["pure_tension_seam_vs_radiation"], p18c["bopp_podolsky_ghost_check"], p18c["geometry3_neumann_slab_propagator"], p18c["diagnostics"]
    if not (
        has_exact_keys(c_sm, ("seam_P_eq_minus_rho_boost_invariant_zero_wind", "radiation_P_eq_plus_rho_over_3_momentum_wind_exact"))
        and has_exact_keys(c_bp, ("partial_fraction_negative_residue_ghost_exact",))
        and has_exact_keys(c_sl, (
            "ode_neumann_bc_and_face_identities_exact", "low_k_4d_coulomb_limit_exact",
            "high_k_cross_exp_and_same_5d_enhancement_exact", "unitary_kk_cross_sum_err_at_x2",
            "angular_integral_5_over_192pi2_exact", "radial_integral_7_over_2_zeta3_rel_err",
            "cross_face_leading_coeff_formula", "cross_face_leading_coeff", "cross_face_drop_1e2_to_1e3",
            "cross_face_benchmark_a_1e_35m_L_1e_20m", "cross_face_cps_scan",
        ))
        and has_exact_keys(c_dg, ("all_finite",))
    ):
        return all_exec_ok, all_passed, False, passed_count, len(expected)

    exp_c_coeff = (35.0 * ZETA_3) / (384.0 * (math.pi ** 2))
    c_scan = c_sl["cross_face_cps_scan"]
    exp_rs = (1.0e-1, 1.0e-2, 1.0e-3)
    c_scan_ok = isinstance(c_scan, list) and len(c_scan) == len(exp_rs)
    if c_scan_ok:
        req_cs = ("a_over_L", "Delta_c_f_over_g2", "leading_35zeta3_over_384pi2_a_over_L_sq", "ratio_to_leading")
        for row, er in zip(c_scan, exp_rs):
            if not has_exact_keys(row, req_cs) or not all(is_finite_real(row[k]) for k in req_cs):
                c_scan_ok = False
                break
            epred = exp_c_coeff * (er ** 2)
            a2 = er * er
            val_ind = _gl_quad(
                lambda phi: -(1.0 / (math.pi ** 3)) * (math.cos(phi) ** 2 - math.sin(phi) ** 2 / 3.0) * (math.sin(phi) ** 2)
                * _gl_quad(
                    lambda xv: (a2 * (math.sin(phi) ** 4) * xv * xv / (math.sinh(xv) * (1.0 + a2 * (math.sin(phi) ** 4) * xv * xv))) if xv > 1.0e-9 else (a2 * (math.sin(phi) ** 4) * xv),
                    0.0, 50.0, n_pts=48, panels=5,
                ),
                0.0, 0.5 * math.pi, n_pts=24, panels=3,
            )
            if not (
                float(row["a_over_L"]) == er
                and abs(float(row["Delta_c_f_over_g2"]) - val_ind) <= 1.0e-10 * abs(val_ind)
                and abs(float(row["leading_35zeta3_over_384pi2_a_over_L_sq"]) - epred) <= 1.0e-13 * epred
                and abs(float(row["ratio_to_leading"]) - float(row["Delta_c_f_over_g2"]) / epred) < 1.0e-12
            ):
                c_scan_ok = False
                break

    c_drop_ok = False
    if c_scan_ok and is_finite_real(c_sl["cross_face_drop_1e2_to_1e3"]):
        re_drop = float(c_scan[1]["Delta_c_f_over_g2"]) / float(c_scan[2]["Delta_c_f_over_g2"])
        c_drop_ok = abs(float(c_sl["cross_face_drop_1e2_to_1e3"]) - re_drop) < 1.0e-9 and 98.0 < re_drop < 102.0

    # Independent check of KK truncation residual for 20,000 modes at x = 2.0 (alternating tail ~ 2*4/(20001^2 pi^2) ~ 1.013e-9):
    exp_kk_sum = 1.0 + 2.0 * sum(((-1) ** n) * 4.0 / (4.0 + (n * math.pi) ** 2) for n in range(1, 20001))
    exp_kk_err = abs(exp_kk_sum - 2.0 / math.sinh(2.0))
    c_sl_nums_ok = all(is_finite_real(c_sl[k]) for k in (
        "unitary_kk_cross_sum_err_at_x2", "radial_integral_7_over_2_zeta3_rel_err",
        "cross_face_leading_coeff", "cross_face_drop_1e2_to_1e3", "cross_face_benchmark_a_1e_35m_L_1e_20m",
    ))

    c_ok = bool(
        c_scan_ok and c_drop_ok and c_sl_nums_ok
        and c_sm["seam_P_eq_minus_rho_boost_invariant_zero_wind"] is True
        and c_sm["radiation_P_eq_plus_rho_over_3_momentum_wind_exact"] is True
        and c_bp["partial_fraction_negative_residue_ghost_exact"] is True
        and c_sl["ode_neumann_bc_and_face_identities_exact"] is True
        and c_sl["low_k_4d_coulomb_limit_exact"] is True
        and c_sl["high_k_cross_exp_and_same_5d_enhancement_exact"] is True
        and abs(float(c_sl["unitary_kk_cross_sum_err_at_x2"]) - exp_kk_err) <= 1.0e-12 * exp_kk_err
        and float(c_sl["unitary_kk_cross_sum_err_at_x2"]) > 0.0
        and c_sl["angular_integral_5_over_192pi2_exact"] is True
        and 0.0 <= float(c_sl["radial_integral_7_over_2_zeta3_rel_err"]) < 1.0e-12
        and c_sl["cross_face_leading_coeff_formula"] == "+35 * zeta(3) / (384 * pi^2)"
        and abs(float(c_sl["cross_face_leading_coeff"]) - exp_c_coeff) < 1.0e-14
        and abs(float(c_sl["cross_face_benchmark_a_1e_35m_L_1e_20m"]) - exp_c_coeff * 1.0e-30) <= 1.0e-13 * (exp_c_coeff * 1.0e-30)
        and c_dg["all_finite"] is True
    )

    run_valid = bool(all_passed and a_ok and b_ok and c_ok)
    return all_exec_ok, all_passed, run_valid, passed_count, len(expected)


def evaluate_record_valid(results: Dict[str, Any], expected_script: Any = None, expected_sha256: Any = None) -> bool:
    req_root = ("probe", "script", "script_sha256", "elapsed_seconds", "modules", "overall")
    req_ov = ("module_count", "passed_count", "all_modules_executed_ok", "all_modules_passed", "run_valid")
    if not has_exact_keys(results, req_root) or not all_numeric_leaves_finite(results, max_depth=14):
        return False
    exp_script_val = str(SCRIPT_PATH) if expected_script is None else expected_script
    exp_sha_val = compute_script_sha256(SCRIPT_PATH) if expected_sha256 is None else expected_sha256
    if results["probe"] != "Probe 18" or results["script"] != exp_script_val or results["script_sha256"] != exp_sha_val:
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
    a, b, c = m["P18A"], m["P18B"], m["P18C"]
    ov = results["overall"]
    a_syn = a["buoyancy_plus_bending_synergy"]
    b_bi = b["born_infeld_core_and_saturation"]
    b_qw = b["quiver_wind_anisotropy_trap"]
    c_sl = c["geometry3_neumann_slab_propagator"]

    lines = [
        "=== Probe 18: Phase Buoyancy, DBI Quiver-Wind Benchmark & Geometry-3 Slab Cushion ===",
        f"script_sha256: {results['script_sha256']}",
        "",
        f"[P18A] Phase Buoyancy + Bogoliubov Bending Stiffness: {'PASS' if a['passed'] else 'FAIL'}",
        f"  Static pinning exact (W_0 = p_0/mu_pin^2; a=0 Yukawa): {a['static_pinning']['static_W_k_finite_and_yukawa_exact']}; "
        f"buoyancy alone (a=0, incomp) always dips < c ({a['buoyancy_alone_sub_c_dip']['all_scan_minima_strictly_below_c']}, eta=100 -> v_min/c={a['buoyancy_alone_sub_c_dip']['scan'][-1]['v_min_over_c']:.6f})",
        f"  Hidden synergy (buoyancy + a^2 k^4): incomp all-k super-c iff k_pin > {a_syn['threshold_numeric_coeff']:.6f}*(k_bulk^2/a)^(1/3); "
        f"finite cb=10c shifts threshold by {a_syn['cb10_threshold_multiplier']:.6f}x (1.001x_inc -> {a_syn['cb10_v_ph_at_1p001_inc_thresh']:.6f} c, 1.001x_cb10 -> {a_syn['cb10_v_ph_at_1p001_cb10_thresh']:.6f} c)",
        "",
        f"[P18B] Candidate 2 (Born-Infeld Ceiling vs. Quartic Quiver-Wind Benchmark): {'PASS' if b['passed'] else 'FAIL'}",
        f"  BI classical core: U_BI = {b_bi['self_energy_coeff_exact']:.5f}*alpha/r_0 (rel err={b_bi['self_energy_coeff_rel_err']:.2e}), "
        f"r_0 / R_sat = (pi*alpha)^(1/4) = {b_bi['ratio_r0_over_Rsat_val']:.6f} (same scale)",
        f"  Quartic L_4 benchmark: <d2L_4> = +(E_sq/(3 b^2))*(e^2+b^2) ({b_qw['isotropic_rest_frame_plus_sign_exact']}), "
        f"covariant correlator -> pure (e^2-b^2) / c_eff=1 ({b_qw['covariant_correlator_pure_renorm_c_eff_1_exact']}); "
        f"Earth CMB ray MM aniso (L_4 at xi=1/6): exact_ray={b_qw['earth_cmb_ray_mm_aniso_quartic_model']:.3e} (O(xi)={b_qw['earth_cmb_ray_mm_aniso_O1_xi']:.3e})",
        "",
        f"[P18C] Candidate 3 (Pure-Tension Seam P=-rho) & Geometry-3 Slab Cushion: {'PASS' if c['passed'] else 'FAIL'}",
        f"  Seam P=-rho boost-inv zero wind ({c['pure_tension_seam_vs_radiation']['seam_P_eq_minus_rho_boost_invariant_zero_wind']}), "
        f"radiation wind exact ({c['pure_tension_seam_vs_radiation']['radiation_P_eq_plus_rho_over_3_momentum_wind_exact']}), "
        f"Bopp-Podolsky ghost residue=-1 ({c['bopp_podolsky_ghost_check']['partial_fraction_negative_residue_ghost_exact']})",
        f"  Neumann slab [0,L] (unitary, 0 ghosts, 4D 1/r potential at KL<<1): cross-face x/sinh(x) -> CPS coeff = +{c_sl['cross_face_leading_coeff']:.6e}*(a/L)^2 "
        f"(drop 1e-2->1e-3 = {c_sl['cross_face_drop_1e2_to_1e3']:.2f}x, bench a=1e-35m/L=1e-20m -> {c_sl['cross_face_benchmark_a_1e_35m_L_1e_20m']:.2e}); "
        f"same-face x*coth(x) enhances UV as 5D ({c_sl['high_k_cross_exp_and_same_5d_enhancement_exact']})",
        "",
        f"OVERALL: {ov['passed_count']}/{ov['module_count']} PASS | all_exec_ok={ov['all_modules_executed_ok']} | run_valid={ov['run_valid']}",
    ]
    return "\n".join(lines) + "\n"


def main() -> int:
    t0 = time.perf_counter()
    script_sha = compute_script_sha256(SCRIPT_PATH)

    modules = {
        "P18A": run_p18a_phase_buoyancy(),
        "P18B": run_p18b_dbi_ceiling_and_quiver_wind(),
        "P18C": run_p18c_seam_and_slab_cushion(),
    }
    all_exec_ok, all_passed, run_valid, passed_count, mod_count = evaluate_run_valid(modules)
    elapsed = time.perf_counter() - t0

    results: Dict[str, Any] = {
        "probe": "Probe 18",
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
    if not evaluate_record_valid(results):
        sys.stderr.write("ERROR: record provenance/schema validation failed; artifacts not published.\n")
        return 1

    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    json_payload = json.dumps(results, indent=2, sort_keys=False, allow_nan=False) + "\n"
    stdout_text = format_stdout(results)
    tmp_json = JSON_OUT.with_name(f".{JSON_OUT.name}.{os.getpid()}.tmp")
    tmp_stdout = STDOUT_OUT.with_name(f".{STDOUT_OUT.name}.{os.getpid()}.tmp")
    try:
        tmp_json.write_text(json_payload, encoding="utf-8")
        tmp_stdout.write_text(stdout_text, encoding="utf-8")
        os.replace(tmp_json, JSON_OUT)
        os.replace(tmp_stdout, STDOUT_OUT)
    except Exception:
        for p_tmp in (tmp_json, tmp_stdout):
            if p_tmp.exists():
                p_tmp.unlink()
        raise
    sys.stdout.write(stdout_text)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
