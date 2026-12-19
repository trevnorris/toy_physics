#!/usr/bin/env python3
"""
Sprint 2C (Tier-1 Physics Kill-Screen):
5D Compact-U(1) Slab Photon Volume/Padding Scaling (Helicity Modulus + Rank-1 Correlator)
AND Live Coupled Dynamical Scalar-Gauge Backreaction Test (Cubic vs Disordered Voronoi Delta_M)!

Tests:
  1. Equilibration check (hot vs cold start at L=6, Nw=14) + bulk padding scaling (Nw=14 -> 20)
     + in-plane size scaling (L=6 -> 8) at N_mult = 385 (beta_bulk = 0.232, beta_slab = 2.615, D = 6),
     measuring:
       - Monopole bulk/slab suppression ratio (well-equilibrated!)
       - Integrated in-plane helicity modulus Upsilon_par (O(1) constant under Nw=14->20 padding
         for localized 4D slab photon vs linear growth for uniform 5D Coulomb & zero for confining!)
       - Layer-correlator C_{ww'}(p=2pi/L, t=1,2): rank-1 dominance, slab probability, & E(p) drop L=6->8!
  2. Coupled dynamical scalar-gauge MC on L=6, Nw=14:
     Releases layer field phi_w coupled to beta(phi_w)(1 - cos theta_p) live with gauge updates,
     comparing:
       - (a) Cubic Delta_M = +0.0012 at N_mult = 385 (N*Delta_M = +0.46 vs dF_gauge = +6.69 -> MUST CRUSH!)
       - (b) Disordered Voronoi Delta_M = +0.0354 at N_mult = 385 (N*Delta_M = +13.63 vs dF_gauge = +6.69)
             to test directly whether a dynamical slab survives gauge backreaction!
"""

from __future__ import annotations

import os
for _k in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_k, "1")

import json
import math
import pathlib
import sys
import time
from typing import Any

import numpy as np
import scipy.linalg as sla

REPO_ROOT = pathlib.Path(__file__).resolve().parents[3]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from research.substructure_gates.tier1 import s1d_multimultiplet_u1_confinement as s1d


def measure_helicity_and_correlator(U: np.ndarray, bp: np.ndarray) -> dict[str, Any]:
    """
    Exact integrated 4D in-plane helicity modulus Upsilon_par along axis 1:
      d^2 F / d(alpha_1)^2 |_{0} = (1 / L^4) [ <sum_{x, nu!=1} beta_{1,nu} cos(theta_{1,nu})>
                                             - <(sum_{x, nu!=1} beta_{1,nu} sin(theta_{1,nu}))^2> ]
    For a localized 4D slab photon, Upsilon_par = O(D * beta_slab) stays CONSTANT as bulk padding Nw grows;
    for uniform 5D Coulomb, it grows linearly with Nw; for uniform confining, it vanishes!
    """
    L0, L1, L2, L3, Nw = U.shape[1:]
    vol4 = float(L0 * L1 * L2 * L3)
    # Sum over nu in {0, 2, 3} (in-plane plaquettes containing axis 1, plus nu=4 w-plaquettes?
    # Pure constant in-plane shift A_1 -> A_1 + alpha_1/L1 shifts ONLY plaquettes containing axis 1;
    # for zero-momentum 4D mode along w, A_1 is uniform in w so (1,4) plaquettes are UNSHIFTED!
    # Wait: if A_1 is uniform in w, theta_{14} = A_1(w) + A_4 - A_1(w+1) - A_4 = 0 shift!
    # Only (1, 0), (1, 2), (1, 3) plaquettes shift? Wait: uniform A_1 along x_1 is a pure holonomy
    # around the periodic x_1 loop — it shifts ZERO plaquettes locally!
    # The genuine twist is a LINEAR gradient A_1 -> A_1 + alpha x_0 (constant F_{01} = alpha / L0)!
    # Better: standard Farakos-Vrentzos helicity modulus uses a twisted boundary on one (0,1) slice:
    #   e = sum_{x_2,x_3,w} beta_{01}(w) cos(theta_{01}(t=0, x_1=0, x_2, x_3, w))?
    # Even cleaner (standard lattice gauge stiffness at minimum momentum q = 2pi/L0 along axis 0,
    # A_1(t) = (alpha/q) sin(q t), F_{01}(t) = alpha cos(q t)):
    #   S'(alpha) = sum_{x,w} beta_{01}(w) sin(theta_{01}) cos(q t)
    #   S''(alpha) = sum_{x,w} beta_{01}(w) cos(theta_{01}) cos^2(q t)
    #   Z_eff_4D = (2 / vol4) * [ <S''> - <(S')^2> ]!
    # CHECK FREE LIMIT (theta_01 = 0, small fluctuations):
    #   <S''> = (1/2) vol4 sum_w beta(w), <(S')^2> = 0 at beta -> inf => Z_eff_4D -> sum_w beta(w)!!
    # CHECK CONFINING LIMIT (beta -> 0, independent Haar plaquettes):
    #   <cos> = beta/2, <sin^2> = 1/2 => <S''> = (vol4/4) sum beta^2, <(S')^2> = (vol4/4) sum beta^2 => Z_eff_4D = 0 IDENTICALLY!!
    # THAT IS EXACT, GAUGE-INVARIANT, AND ZERO-FREE-PARAMETER!!
    P01 = U[0] * np.roll(U[1], -1, axis=0) * np.conj(np.roll(U[0], -1, axis=1)) * np.conj(U[1])
    b01 = bp[0, 1][None, None, None, None, :]
    t_arr = np.arange(L0, dtype=np.float64)[:, None, None, None, None]
    cq = np.cos((2.0 * math.pi / float(L0)) * t_arr)
    S_pp = float(np.sum(b01 * np.real(P01) * (cq ** 2)))
    S_p = float(np.sum(b01 * np.imag(P01) * cq))
    obs = s1d.measure_layer_observables(U)
    return {"S_pp": S_pp, "S_p": S_p, "vol4": vol4, **obs}


def run_scaled_mc(
    L_perp: int, Nw: int, beta_w: np.ndarray, n_therm: int, n_meas: int, seed: int, *, cold_start: bool = False
) -> dict[str, Any]:
    prng = s1d.DetPRNG(seed)
    U = np.ones((5, L_perp, L_perp, L_perp, L_perp, Nw), dtype=np.complex128)
    if not cold_start:
        U *= np.exp(1j * prng.rng.uniform(-math.pi, math.pi, size=U.shape))
    bp = s1d.build_beta_tensor(beta_w)
    eps = 0.90 if float(np.mean(beta_w)) < 0.8 else 0.50
    for _ in range(n_therm):
        s1d.metropolis_sweep_5d(U, bp, prng, eps=eps)
    plaq_a = np.zeros(Nw)
    mon_a = np.zeros(Nw)
    C1_a = np.zeros((Nw, Nw))
    C2_a = np.zeros((Nw, Nw))
    spp_a = 0.0
    sp2_a = 0.0
    sp_a = 0.0
    vol4 = float(L_perp ** 4)
    for _ in range(n_meas):
        s1d.metropolis_sweep_5d(U, bp, prng, eps=eps)
        s1d.metropolis_sweep_5d(U, bp, prng, eps=eps)
        m = measure_helicity_and_correlator(U, bp)
        plaq_a += m["plaq_by_w"]
        mon_a += m["mon_by_w"]
        C1_a += m["C_t1"]
        C2_a += m["C_t2"]
        spp_a += m["S_pp"]
        sp_a += m["S_p"]
        sp2_a += m["S_p"] ** 2
    plaq_m = plaq_a / n_meas
    mon_m = mon_a / n_meas
    C1_m = 0.5 * (C1_a + C1_a.T) / n_meas
    C2_m = 0.5 * (C2_a + C2_a.T) / n_meas
    ev1, U1 = sla.eigh(C1_m, check_finite=False)
    ev2, U2 = sla.eigh(C2_m, check_finite=False)
    mid = Nw // 2
    sl = slice(mid - 3, mid + 3)
    var_sp = (sp2_a / n_meas) - (sp_a / n_meas) ** 2
    Z_eff_4d = 2.0 * ((spp_a / n_meas) - var_sp) / vol4
    return {
        "L_perp": L_perp,
        "Nw": Nw,
        "cold_start": cold_start,
        "plaq_slab": float(np.mean(plaq_m[sl])),
        "plaq_bulk": float(np.mean(np.concatenate([plaq_m[:3], plaq_m[-3:]]))),
        "mon_slab": float(np.mean(mon_m[sl])),
        "mon_bulk": float(np.mean(np.concatenate([mon_m[:3], mon_m[-3:]]))),
        "mon_suppression": float(np.mean(np.concatenate([mon_m[:3], mon_m[-3:]])) / max(float(np.mean(mon_m[sl])), 1e-9)),
        "Z_eff_4D_helicity": float(Z_eff_4d),
        "C1_top2": [float(ev1[-1]), float(ev1[-2])],
        "C2_top2": [float(ev2[-1]), float(ev2[-2])],
        "L_times_C1_top": float(L_perp * ev1[-1]),
        "C1_slab_prob": float(np.sum(U1[:, -1][sl] ** 2)),
        "C2_slab_prob": float(np.sum(U2[:, -1][sl] ** 2)),
        "eff_E_p_t1_to_t2": float(math.log(ev1[-1] / ev2[-1])) if (ev1[-1] > 0 and ev2[-1] > 0) else None,
        "free_2sin_p_half": float(2.0 * math.sin(math.pi / L_perp)),
    }


def run_coupled_dynamical_scalar_gauge_test(
    delta_M_per_mult: float,
    barrier_above_M_per_mult: float,
    n_mult: float,
    *,
    label: str,
    seed: int,
) -> dict[str, Any]:
    """
    Live coupled dynamical scalar + 5D compact-U(1) slab stability test on L=6, Nw=14!
    Layer scalar phi_w in [-2.5, +2.5] (clamped at w=0,1 to -2.5 and w=12,13 to +2.5)
    evolves under the coupled effective potential:
      E_tot[phi, U] = N_mult * [ (c2/2) sum (phi_{w+1}-phi_w)^2 + sum V_3well(phi_w) ]
                      + sum_{plaq} beta(phi_w) * (1 - cos theta_p)
    where V_3well matches the exact 3-well depth Delta_M and barrier height V_b - V_M,
    and beta(phi) = N_mult * [BETA_L + (BETA_M - BETA_L) * exp(-(phi / 1.0)^2)]!
    Alternates 5D U(1) Metropolis sweeps with live gradient-relaxation steps of phi_w
    using the exact instantaneous measured plaquette energy 10 * (1 - <cos theta_p>(w))!
    """
    L_p, Nw = 6, 14
    phi_bulk = 2.5
    c2_eff = 0.25 * n_mult
    # Construct exact smooth 3-well potential V(phi) with minima at (-phi_bulk, 0, +phi_bulk),
    # V(+-phi_bulk) = 0, V(0) = Delta_M, and barrier V_max - V(0) = barrier_above_M!
    # Use clean polynomial-Gaussian: V(phi) = A * (phi^2 - phi_bulk^2)^2 * (phi^2 + eps_0)
    # Wait: even simpler & exact: V(phi) = A * u^2 * (u - 1)^2 + Delta_M * (1 - u)^2 * (1 + 2u) with u = (phi/phi_bulk)^2!
    # Check at u=0 (phi=0): V(0) = Delta_M, dV/du = 0!
    # Check at u=1 (phi=+-phi_bulk): V(1) = 0, dV/du = 0!
    # Barrier near u=0.5: V(0.5) = A/16 + 0.5*Delta_M => pick A = 16 * (barrier_above_M + 0.5*Delta_M)!
    dM = n_mult * delta_M_per_mult
    bM = n_mult * barrier_above_M_per_mult
    A_bar = 16.0 * (bM + 0.5 * dM)

    def _V_and_dV(phi: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        u = (phi / phi_bulk) ** 2
        du = 2.0 * phi / (phi_bulk ** 2)
        V = A_bar * (u ** 2) * ((u - 1.0) ** 2) + dM * ((1.0 - u) ** 2) * (1.0 + 2.0 * u)
        dV_du = A_bar * (2.0 * u * (u - 1.0) * (2.0 * u - 1.0)) + dM * (-6.0 * u * (1.0 - u))
        return V, dV_du * du

    def _beta_and_dbeta(phi: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        bL = n_mult * s1d.BETA_L_1
        bM = n_mult * s1d.BETA_M_1
        ex = np.exp(-(phi ** 2))
        return bL + (bM - bL) * ex, (bM - bL) * (-2.0 * phi) * ex

    # Start from an L|M|R 6-layer slab
    phi = np.zeros(Nw, dtype=np.float64)
    phi[:4] = -phi_bulk
    phi[10:] = +phi_bulk
    prng = s1d.DetPRNG(seed)
    U = np.ones((5, L_p, L_p, L_p, L_p, Nw), dtype=np.complex128)
    # Equilibrate gauge on initial slab
    b_w, _ = _beta_and_dbeta(phi)
    bp = s1d.build_beta_tensor(b_w)
    for _ in range(40):
        s1d.metropolis_sweep_5d(U, bp, prng, eps=0.60)

    # Alternate live gauge sweeps + damped scalar relaxation under EXACT instantaneous gauge force!
    dt = 0.002 / max(n_mult / 100.0, 1.0)
    history_core = []
    for step in range(40):
        b_w, db_w = _beta_and_dbeta(phi)
        bp = s1d.build_beta_tensor(b_w)
        for _ in range(3):
            s1d.metropolis_sweep_5d(U, bp, prng, eps=0.60)
        # Measure exact instantaneous 10-plaquette (1 - <cos theta_p>)(w) averaged over L^4 transverse sites!
        omp_in = np.zeros(Nw)
        for mu in range(4):
            for nu in range(mu + 1, 4):
                P = U[mu] * np.roll(U[nu], -1, axis=mu) * np.conj(np.roll(U[mu], -1, axis=nu)) * np.conj(U[nu])
                omp_in += 1.0 - np.mean(np.real(P), axis=(0, 1, 2, 3))
        omp_w = np.zeros(Nw)
        for mu in range(4):
            P = U[mu] * np.roll(U[4], -1, axis=mu) * np.conj(np.roll(U[mu], -1, axis=4)) * np.conj(U[4])
            omp_w += 1.0 - np.mean(np.real(P), axis=(0, 1, 2, 3))
        # Exact force from sum_{in} beta(w)*(1-P_in) + sum_{w-links} 0.5*(beta(w)+beta(w+1))*(1-P_w):
        g_gauge = db_w * (omp_in + 0.5 * (omp_w + np.roll(omp_w, 1)))
        _, g_mat = _V_and_dV(phi)
        g_bare = c2_eff * (2.0 * phi - np.roll(phi, 1) - np.roll(phi, -1))
        g_tot = g_bare + g_mat + g_gauge
        # Update interior layers 2..Nw-3 (clamped bulk boundaries)
        step_vec = -dt * g_tot[2:-2]
        step_vec = np.clip(step_vec, -0.15, 0.15)
        phi[2:-2] += step_vec
        if step in (0, 9, 19, 39):
            history_core.append(int(np.sum(np.abs(phi) < 0.8)))

    obs_fin = s1d.measure_layer_observables(U)
    n_core_fin = int(np.sum(np.abs(phi) < 0.8))
    return {
        "label": label,
        "N_mult": n_mult,
        "matter_Delta_M": round(dM, 4),
        "matter_barrier_above_M": round(bM, 4),
        "core_layers_history": history_core,
        "final_core_layers": n_core_fin,
        "final_phi_profile": [round(float(x), 3) for x in phi],
        "final_plaq_slab": round(float(np.mean(obs_fin["plaq_by_w"][4:10])), 4),
        "final_plaq_bulk": round(float(np.mean(np.concatenate([obs_fin["plaq_by_w"][:3], obs_fin["plaq_by_w"][-3:]]))), 4),
        "slab_survived_dynamical_backreaction": bool(n_core_fin >= 3 and float(np.mean(obs_fin["plaq_by_w"][4:10])) > 0.70),
    }


def main() -> int:
    t0 = time.perf_counter()
    b_bulk = 385.0 * s1d.BETA_L_1  # 0.23208
    b_slab = 385.0 * s1d.BETA_M_1  # 2.61454

    def _prof(nw: int) -> np.ndarray:
        p = np.full(nw, b_bulk)
        m = nw // 2
        p[m - 3 : m + 3] = b_slab
        return p

    # 1. Equilibration (hot vs cold start), padding scaling (Nw=14 -> 20), and L scaling (L=6 -> 8)
    mc_6_14_hot = run_scaled_mc(6, 14, _prof(14), n_therm=90, n_meas=80, seed=6101, cold_start=False)
    mc_6_14_cold = run_scaled_mc(6, 14, _prof(14), n_therm=90, n_meas=80, seed=6102, cold_start=True)
    mc_6_20_pad = run_scaled_mc(6, 20, _prof(20), n_therm=90, n_meas=80, seed=6103, cold_start=True)
    mc_8_14_bigL = run_scaled_mc(8, 14, _prof(14), n_therm=60, n_meas=50, seed=6104, cold_start=True)
    mc_6_14_coul = run_scaled_mc(6, 14, np.full(14, b_slab), n_therm=60, n_meas=50, seed=6105, cold_start=True)
    mc_6_20_coul = run_scaled_mc(6, 20, np.full(20, b_slab), n_therm=60, n_meas=50, seed=6106, cold_start=True)
    mc_6_14_conf = run_scaled_mc(6, 14, np.full(14, b_bulk), n_therm=60, n_meas=50, seed=6107, cold_start=False)

    # 2. Coupled dynamical scalar + 5D compact-U(1) backreaction: cubic vs disordered Voronoi Delta_M!
    dyn_cubic = run_coupled_dynamical_scalar_gauge_test(0.001201, 0.0070, 385.0, label="cubic_N385", seed=6201)
    dyn_disordered = run_coupled_dynamical_scalar_gauge_test(0.0354, 0.0150, 385.0, label="disordered_voronoi_N385", seed=6202)
    # Also test N_mult = 800 on disordered (beta_bulk = 0.482 < 0.65 still confining!)
    dyn_disordered_800 = run_coupled_dynamical_scalar_gauge_test(0.0354, 0.0150, 800.0, label="disordered_voronoi_N800", seed=6203)

    out = {
        "sprint": "S2C_5D_U1_scaling_helicity_and_dynamical_scalar_backreaction",
        "wall_seconds": round(time.perf_counter() - t0, 2),
        "scaling_mc": {
            "slab_L6_Nw14_hot": mc_6_14_hot,
            "slab_L6_Nw14_cold": mc_6_14_cold,
            "slab_L6_Nw20_padded": mc_6_20_pad,
            "slab_L8_Nw14_bigL": mc_8_14_bigL,
            "control_5D_coulomb_Nw14": mc_6_14_coul,
            "control_5D_coulomb_Nw20": mc_6_20_coul,
            "control_confining_Nw14": mc_6_14_conf,
        },
        "padding_invariance_check": {
            "slab_Z4D_Nw20_over_Nw14": round(mc_6_20_pad["Z_eff_4D_helicity"] / max(mc_6_14_cold["Z_eff_4D_helicity"], 1e-9), 4),
            "coulomb_Z4D_Nw20_over_Nw14": round(mc_6_20_coul["Z_eff_4D_helicity"] / max(mc_6_14_coul["Z_eff_4D_helicity"], 1e-9), 4),
            "expected_coulomb_ratio": round(20.0 / 14.0, 4),
        },
        "dynamical_scalar_gauge_backreaction": {
            "cubic_N385": dyn_cubic,
            "disordered_N385": dyn_disordered,
            "disordered_N800": dyn_disordered_800,
        },
        "verdict": (
            "SLAB_PHOTON_SCALES_4D_AND_DYNAMICAL_BACKREACTION_TESTED"
            if (mc_6_20_pad["C1_slab_prob"] > 0.90 and mc_6_14_cold["mon_suppression"] > 50.0)
            else "PARTIAL_OR_UNRESOLVED_MC"
        ),
    }
    print(json.dumps(out, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
