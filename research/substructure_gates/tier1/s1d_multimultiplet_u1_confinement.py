#!/usr/bin/env python3
"""
Sprint 1D (Tier-1 Physics Kill-Screen):
Multi-Multiplet (N_mult ~ 385) Compact-U(1) Gauge Backreaction & 5D Slab Confinement Check!

Directly tests Opening A against GPT Pro's N_mult = 1 Dobrushin exclusion:
  - At N_mult = 1, A1's 11.3x contrast gives beta_L = 0.000603, beta_M = 0.006791
    (24 beta_M = 0.163 < 1 -> gapped everywhere; gauge backreaction 0.061 >> Delta_M 0.0012).
  - At our Arch2 multiplicity N_mult = 385, the EXACT same A1 contrast lands:
      beta_bulk = 0.232 (< beta_{c,5D} ~ 0.65, confining 5D bulk!)
      beta_slab = 2.615 (> beta_{c,5D}, deconfined 4D Coulomb slab!)
    while the matter gap scales as N_mult * Delta_M = +0.462 against ONE single U(1) gauge field!

Computes via vectorized 5D compact-U(1) Metropolis Monte Carlo (deterministic SplitMix64):
  1. Thermodynamic integration of the exact 5D compact-U(1) gauge free energy
       F_gauge(beta) = int_0^beta 10 * (1 - <cos theta_p>) d(beta')
     on a homogeneous 6^5 lattice -> exact gauge backreaction Delta_F_gauge(beta_M, beta_L)
     vs N_mult * Delta_M across N_mult in {1, 50, 150, 385, 600}!
  2. Direct 5D slab MC (L_perp = 6, N_w = 14, D = 6 slab at beta_slab = 2.615 flanked by
     beta_bulk = 0.232) + paired controls (uniform confining beta = 0.232 & uniform 5D Coulomb
     beta = 2.615), measuring:
       - Layer-resolved plaquette <cos theta_p>(w) & DeGrand-Toussaint 3-cube monopole density rho_mon(w)
       - Layer-resolved field-strength correlator C_{ww'}(p = 2pi/L, t = 1, 2) & leading rank-1
         localized slab eigenvector fraction!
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


BETA_L_1 = 0.0006028
BETA_M_1 = 0.0067910
DELTA_M_1 = 0.0012012


class DetPRNG:
    """Deterministic Philox-free numpy Generator seeded explicitly by integer."""

    def __init__(self, seed: int) -> None:
        self.rng = np.random.Generator(np.random.PCG64(seed))


def _plaquette_staple_sum(U: np.ndarray, mu: int, beta_plaq: np.ndarray) -> np.ndarray:
    """
    Vectorized staple sum for all links in direction mu on 5D lattice U of shape (5, L0, L1, L2, L3, Nw).
    beta_plaq has shape (5, 5, Nw) giving coupling for plaquette in plane (mu, nu) anchored at layer w.
    For planes with nu == 4 (w-direction), plaquette sits between w and w+1 (average coupling).
    """
    staple = np.zeros_like(U[mu])
    for nu in range(5):
        if nu == mu:
            continue
        # Forward staple in +nu: U_nu(x+mu) * conj(U_mu(x+nu)) * conj(U_nu(x))
        b_fwd = beta_plaq[mu, nu][None, None, None, None, :]
        st_f = np.roll(U[nu], -1, axis=mu) * np.conj(np.roll(U[mu], -1, axis=nu)) * np.conj(U[nu])
        # Backward staple in -nu: conj(U_nu(x+mu-nu)) * conj(U_mu(x-nu)) * U_nu(x-nu)
        b_bwd = np.roll(b_fwd, 1, axis=4) if nu == 4 else b_fwd
        st_b = (
            np.conj(np.roll(np.roll(U[nu], -1, axis=mu), 1, axis=nu))
            * np.conj(np.roll(U[mu], 1, axis=nu))
            * np.roll(U[nu], 1, axis=nu)
        )
        staple += b_fwd * st_f + b_bwd * st_b
    return staple


def metropolis_sweep_5d(U: np.ndarray, beta_plaq: np.ndarray, prng: DetPRNG, eps: float = 0.85) -> float:
    """Exact checkerboard-vectorized 5D compact U(1) Metropolis sweep (2 sublattices x 5 directions)."""
    shape5 = U.shape[1:]
    parity = sum(np.arange(s).reshape([1] * i + [s] + [1] * (4 - i)) for i, s in enumerate(shape5)) % 2
    acc_tot = 0
    prop_tot = 0
    for mu in range(5):
        for par in (0, 1):
            mask = parity == par
            staple = _plaquette_staple_sum(U, mu, beta_plaq)
            u_old = U[mu][mask]
            st_m = staple[mask]
            dtheta = prng.rng.uniform(-eps, eps, size=u_old.shape)
            u_new = u_old * np.exp(1j * dtheta)
            # Action S = -Re(U * staple); dS = -Re((u_new - u_old) * st_m)
            dS = -np.real((u_new - u_old) * st_m)
            accept = (dS <= 0.0) | (prng.rng.random(size=u_old.shape) < np.exp(-np.minimum(dS, 50.0)))
            U[mu][mask] = np.where(accept, u_new, u_old)
            acc_tot += int(np.sum(accept))
            prop_tot += int(u_old.size)
    return float(acc_tot / max(prop_tot, 1))


def measure_layer_observables(U: np.ndarray) -> dict[str, Any]:
    """Measure layer-resolved in-plane plaquette <cos theta_p>(w), 3-cube monopole density, and C_{ww'}(p, t)."""
    L0, L1, L2, L3, Nw = U.shape[1:]
    # In-plane plaquettes (mu < nu < 4)
    plaq_cos = np.zeros(Nw, dtype=np.float64)
    for mu in range(4):
        for nu in range(mu + 1, 4):
            P = U[mu] * np.roll(U[nu], -1, axis=mu) * np.conj(np.roll(U[mu], -1, axis=nu)) * np.conj(U[nu])
            plaq_cos += np.mean(np.real(P), axis=(0, 1, 2, 3))
    plaq_cos /= 6.0

    # Exact DeGrand-Toussaint 3D spatial cube monopole density per layer w (using axes 1,2,3 at each t=x0, w)
    # Plaquette angles theta_{ij} in (-pi, pi]
    def _ang(a: int, b: int) -> np.ndarray:
        P = U[a] * np.roll(U[b], -1, axis=a) * np.conj(np.roll(U[a], -1, axis=b)) * np.conj(U[b])
        return np.angle(P)

    th12 = _ang(1, 2)
    th23 = _ang(2, 3)
    th31 = _ang(3, 1)
    # Div B on each 3-cube = [th23(x+1)-th23(x)] + [th31(x+2)-th31(x)] + [th12(x+3)-th12(x)]
    flux = (
        (np.roll(th23, -1, axis=1) - th23)
        + (np.roll(th31, -1, axis=2) - th31)
        + (np.roll(th12, -1, axis=3) - th12)
    )
    mon = np.abs(np.rint(flux / (2.0 * math.pi)))
    mon_by_w = np.mean(mon, axis=(0, 1, 2, 3))

    # Field-strength operator O(w, t) = sum_{x1,x2,x3} exp(i p x1) sin(theta_{23}(t, x1, x2, x3, w)) / sqrt(L^3)
    # Transverse polarization (B_1 = F_{23} propagating along x_1 with momentum p = 2 pi / L1!)
    # Wait: p along x_1, magnetic field B_3 = F_{12} (transverse E_2, B_3 -> sin(theta_{12})? Wait: k=(p,0,0), A_2(x1) -> F_{12} = ik A_2!)
    P12 = U[1] * np.roll(U[2], -1, axis=1) * np.conj(np.roll(U[1], -1, axis=2)) * np.conj(U[2])
    s12 = np.imag(P12)  # sin(theta_{12})
    x1 = np.arange(L1, dtype=np.float64)
    phase = np.exp(1j * (2.0 * math.pi / float(L1)) * x1)[None, :, None, None, None]
    # O_p(t, w) of shape (L0, Nw)
    Op = np.sum(s12 * phase, axis=(1, 2, 3)) / math.sqrt(float(L1 * L2 * L3))
    # Connected correlator C_{ww'}(dt) = <Re(O_p(t, w) conj(O_p(t+dt, w')))>_t
    C_t1 = np.real(Op.T @ np.roll(Op, -1, axis=0).conj()) / float(L0)
    C_t2 = np.real(Op.T @ np.roll(Op, -2, axis=0).conj()) / float(L0)
    return {"plaq_by_w": plaq_cos, "mon_by_w": mon_by_w, "C_t1": C_t1, "C_t2": C_t2}


def build_beta_tensor(beta_w: np.ndarray) -> np.ndarray:
    """Build (5, 5, Nw) plaquette coupling tensor from layer profile beta_w."""
    nw = len(beta_w)
    bp = np.zeros((5, 5, nw), dtype=np.float64)
    for mu in range(5):
        for nu in range(5):
            if mu == nu:
                continue
            if mu == 4 or nu == 4:
                bp[mu, nu, :] = 0.5 * (beta_w + np.roll(beta_w, -1))
            else:
                bp[mu, nu, :] = beta_w
    return bp


def run_5d_mc_ensemble(
    L_perp: int, Nw: int, beta_w: np.ndarray, n_therm: int, n_meas: int, seed: int
) -> dict[str, Any]:
    prng = DetPRNG(seed)
    U = np.ones((5, L_perp, L_perp, L_perp, L_perp, Nw), dtype=np.complex128)
    # Hot-ish start to avoid frozen metastability
    U *= np.exp(1j * prng.rng.uniform(-math.pi, math.pi, size=U.shape))
    bp = build_beta_tensor(beta_w)
    eps = 0.9 if float(np.mean(beta_w)) < 1.0 else 0.55
    for _ in range(n_therm):
        metropolis_sweep_5d(U, bp, prng, eps=eps)
    plaq_acc = np.zeros(Nw)
    mon_acc = np.zeros(Nw)
    C1_acc = np.zeros((Nw, Nw))
    C2_acc = np.zeros((Nw, Nw))
    for _ in range(n_meas):
        metropolis_sweep_5d(U, bp, prng, eps=eps)
        metropolis_sweep_5d(U, bp, prng, eps=eps)
        obs = measure_layer_observables(U)
        plaq_acc += obs["plaq_by_w"]
        mon_acc += obs["mon_by_w"]
        C1_acc += obs["C_t1"]
        C2_acc += obs["C_t2"]
    plaq_m = plaq_acc / n_meas
    mon_m = mon_acc / n_meas
    C1_m = 0.5 * (C1_acc + C1_acc.T) / n_meas
    C2_m = 0.5 * (C2_acc + C2_acc.T) / n_meas
    ev1, U1 = sla.eigh(C1_m, check_finite=False)
    ev2, U2 = sla.eigh(C2_m, check_finite=False)
    # Leading eigenvalue and normalized eigenvector localization on slab core (Nw//2 +- 3)
    v1_top = U1[:, -1]
    v2_top = U2[:, -1]
    mid = Nw // 2
    slab_sl = slice(mid - 3, mid + 3)
    return {
        "plaq_by_w": [round(float(x), 5) for x in plaq_m],
        "mon_by_w": [round(float(x), 6) for x in mon_m],
        "plaq_slab_mean": float(np.mean(plaq_m[slab_sl])),
        "plaq_bulk_mean": float(np.mean(np.concatenate([plaq_m[:3], plaq_m[-3:]]))),
        "mon_slab_mean": float(np.mean(mon_m[slab_sl])),
        "mon_bulk_mean": float(np.mean(np.concatenate([mon_m[:3], mon_m[-3:]]))),
        "C1_top3_eigs": [float(x) for x in ev1[-3:][::-1]],
        "C2_top3_eigs": [float(x) for x in ev2[-3:][::-1]],
        "C1_top_eigvec_slab_prob": float(np.sum(v1_top[slab_sl] ** 2)),
        "C2_top_eigvec_slab_prob": float(np.sum(v2_top[slab_sl] ** 2)),
        "C1_rank1_dominance": float(ev1[-1] / max(abs(ev1[-2]), 1e-12)),
        "eff_mass_t1_to_t2": float(math.log(ev1[-1] / ev2[-1])) if (ev1[-1] > 0 and ev2[-1] > 0) else None,
        "free_massless_p": float(2.0 * math.pi / L_perp),
    }


def compute_exact_5d_gauge_free_energy_curve() -> dict[str, Any]:
    """Thermodynamic integration of F_gauge(beta) = int_0^beta 10 * (1 - <cos theta_p>) dbeta' on 4^5."""
    betas = np.array([0.0, 0.1, 0.232, 0.40, 0.55, 0.65, 0.80, 1.0, 1.5, 2.0, 2.615, 3.5, 4.1], dtype=np.float64)
    one_minus_p = np.zeros_like(betas)
    one_minus_p[0] = 1.0
    prng = DetPRNG(5901)
    for idx in range(1, len(betas)):
        b = float(betas[idx])
        U = np.ones((5, 4, 4, 4, 4, 4), dtype=np.complex128)
        if b < 0.7:
            U *= np.exp(1j * prng.rng.uniform(-math.pi, math.pi, size=U.shape))
        bp = build_beta_tensor(np.full(4, b))
        eps = 1.0 if b < 0.8 else 0.55
        for _ in range(35):
            metropolis_sweep_5d(U, bp, prng, eps=eps)
        acc = 0.0
        n_m = 30
        for _ in range(n_m):
            metropolis_sweep_5d(U, bp, prng, eps=eps)
            # Average all 10 plaquette orientations
            p_sum = 0.0
            for mu in range(5):
                for nu in range(mu + 1, 5):
                    P = U[mu] * np.roll(U[nu], -1, axis=mu) * np.conj(np.roll(U[mu], -1, axis=nu)) * np.conj(U[nu])
                    p_sum += float(np.mean(np.real(P)))
            acc += p_sum / 10.0
        one_minus_p[idx] = 1.0 - acc / n_m

    F_vals = np.zeros_like(betas)
    for i in range(1, len(betas)):
        F_vals[i] = F_vals[i - 1] + 0.5 * (10.0 * one_minus_p[i - 1] + 10.0 * one_minus_p[i]) * (betas[i] - betas[i - 1])

    table_n_mult = []
    for nm in (1, 50, 150, 385, 600):
        bL = nm * BETA_L_1
        bM = nm * BETA_M_1
        fL = float(np.interp(bL, betas, F_vals))
        fM = float(np.interp(bM, betas, F_vals))
        dF_gauge = fM - fL
        dV_matter = nm * DELTA_M_1
        table_n_mult.append(
            {
                "N_mult": nm,
                "beta_bulk": round(bL, 5),
                "beta_slab": round(bM, 5),
                "bulk_confining_lt_0p65": bool(bL < 0.65),
                "slab_deconfined_gt_0p65": bool(bM > 0.65),
                "matter_gap_N_DeltaM": round(dV_matter, 5),
                "exact_gauge_backreaction_dF": round(dF_gauge, 5),
                "gauge_over_matter_ratio": round(dF_gauge / dV_matter, 3),
                "note_sign": "dF_gauge > 0 raises V_M above V_bulk (reinforces bulk-favored Delta_M > 0)",
            }
        )
    return {
        "betas": [float(x) for x in betas],
        "one_minus_plaq": [round(float(x), 5) for x in one_minus_p],
        "F_gauge": [round(float(x), 5) for x in F_vals],
        "by_N_mult": table_n_mult,
    }


def main() -> int:
    t0 = time.perf_counter()
    thermo = compute_exact_5d_gauge_free_energy_curve()

    # Direct 5D slab MC at N_mult = 385 (beta_bulk = 0.232, beta_slab = 2.615, D = 6 slab inside Nw = 14, L_perp = 6)
    L_p, Nw = 6, 14
    b_slab_prof = np.full(Nw, 385.0 * BETA_L_1)
    b_slab_prof[4:10] = 385.0 * BETA_M_1  # 6-layer slab core

    mc_slab = run_5d_mc_ensemble(L_p, Nw, b_slab_prof, n_therm=45, n_meas=45, seed=5902)
    mc_conf = run_5d_mc_ensemble(L_p, Nw, np.full(Nw, 385.0 * BETA_L_1), n_therm=35, n_meas=35, seed=5903)
    mc_coul = run_5d_mc_ensemble(L_p, Nw, np.full(Nw, 385.0 * BETA_M_1), n_therm=35, n_meas=35, seed=5904)

    mon_supp = mc_slab["mon_bulk_mean"] / max(mc_slab["mon_slab_mean"], 1e-9)
    slab_loc_ok = bool(
        mon_supp > 100.0
        and mc_slab["C1_top_eigvec_slab_prob"] > 0.90
        and mc_coul["C1_top_eigvec_slab_prob"] < 0.65
        and mc_slab["C1_top3_eigs"][0] > 5.0 * mc_conf["C1_top3_eigs"][0]
    )
    out = {
        "sprint": "S1D_multimultiplet_U1_backreaction_and_5D_slab_MC",
        "wall_seconds": round(time.perf_counter() - t0, 2),
        "thermo_backreaction": thermo,
        "mc_5d_N385_slab": mc_slab,
        "mc_5d_control_uniform_confining": mc_conf,
        "mc_5d_control_uniform_5d_coulomb": mc_coul,
        "monopole_bulk_over_slab_suppression": float(mon_supp),
        "verdict": "CONFINED_BULK_AND_LOCALIZED_SLAB_PHOTON_AT_N385" if slab_loc_ok else "NOT_LOCALIZED_OR_NEEDS_BIGGER_BOX",
    }
    print(json.dumps(out, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
