#!/usr/bin/env python3
"""
Tier-1 Sprint 19A (S19A): Proper-Strain Normal-Bond Elasticity, Breathing Obstructions,
and Matched Chiral-Fermion vs Confined-Photon Speed Cones on Flat and Stepped D=8 Slabs.

Local deterministic calculation (zero Monte Carlo, zero _scratch/ reads, zero AST Assert).
Imports only standard scientific libraries and committed sibling tier1 modules.

Gates:
  S19A-G1: Independent verification of the Sprint 19 Active benchmarks:
           (a) Continuum mobile-face proper-width benchmark (omega_b = 0.03955,
               K_D = kappa*Pi_0 = 2.0878e-4, 99.947% pole fraction, 6.91e5 compliance gap
               vs S18A independent-domino occupation compliance, concentric Laplace force);
           (b) Exact 7-interior-bond Relay interval continuation (A(h), B(h), rank-one
               Schur Hessian kappa*Pi_0 11^T, dynamical poles at M_d = 0 vs sigma_0/2);
           (c) Mass-only active Relay well exclusion (odd binding mu_act < 0.640515 vs
               9th-layer takeover mu_act < 0.697621, v^2 rescaling incompatibility,
               uncanceled bulk ZPE bound <= -0.006047/site);
           (d) Static-preserving edge-inertia control (outer d=9 & inner d=7 odd poles,
               exact tangent speed ceiling c_parallel <= omega_0/mu, 3^3x20 neutral overlap).
  S19A-G2: Full microscopic 7-bond normal-strain elasticity & traction on the D=8 sharp slab
           combining 4D U=1 Wilson fermions, 4D compact U(1) live SCHA, and Relay bonds
           (static fixed-occupation Hessian scope; dynamical backreaction and orbital
           conversion remain outside this calculation):
           - Fixed-grain physical positive magnetic Hamiltonian H_phys = E_elec + beta*(1-cos Phi)
             (zero classical U=1 vacuum energy for all h) with strain-dependent Wilson reference
             2*sum(m_eff): all 7 Hessian eigenvalues strictly positive both at h=1 (K_relax=+0.2488,
             +1,192x Relay K_D) and at the constrained uniform-pressure mechanical equilibrium h*
             (sum(h*)=7, P_ext=0.8094, K_relax(h*)=+0.2492, +1,194x Relay K_D), pushing the
             static-stiffness/assumed-mass estimate sqrt(K_relax/(sigma_0/2)) to 1.58 (> 2*mu_bulk);
           - Fixed Wilson atomic reference 2*sum(m_0) comparison: holding the reference fixed
             removes +0.5612 from uniform curvature and flips combined raw curvature concave
             (-0.3044, -1,458x Relay K_D);
           - Exact bulk-subtracted interfacial excess E(D=8,h) - n_b*(E(D=10,h)-E(D=8,h))/2:
             bulk traction cancels in interior, leaving combined excess curvature strictly negative
             (-105.1x Relay K_D for 7 interior bonds [-108.0x gauge-only]; -162.9x for 9 bonds
             including crossing [-210.6x gauge-only], where 9-bond assumes interior Relay
             continuation across boundary jumps);
           - Tension bookkeeping reported explicitly under BOTH S17A's sum(s)-weighted bulk
             subtraction (sum(z)=sum(s)=7.75 => Delta T_{sum s} = 0 exact preservation of
             T_s17a=0.536753) and D=8-site subtraction (Delta T_D = -2.400);
           - Plus FD step-halving and L_t=12 vs L_t=16 transverse-BZ convergence checks.
  S19A-G3: Matched chiral-fermion vs confined 4D SCHA photon vs neutral graviton velocity
           cones on identical D=8 flat, registered-step, shifted-step, and alternating-saw
           geometries (plus D=12 chiral gap scaling, step_reg dk & L_t=6 vs L_t=8 convergence,
           and analytic slab photon inertia law):
           - Flat D=8 three-way cone mismatch: c_grav = 1.000 (imposed) vs c_ferm = 0.7638 vs
             c_gamma = 0.4472 (72.1% of confined photon electric inertia sits on the two
             inactive exterior transition layers);
           - Stepped D=8 anisotropy & photon birefringence: fermions slow -35.8% across steps
             (0.4237 vs 0.6603, ratio 0.6417), while photons stay 0.4465 across steps and split
             birefringently along steps (0.43254 and 0.45569 [5.35%] on step 8 0, straddling
             c_x; 0.32113 and 0.45427 [41.5%] on saw 8 0), so neither polarization matches
             fermion anisotropy (ratios 1.032 and 0.980 vs 0.642).
  S19A-G4: Exact calibrations against s17a (h=1 slab & bulk) and four non-tautological physical
           MUST-FAIL controls (omitted contact breaks K_+(0)=0; raw -cos Phi bare CC flips bulk
           gauge modulus concave; removing exterior transition-layer inertia jumps flat photon
           speed toward bulk; fixed Wilson m_0 reference flips raw slab curvature concave).
"""

from __future__ import annotations

import json
import math
import os
import sys
import time
from pathlib import Path
from typing import Any

for _env_k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_env_k] = "1"

import numpy as np
from numpy.linalg import eigh, eigvalsh, norm, solve
from scipy.optimize import brentq

TIER1_DIR = Path(__file__).resolve().parent
if str(TIER1_DIR) not in sys.path:
    sys.path.insert(0, str(TIER1_DIR))

import s17a_relay_stability_and_step_mobility as s17a


# =============================================================================
# Shared helpers & Gate 1: Benchmarks (Proper, Bonds, Well, Inertia)
# =============================================================================

MU_EXT = 0.75
V_POL = 0.625
D_SLAB = 8
SIGMA_0 = 0.1996014714988883
OCC_CHI_S18A = 0.00692787715556064
KAPPA_R = 2.0 * math.asinh(MU_EXT / 2.0)
SIGMA_B = (MU_EXT ** 2) * (V_POL ** 2) / (4.0 * math.sinh(KAPPA_R))
PI_0 = 2.0 * SIGMA_B * KAPPA_R * math.exp(-D_SLAB * KAPPA_R)
K_D_RELAY = KAPPA_R * PI_0


def run_gate1_benchmarks() -> dict[str, Any]:
    """Independent computation & verification of Proper, Bonds, Well, and Inertia."""
    # --- 1A. Continuum mobile-face benchmark (Proper) ---
    r_exp = math.exp(-KAPPA_R * D_SLAB)

    def k_face(x: float, sign: int, include_contact: bool = True) -> float:
        z = math.sqrt(KAPPA_R * KAPPA_R + x)
        contact = (1.0 + r_exp) if include_contact else 0.0
        return SIGMA_0 * x + 2.0 * SIGMA_B * (KAPPA_R ** 2) * (
            contact - (KAPPA_R / z) * (1.0 + sign * math.exp(-D_SLAB * z))
        )

    def dk_face(x: float, sign: int) -> float:
        z = math.sqrt(KAPPA_R * KAPPA_R + x)
        return SIGMA_0 + SIGMA_B * ((KAPPA_R / z) ** 3) * (
            1.0 + sign * (1.0 + D_SLAB * z) * math.exp(-D_SLAB * z)
        )

    omega_b = float(brentq(lambda om: k_face(-(om ** 2), -1), 0.0, KAPPA_R * 0.999, xtol=1e-15))
    k_d_val = 0.5 * k_face(0.0, -1)
    chi_d0 = 1.0 / k_d_val
    z_res = 2.0 / dk_face(-(omega_b ** 2), -1)
    pole_chi = z_res / (omega_b ** 2)
    pole_frac = pole_chi / chi_d0
    k_plus_0 = k_face(0.0, +1, include_contact=True)
    k_plus_0_no_contact = k_face(0.0, +1, include_contact=False)
    kp_plus_0 = dk_face(0.0, +1)
    half_stress = SIGMA_0 + SIGMA_B * (1.0 + r_exp * (1.0 + D_SLAB * KAPPA_R))
    deficit_ratio = pole_chi / OCC_CHI_S18A
    max_amp_ratio = math.sqrt(OCC_CHI_S18A / pole_chi)

    # S18A two-cell corner detuning vs hopping (gauge-omitted)
    t_eff_s18 = 0.010 * 0.9242724072345255 * 0.9835304120505869
    delta_s18 = 0.07255976845428336 - 0.01227589824577846 + 2.0 * PI_0
    hyp_s18 = math.hypot(delta_s18, 2.0 * t_eff_s18)
    min_prob_s18 = 0.5 * (1.0 - delta_s18 / hyp_s18)

    # Concentric Laplace compression at R = 420
    R_ex = 420.0
    laplace_net = {}
    for p_curv in (2, 3):
        laplace_net[f"p{p_curv}"] = float(
            (SIGMA_0 + SIGMA_B) * p_curv / (2.0 * R_ex)
            * ((1.0 + D_SLAB / (2.0 * R_ex)) ** (p_curv - 1) - (1.0 - D_SLAB / (2.0 * R_ex)) ** (p_curv - 1))
        )

    proper_res = {
        "kappa": KAPPA_R,
        "sigma_b": SIGMA_B,
        "pi_0": PI_0,
        "k_d": k_d_val,
        "k_d_minus_kappa_pi": abs(k_d_val - K_D_RELAY),
        "chi_d0": chi_d0,
        "omega_b": omega_b,
        "z_residue": z_res,
        "pole_fraction": pole_frac,
        "k_plus_0": k_plus_0,
        "k_plus_0_no_contact": k_plus_0_no_contact,
        "kp_plus_0": kp_plus_0,
        "kp_minus_half_stress": abs(kp_plus_0 - half_stress),
        "occ_compliance_deficit_ratio": deficit_ratio,
        "occ_max_relative_amp": max_amp_ratio,
        "s18_detuning_over_hop": delta_s18 / t_eff_s18,
        "s18_two_state_minority_prob": min_prob_s18,
        "laplace_R420_net_compression": laplace_net,
    }

    # --- 1B. Exact 7-bond Relay interval continuation (Bonds) ---
    inds = np.arange(-40, D_SLAB + 42)
    S_vec = np.where(inds <= 0, 1.0, np.where(inds > D_SLAB, -1.0, 0.0))
    L_diff = np.diff(np.eye(len(inds)), axis=0)
    inner = np.where((inds[:-1] > 0) & (inds[:-1] < D_SLAB))[0]
    n_in = len(inner)

    def bond_law(t_arr: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        h_arr = 1.0 + t_arr
        return np.sinh(KAPPA_R) / np.sinh(KAPPA_R * h_arr), np.tanh(0.5 * KAPPA_R * h_arr) / math.tanh(0.5 * KAPPA_R)

    def K_chain(t_arr: np.ndarray) -> np.ndarray:
        a_v, b_v = bond_law(t_arr)
        return L_diff.T @ (a_v[:, None] * L_diff) + (MU_EXT ** 2) * np.diag(0.5 * (np.r_[1.0, b_v] + np.r_[b_v, 1.0]))

    def E_chain(t_arr: np.ndarray) -> tuple[np.ndarray, float]:
        q_v = solve(K_chain(t_arr), (MU_EXT ** 2) * V_POL * S_vec)
        return q_v, float(0.5 * (MU_EXT ** 2) * V_POL * (S_vec @ (V_POL * S_vec - q_v)))

    u0 = np.zeros(len(L_diff))
    q0, _ = E_chain(u0)
    w_eig, U_eig = eigh(K_chain(u0))

    max_comp_err = 0.0
    for x_ext in (-0.32, 0.21, 0.50):
        for pat in (np.arange(n_in) == 3, np.ones(n_in), (np.arange(n_in) % 2 == 0).astype(float)):
            z_t = u0.copy()
            z_t[inner] = x_ext * pat / float(np.sum(pat))
            _, e_num = E_chain(z_t)
            e_exact = 2.0 * SIGMA_B * (1.0 + math.exp(-KAPPA_R * (D_SLAB + float(np.sum(z_t)))))
            max_comp_err = max(max_comp_err, abs(e_num - e_exact))

    a1 = -KAPPA_R / math.tanh(KAPPA_R)
    b1 = KAPPA_R / math.sinh(KAPPA_R)
    a2 = (KAPPA_R ** 2) * (1.0 + 2.0 / (math.sinh(KAPPA_R) ** 2))
    b2 = -KAPPA_R * b1 * math.tanh(0.5 * KAPPA_R)
    H0_b = np.diag(0.5 * a2 * ((L_diff @ q0)[inner] ** 2) + 0.25 * b2 * (MU_EXT ** 2) * (q0[inner] ** 2 + q0[inner + 1] ** 2))
    f_b = a1 * (L_diff @ q0)[inner, None] * L_diff[inner] + 0.5 * (MU_EXT ** 2) * b1 * np.abs(L_diff[inner]) * q0[None, :]
    F_b = f_b @ U_eig
    relax_b = (F_b / w_eig[None, :]) @ F_b.T
    H_schur_relay = H0_b - relax_b
    schur_max_err = float(np.max(np.abs(H_schur_relay - K_D_RELAY * np.ones((n_in, n_in)))))

    dyn_packets = {}
    for lab, r_w in [
        ("center", (np.arange(n_in) == 3).astype(float)),
        ("uniform", np.ones(n_in)),
        ("two_outer", (np.abs(np.arange(n_in) - 3) == 3).astype(float)),
    ]:
        p_w = r_w / float(np.sum(r_w))
        z_p = F_b.T @ p_w
        entry: dict[str, Any] = {
            "frozen_stiffness": float(p_w @ H0_b @ p_w),
            "relax_shift": float(p_w @ relax_b @ p_w),
            "induced_inertia": float(np.sum((z_p / w_eig) ** 2)),
        }
        for m_lbl, m_val in [("M0", 0.0), ("M_half_sigma0", 0.5 * SIGMA_0)]:
            def h_dyn(x_val: float, m_v: float = m_val, pv: np.ndarray = p_w, zp: np.ndarray = z_p) -> float:
                return float(m_v * x_val + (pv @ H0_b @ pv) - np.sum((zp ** 2) / (w_eig + x_val)))

            if h_dyn(-(MU_EXT ** 2) + 1e-10) > 0.0:
                entry[m_lbl] = {"subgap_root": False, "omega": None}
            else:
                om_r = float(brentq(lambda y: h_dyn(-(y ** 2)), 0.0, MU_EXT - 1e-10, xtol=1e-14))
                res_r = 1.0 / (m_val + float(np.sum((z_p / (w_eig - om_r ** 2)) ** 2)))
                entry[m_lbl] = {"subgap_root": True, "omega": om_r, "static_pole_fraction": float(res_r * K_D_RELAY / (om_r ** 2))}
        dyn_packets[lab] = entry

    bonds_res = {
        "n_interior_bonds": n_in,
        "max_composition_err": max_comp_err,
        "schur_rank1_max_err": schur_max_err,
        "b_el_double_relay": (D_SLAB - 1) * K_D_RELAY,
        "dynamic_packets": dyn_packets,
    }

    # --- 1C. Mass-only Relay well exclusion (Well) ---
    ke = math.acosh(1.0 + 0.5 * MU_EXT ** 2)
    g_ext = math.exp(ke) - 1.0

    def well_E_P(d_len: int, a_mass: float) -> tuple[float, float]:
        if a_mass > 0.0:
            ka = math.acosh(1.0 + 0.5 * a_mass ** 2)
            f_val = 1.0 - math.sinh(0.5 * (d_len - 1) * ka) / math.sinh(0.5 * (d_len + 1) * ka)
            df_val = -ka * math.sinh(ka) / (2.0 * (math.sinh(0.5 * (d_len + 1) * ka) ** 2))
        else:
            f_val = 2.0 / float(d_len + 1)
            df_val = -2.0 / float((d_len + 1) ** 2)
        e_val = (V_POL ** 2) * g_ext * f_val / (g_ext + f_val)
        p_val = -(V_POL ** 2) * (g_ext ** 2) * df_val / ((g_ext + f_val) ** 2)
        return float(e_val), float(p_val)

    def well_diff(d_len: int, a_mass: float) -> float:
        return well_E_P(d_len, a_mass)[0] - well_E_P(d_len + 1, a_mass)[0]

    # S17A L=32 nonpolarization differences from s17a_relay_stability_and_step_mobility
    m89 = 8.322778485809047e-5 + well_diff(8, MU_EXT) - PI_0
    m21 = 0.03252548513038089

    def gap9_fn(a_mass: float) -> float:
        return PI_0 + m89 - well_diff(8, a_mass)

    odd_thresh = math.sqrt(MU_EXT ** 2 - 4.0 * (math.sin(math.pi / (2.0 * D_SLAB)) ** 2))
    d9_degen = float(brentq(gap9_fn, 0.0, MU_EXT, xtol=1e-15))
    gap9_at_odd_thresh = gap9_fn(odd_thresh)
    v2_min_d1 = (m21 + PI_0) / well_diff(1, 0.0)
    v2_max_d9 = (m89 + PI_0) / well_diff(8, odd_thresh)

    def odd_well_pole(a_mass: float) -> dict[str, Any]:
        I_half = np.eye(D_SLAB)[:, : D_SLAB // 2]
        F_odd = (I_half - I_half[::-1]) / math.sqrt(2.0)
        L_int = np.diff(np.eye(D_SLAB), axis=0)
        L2_int = L_int.T @ L_int

        def sub_odd(z_val: float) -> tuple[np.ndarray, float]:
            r_v = math.exp(-math.acosh(1.0 + 0.5 * (MU_EXT ** 2 - z_val)))
            H_i = L2_int + (a_mass ** 2 - z_val) * np.eye(D_SLAB)
            H_i[0, 0] += 1.0 - r_v
            H_i[-1, -1] += 1.0 - r_v
            return F_odd.T @ H_i @ F_odd, r_v

        if float(eigvalsh(sub_odd(MU_EXT ** 2)[0])[0]) > -1e-11:
            return {"bound": False, "omega_canonical": None}
        z_root = float(brentq(lambda z: float(eigvalsh(sub_odd(z)[0])[0]), 0.0, MU_EXT ** 2, xtol=1e-15))
        M_sub, r_v = sub_odd(z_root)
        _, vecs = eigh(M_sub)
        u_vec = F_odd @ vecs[:, 0]
        p_end = float(u_vec[0] ** 2 + u_vec[-1] ** 2)
        inside_frac = 1.0 / (1.0 + p_end * (r_v ** 2) / (1.0 - r_v ** 2))
        return {
            "bound": True,
            "omega_canonical": math.sqrt(z_root),
            "omega_hopping": z_root / 4.0,
            "inside_norm_fraction": inside_frac,
        }

    w_mix = 0.5 * (math.sqrt(4.0 + MU_EXT ** 2) - MU_EXT)
    zpe_bound_at_thresh = -(MU_EXT ** 2 - odd_thresh ** 2) / (4.0 * math.sqrt(MU_EXT ** 2 + 16.0 + 48.0 * w_mix ** 2))

    well_res = {
        "odd_binding_threshold_mu_act": odd_thresh,
        "d9_takeover_mu_act": d9_degen,
        "incompatible_threshold_gap": d9_degen - odd_thresh,
        "gap9_at_odd_threshold": gap9_at_odd_thresh,
        "v2_ratio_d1_min": v2_min_d1,
        "v2_ratio_d9_max": v2_max_d9,
        "v2_incompatibility_gap": v2_min_d1 - v2_max_d9,
        "odd_pole_at_0p5": odd_well_pole(0.5),
        "odd_pole_at_0p0_floor": odd_well_pole(0.0),
        "uncanceled_zpe_bound_at_thresh": zpe_bound_at_thresh,
    }

    # --- 1D. Static-preserving edge-inertia control (Inertia) ---
    b_mix = 0.5 * (w_mix ** 2)
    m2 = MU_EXT ** 2

    def inertia_pole(d_sep: int, eta_val: float, par: int = -1) -> dict[str, Any]:
        if par == -1 and eta_val <= 2.0 / (m2 * d_sep):
            return {"bound": False}

        def gp(e_val: float) -> float:
            ka = 2.0 * math.asinh(0.5 * math.sqrt(m2 - e_val))
            return (-math.expm1(-ka * d_sep) if par == -1 else (1.0 + math.exp(-ka * d_sep))) / (2.0 * math.sinh(ka))

        e_root = float(brentq(lambda e_v: eta_val * e_v * gp(e_v) - 1.0, 0.0, m2 - 1e-15, xtol=1e-15))
        ka = 2.0 * math.asinh(0.5 * math.sqrt(m2 - e_root))
        z_s = 1.0 / math.tanh(ka)
        c_s = math.exp(-ka * d_sep) * (d_sep + z_s)
        bare = 2.0 * (z_s + par * c_s)
        at_def = 2.0 * ((1.0 + par * math.exp(-d_sep * ka)) ** 2)
        denom = bare + eta_val * at_def
        c_par2 = (bare + b_mix * (e_root * denom - m2 * bare)) / denom
        om = math.sqrt(e_root)
        return {
            "bound": True,
            "omega": om,
            "c_parallel": math.sqrt(c_par2),
            "c_bound_omega_over_mu": om / MU_EXT,
            "satisfies_speed_ceiling": bool(math.sqrt(c_par2) <= om / MU_EXT + 1e-12),
        }

    # Exact eta for omega = 0.1 on inner (d=7):
    ka_01 = 2.0 * math.asinh(0.5 * math.sqrt(m2 - 0.01))
    gp_01_in = -math.expm1(-ka_01 * 7) / (2.0 * math.sinh(ka_01))
    eta_01_in = 1.0 / (0.01 * gp_01_in)

    # Exact 3^3 x 20 periodic neutral Gaussian + 8-oscillator squeeze + fermion overlap (inner selector)
    shape_ov = (3, 3, 3, 20)
    n_ov = int(np.prod(shape_ov))
    p_idx = np.indices(shape_ov)
    x_ov = p_idx[3].ravel() - (20 - D_SLAB) // 2 + 1
    act_ov = np.where(x_ov <= 0, 1, np.where(x_ov > D_SLAB, -1, 0))
    nn_ov = np.arange(n_ov).reshape(shape_ov)
    neigh_ov = [np.roll(nn_ov, -t_s, axis=ax_i).ravel() for ax_i in range(4) for t_s in (1, -1)]
    L_ov = [2.0 * np.eye(n_ov) - np.eye(n_ov)[a_i] - np.eye(n_ov)[c_i] for a_i, c_i in zip(neigh_ov[::2], neigh_ov[1::2])]
    K_ov = m2 * np.eye(n_ov) + sum(L_ov) + b_mix * sum(L_ov[i] @ L_ov[j] for i in range(4) for j in range(i))

    def inner_sel(s_cfg: np.ndarray) -> np.ndarray:
        masks = []
        for u_dir in range(8):
            r = neigh_ov[u_dir]
            y = neigh_ov[u_dir ^ 1]
            masks.append((s_cfg == 0) & (s_cfg[r] == 0) & (s_cfg[r[r]] == 0) & (s_cfg[y] != 0) & (s_cfg[y[y]] == s_cfg[y]) & (s_cfg[y[y[y]]] == s_cfg[y]))
        return np.logical_or.reduce(masks)

    def ov_ground(s_cfg: np.ndarray, eta_v: float) -> tuple[np.ndarray, np.ndarray]:
        inv_s = 1.0 / np.sqrt(1.0 + eta_v * inner_sel(s_cfg).astype(float))
        val, vec = eigh((inv_s[:, None] * K_ov) * inv_s[None, :])
        A_m = ((vec * np.sqrt(val)) @ vec.T) / (inv_s[:, None] * inv_s[None, :])
        B_m = inv_s[:, None] * ((vec / np.sqrt(val)) @ vec.T)
        return A_m, B_m

    s_bump = act_ov.copy()
    ix_b = int(nn_ov[0, 0, 0, (20 - D_SLAB) // 2 - 1])
    s_bump[[ix_b, int(neigh_ov[0][ix_b])]] = 0
    dq_ov = solve(K_ov, m2 * V_POL * (s_bump - act_ov))
    overlap_3x3x20: dict[str, float] = {}
    for eta_v in (0.0, 2.0, 4.0):
        A1, B1 = ov_ground(act_ov, eta_v)
        A2, B2 = ov_ground(s_bump, eta_v)
        c_term = -0.5 * float(dq_ov @ (A2 @ solve(A1 + A2, A1 @ dq_ov)))
        sq_term = 2.0 * (float(np.linalg.slogdet(A1)[1]) + float(np.linalg.slogdet(A2)[1]) - 2.0 * float(np.linalg.slogdet(0.5 * (A1 + A2))[1]))
        f_term = 4.0 * float(np.linalg.slogdet(0.5 * (np.eye(n_ov) + B1.T @ K_ov @ B2))[1])
        overlap_3x3x20[f"inner_eta{int(eta_v)}_bump"] = float(math.exp(c_term + sq_term + f_term))

    inertia_res = {
        "outer_d9_odd_threshold": 2.0 / (m2 * 9),
        "inner_d7_odd_threshold": 2.0 / (m2 * 7),
        "outer_eta2_odd": inertia_pole(9, 2.0, -1),
        "inner_eta2_odd": inertia_pole(7, 2.0, -1),
        "inner_eta4_odd": inertia_pole(7, 4.0, -1),
        "inner_omega0p1_eta": eta_01_in,
        "inner_omega0p1_odd": inertia_pole(7, eta_01_in, -1),
        "overlap_3x3x20": overlap_3x3x20,
    }

    gate_pass = (
        proper_res["k_d_minus_kappa_pi"] < 1e-14
        and abs(proper_res["k_plus_0"]) < 1e-14
        and proper_res["kp_minus_half_stress"] < 1e-14
        and abs(proper_res["omega_b"] - 0.03954722) < 1e-6
        and bonds_res["max_composition_err"] < 1e-12
        and bonds_res["schur_rank1_max_err"] < 1e-13
        and well_res["incompatible_threshold_gap"] > 0.05
        and well_res["gap9_at_odd_threshold"] < -1e-4
        and well_res["v2_incompatibility_gap"] > 0.09
        and inertia_res["inner_eta2_odd"]["satisfies_speed_ceiling"]
        and inertia_res["inner_omega0p1_odd"]["satisfies_speed_ceiling"]
        and inertia_res["inner_omega0p1_odd"]["c_parallel"] < 0.11
    )
    return {
        "gate": "S19A-G1",
        "pass": bool(gate_pass),
        "proper": proper_res,
        "bonds": bonds_res,
        "well": well_res,
        "inertia": inertia_res,
    }


# =============================================================================
# Gate 2: Microscopic 7-Bond Normal-Strain Elasticity (Wilson + SCHA + Relay)
# =============================================================================

def wilson_sea_1d_strained(s: np.ndarray, h_bonds: np.ndarray, L: int = 12) -> float:
    """4D U=1 Wilson fermion ground-state energy per transverse area under covariant
    normal-bond lengths h_bonds (len N-1). Normal hopping and normal Wilson shift scale as 1/h_i,
    preserving physical k=0 fermion mass independent of h. Calibrated to s17a._wilson_sea_1d at h=1."""
    s = np.asarray(s, dtype=float)
    h_bonds = np.asarray(h_bonds, dtype=float)
    n_sites = len(s)
    z = 0.5 * (s[1:] + s[:-1])
    inv_h = 1.0 / h_bonds
    z_eff = z * inv_h
    dm_w = np.zeros(n_sites, dtype=float)
    dm_w[:-1] += 0.5 * z * (inv_h - 1.0)
    dm_w[1:] += 0.5 * z * (inv_h - 1.0)
    m_eff = 1.0 + 1.5 * s + dm_w

    B_m = np.diag([1.0, -1.0])
    W_m = np.array([[0.0, 1.0], [1.0, 0.0]], dtype=float)
    Y_m = np.array([[0.0, -1j], [1j, 0.0]], dtype=complex)
    h_mat = np.kron(np.diag(z_eff, 1), -(B_m + 1j * W_m) / 2.0)
    h_mat = h_mat + h_mat.conj().T + np.kron(np.diag(m_eff), B_m)
    Hc = np.kron(np.diag(s), B_m)
    Hp = np.kron(np.diag(s), Y_m)
    c_k, p_k, w_k = s17a._trans_bz3(L, ap=True)
    tot = 0.0
    for sub in np.array_split(np.arange(len(w_k)), len(w_k) // 80 + 1):
        hs = h_mat - c_k[sub, None, None] * Hc + np.sqrt(p_k[sub, None, None]) * Hp
        tot += float(np.abs(eigvalsh(hs)).sum(axis=1) @ w_k[sub])
    return float(2.0 * np.sum(m_eff) - tot)


def wilson_uniform_bulk_strained(h: float, L: int = 12) -> float:
    """Uniform 4D periodic U=1 Wilson bulk energy per site under uniform normal stretch h."""
    t_k = np.arange(L, dtype=float) * (2.0 * math.pi / L)
    y_k = np.cos(t_k + math.pi / L)
    ct3 = y_k[:, None, None] + y_k[None, :, None] + y_k[None, None, :]
    st3 = (1.0 - y_k ** 2)[:, None, None] + (1.0 - y_k ** 2)[None, :, None] + (1.0 - y_k ** 2)[None, None, :]
    cw = y_k
    sw = 1.0 - y_k ** 2
    M_k = -1.5 + (3.0 - ct3)[:, :, :, None] + (1.0 - cw)[None, None, None, :] / h
    S2 = st3[:, :, :, None] + sw[None, None, None, :] / (h * h)
    E_k = np.sqrt(M_k * M_k + S2)
    m_eff = 2.5 + (1.0 / h - 1.0)
    return float(2.0 * m_eff - 2.0 * np.mean(E_k))


def scha_film_1d_strained(
    s: np.ndarray,
    h_bonds: np.ndarray,
    L: int = 12,
    beta: float = 1.6,
    eps0: float = 0.02,
    tol: float = 1e-11,
    phys_magnetic: bool = True,
) -> tuple[float, int, bool, np.ndarray, np.ndarray, np.ndarray]:
    """Covariant normal-bond strained 4D compact U(1) live SCHA on 1D slab profile s.
    Metric factors: a_t = a_t0 / h_site, a_w = a_w0 * h_bond,
    beta_tt = beta * s * h_site, beta_wt = beta * z / h_bond.
    phys_magnetic=True uses H_B = beta * w_p * (1 - cos Phi) (zero classical vacuum CC for all h);
    phys_magnetic=False uses raw -beta * w_p * cos Phi (exact s17a._scha_film_1d at h=1)."""
    s = np.asarray(s, dtype=float)
    h_bonds = np.asarray(h_bonds, dtype=float)
    n_sites = len(s)
    z = 0.5 * (s[1:] + s[:-1])
    h_site = np.ones(n_sites, dtype=float)
    h_site[0] = 0.5 * (1.0 + h_bonds[0])
    h_site[-1] = 0.5 * (h_bonds[-1] + 1.0)
    h_site[1:-1] = 0.5 * (h_bonds[:-1] + h_bonds[1:])

    a0 = eps0 + (1.0 - eps0) * (4.0 * s + np.r_[0.0, z] + np.r_[z, 0.0]) / 6.0
    b0 = eps0 + (1.0 - eps0) * z
    a = a0 / h_site
    b = b0 * h_bonds
    s_eff = s * h_site
    z_eff = z / h_bonds

    D_mat = np.diff(np.eye(n_sites), axis=0)
    cs, _, ws = s17a._trans_bz3(L, ap=False)
    p2s = np.maximum(0.0, 6.0 - 2.0 * cs)
    c_t = np.where(s > 1e-15, 0.78, 0.0)
    c_m = np.where(z > 1e-15, 0.78, 0.0)
    sqrt_a = np.sqrt(a)
    M_base = (D_mat * a) @ D_mat.T
    e_var = 0.0
    converged = False
    iters = 0
    for iters in range(1, 201):
        phi2_t = np.zeros(n_sites, dtype=float)
        phi2_m = np.zeros(n_sites - 1, dtype=float)
        e_el = 0.0
        wt_t = s_eff * c_t
        wt_m = z_eff * c_m
        act_t = wt_t > 1e-15
        act_m = wt_m > 1e-15
        for p2, w_val in zip(p2s, ws):
            if np.any(act_t) or np.any(act_m):
                Vt = p2 * np.diag(wt_t) + (D_mat.T * wt_m) @ D_mat
                Mt = (sqrt_a[:, None] * Vt) * sqrt_a[None, :]
                evals, U = eigh(Mt)
                pos = evals > 1e-14
                if np.any(pos):
                    om = np.sqrt(evals[pos])
                    e_el += float(w_val) * 0.5 * float(np.sum(om))
                    V_a = (sqrt_a[:, None] * U[:, pos]) / np.sqrt(om)[None, :]
                    phi2_t += float(w_val) * (2.0 / 3.0) * (1.0 / (2.0 * beta)) * float(p2) * np.sum(V_a * V_a, axis=1)
                    DV_a = D_mat @ V_a
                    phi2_m += float(w_val) * (2.0 / 3.0) * (1.0 / (2.0 * beta)) * np.sum(DV_a * DV_a, axis=1)
            if np.any(act_m):
                idx = np.where(act_m)[0]
                BL = M_base[np.ix_(idx, idx)] + float(p2) * np.diag(b[idx])
                sq = np.sqrt(wt_m[idx])
                ML = (sq[:, None] * BL) * sq[None, :]
                el_l, Ul = eigh(ML)
                pos_l = el_l > 1e-14
                if np.any(pos_l):
                    om_l = np.sqrt(el_l[pos_l])
                    e_el += float(w_val) * 0.25 * float(np.sum(om_l))
                    phi2_m[idx] += float(w_val) * (1.0 / 3.0) * (1.0 / (2.0 * beta)) * ((Ul[:, pos_l] ** 2) @ om_l) / wt_m[idx]
        c_eval_t = np.where(act_t & (phi2_t > 0.0), np.exp(-0.5 * phi2_t), 0.0)
        c_eval_m = np.where(act_m & (phi2_m > 0.0), np.exp(-0.5 * phi2_m), 0.0)
        if phys_magnetic:
            e_var = e_el + 3.0 * beta * (float(np.dot(s_eff, 1.0 - c_eval_t)) + float(np.dot(z_eff, 1.0 - c_eval_m)))
        else:
            e_var = e_el - 3.0 * beta * (float(np.dot(s_eff, c_eval_t)) + float(np.dot(z_eff, c_eval_m)))
        c_t_new = np.where(c_eval_t >= 1e-12, c_eval_t, 0.0)
        c_m_new = np.where(c_eval_m >= 1e-12, c_eval_m, 0.0)
        if max(float(np.max(np.abs(c_t_new - c_t))), float(np.max(np.abs(c_m_new - c_m)))) < tol:
            c_t, c_m = c_t_new, c_m_new
            converged = True
            break
        c_t, c_m = c_t_new, c_m_new
    return float(e_var), iters, converged, a, s_eff * c_t, z_eff * c_m


def scha_uniform_bulk_strained(
    h: float, L: int = 12, beta: float = 1.6, tol: float = 1e-12, phys_magnetic: bool = True
) -> tuple[float, float, float]:
    """Uniform 4D periodic SCHA bulk energy per site at normal stretch h."""
    cs3, _, ws3 = s17a._trans_bz3(L, ap=False)
    p2_t = np.maximum(0.0, 6.0 - 2.0 * cs3)
    kw = 2.0 * math.pi * np.arange(L) / L
    p2_w = 2.0 - 2.0 * np.cos(kw)
    c_t, c_m = 0.78, 0.78
    w2d = ws3[:, None] / float(L)
    e_var = 0.0
    for _ in range(200):
        om_T = np.sqrt(np.maximum(0.0, c_t * p2_t[:, None] + (c_m / (h * h)) * p2_w[None, :]))
        om_L = np.sqrt(np.maximum(0.0, c_m * (p2_t[:, None] + p2_w[None, :] / (h * h))))
        e_el = float(np.sum(w2d * (0.5 * om_T + 0.25 * om_L)))
        pos_T = om_T > 1e-14
        pos_L = om_L > 1e-14
        phi2_t = float(np.sum(np.where(pos_T, w2d * (2.0 / 3.0) * (1.0 / (2.0 * beta)) * (p2_t[:, None] / h) / np.where(pos_T, om_T, 1.0), 0.0)))
        phi2_m = float(np.sum(np.where(pos_T, w2d * (2.0 / 3.0) * (1.0 / (2.0 * beta)) * (p2_w[None, :] / h) / np.where(pos_T, om_T, 1.0), 0.0)))
        phi2_m += float(np.sum(np.where(pos_L, w2d * (1.0 / 3.0) * (1.0 / (2.0 * beta)) * h * om_L / c_m, 0.0)))
        c_tn, c_mn = math.exp(-0.5 * phi2_t), math.exp(-0.5 * phi2_m)
        if max(abs(c_tn - c_t), abs(c_mn - c_m)) < tol:
            c_t, c_m = c_tn, c_mn
            break
        c_t, c_m = c_tn, c_mn
    if phys_magnetic:
        e_var = e_el + 3.0 * beta * (h * (1.0 - c_t) + (1.0 / h) * (1.0 - c_m))
    else:
        e_var = e_el - 3.0 * beta * (h * c_t + (1.0 / h) * c_m)
    return float(e_var), float(c_t), float(c_m)


def _sharp_slab_s(D: int, pad: int = 3) -> np.ndarray:
    n_occ = np.zeros(D + 2 * pad, dtype=int)
    n_occ[pad : pad + D] = 1
    return s17a._compute_s_2d(n_occ[:, None])[:, 0]


def _full_7x7_grad_hess(fn, eps: float = 1e-4) -> tuple[float, np.ndarray, np.ndarray]:
    f0 = float(fn(np.ones(7, dtype=float)))
    g = np.zeros(7, dtype=float)
    H = np.zeros((7, 7), dtype=float)
    for i in range(7):
        ep = np.zeros(7, dtype=float)
        ep[i] = eps
        fp, fm = float(fn(1.0 + ep)), float(fn(1.0 - ep))
        g[i] = (fp - fm) / (2.0 * eps)
        H[i, i] = (fp + fm - 2.0 * f0) / (eps * eps)
    for i in range(7):
        for j in range(i):
            eij = np.zeros(7, dtype=float)
            eij[i] = eps
            eij[j] = eps
            val = (float(fn(1.0 + eij)) + float(fn(1.0 - eij)) - 2.0 * f0) / (eps * eps)
            H[i, j] = H[j, i] = 0.5 * (val - H[i, i] - H[j, j])
    return f0, g, H


def run_gate2_strained_elasticity() -> dict[str, Any]:
    """Full 7-bond microscopic elasticity, traction, exact D=10 minus D=8 bulk subtraction,
    and gravitational stress budget check."""
    L_main = 12
    s_d8 = _sharp_slab_s(8, pad=3)  # len 14, active sites 3..10, 7 interior active-active bonds 3..9
    idx7 = np.arange(3, 10)
    n_bonds_tot = len(s_d8) - 1

    # Bulk 1st & 2nd strain derivatives at h=1
    eps_b = 1e-4
    bulk_summary: dict[str, Any] = {}
    for lbl, fn in [
        ("wilson", lambda h: wilson_uniform_bulk_strained(h, L=L_main)),
        ("scha_phys", lambda h: scha_uniform_bulk_strained(h, L=L_main, phys_magnetic=True)[0]),
        ("scha_raw_cc", lambda h: scha_uniform_bulk_strained(h, L=L_main, phys_magnetic=False)[0]),
    ]:
        f0, fp, fm = fn(1.0), fn(1.0 + eps_b), fn(1.0 - eps_b)
        bulk_summary[lbl] = {
            "e0": float(f0),
            "de_dh": float((fp - fm) / (2.0 * eps_b)),
            "d2e_dh2": float((fp + fm - 2.0 * f0) / (eps_b ** 2)),
        }

    # Exact 7x7 Hessians on the 7 interior active-active bonds of D=8
    def eval_w7(h7: np.ndarray, L_val: int = L_main) -> float:
        hb = np.ones(n_bonds_tot, dtype=float)
        hb[idx7] = h7
        return wilson_sea_1d_strained(s_d8, hb, L=L_val)

    def eval_sp7(h7: np.ndarray, L_val: int = L_main) -> float:
        hb = np.ones(n_bonds_tot, dtype=float)
        hb[idx7] = h7
        return scha_film_1d_strained(s_d8, hb, L=L_val, phys_magnetic=True)[0]

    def eval_sr7(h7: np.ndarray, L_val: int = L_main) -> float:
        hb = np.ones(n_bonds_tot, dtype=float)
        hb[idx7] = h7
        return scha_film_1d_strained(s_d8, hb, L=L_val, phys_magnetic=False)[0]

    p_unif = np.ones(7, dtype=float) / 7.0
    p_alt = np.array([1, -1, 1, -1, 1, -1, 1], dtype=float)
    p_alt -= p_alt.mean()
    p_alt /= norm(p_alt)

    H_relay = K_D_RELAY * np.ones((7, 7), dtype=float)
    g_relay = -PI_0 * np.ones(7, dtype=float)

    f0_w, g_w, H_w = _full_7x7_grad_hess(eval_w7, eps=1e-4)
    f0_sp, g_sp, H_sp = _full_7x7_grad_hess(eval_sp7, eps=1e-4)
    f0_sr, g_sr, H_sr = _full_7x7_grad_hess(eval_sr7, eps=1e-4)

    g_comb_raw = g_w + g_sp + g_relay
    H_comb_raw = H_w + H_sp + H_relay
    ev_comb_raw = eigvalsh(H_comb_raw)
    k_relax_raw = float(1.0 / (np.ones(7) @ solve(H_comb_raw, np.ones(7))))
    d2_unif_raw = float(p_unif @ H_comb_raw @ p_unif)
    d2_alt_raw = float(p_alt @ H_comb_raw @ p_alt)
    omega_raw_m_sigma0 = math.sqrt(k_relax_raw / (0.5 * SIGMA_0))

    # Fixed Wilson atomic reference 2*sum(m_0) comparison (removes strain-dependent 2*sum(z*(1/h - 1))):
    z_d8 = 0.5 * (s_d8[1:] + s_d8[:-1])
    def eval_w7_fixed_ref(h7: np.ndarray, L_val: int = L_main) -> float:
        return eval_w7(h7, L_val=L_val) - 2.0 * float(np.sum(z_d8[idx7] * (1.0 / h7 - 1.0)))

    f0_wf, g_wf, H_wf = _full_7x7_grad_hess(eval_w7_fixed_ref, eps=1e-4)
    H_comb_fixed_ref = H_wf + H_sp + H_relay
    ev_comb_fixed_ref = eigvalsh(H_comb_fixed_ref)
    d2_unif_fixed_ref = float(p_unif @ H_comb_fixed_ref @ p_unif)
    k_relax_fixed_ref = float(1.0 / (np.ones(7) @ solve(H_comb_fixed_ref, np.ones(7))))

    # Constrained uniform-pressure mechanical equilibrium h* (sum(h*) = 7, equalized bond tractions!)
    def E_comb_phys_raw(h7: np.ndarray) -> float:
        return eval_w7(h7) + eval_sp7(h7) + 2.0 * SIGMA_B * (1.0 + math.exp(-KAPPA_R * (D_SLAB + float(np.sum(h7 - 1.0)))))

    h_eq = np.ones(7, dtype=float)
    P_perp = np.eye(7) - np.ones((7, 7)) / 7.0
    g_eq = np.zeros(7, dtype=float)
    H_eq = np.zeros((7, 7), dtype=float)
    for _ in range(6):
        f_c = E_comb_phys_raw(h_eq)
        eps_eq = 1e-4
        g_eq = np.array([(E_comb_phys_raw(h_eq + eps_eq * np.eye(7)[i]) - E_comb_phys_raw(h_eq - eps_eq * np.eye(7)[i])) / (2.0 * eps_eq) for i in range(7)])
        H_eq = np.zeros((7, 7), dtype=float)
        for i in range(7):
            ep = np.zeros(7); ep[i] = eps_eq
            H_eq[i, i] = (E_comb_phys_raw(h_eq + ep) + E_comb_phys_raw(h_eq - ep) - 2.0 * f_c) / (eps_eq ** 2)
            for j in range(i):
                eij = np.zeros(7); eij[i] = eps_eq; eij[j] = eps_eq
                H_eq[i, j] = H_eq[j, i] = 0.5 * ((E_comb_phys_raw(h_eq + eij) + E_comb_phys_raw(h_eq - eij) - 2.0 * f_c) / (eps_eq ** 2) - H_eq[i, i] - H_eq[j, j])
        if norm(P_perp @ g_eq) < 1e-7:
            break
        KKT = np.block([[H_eq, np.ones((7, 1))], [np.ones((1, 7)), np.zeros((1, 1))]])
        h_eq = h_eq + solve(KKT, np.r_[-g_eq, 0.0])[:7]
    ev_eq = eigvalsh(H_eq)
    k_relax_eq = float(1.0 / (np.ones(7) @ solve(H_eq, np.ones(7))))
    p_ext_eq = float(-np.mean(g_eq))
    eq_grad_perp_norm = float(norm(P_perp @ g_eq))

    # FD step-halving check (eps = 2e-4 vs 1e-4) on uniform & alternating projections of combined raw
    eps_2 = 2e-4
    d2_unif_raw_e2 = float(
        (eval_w7(1.0 + eps_2 * p_unif) + eval_w7(1.0 - eps_2 * p_unif) - 2.0 * f0_w
         + eval_sp7(1.0 + eps_2 * p_unif) + eval_sp7(1.0 - eps_2 * p_unif) - 2.0 * f0_sp) / (eps_2 ** 2)
        + K_D_RELAY
    )
    fd_step_rel_err = abs(d2_unif_raw_e2 - d2_unif_raw) / abs(d2_unif_raw)

    # Transverse BZ convergence check: L=12 vs L=16 on uniform stretch!
    eps_u = 1e-3
    def unif_stretch_energy(D: int, h: float, vary_crossing: bool, L_val: int, sector: str) -> float:
        s_prof = _sharp_slab_s(D, pad=3)
        hb = np.ones(len(s_prof) - 1, dtype=float)
        if vary_crossing:
            hb[2 : 3 + D] = h
        else:
            hb[3 : 2 + D] = h
        if sector == "wilson":
            return wilson_sea_1d_strained(s_prof, hb, L=L_val)
        if sector == "scha_phys":
            return scha_film_1d_strained(s_prof, hb, L=L_val, phys_magnetic=True)[0]
        return scha_film_1d_strained(s_prof, hb, L=L_val, phys_magnetic=False)[0]

    # Exact interfacial bulk subtraction: E_ex(h) = E(D=8, h) - n_b * 0.5*(E(D=10, h) - E(D=8, h))
    interfacial_excess: dict[str, Any] = {}
    for vc_lbl, vc_flag, n_b in [("interior_7_bonds", False, 7.0), ("with_crossing_9_bonds", True, 9.0)]:
        sec_out: dict[str, Any] = {}
        d1_tot_ex = -PI_0
        d2_tot_ex = K_D_RELAY
        for sec in ("wilson", "scha_phys"):
            e8 = [unif_stretch_energy(8, 1.0 + dh, vc_flag, L_main, sec) for dh in (-eps_u, 0.0, eps_u)]
            e10 = [unif_stretch_energy(10, 1.0 + dh, vc_flag, L_main, sec) for dh in (-eps_u, 0.0, eps_u)]
            eb = [0.5 * (b_v - a_v) for a_v, b_v in zip(e8, e10)]
            ex = [e8[i] - n_b * eb[i] for i in range(3)]
            d1_ex = (ex[2] - ex[0]) / (2.0 * eps_u) / n_b
            d2_ex = (ex[2] + ex[0] - 2.0 * ex[1]) / (eps_u ** 2) / (n_b ** 2)
            d1_raw = (e8[2] - e8[0]) / (2.0 * eps_u) / n_b
            d2_raw = (e8[2] + e8[0] - 2.0 * e8[1]) / (eps_u ** 2) / (n_b ** 2)
            sec_out[sec] = {
                "d1_raw_per_Dg": float(d1_raw),
                "d2_raw_per_Dg2": float(d2_raw),
                "d1_excess_per_Dg": float(d1_ex),
                "d2_excess_per_Dg2": float(d2_ex),
                "d2_excess_over_relay": float(d2_ex / K_D_RELAY),
            }
            d1_tot_ex += d1_ex
            d2_tot_ex += d2_ex
        interfacial_excess[vc_lbl] = {
            "n_bonds": n_b,
            "sectors": sec_out,
            "combined_d1_excess_per_Dg": float(d1_tot_ex),
            "combined_d2_excess_per_Dg2": float(d2_tot_ex),
            "combined_d2_excess_over_relay": float(d2_tot_ex / K_D_RELAY),
        }

    # L=16 convergence check on interior 7-bond uniform stretch (both raw and bulk-subtracted)
    e8_w16 = [unif_stretch_energy(8, 1.0 + dh, False, 16, "wilson") for dh in (-eps_u, 0.0, eps_u)]
    e8_s16 = [unif_stretch_energy(8, 1.0 + dh, False, 16, "scha_phys") for dh in (-eps_u, 0.0, eps_u)]
    e10_w16 = [unif_stretch_energy(10, 1.0 + dh, False, 16, "wilson") for dh in (-eps_u, 0.0, eps_u)]
    e10_s16 = [unif_stretch_energy(10, 1.0 + dh, False, 16, "scha_phys") for dh in (-eps_u, 0.0, eps_u)]
    d2_raw_L16 = ((e8_w16[2] + e8_w16[0] - 2.0 * e8_w16[1]) + (e8_s16[2] + e8_s16[0] - 2.0 * e8_s16[1])) / (eps_u ** 2) / 49.0 + K_D_RELAY
    ex16 = [(e8_w16[i] + e8_s16[i]) - 3.5 * ((e10_w16[i] - e8_w16[i]) + (e10_s16[i] - e8_s16[i])) for i in range(3)]
    d2_ex_L16 = (ex16[2] + ex16[0] - 2.0 * ex16[1]) / (eps_u ** 2) / 49.0 + K_D_RELAY

    # Tension bookkeeping under BOTH S17A's sum(s)-weighted bulk subtraction AND D=8-site subtraction:
    # For this D=8 sharp slab: sum(s) = 6*1 + 2*(7/8) = 7.75, and sum(z) = 7*1 + 2*(7/16) - ... wait:
    # z = 0.5*(s[1:]+s[:-1]) -> sum(z) = sum(s) - 0.5*(s[0]+s[-1]) = 7.75 exactly!
    # Therefore:
    #   - Under S17A's sum(s)-weighted bulk subtraction (E_slab - (sum s)*e_bulk):
    #     Delta T_{sum s} = 3*beta*(sum(s) + sum(z) - 2*sum(s)) = 0.0 EXACTLY!
    #     Switching H_B from -cos Phi to (1 - cos Phi) preserves T_s17a = 0.536753 identically.
    #   - Under D=8-site bulk subtraction (E_slab - D*e_bulk):
    #     Delta T_D = 3*beta*(7.75 + 7.75 - 16.0) = -2.400000 (NOT compatible with S17A's sum(s) convention).
    sum_s_d8 = float(np.sum(s_d8))
    sum_z_d8 = float(np.sum(z_d8))
    e_w_bulk_12 = wilson_uniform_bulk_strained(1.0, L=12)
    e_sp_bulk_12 = scha_uniform_bulk_strained(1.0, L=12, phys_magnetic=True)[0]
    e_sr_bulk_12 = scha_uniform_bulk_strained(1.0, L=12, phys_magnetic=False)[0]
    e_relay_d8 = 2.0 * SIGMA_B * (1.0 + math.exp(-D_SLAB * KAPPA_R))
    sigma_sp_sum_s = f0_sp - sum_s_d8 * e_sp_bulk_12
    sigma_sr_sum_s = f0_sr - sum_s_d8 * e_sr_bulk_12
    sigma_sp_D8 = f0_sp - D_SLAB * e_sp_bulk_12
    sigma_sr_D8 = f0_sr - D_SLAB * e_sr_bulk_12
    delta_T_sum_s = sigma_sp_sum_s - sigma_sr_sum_s
    delta_T_D8 = sigma_sp_D8 - sigma_sr_D8
    t_s17a_ref = 0.536753067112865

    # Also compute exact 1-face normal stiffness proxy for coupling to S19N Face.py:
    # 2 faces in series => K_face = 2 * K_relax_raw = sigma_face * (1 + 8*c_micro)
    sigma_face_ref = SIGMA_0 + SIGMA_B * (1.0 + math.exp(-D_SLAB * KAPPA_R) * (1.0 + D_SLAB * KAPPA_R))
    c_micro_krelax = ((2.0 * k_relax_raw / sigma_face_ref) - 1.0) / 8.0
    c_micro_bulk = (((bulk_summary["wilson"]["d2e_dh2"] + bulk_summary["scha_phys"]["d2e_dh2"]) / sigma_face_ref) - 1.0) / 8.0

    def _pack_sector(g_v: np.ndarray, H_m: np.ndarray) -> dict[str, Any]:
        ev = eigvalsh(H_m)
        return {
            "g_edge": float(g_v[0]),
            "g_mid": float(g_v[3]),
            "g_mean": float(np.mean(g_v)),
            "d2_unif": float(p_unif @ H_m @ p_unif),
            "k_relax": float(1.0 / (np.ones(7) @ solve(H_m, np.ones(7)))),
            "d2_alt": float(p_alt @ H_m @ p_alt),
            "eig_min": float(ev[0]),
            "eig_max": float(ev[-1]),
            "eigs": [float(x) for x in ev],
        }

    gate_pass = (
        float(ev_comb_raw[0]) > 0.4
        and k_relax_raw > 1000.0 * K_D_RELAY
        and float(ev_eq[0]) > 0.4
        and eq_grad_perp_norm < 1e-7
        and k_relax_eq > 1000.0 * K_D_RELAY
        and d2_unif_fixed_ref < -1000.0 * K_D_RELAY
        and d2_alt_raw > 0.4
        and omega_raw_m_sigma0 > 2.0 * MU_EXT
        and abs(delta_T_sum_s) < 1e-11
        and abs(delta_T_D8 - (-2.4)) < 1e-10
        and interfacial_excess["interior_7_bonds"]["combined_d2_excess_per_Dg2"] < -50.0 * K_D_RELAY
        and interfacial_excess["with_crossing_9_bonds"]["combined_d2_excess_per_Dg2"] < -100.0 * K_D_RELAY
        and fd_step_rel_err < 1e-4
        and abs(d2_raw_L16 - d2_unif_raw) / abs(d2_unif_raw) < 2e-3
        and abs(d2_ex_L16 - interfacial_excess["interior_7_bonds"]["combined_d2_excess_per_Dg2"])
        / abs(interfacial_excess["interior_7_bonds"]["combined_d2_excess_per_Dg2"]) < 2e-2
    )
    return {
        "gate": "S19A-G2",
        "pass": bool(gate_pass),
        "scope_note": "Static 7-bond Hessian and assumed-mass stiffness estimates at fixed occupation; excludes dynamical polarization backreaction, orbital conversion, and gauge-fermion coupling. 9-bond excess additionally assumes interior Relay continuation across boundary source jumps.",
        "L_transverse": L_main,
        "bulk_derivatives": bulk_summary,
        "sectors_7x7_raw": {
            "wilson_raw_meff_ref": _pack_sector(g_w, H_w),
            "wilson_raw_fixed_m0_ref": _pack_sector(g_wf, H_wf),
            "scha_phys_raw": _pack_sector(g_sp, H_sp),
            "scha_raw_cc": _pack_sector(g_sr, H_sr),
            "combined_phys_raw_meff_ref": _pack_sector(g_comb_raw, H_comb_raw),
            "combined_phys_raw_fixed_m0_ref": _pack_sector(g_wf + g_sp + g_relay, H_comb_fixed_ref),
        },
        "constrained_pressure_equilibrium_h_star": {
            "h_star": [float(x) for x in h_eq],
            "P_ext_equilibrium": p_ext_eq,
            "grad_perp_norm": eq_grad_perp_norm,
            "eigs": [float(x) for x in ev_eq],
            "k_relax_eq": k_relax_eq,
            "k_relax_eq_over_relay": float(k_relax_eq / K_D_RELAY),
            "omega_static_est_at_M_half_sigma0": float(math.sqrt(k_relax_eq / (0.5 * SIGMA_0))),
        },
        "combined_raw_k_relax_over_relay": float(k_relax_raw / K_D_RELAY),
        "combined_fixed_m0_ref_d2_unif_over_relay": float(d2_unif_fixed_ref / K_D_RELAY),
        "combined_raw_omega_static_est_at_M_half_sigma0": float(omega_raw_m_sigma0),
        "combined_raw_omega_over_mu_bulk": float(omega_raw_m_sigma0 / MU_EXT),
        "fd_step_halving_rel_err": float(fd_step_rel_err),
        "interfacial_excess_D10_minus_D8": interfacial_excess,
        "L16_convergence_check": {
            "d2_unif_raw_L12": float(d2_unif_raw),
            "d2_unif_raw_L16": float(d2_raw_L16),
            "raw_rel_diff": float(abs(d2_raw_L16 - d2_unif_raw) / abs(d2_unif_raw)),
            "d2_ex_7b_L12": float(interfacial_excess["interior_7_bonds"]["combined_d2_excess_per_Dg2"]),
            "d2_ex_7b_L16": float(d2_ex_L16),
            "excess_rel_diff": float(
                abs(d2_ex_L16 - interfacial_excess["interior_7_bonds"]["combined_d2_excess_per_Dg2"])
                / abs(interfacial_excess["interior_7_bonds"]["combined_d2_excess_per_Dg2"])
            ),
        },
        "s19n_coupling_constitutive_match": {
            "sigma_face_ref": float(sigma_face_ref),
            "c_micro_krelax": float(c_micro_krelax),
            "c_micro_bulk": float(c_micro_bulk),
        },
        "tension_subtraction_bookkeeping": {
            "sum_s_d8": sum_s_d8,
            "sum_z_d8": sum_z_d8,
            "s17a_sum_s_convention": {
                "sigma_scha_raw_sum_s": float(sigma_sr_sum_s),
                "sigma_scha_phys_sum_s": float(sigma_sp_sum_s),
                "delta_T_hphys_minus_raw": float(delta_T_sum_s),
                "t_s17a_preserved": float(t_s17a_ref + delta_T_sum_s),
            },
            "D8_site_convention": {
                "sigma_scha_raw_D8": float(sigma_sr_D8),
                "sigma_scha_phys_D8": float(sigma_sp_D8),
                "delta_T_hphys_minus_raw": float(delta_T_D8),
            },
            "e_relay_d8": float(e_relay_d8),
            "note": "Under S17A's sum(s)-weighted bulk subtraction, sum(z) = sum(s) = 7.75 so shifting -cos Phi to (1 - cos Phi) gives Delta T_{sum s} = 0 identically, preserving T_s17a = 0.536753. Under D=8-site subtraction, Delta T_D = 3*beta*(7.75+7.75-16) = -2.400 (a subtraction-convention difference, not a negative tension under S17A's convention).",
        },
    }


# =============================================================================
# Gate 3: Matched Chiral Fermion vs Confined 4D SCHA Photon Velocity Cones
# =============================================================================

def _make_pattern_grid(kind: str, D: int, offset: int, Lx: int = 8) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Exact Chiral.py active pattern on y in [-2, D+2], x in [0, Lx-1]."""
    x = np.arange(Lx)
    f = (x < Lx // 2).astype(int) if kind == "step" else ((x % 2) if kind == "saw" else np.zeros(Lx, dtype=int))
    h = D + np.roll(f, offset)
    y = np.arange(-2, D + 3)[:, None]
    n_grid = ((y >= f) & (y < h)).astype(int)
    s_grid = s17a._compute_s_2d(n_grid)
    return n_grid, s_grid, f, h


def _chiral_surface_diagnostic(kind: str, D: int, offset: int, Lx: int = 8) -> dict[str, Any]:
    """4-component Wilson surface doublet diagnostic matching Chiral.py."""
    I2 = np.eye(2)
    sx = np.array([[0.0, 1.0], [1.0, 0.0]])
    sy = np.array([[0.0, -1j], [1j, 0.0]])
    sz = np.diag([1.0, -1.0])
    B_dir = np.kron(sz, sz)
    al = [np.kron(sx, I2), np.kron(sy, I2), np.kron(sz, sx), np.kron(sz, sy)]

    n_grid, s_grid, f_arr, h_arr = _make_pattern_grid(kind, D, offset, Lx=Lx)
    w_len, l_len = s_grid.shape
    N_tot = w_len * l_len
    s_flat = s_grid.ravel()
    y_col = np.arange(-2, D + 3)[:, None]

    def build_H(k_vec: np.ndarray) -> np.ndarray:
        H = np.kron(np.diag(1.0 + 1.5 * s_flat), B_dir).astype(complex)
        for ax in range(4):
            T = np.eye(N_tot).reshape(w_len, l_len, N_tot)
            if ax < 2:
                T = np.roll(T, -1, axis=ax)
            if ax == 0:
                T[-1] = 0.0
            T = T.reshape(N_tot, N_tot) * 0.5 * (s_flat[:, None] + s_flat[None, :])
            if ax > 0:
                T = T * np.exp(1j * k_vec[ax - 1])
            J = np.kron(T, 0.5 * (-B_dir - 1j * al[ax]))
            H += J + J.conj().T
        return H

    M0 = build_H(np.zeros(3))
    evals, U = eigh(M0)
    ix = np.argsort(np.abs(evals))
    A_sub = U[:, ix[:4]]
    right_mask = np.repeat((y_col >= 0.5 * (f_arr + h_arr - 1)).ravel(), 4)
    w_proj, Q_proj = eigh(A_sub.conj().T @ (A_sub * right_mask[:, None]))
    P_sub = A_sub @ Q_proj

    dk = 1e-5
    V_k = np.array([
        P_sub.conj().T @ ((build_H(kv) - build_H(-kv)) / (2.0 * dk)) @ P_sub
        for kv in dk * np.eye(3)
    ])
    dets, svds = [], []
    for j_off in (0, 2):
        v_blk = V_k[:, j_off : j_off + 2, j_off : j_off + 2]
        v_mat = np.array([[0.5 * np.trace(u_m @ g_m).real for g_m in (sx, sy, sz)] for u_m in v_blk])
        dets.append(float(np.linalg.det(v_mat)))
        svds.append([float(x) for x in np.linalg.svd(v_mat, compute_uv=False)])

    def sq_slopes(dt: float) -> tuple[float, float]:
        e0_sq = float(np.mean(evals[ix[:4]] ** 2))
        out_s = []
        for ax_k in range(2):
            kv = np.zeros(3)
            kv[ax_k] = dt
            ep = float(np.mean(np.sort(eigvalsh(build_H(kv)) ** 2)[:4]))
            em = float(np.mean(np.sort(eigvalsh(build_H(-kv)) ** 2)[:4]))
            out_s.append(math.sqrt(max(0.0, (0.5 * (ep + em) - e0_sq) / (dt * dt))))
        return out_s[0], out_s[1]

    cx_2, cy_2 = sq_slopes(0.002)
    cx_1, cy_1 = sq_slopes(0.001)
    return {
        "gap": float(np.max(np.abs(evals[ix[:4]]))),
        "first_outside_quartet": float(abs(evals[ix[4]])),
        "worst_wrong_half_prob": float(max(w_proj[1], 1.0 - w_proj[2])),
        "det_L": dets[0],
        "det_R": dets[1],
        "opposite_chirality": bool(dets[0] * dets[1] < 0.0),
        "c_x_across": float(cx_1),
        "c_y_along": float(cy_1),
        "c_x_over_c_y": float(cx_1 / cy_1),
        "slope_step_diff": float(max(abs(cx_2 - cx_1), abs(cy_2 - cy_1))),
    }


def _scha_2d_confined_photon(
    n_grid: np.ndarray, L_t: int = 6, beta: float = 1.6, eps0: float = 0.02, tol: float = 1e-10, dk: float = 1e-3
) -> dict[str, Any]:
    """Symmetrized 2D cross-section (w open, x periodic Lx) x L_t^2 (y, z periodic) 4D compact U(1)
    live SCHA confined photon dispersion velocities (c_x, c_y, c_z) for both transverse polarizations."""
    Lw, Lx = n_grid.shape
    N2 = Lw * Lx
    Nw = (Lw - 1) * Lx
    s = s17a._compute_s_2d(n_grid)

    def vid(w: int, x: int) -> int:
        return w * Lx + (x % Lx)

    off_w, off_x, off_y, off_z = 0, Nw, Nw + N2, Nw + 2 * N2
    N_E = Nw + 3 * N2
    plaq_sp: list[float] = []
    plaq_edges: list[list[tuple[int, float, int, int, int]]] = []
    ae = np.full(N_E, eps0, dtype=float)

    def add_plaq(sp_val: float, terms: list[tuple[int, float, int, int, int]]) -> None:
        plaq_sp.append(sp_val)
        plaq_edges.append(terms)
        for eid, _, _, _, _ in terms:
            ae[eid] += (1.0 - eps0) * sp_val / 6.0

    for w in range(Lw - 1):
        for x in range(Lx):
            xn = (x + 1) % Lx
            wx_w = 1 if (x + 1 == Lx) else 0
            add_plaq(
                0.25 * (s[w, x] + s[w + 1, x] + s[w, xn] + s[w + 1, xn]),
                [(off_w + vid(w, x), 1.0, 0, 0, 0), (off_x + vid(w + 1, x), 1.0, 0, 0, 0),
                 (off_w + vid(w, xn), -1.0, wx_w, 0, 0), (off_x + vid(w, x), -1.0, 0, 0, 0)],
            )
    for w in range(Lw - 1):
        for x in range(Lx):
            spv = 0.5 * (s[w, x] + s[w + 1, x])
            add_plaq(spv, [(off_w + vid(w, x), 1.0, 0, 0, 0), (off_w + vid(w, x), -1.0, 0, 1, 0),
                           (off_y + vid(w + 1, x), 1.0, 0, 0, 0), (off_y + vid(w, x), -1.0, 0, 0, 0)])
    for w in range(Lw - 1):
        for x in range(Lx):
            spv = 0.5 * (s[w, x] + s[w + 1, x])
            add_plaq(spv, [(off_w + vid(w, x), 1.0, 0, 0, 0), (off_w + vid(w, x), -1.0, 0, 0, 1),
                           (off_z + vid(w + 1, x), 1.0, 0, 0, 0), (off_z + vid(w, x), -1.0, 0, 0, 0)])
    for w in range(Lw):
        for x in range(Lx):
            xn = (x + 1) % Lx
            wx_w = 1 if (x + 1 == Lx) else 0
            spv = 0.5 * (s[w, x] + s[w, xn])
            add_plaq(spv, [(off_x + vid(w, x), 1.0, 0, 0, 0), (off_x + vid(w, x), -1.0, 0, 1, 0),
                           (off_y + vid(w, xn), 1.0, wx_w, 0, 0), (off_y + vid(w, x), -1.0, 0, 0, 0)])
    for w in range(Lw):
        for x in range(Lx):
            xn = (x + 1) % Lx
            wx_w = 1 if (x + 1 == Lx) else 0
            spv = 0.5 * (s[w, x] + s[w, xn])
            add_plaq(spv, [(off_x + vid(w, x), 1.0, 0, 0, 0), (off_x + vid(w, x), -1.0, 0, 0, 1),
                           (off_z + vid(w, xn), 1.0, wx_w, 0, 0), (off_z + vid(w, x), -1.0, 0, 0, 0)])
    for w in range(Lw):
        for x in range(Lx):
            add_plaq(s[w, x], [(off_y + vid(w, x), 1.0, 0, 0, 0), (off_y + vid(w, x), -1.0, 0, 0, 1),
                               (off_z + vid(w, x), -1.0, 0, 0, 0), (off_z + vid(w, x), 1.0, 0, 1, 0)])

    sp = np.array(plaq_sp, dtype=float)
    N_P = len(sp)
    sl_wy, sl_wz = slice(Nw, 2 * Nw), slice(2 * Nw, 3 * Nw)
    sl_xy, sl_xz = slice(3 * Nw, 3 * Nw + N2), slice(3 * Nw + N2, 3 * Nw + 2 * N2)

    def build_Ck(kx_cell: float, ky: float, kz: float) -> np.ndarray:
        C = np.zeros((N_P, N_E), dtype=complex)
        ex, ey, ez = np.exp(1j * kx_cell), np.exp(1j * ky), np.exp(1j * kz)
        for pid, terms in enumerate(plaq_edges):
            for eid, sgn, wx, wy, wz in terms:
                C[pid, eid] += sgn * (ex if wx else 1.0) * (ey if wy else 1.0) * (ez if wz else 1.0)
        return C * np.sqrt(ae)[None, :]

    ks = 2.0 * math.pi * np.arange(L_t // 2 + 1) / L_t
    k_list = []
    for i in range(len(ks)):
        for j in range(i, len(ks)):
            wi = 1 if (i == 0 or 2 * i == L_t) else 2
            wj = 1 if (j == 0 or 2 * j == L_t) else 2
            wt = wi * wj * (1 if i == j else 2) / float(L_t * L_t)
            k_list.append((wt, build_Ck(0.0, ks[i], ks[j])))

    c_p = np.where(sp > 1e-15, 0.78, 0.0)
    it = 0
    for it in range(1, 150):
        wt_p = sp * c_p
        act = wt_p > 1e-15
        phi2 = np.zeros(N_P, dtype=float)
        for w_k, Ck in k_list:
            Ca = Ck[act]
            Mw = (Ca.conj().T * wt_p[act][None, :]) @ Ca
            Mw = 0.5 * (Mw + Mw.conj().T)
            ev, U = eigh(Mw)
            pos = ev > 1e-13
            if np.any(pos):
                om = np.sqrt(ev[pos])
                CU = (Ca @ U[:, pos]) / np.sqrt(om)[None, :]
                phi2[act] += w_k * (1.0 / (2.0 * beta)) * np.sum(np.abs(CU) ** 2, axis=1)
        phi2[sl_wy] = phi2[sl_wz] = 0.5 * (phi2[sl_wy] + phi2[sl_wz])
        phi2[sl_xy] = phi2[sl_xz] = 0.5 * (phi2[sl_xy] + phi2[sl_xz])
        c_eval = np.where(act & (phi2 > 0.0), np.exp(-0.5 * phi2), 0.0)
        c_new = np.where(c_eval >= 1e-12, c_eval, 0.0)
        if np.max(np.abs(c_new - c_p)) < tol:
            c_p = c_new
            break
        c_p = c_new

    wt_p = sp * c_p
    act = wt_p > 1e-15
    speeds: dict[str, list[float]] = {}
    for lbl, (kxc, ky, kz) in [("x", (dk * Lx, 0.0, 0.0)), ("y", (0.0, dk, 0.0)), ("z", (0.0, 0.0, dk))]:
        Ck = build_Ck(kxc, ky, kz)[act]
        Mw = (Ck.conj().T * wt_p[act][None, :]) @ Ck
        Mw = 0.5 * (Mw + Mw.conj().T)
        pos = eigvalsh(Mw)
        pos = pos[pos > 1e-11]
        speeds[lbl] = [float(math.sqrt(v) / dk) for v in pos[:3]]

    return {
        "iters": it,
        "c_x": speeds["x"][:2],
        "c_y": speeds["y"][:2],
        "c_z": speeds["z"][:2],
        "y_birefringence_rel": float((speeds["y"][1] - speeds["y"][0]) / speeds["y"][0]),
        "first_kk_gap_y": float(speeds["y"][2] * dk),
    }


def _flat_1d_scha_photon_and_analytic(D: int = 8, L: int = 12, beta: float = 1.6, eps0: float = 0.02) -> dict[str, Any]:
    """Exact 1D flat D=8 slab confined photon speed, eigenvector inertia breakdown,
    and closed-form analytic Rayleigh-quotient law c_gamma = sqrt(sum wt_t / sum(1/a_t))."""
    s = _sharp_slab_s(D, pad=3)
    h1 = np.ones(len(s) - 1, dtype=float)
    _, iters, conv, a_t, wt_t, wt_m = scha_film_1d_strained(s, h1, L=L, beta=beta, eps0=eps0, phys_magnetic=True)
    # Exact transverse photon operator at small p_t^2 = dk^2:
    # Mt = sqrt(a_t) * (dk^2 * diag(wt_t) + D^T diag(wt_m) D) * sqrt(a_t)
    # On the active+transition connected component (layers where wt_m connects them: indices 2..11 for pad=3, D=8),
    # the constant-A_t zero mode of D^T wt_m D has eigenvector psi_w propto 1/sqrt(a_t(w)) on the connected block!
    # Wait: the exact Rayleigh quotient on that zero mode is:
    #   c_gamma^2 = sum_{w in conn} wt_t(w) / sum_{w in conn} (1 / a_t(w))!
    D_mat = np.diff(np.eye(len(s)), axis=0)
    dk = 1e-3
    Vt = (dk ** 2) * np.diag(wt_t) + (D_mat.T * wt_m) @ D_mat
    sqrt_a = np.sqrt(a_t)
    Mt = (sqrt_a[:, None] * Vt) * sqrt_a[None, :]
    ev, U = eigh(Mt)
    pos = ev > 1e-13
    ev_pos = ev[pos]
    u0 = U[:, np.where(pos)[0][0]]
    c_num = math.sqrt(float(ev_pos[0])) / dk
    # Connected active+transition layers: layers touching any nonzero wt_m bond!
    conn = np.zeros(len(s), dtype=bool)
    for bi in range(len(wt_m)):
        if wt_m[bi] > 1e-15:
            conn[bi] = True
            conn[bi + 1] = True
    c_analytic = math.sqrt(float(np.sum(wt_t[conn])) / float(np.sum(1.0 / a_t[conn])))
    prob_w = u0 ** 2
    ext_trans_mask = conn & (s < 1e-12)
    ext_inertia_frac = float(np.sum(prob_w[ext_trans_mask]))
    _, c_bulk_t, _ = scha_uniform_bulk_strained(1.0, L=L, beta=beta, phys_magnetic=True)
    return {
        "eps0": eps0,
        "iters": iters,
        "converged": conv,
        "c_gamma_slab_num": float(c_num),
        "c_gamma_slab_analytic": float(c_analytic),
        "analytic_rel_err": float(abs(c_num - c_analytic) / c_analytic),
        "exterior_transition_inertia_fraction": ext_inertia_frac,
        "c_gamma_uniform_bulk": math.sqrt(c_bulk_t),
    }


def run_gate3_speed_cones() -> dict[str, Any]:
    """Matched chiral fermion vs confined 4D SCHA photon vs neutral graviton cones."""
    chiral_d8 = {}
    photon_d8 = {}
    for name, kind, off in [
        ("flat", "flat", 0),
        ("step_reg", "step", 0),
        ("step_off1", "step", 1),
        ("saw_alt", "saw", 0),
    ]:
        chiral_d8[name] = _chiral_surface_diagnostic(kind, 8, off, Lx=8)
        n_grid, _, _, _ = _make_pattern_grid(kind, 8, off, Lx=8)
        photon_d8[name] = _scha_2d_confined_photon(n_grid, L_t=6, beta=1.6, eps0=0.02)

    # Stepped photon convergence checks on step_reg: dk-halving (1e-3 vs 5e-4) AND L_t=6 vs L_t=8!
    n_step_reg, _, _, _ = _make_pattern_grid("step", 8, 0, Lx=8)
    phot_step_dk5e4 = _scha_2d_confined_photon(n_step_reg, L_t=6, beta=1.6, eps0=0.02, dk=5e-4)
    phot_step_Lt8 = _scha_2d_confined_photon(n_step_reg, L_t=8, beta=1.6, eps0=0.02, dk=1e-3)
    step_dk_max_diff = float(max(
        max(abs(a - b) for a, b in zip(photon_d8["step_reg"]["c_x"], phot_step_dk5e4["c_x"])),
        max(abs(a - b) for a, b in zip(photon_d8["step_reg"]["c_y"], phot_step_dk5e4["c_y"])),
    ))
    step_Lt_max_diff = float(max(
        max(abs(a - b) for a, b in zip(photon_d8["step_reg"]["c_x"], phot_step_Lt8["c_x"])),
        max(abs(a - b) for a, b in zip(photon_d8["step_reg"]["c_y"], phot_step_Lt8["c_y"])),
    ))

    # D=12 chiral scaling check (flat & step_reg)
    chiral_d12 = {
        "flat": _chiral_surface_diagnostic("flat", 12, 0, Lx=8),
        "step_reg": _chiral_surface_diagnostic("step", 12, 0, Lx=8),
    }

    # Exact 1D flat photon analytic inertia breakdown across eps0 in {0.05, 0.02, 0.005}
    flat_1d_eps0 = {
        f"eps0_{str(e0).replace('.', 'p')}": _flat_1d_scha_photon_and_analytic(D=8, L=12, beta=1.6, eps0=e0)
        for e0 in (0.05, 0.02, 0.005)
    }

    c_ferm_flat = chiral_d8["flat"]["c_x_across"]
    c_phot_flat = flat_1d_eps0["eps0_0p02"]["c_gamma_slab_num"]
    c_grav_flat = 1.0
    ferm_over_phot_flat = c_ferm_flat / c_phot_flat
    grav_over_phot_flat = c_grav_flat / c_phot_flat

    # Step 8 0 anisotropy comparison for EACH polarization separately AND polarization average:
    # Note: c_y splits [0.43254, 0.45569] straddling c_x = 0.44651, so opposite-sign anisotropy
    # holds for the average & slow polarization (c_x/c_y_lo = 1.032), while c_x/c_y_hi = 0.980;
    # NEITHER polarization individually approaches fermion c_x/c_y = 0.6417!
    r_ferm_step = chiral_d8["step_reg"]["c_x_over_c_y"]
    c_phot_step_x = 0.5 * sum(photon_d8["step_reg"]["c_x"])
    c_phot_step_y_lo, c_phot_step_y_hi = photon_d8["step_reg"]["c_y"]
    r_phot_step_lo = c_phot_step_x / c_phot_step_y_lo
    r_phot_step_hi = c_phot_step_x / c_phot_step_y_hi
    r_phot_step_avg = c_phot_step_x / (0.5 * (c_phot_step_y_lo + c_phot_step_y_hi))
    min_pol_anisotropy_mismatch = min(abs(r_ferm_step / r_phot_step_lo - 1.0), abs(r_ferm_step / r_phot_step_hi - 1.0))

    gate_pass = (
        all(v["opposite_chirality"] for v in chiral_d8.values())
        and chiral_d12["step_reg"]["gap"] < 2e-5
        and abs(chiral_d8["flat"]["c_x_across"] - 0.76377) < 1e-4
        and abs(chiral_d8["step_reg"]["c_x_across"] - 0.42369) < 1e-4
        and abs(chiral_d8["step_reg"]["c_y_along"] - 0.66030) < 1e-4
        and flat_1d_eps0["eps0_0p02"]["analytic_rel_err"] < 1e-3
        and flat_1d_eps0["eps0_0p02"]["exterior_transition_inertia_fraction"] > 0.70
        and ferm_over_phot_flat > 1.65
        and photon_d8["step_reg"]["y_birefringence_rel"] > 0.04
        and photon_d8["saw_alt"]["y_birefringence_rel"] > 0.35
        and min_pol_anisotropy_mismatch > 0.30
        and step_dk_max_diff < 1e-5
        and step_Lt_max_diff < 5e-4
    )
    return {
        "gate": "S19A-G3",
        "pass": bool(gate_pass),
        "chiral_d8": chiral_d8,
        "chiral_d12": chiral_d12,
        "photon_2d_d8_Lt6": photon_d8,
        "step_reg_photon_convergence": {
            "c_x_Lt6_dk1e3": photon_d8["step_reg"]["c_x"],
            "c_y_Lt6_dk1e3": photon_d8["step_reg"]["c_y"],
            "c_x_Lt6_dk5e4": phot_step_dk5e4["c_x"],
            "c_y_Lt6_dk5e4": phot_step_dk5e4["c_y"],
            "c_x_Lt8_dk1e3": phot_step_Lt8["c_x"],
            "c_y_Lt8_dk1e3": phot_step_Lt8["c_y"],
            "dk_halving_max_diff": step_dk_max_diff,
            "Lt_refinement_max_diff": step_Lt_max_diff,
        },
        "photon_1d_flat_analytic": flat_1d_eps0,
        "cone_mismatch_summary": {
            "c_grav_flat_imposed": c_grav_flat,
            "c_ferm_flat": float(c_ferm_flat),
            "c_photon_flat_eps0_0p02": float(c_phot_flat),
            "c_ferm_over_c_photon_flat": float(ferm_over_phot_flat),
            "c_grav_over_c_photon_flat": float(grav_over_phot_flat),
            "step_reg_ferm_cx_over_cy": float(r_ferm_step),
            "step_reg_photon_cx_over_cy_lo": float(r_phot_step_lo),
            "step_reg_photon_cx_over_cy_hi": float(r_phot_step_hi),
            "step_reg_photon_cx_over_cy_avg": float(r_phot_step_avg),
            "step_reg_min_pol_anisotropy_mismatch": float(min_pol_anisotropy_mismatch),
            "step_reg_photon_y_birefringence": float(photon_d8["step_reg"]["y_birefringence_rel"]),
            "saw_alt_photon_y_birefringence": float(photon_d8["saw_alt"]["y_birefringence_rel"]),
        },
    }


# =============================================================================
# Gate 4: Calibrations & MUST-FAIL Controls
# =============================================================================

def run_gate4_calibrations_and_controls(g1: dict[str, Any], g2: dict[str, Any], g3: dict[str, Any]) -> dict[str, Any]:
    """Exact h=1 calibrations against s17a and four physical MUST-FAIL controls."""
    s_d8 = _sharp_slab_s(8, pad=3)
    h1 = np.ones(len(s_d8) - 1, dtype=float)
    w_slab_diff = abs(wilson_sea_1d_strained(s_d8, h1, L=12) - s17a._wilson_sea_1d(s_d8, L=12))
    g_slab_diff = abs(scha_film_1d_strained(s_d8, h1, L=12, phys_magnetic=False)[0] - s17a._scha_film_1d(s_d8, L=12)[0])
    w_bulk_diff = abs(wilson_uniform_bulk_strained(1.0, L=12) - s17a._uniform_wilson(12))
    g_bulk_diff = abs(scha_uniform_bulk_strained(1.0, L=12, phys_magnetic=False)[0] - s17a._scha_uniform(12)[0])

    # Control 1: Omitting boundary contact destroys K_+(0) = 0 in Proper benchmark
    c1_pass = abs(g1["proper"]["k_plus_0_no_contact"]) > 0.05
    # Control 2: Raw -cos Phi unshifted bare CC flips bulk gauge elasticity strongly concave (< -5 vs +2.5 physical)
    c2_pass = g2["bulk_derivatives"]["scha_raw_cc"]["d2e_dh2"] < -5.0 and g2["bulk_derivatives"]["scha_phys"]["d2e_dh2"] > 2.0
    # Control 3 (non-tautological): Setting a_t = 1 on exterior transition layers removes exterior inertia and jumps flat photon speed from 0.447 to >0.75!
    _, _, _, a_t_orig, wt_t_orig, wt_m_orig = scha_film_1d_strained(s_d8, h1, L=12, phys_magnetic=True)
    a_t_no_ext = np.where(s_d8 < 1e-12, 1.0, a_t_orig)
    D_mat_c = np.diff(np.eye(len(s_d8)), axis=0)
    dk_c = 1e-3
    Vt_c = (dk_c ** 2) * np.diag(wt_t_orig) + (D_mat_c.T * wt_m_orig) @ D_mat_c
    Mt_c = (np.sqrt(a_t_no_ext)[:, None] * Vt_c) * np.sqrt(a_t_no_ext)[None, :]
    ev_c = eigvalsh(Mt_c)
    c_photon_no_ext_inertia = math.sqrt(float(ev_c[ev_c > 1e-13][0])) / dk_c
    c3_pass = c_photon_no_ext_inertia > 0.75 and g3["cone_mismatch_summary"]["c_photon_flat_eps0_0p02"] < 0.46
    # Control 4 (non-tautological): Fixed Wilson m_0 vacuum reference reverses combined raw uniform curvature sign (+0.257 -> -0.304)
    d2_meff = g2["sectors_7x7_raw"]["combined_phys_raw_meff_ref"]["d2_unif"]
    d2_m0 = g2["sectors_7x7_raw"]["combined_phys_raw_fixed_m0_ref"]["d2_unif"]
    c4_pass = d2_meff > 0.2 and d2_m0 < -0.2

    all_cal_ok = max(w_slab_diff, g_slab_diff, w_bulk_diff, g_bulk_diff) < 1e-12
    gate_pass = all_cal_ok and c1_pass and c2_pass and c3_pass and c4_pass
    return {
        "gate": "S19A-G4",
        "pass": bool(gate_pass),
        "calibrations_vs_s17a_L12": {
            "wilson_slab_h1_diff": float(w_slab_diff),
            "scha_raw_slab_h1_diff": float(g_slab_diff),
            "wilson_bulk_h1_diff": float(w_bulk_diff),
            "scha_raw_bulk_h1_diff": float(g_bulk_diff),
        },
        "must_fail_controls": {
            "C1_omit_contact_breaks_translation_zero": {"pass": bool(c1_pass), "k_plus_0_no_contact": float(g1["proper"]["k_plus_0_no_contact"])},
            "C2_raw_neg_cos_bare_cc_concave": {
                "pass": bool(c2_pass),
                "scha_raw_bulk_d2": float(g2["bulk_derivatives"]["scha_raw_cc"]["d2e_dh2"]),
                "scha_phys_bulk_d2": float(g2["bulk_derivatives"]["scha_phys"]["d2e_dh2"]),
            },
            "C3_remove_exterior_inertia_restores_fast_photon": {
                "pass": bool(c3_pass),
                "c_photon_physical_eps0_0p02": float(g3["cone_mismatch_summary"]["c_photon_flat_eps0_0p02"]),
                "c_photon_without_exterior_inertia": float(c_photon_no_ext_inertia),
            },
            "C4_fixed_wilson_m0_ref_flips_raw_curvature_concave": {
                "pass": bool(c4_pass),
                "d2_unif_meff_ref": float(d2_meff),
                "d2_unif_fixed_m0_ref": float(d2_m0),
            },
        },
    }


def main() -> None:
    t0 = time.time()
    g1 = run_gate1_benchmarks()
    g2 = run_gate2_strained_elasticity()
    g3 = run_gate3_speed_cones()
    g4 = run_gate4_calibrations_and_controls(g1, g2, g3)

    all_pass = bool(g1["pass"] and g2["pass"] and g3["pass"] and g4["pass"])
    elapsed = time.time() - t0

    out = {
        "sprint": "S19A",
        "title": "Proper-Strain Normal-Bond Elasticity, Breathing Obstructions, and Chiral vs Confined-Photon Speed Cones",
        "ALL_PASS": all_pass,
        "elapsed_seconds": float(elapsed),
        "gates": {
            "S19A-G1": g1,
            "S19A-G2": g2,
            "S19A-G3": g3,
            "S19A-G4": g4,
        },
        "physics_verdict": {
            "proper_width_radion_static_elasticity_screen": "STATIC_STIFFNESS_MISMATCH_IN_ALL_TESTED_PRESCRIPTIONS",
            "scope_note": "Static 7-bond Hessian and assumed-mass estimates at fixed occupation; dynamical polarization backreaction, orbital conversion, and gauge-fermion coupling remain outside this test.",
            "fixed_grain_meff_ref_eq_stiffness_over_relay": float(g2["constrained_pressure_equilibrium_h_star"]["k_relax_eq_over_relay"]),
            "fixed_grain_m0_ref_stiffness_over_relay": float(g2["combined_fixed_m0_ref_d2_unif_over_relay"]),
            "interfacial_bulk_sub_7b_stiffness_over_relay": float(g2["interfacial_excess_D10_minus_D8"]["interior_7_bonds"]["combined_d2_excess_over_relay"]),
            "s17a_sum_s_tension_preserved_under_hphys": True,
            "three_way_flat_cone_mismatch": {
                "c_grav_imposed": 1.0,
                "c_ferm": float(g3["cone_mismatch_summary"]["c_ferm_flat"]),
                "c_photon": float(g3["cone_mismatch_summary"]["c_photon_flat_eps0_0p02"]),
            },
            "step_anisotropy_and_birefringence": {
                "fermion_cx_over_cy": float(g3["cone_mismatch_summary"]["step_reg_ferm_cx_over_cy"]),
                "photon_cx_over_cy_lo": float(g3["cone_mismatch_summary"]["step_reg_photon_cx_over_cy_lo"]),
                "photon_cx_over_cy_hi": float(g3["cone_mismatch_summary"]["step_reg_photon_cx_over_cy_hi"]),
                "photon_step_birefringence": float(g3["cone_mismatch_summary"]["step_reg_photon_y_birefringence"]),
                "photon_saw_birefringence": float(g3["cone_mismatch_summary"]["saw_alt_photon_y_birefringence"]),
            },
        },
    }

    res_dir = TIER1_DIR / "results"
    res_dir.mkdir(parents=True, exist_ok=True)
    out_path = res_dir / "s19a_proper_strain_breathing_and_chiral_cone.json"
    out_path.write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")

    print(f"S19A ALL_PASS={all_pass} elapsed={elapsed:.2f}s")
    for k, g in out["gates"].items():
        print(f"  {k}: pass={g['pass']}")
    print(f"  G2 raw(m_eff) K_relax(h*)={g2['constrained_pressure_equilibrium_h_star']['k_relax_eq']:+.6f} "
          f"({g2['constrained_pressure_equilibrium_h_star']['k_relax_eq_over_relay']:+.1f}x Relay), "
          f"fixed_m0 d2={g2['sectors_7x7_raw']['combined_phys_raw_fixed_m0_ref']['d2_unif']:+.6f} "
          f"({g2['combined_fixed_m0_ref_d2_unif_over_relay']:+.1f}x Relay)")
    print(f"  G2 bulk-sub 7b d2_ex={g2['interfacial_excess_D10_minus_D8']['interior_7_bonds']['combined_d2_excess_per_Dg2']:+.6f} "
          f"({g2['interfacial_excess_D10_minus_D8']['interior_7_bonds']['combined_d2_excess_over_relay']:+.1f}x Relay), "
          f"Delta_T(sum_s)={g2['tension_subtraction_bookkeeping']['s17a_sum_s_convention']['delta_T_hphys_minus_raw']:+.2e}")
    print(f"  G3 flat cones: grav=1.0000, ferm={g3['cone_mismatch_summary']['c_ferm_flat']:.5f}, "
          f"photon={g3['cone_mismatch_summary']['c_photon_flat_eps0_0p02']:.5f} "
          f"(ext_inertia={g3['photon_1d_flat_analytic']['eps0_0p02']['exterior_transition_inertia_fraction']*100:.1f}%)")
    print(f"  G3 step_reg: ferm=({g3['chiral_d8']['step_reg']['c_x_across']:.5f}, {g3['chiral_d8']['step_reg']['c_y_along']:.5f}), "
          f"photon_x={g3['photon_2d_d8_Lt6']['step_reg']['c_x']}, photon_y={g3['photon_2d_d8_Lt6']['step_reg']['c_y']}, "
          f"Lt6_vs_Lt8_diff={g3['step_reg_photon_convergence']['Lt_refinement_max_diff']:.2e}")
    print(f"Wrote {out_path}")


if __name__ == "__main__":
    main()
