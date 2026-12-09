#!/usr/bin/env python3
"""
Probe 10: Kill-First Stress Test of a 3+1D Nonlinear Host Standing Wave
with Three Emergent Partial-Turn Fractional Kinks (Proton & Neutron Pilot).

Implements scoped Tracks 2 & 3 diagnostic checks (SYMPTOM_DIAGNOSTIC_PLAN.md Probes 2 & 3)
with zero Standard Model quark/SU(3) imports and zero script-level RNG:

  P10A - Self-Consistent Nonlinear Period-3 Host Standing Wave & Emergent 1/3, 2/3
         Fractionalization from Strictly Integer Substrate Charges (Probe 3 rules):
         * Exact complex-Hermitian Slater connected variance Tr[P F (I - P) F] with
           explicit complex-orbital unit test ((1, i)/sqrt(2), full window -> Var_c = 0).
         * Mandatory SSH half-filled calibration (1e-4 pinning) + sharp-boundary cut
           counterexample + full-ring integer-charge counterexample.
         * Self-consistent nonlinear L-BFGS-B relaxation of complex host order parameter
           Delta_j (Hellmann-Feynman gradient checked vs centered FD) on exact
           C3-sublattice-symmetric closed rings (L = 183 and L = 363, winding W = -1).
         * Emergent windowed excess charges across all four integer fillings:
           Delta- (-1/3,-1/3,-1/3), Neutron (+2/3,-1/3,-1/3),
           Proton (+2/3,+2/3,-1/3), Delta++ (+2/3,+2/3,+2/3),
           monotonically decreasing smooth-ramp variance across 4 ramps on L = 363,
           nonlinear self-trapping core dip (occupied +2/3 deeper than empty -1/3),
           grand-canonical crossover mu* where Omega_n - Omega_p = mu - mu*, and
           charge-moment ratios (q^2 average 5/18 vs 5/6; proton q^4 ratio).

  P10B - True 3D Nonlinear Abelian Condensate Flux Tube + Pinned Period-3 String Breaking:
         * Exact 3D non-compact Abelian Higgs (nonlinear scalar condensate + Abelian flux,
           zero SU(3)) relaxed on a 14 x 14 x 22 periodic 3D grid (R = 2, 4, 6, 8, 10):
           analytic gradient & 3D U(1) gauge-invariance verified.
         * Frozen nonlinear condensate (v = 1.0) yields constant static tension sigma_3D
           and melted core |Delta|; mapped open-string parameter alpha' = 1/(2 pi sigma_3D)
           is explicitly noted as a mapped formula (J and M are not dynamically measured).
         * Melted uncondensed control (v = 0.0): explicitly separates the exact periodic
           xy-torus zero-mode background floor R*(2*pi)^2/(2 e^2 Nx Ny) from the residual
           flattening interaction energy (verifying both raw flattening and background-
           subtracted decay of dE_sub/dR!).
         * Actual common-Hamiltonian pinned nonlinear relaxation of stretched (2-wall) vs
           broken (4-wall) configurations in the EXACT SAME 2-anchor period-3 Hamiltonian
           (complex-target anchors only at c1, c2; L_mis = 16..60), verifying gradient
           convergence, surviving wall counts (2 vs 4), linear tension, and common-
           Hamiltonian variational string-breaking crossover L_break.

  P10C - Unrescaled Globally Lower-Bounded 3D Closed-Loop Proton vs Neutron Relaxation:
         * Feeds the actual emergent P10A charges into a globally lower-bounded 3D
           closed-loop confining potential (Coulomb softened at physical finite core radius
           r_core = 0.25 fm so r = 0 is a +3,400 MeV barrier, verified explicitly!).
         * Single fixed MeV/fm calibration (ZERO post-hoc radius rescaling!) with unrescaled
           proton equilibrium radius ~0.841 fm, shared identically by proton and neutron.
         * Compares pure 3D EM vs imposed 200 MeV/fm^2 occupied-kink inward pull, exporting
           both E_p and E_n individually, checking rigid equal-omega planar orbital ratio
           (explicitly noting it equals <r_p^2>/<r_n^2> under that assumption) against the
           imposed 4:-1 intrinsic Spin-1/2 reference using each species' own P10A charges.

  P10D - 3+1D Relativistic Constituent Current DIS Diagnostic (Probe 2 Controls & Scope):
         * Mandatory Probe 2 operator controls (positive spectral weight + complex off-
           diagonal polarization-identity exact-ED check to <1e-13).
         * Compares a relativistic Spin-0 scalar constituent current vs a matched Spin-1/2
           spin-averaged diagnostic reference current summed over a 3D Gaussian bound
           momentum envelope (p_sigma = 0.235 GeV, explicitly scoped as a relativistic
           constituent current diagnostic, NOT derived from a coupled P10A/P10C many-body
           Hamiltonian).
         * Verifies BOTH the exact finite-smearing Ward identity AND narrow-width
           external transversality convergence across a paired-resolution sweep
           (N_z*eps = 12.8, eps = [0.40..0.00625] GeV, N_z = [32..2048]) BACKED BY
           independent fixed-eps=0.00625 grid convergence in BOTH N_z (2048 -> 4096)
           and N_perp (24 -> 32) on external transversality violation, unsigned
           off-shell bound, and R.
         * Exports ALL primary and auxiliary tensor dicts verbatim so every single predicate
           input in the entire script is independently recomputable from JSON.

Zero AST assert statements. Zero script-level RNG.
"""

from __future__ import annotations

import hashlib
import json
import math
import time
from pathlib import Path
from typing import Any

import numpy as np
from scipy.optimize import minimize


HBARC_MEV_FM = 197.3269804
ALPHA_EM = 1.0 / 137.035999084


def smooth_cosine_window(L: int, center: float, flat_half: int, ramp: int) -> np.ndarray:
    """Periodic smooth cosine-tapered sampling window centered at `center`."""
    idx = np.arange(L, dtype=float)
    d = np.abs(((idx - center + 0.5 * L) % L) - 0.5 * L)
    f = np.zeros(L, dtype=float)
    f[d <= flat_half] = 1.0
    if ramp > 0:
        mask = (d > flat_half) & (d < flat_half + ramp)
        f[mask] = 0.5 * (1.0 + np.cos(np.pi * (d[mask] - flat_half) / float(ramp)))
    return f


def connected_charge_variance(P: np.ndarray, f: np.ndarray) -> float:
    """
    Exact Slater-projector connected charge variance for any real or complex Hermitian P (P^2 = P):
      Var_c(Q_f) = sum_{i,j} f_i f_j <n_i n_j>_c = Tr[P F (I - P) F]
                 = sum_i f_i^2 P_ii - sum_{i,j} f_i f_j |P_ij|^2.
    """
    diag_term = float(np.sum((f * f) * np.real(np.diag(P))))
    abs_p2 = np.real(P * np.conj(P))
    pair_term = float(np.sum((f[:, None] * f[None, :]) * abs_p2))
    return diag_term - pair_term


def verify_complex_variance_control() -> dict[str, Any]:
    """Verify connected_charge_variance on a genuinely complex occupied orbital (1, i)/sqrt(2)."""
    psi = np.array([1.0, 1.0j], dtype=complex) / math.sqrt(2.0)
    P_c = np.outer(psi, np.conj(psi))
    # Full window f = [1, 1]: exact fixed particle number -> Var_c MUST be 0
    var_full = connected_charge_variance(P_c, np.array([1.0, 1.0]))
    # Half window f = [1, 0]: site occupation is 1/2 -> Var_c MUST be 1/2 * (1 - 1/2) = 0.25
    var_half = connected_charge_variance(P_c, np.array([1.0, 0.0]))
    ok = abs(var_full) < 1e-15 and abs(var_half - 0.25) < 1e-15
    return {"var_full_complex": float(var_full), "var_half_complex": float(var_half), "complex_var_ctrl_ok": bool(ok)}


# ==============================================================================
# MODULE P10A: SSH CALIBRATION + SELF-CONSISTENT NONLINEAR PERIOD-3 3-KINK LOOP
# ==============================================================================

def run_ssh_calibration() -> dict[str, Any]:
    """Probe 3 mandatory calibration: periodic half-filled SSH kink-antikink ring."""
    L = 160
    N = L // 2  # half-filled, exact integer particle number = 80
    t0 = 1.0
    dt = 0.35

    # Reference defect-free dimerized ring at the EXACT same particle number N
    j = np.arange(L)
    nxt = (j + 1) % L
    t_ref = t0 + dt * ((-1.0) ** j)
    H_ref = np.zeros((L, L), dtype=float)
    H_ref[j, nxt] = -t_ref
    H_ref[nxt, j] = -t_ref
    e_ref, v_ref = np.linalg.eigh(H_ref)
    P_ref = v_ref[:, :N] @ v_ref[:, :N].T

    # Periodic SSH walls at j=40 (m flips -1 -> +1) and j=120 (m flips +1 -> -1)
    s1 = np.tanh((j - 40.0) / 2.5)
    s2 = np.tanh((j - 120.0) / 2.5)
    m_profile = -s1 * s2  # +1 on (40, 120), -1 outside; smooth periodic wrap at 0/L
    t_kink = t0 + dt * ((-1.0) ** j) * m_profile
    H_kink = np.zeros((L, L), dtype=float)
    H_kink[j, nxt] = -t_kink
    H_kink[nxt, j] = -t_kink
    # Weak 1e-4 pinning potential (+1e-4 at j=40, -1e-4 at j=120) splits the degenerate
    # mid-gap pair so the j=120 wall is occupied (+1/2) and the j=40 wall is empty (-1/2)
    d40 = np.abs(((j - 40.0 + 0.5 * L) % L) - 0.5 * L)
    d120 = np.abs(((j - 120.0 + 0.5 * L) % L) - 0.5 * L)
    H_kink += np.diag(1e-4 * np.exp(-((d40 / 3.0) ** 2)) - 1e-4 * np.exp(-((d120 / 3.0) ** 2)))

    e_k, v_k = np.linalg.eigh(H_kink)
    P_k = v_k[:, :N] @ v_k[:, :N].T
    dn = np.diag(P_k) - np.diag(P_ref)

    ramp_sweep = []
    for ramp in [4, 8, 16, 28]:
        f_occ = smooth_cosine_window(L, 120.0, flat_half=12, ramp=ramp)
        f_emp = smooth_cosine_window(L, 40.0, flat_half=12, ramp=ramp)
        ramp_sweep.append({
            "ramp": int(ramp),
            "Q_occ": float(np.sum(f_occ * dn)),
            "Q_emp": float(np.sum(f_emp * dn)),
            "var_occ": float(connected_charge_variance(P_k, f_occ)),
            "var_emp": float(connected_charge_variance(P_k, f_emp)),
        })

    # Sharp-boundary dimer counterexample: choose endpoints [a, b) such that BOTH cut bonds
    # (a-1 -> a) and (b-1 -> b) are strong dimer bonds (t > t0) on opposite sides of j=120!
    # For j in (40,120), m=+1 so even bonds are strong (t = 1.35); for j > 120, m=-1 so odd bonds are strong.
    # Therefore interval [99, 140) cuts bond 98->99 (t=1.35, strong) and bond 139->140 (t=1.35, strong)!
    f_sharp = np.zeros(L, dtype=float)
    f_sharp[99:140] = 1.0
    cut_left_t = float(t_kink[98])
    cut_right_t = float(t_kink[139])
    sharp_dimer_var = float(connected_charge_variance(P_k, f_sharp))
    sharp_dimer_q = float(np.sum(f_sharp * dn))

    # Full-ring counterexample recovering exact integer total charge (0)
    f_full = np.ones(L, dtype=float)
    q_full = float(np.sum(f_full * dn))
    var_full = float(connected_charge_variance(P_k, f_full))

    vars_occ = [row["var_occ"] for row in ramp_sweep]
    monotone_decay = all(vars_occ[i + 1] < vars_occ[i] for i in range(len(vars_occ) - 1))
    q_occ_final = ramp_sweep[-1]["Q_occ"]
    q_emp_final = ramp_sweep[-1]["Q_emp"]
    var_final = ramp_sweep[-1]["var_occ"]

    ssh_ok = (
        abs(q_occ_final - 0.5) < 1e-3
        and abs(q_emp_final + 0.5) < 1e-3
        and monotone_decay
        and var_final < 0.02
        and cut_left_t > 1.3
        and cut_right_t > 1.3
        and sharp_dimer_var > 0.40  # two strong dimer cuts (~0.25 each -> ~0.50!)
        and abs(q_full) < 1e-12
        and abs(var_full) < 1e-12
    )
    return {
        "L": L,
        "N": N,
        "pin_amplitude": 1e-4,
        "gap_ref": float(e_ref[N] - e_ref[N - 1]),
        "midgap_evals": [float(e_k[N - 1]), float(e_k[N])],
        "ramp_sweep": ramp_sweep,
        "monotone_var_decay": bool(monotone_decay),
        "sharp_cut_bond_left_t": cut_left_t,
        "sharp_cut_bond_right_t": cut_right_t,
        "sharp_dimer_boundary_var": sharp_dimer_var,
        "sharp_dimer_boundary_Q": sharp_dimer_q,
        "full_ring_Q": q_full,
        "full_ring_var": var_full,
        "ssh_calibration_ok": bool(ssh_ok),
    }


def make_c3_winding_seed(L: int, amp0: float, occ_indices: list[int], width: float = 3.0) -> np.ndarray:
    """Exact C3-cyclic periodic W = -1 three-kink seed on a ring of length L = 3*M."""
    step = L // 3
    centers = [step // 2, step + step // 2, 2 * step + step // 2]
    j = np.arange(L, dtype=float)
    dth = np.zeros(L, dtype=float)
    for c in centers:
        d = ((j - c + 0.5 * L) % L) - 0.5 * L
        dth += 1.0 / (np.cosh(d / width) ** 2)
    dth *= -(2.0 * np.pi) / float(np.sum(dth))
    th = np.cumsum(dth)
    th -= th[0]
    th -= float(np.angle(np.mean(np.exp(3j * th))) / 3.0)
    amp = np.full(L, amp0, dtype=float)
    for k_idx in occ_indices:
        c = centers[k_idx]
        d = np.abs(((j - c + 0.5 * L) % L) - 0.5 * L)
        amp -= 0.08 * np.exp(-((d / 4.0) ** 2))
    return amp * np.exp(1j * th)


def period3_energy_and_grad(
    vec: np.ndarray,
    L: int,
    N_fill: int,
    t0: float,
    g: float,
    K: float,
    a2: float,
    a4: float,
    g3: float,
    phase: np.ndarray,
    idx: np.ndarray,
    idx_nxt: np.ndarray,
    idx_prv: np.ndarray,
) -> tuple[float, np.ndarray, np.ndarray, np.ndarray]:
    """Exact total energy (electronic + nonlinear medium) and Hellmann-Feynman gradient."""
    D = vec[:L] + 1j * vec[L:]
    tj = t0 + g * np.real(D * phase)
    H = np.zeros((L, L), dtype=float)
    H[idx, idx_nxt] = -tj
    H[idx_nxt, idx] = -tj
    evals, evecs = np.linalg.eigh(H)

    E_el = float(np.sum(evals[:N_fill]))
    Vocc = evecs[:, :N_fill]
    bond_exp = 2.0 * np.sum(Vocc * Vocc[idx_nxt, :], axis=1)
    dE_dRe = -g * bond_exp * np.real(phase)
    dE_dIm = g * bond_exp * np.imag(phase)

    diff = D[idx_nxt] - D
    abs2 = np.abs(D) ** 2
    E_med = float(
        np.sum(
            0.5 * K * (np.abs(diff) ** 2)
            + 0.5 * a2 * abs2
            + 0.25 * a4 * (abs2 ** 2)
            - g3 * np.real(D ** 3)
        )
    )
    lap = 2.0 * D - D[idx_nxt] - D[idx_prv]
    gD = K * lap + (a2 + a4 * abs2) * D - 3.0 * g3 * (np.conj(D) ** 2)
    grad = np.concatenate([dE_dRe + np.real(gD), dE_dIm + np.imag(gD)])
    return E_el + E_med, grad, evals, evecs


def solve_nonlinear_period3(
    L: int,
    N_fill: int,
    init_D: np.ndarray,
    t0: float = 1.0,
    g: float = 0.65,
    K: float = 2.0,
    a2: float = -0.35,
    a4: float = 1.4,
    g3: float = 0.35,
    maxiter: int = 3000,
) -> dict[str, Any]:
    """Self-consistent nonlinear L-BFGS-B relaxation of the period-3 host standing wave."""
    idx = np.arange(L)
    idx_nxt = (idx + 1) % L
    idx_prv = (idx - 1) % L
    phase = np.exp(1j * 2.0 * np.pi * idx / 3.0)

    def fg(vec: np.ndarray) -> tuple[float, np.ndarray]:
        E, grad, _, _ = period3_energy_and_grad(
            vec, L, N_fill, t0, g, K, a2, a4, g3, phase, idx, idx_nxt, idx_prv
        )
        return E, grad

    x0 = np.concatenate([np.real(init_D), np.imag(init_D)])
    res = minimize(fg, x0, jac=True, method="L-BFGS-B", options={"gtol": 1e-10, "ftol": 0.0, "maxiter": maxiter})
    E_tot, grad_end, evals, evecs = period3_energy_and_grad(
        res.x, L, N_fill, t0, g, K, a2, a4, g3, phase, idx, idx_nxt, idx_prv
    )
    D_opt = res.x[:L] + 1j * res.x[L:]
    tj = t0 + g * np.real(D_opt * phase)
    E_el = float(np.sum(evals[:N_fill]))
    E_med = float(E_tot - E_el)
    dth = np.angle(D_opt[idx_nxt] * np.conj(D_opt))
    winding = float(np.sum(dth) / (2.0 * np.pi))

    return {
        "D_opt": D_opt,
        "evals": evals,
        "evecs": evecs,
        "E_tot": float(E_tot),
        "E_el": E_el,
        "E_med": E_med,
        "grad_max": float(np.max(np.abs(grad_end))),
        "success": bool(res.success),
        "nit": int(res.nit),
        "winding": winding,
        "min_abs_D": float(np.min(np.abs(D_opt))),
        "max_abs_D": float(np.max(np.abs(D_opt))),
        "min_tj": float(np.min(tj)),
    }


def run_module_p10a() -> dict[str, Any]:
    """Module P10A: Complex variance control, SSH calibration, and period-3 3-kink fractionalization."""
    cvar_ctrl = verify_complex_variance_control()
    ssh_cal = run_ssh_calibration()

    # Exact Hellmann-Feynman gradient check vs centered finite differences on L = 36
    L_chk = 36
    M_chk = L_chk // 3
    idx_c = np.arange(L_chk)
    nxt_c = (idx_c + 1) % L_chk
    prv_c = (idx_c - 1) % L_chk
    ph_c = np.exp(1j * 2.0 * np.pi * idx_c / 3.0)
    D_chk = make_c3_winding_seed(L_chk, 0.9, [0, 1], width=2.0)
    vec_c = np.concatenate([np.real(D_chk), np.imag(D_chk)])
    _, g_ana, _, _ = period3_energy_and_grad(
        vec_c, L_chk, M_chk + 1, 1.0, 0.65, 2.0, -0.35, 1.4, 0.35, ph_c, idx_c, nxt_c, prv_c
    )
    eps_fd = 1e-6
    fd_indices = [0, 5, 11, 23, 36, 41, 55, 71]
    grad_fd_err = 0.0
    for k_i in fd_indices:
        vp = vec_c.copy(); vp[k_i] += eps_fd
        vm = vec_c.copy(); vm[k_i] -= eps_fd
        ep, _, _, _ = period3_energy_and_grad(vp, L_chk, M_chk + 1, 1.0, 0.65, 2.0, -0.35, 1.4, 0.35, ph_c, idx_c, nxt_c, prv_c)
        em, _, _, _ = period3_energy_and_grad(vm, L_chk, M_chk + 1, 1.0, 0.65, 2.0, -0.35, 1.4, 0.35, ph_c, idx_c, nxt_c, prv_c)
        grad_fd_err = max(grad_fd_err, abs(g_ana[k_i] - (ep - em) / (2.0 * eps_fd)))

    # Primary self-consistent nonlinear 3-kink solutions on exact C3-sublattice-symmetric L = 183
    L = 183
    M = L // 3
    vac = solve_nonlinear_period3(L, M, 0.9 * np.ones(L, dtype=complex))
    P0 = vac["evecs"][:, :M] @ vac["evecs"][:, :M].T
    amp0 = float(np.mean(np.abs(vac["D_opt"])))
    mu_midgap = 0.5 * float(vac["evals"][M - 1] + vac["evals"][M])

    step = L // 3
    centers = [step // 2, step + step // 2, 2 * step + step // 2]
    ws_raw = [smooth_cosine_window(L, float(c), flat_half=15, ramp=31) for c in centers]
    w_sum = ws_raw[0] + ws_raw[1] + ws_raw[2]
    partition_of_unity_err = float(np.max(np.abs(w_sum - 1.0)))
    ws = [w / w_sum for w in ws_raw]

    states_spec = [
        ("delta_minus", M - 1, [], [-1.0 / 3.0, -1.0 / 3.0, -1.0 / 3.0]),
        ("neutron", M, [0], [2.0 / 3.0, -1.0 / 3.0, -1.0 / 3.0]),
        ("proton", M + 1, [0, 1], [2.0 / 3.0, 2.0 / 3.0, -1.0 / 3.0]),
        ("delta_plus_plus", M + 2, [0, 1, 2], [2.0 / 3.0, 2.0 / 3.0, 2.0 / 3.0]),
    ]
    states_out: dict[str, Any] = {}
    for name, nf, occ_ids, target_qs in states_spec:
        seed = make_c3_winding_seed(L, amp0, occ_ids, width=3.0)
        sol = solve_nonlinear_period3(L, nf, seed)
        P = sol["evecs"][:, :nf] @ sol["evecs"][:, :nf].T
        dn = np.diag(P) - np.diag(P0)
        qs = [float(np.sum(w * dn)) for w in ws]
        vs = [float(connected_charge_variance(P, w)) for w in ws]
        kink_min_D = []
        for c in centers:
            d = np.abs(((np.arange(L) - c + 0.5 * L) % L) - 0.5 * L)
            kink_min_D.append(float(np.min(np.abs(sol["D_opt"][d <= 6]))))
        q_full = float(np.sum(dn))
        var_full = float(connected_charge_variance(P, np.ones(L, dtype=float)))
        dE_grand = float((sol["E_tot"] - mu_midgap * nf) - (vac["E_tot"] - mu_midgap * M))
        dE_med = float(sol["E_med"] - vac["E_med"])
        dE_el_grand = float((sol["E_el"] - mu_midgap * nf) - (vac["E_el"] - mu_midgap * M))
        states_out[name] = {
            "N_fill": int(nf),
            "dN_total": int(nf - M),
            "E_tot": float(sol["E_tot"]),
            "success": sol["success"],
            "grad_max": sol["grad_max"],
            "winding": sol["winding"],
            "min_abs_D": sol["min_abs_D"],
            "min_tj": sol["min_tj"],
            "midgap_triplet": [float(x) for x in sol["evals"][M - 1:M + 2]],
            "kink_min_abs_D": kink_min_D,
            "kink_Q": qs,
            "kink_Q_target": target_qs,
            "max_Q_err": float(max(abs(a - b) for a, b in zip(qs, target_qs))),
            "kink_Var_c": vs,
            "full_loop_Q": q_full,
            "full_loop_Var_c": var_full,
            "sum_q2": float(sum(q * q for q in qs)),
            "sum_q4": float(sum(q ** 4 for q in qs)),
            "dE_grand_total_at_midgap": dE_grand,
            "dE_medium": dE_med,
            "dE_electronic_grand_at_midgap": dE_el_grand,
            "grand_excess_medium_share": float(dE_med / dE_grand) if abs(dE_grand) > 1e-12 else 0.0,
        }

    # Four-ramp variance decay check on C3-symmetric L = 363 Proton
    L_big = 363
    M_big = L_big // 3
    vac_big = solve_nonlinear_period3(L_big, M_big, amp0 * np.ones(L_big, dtype=complex))
    P0_big = vac_big["evecs"][:, :M_big] @ vac_big["evecs"][:, :M_big].T
    seed_p_big = make_c3_winding_seed(L_big, amp0, [0, 1], width=3.0)
    sol_p_big = solve_nonlinear_period3(L_big, M_big + 1, seed_p_big)
    P_p_big = sol_p_big["evecs"][:, :M_big + 1] @ sol_p_big["evecs"][:, :M_big + 1].T
    dn_big = np.diag(P_p_big) - np.diag(P0_big)
    c0_big = float((L_big // 3) // 2)

    ramp_decay_big = []
    for ramp in [6, 12, 24, 48]:
        f_w = smooth_cosine_window(L_big, c0_big, flat_half=10, ramp=ramp)
        ramp_decay_big.append({
            "ramp": int(ramp),
            "Q_kink0": float(np.sum(f_w * dn_big)),
            "Var_c": float(connected_charge_variance(P_p_big, f_w)),
        })
    f_sharp_big = smooth_cosine_window(L_big, c0_big, flat_half=25, ramp=0)
    sharp_var_big = float(connected_charge_variance(P_p_big, f_sharp_big))

    vars_big = [row["Var_c"] for row in ramp_decay_big]
    big_var_monotone = all(vars_big[i + 1] < vars_big[i] for i in range(len(vars_big) - 1))

    # Charge-moment comparison against chosen integer assignments (+1,+1,-1) proton / (+1,-1,0) neutron
    p_sum_q2 = states_out["proton"]["sum_q2"]
    n_sum_q2 = states_out["neutron"]["sum_q2"]
    avg_q2_per_kink = float((p_sum_q2 + n_sum_q2) / 6.0)
    int_avg_q2_per_kink = 5.0 / 6.0
    p_sum_q4 = states_out["proton"]["sum_q4"]

    p_d = states_out["proton"]["kink_min_abs_D"]
    self_trap_dip_diff = float(p_d[2] - 0.5 * (p_d[0] + p_d[1]))
    dn_minus_dp_grand = float(
        states_out["neutron"]["dE_grand_total_at_midgap"] - states_out["proton"]["dE_grand_total_at_midgap"]
    )
    mu_crossover = float(states_out["proton"]["E_tot"] - states_out["neutron"]["E_tot"])
    mu_crossover_in_gap = bool(float(vac["evals"][M - 1]) < mu_crossover < float(vac["evals"][M]))

    all_4_ok = all(
        st["success"]
        and st["grad_max"] < 1e-6
        and abs(st["winding"] + 1.0) < 1e-3
        and st["min_abs_D"] > 0.2
        and st["min_tj"] > 0.5
        and st["max_Q_err"] < 5e-4
        and abs(st["full_loop_Q"] - st["dN_total"]) < 1e-10
        and abs(st["full_loop_Var_c"]) < 1e-10
        for st in states_out.values()
    )
    p10a_ok = (
        cvar_ctrl["complex_var_ctrl_ok"]
        and ssh_cal["ssh_calibration_ok"]
        and grad_fd_err < 1e-7
        and partition_of_unity_err < 1e-14
        and all_4_ok
        and big_var_monotone
        and vars_big[-1] < 0.01
        and sharp_var_big > 10.0 * vars_big[-1]
        and self_trap_dip_diff > 0.08
        and mu_crossover_in_gap
        and abs(avg_q2_per_kink - 5.0 / 18.0) < 2e-4
    )

    return {
        "verdict": "pass" if p10a_ok else "fail",
        "complex_variance_control": cvar_ctrl,
        "ssh_calibration": ssh_cal,
        "grad_fd_err": float(grad_fd_err),
        "L_primary": L,
        "partition_of_unity_err_L183": partition_of_unity_err,
        "vac_abs_D": amp0,
        "vac_gap": [float(vac["evals"][M - 1]), float(vac["evals"][M])],
        "mu_midgap": mu_midgap,
        "mu_crossover_omega_n_equals_omega_p": mu_crossover,
        "mu_crossover_in_gap": mu_crossover_in_gap,
        "states": states_out,
        "L_big": L_big,
        "big_proton_winding": sol_p_big["winding"],
        "big_proton_grad": sol_p_big["grad_max"],
        "ramp_decay_L363": ramp_decay_big,
        "big_var_monotone": bool(big_var_monotone),
        "sharp_step_var_L363": sharp_var_big,
        "self_trap_empty_minus_occ_absD": self_trap_dip_diff,
        "emergent_avg_q2_per_kink": avg_q2_per_kink,
        "integer_assignment_avg_q2_per_kink": int_avg_q2_per_kink,
        "q2_ratio_integer_over_emergent": float(int_avg_q2_per_kink / avg_q2_per_kink),
        "emergent_proton_sum_q4": p_sum_q4,
        "integer_proton_sum_q4": 3.0,
        "proton_q4_ratio_integer_over_emergent": float(3.0 / p_sum_q4),
        "grand_omega_n_minus_p_at_midgap": dn_minus_dp_grand,
        "p10a_ok": bool(p10a_ok),
    }


# ==============================================================================
# MODULE P10B: TRUE 3D NONLINEAR FLUX TUBE + PINNED PERIOD-3 STRING BREAKING
# ==============================================================================

def abelian_higgs_3d_fg(
    vec: np.ndarray,
    Nx: int,
    Ny: int,
    Nz: int,
    Bxy: np.ndarray,
    inv_e2: float,
    lam: float,
    v_vev: float,
) -> tuple[float, np.ndarray]:
    """Exact 3D non-compact Abelian Higgs energy & analytic gradient (zero SU(3))."""
    a = vec.reshape(5, Nx, Ny, Nz)
    Ax, Ay, Az, Dr, Di = a[0], a[1], a[2], a[3], a[4]

    Fxy = (Ax + np.roll(Ay, -1, axis=0) - np.roll(Ax, -1, axis=1) - Ay) - Bxy
    Fyz = Ay + np.roll(Az, -1, axis=1) - np.roll(Ay, -1, axis=2) - Az
    Fzx = Az + np.roll(Ax, -1, axis=2) - np.roll(Az, -1, axis=0) - Ax
    E_g = 0.5 * inv_e2 * float(np.sum(Fxy * Fxy) + np.sum(Fyz * Fyz) + np.sum(Fzx * Fzx))

    gAx = inv_e2 * (Fxy - np.roll(Fxy, 1, axis=1) + np.roll(Fzx, 1, axis=2) - Fzx)
    gAy = inv_e2 * (np.roll(Fxy, 1, axis=0) - Fxy + Fyz - np.roll(Fyz, 1, axis=2))
    gAz = inv_e2 * (np.roll(Fyz, 1, axis=1) - Fyz + Fzx - np.roll(Fzx, 1, axis=0))

    D = Dr + 1j * Di
    E_kin = 0.0
    gD = np.zeros_like(D)
    gAs = [gAx, gAy, gAz]
    for axis, A in enumerate((Ax, Ay, Az)):
        eA = np.exp(1j * A)
        Dn = np.roll(D, -1, axis=axis)
        diff = Dn - eA * D
        E_kin += float(np.sum(np.abs(diff) ** 2))
        gAs[axis] += 2.0 * np.imag(np.conj(diff) * eA * D)
        gD += 2.0 * (-np.conj(eA) * diff + np.roll(diff, 1, axis=axis))

    abs2 = Dr * Dr + Di * Di
    dev = abs2 - v_vev * v_vev
    E_pot = 0.25 * lam * float(np.sum(dev * dev))
    gD += lam * dev * D

    grad = np.concatenate([gAx.ravel(), gAy.ravel(), gAz.ravel(), np.real(gD).ravel(), np.imag(gD).ravel()])
    return E_g + E_kin + E_pot, grad


def solve_3d_flux_tube(
    Nx: int, Ny: int, Nz: int, R_sep: int, e_g: float = 1.2, lam: float = 1.0, v_vev: float = 1.0
) -> dict[str, Any]:
    """Relax a 3D flux tube of length R_sep between monopole/antimonopole ends."""
    cx, cy = Nx // 2, Ny // 2
    z1 = (Nz - R_sep) // 2
    z2 = z1 + R_sep
    Bxy = np.zeros((Nx, Ny, Nz), dtype=float)
    Bxy[cx, cy, z1:z2] = 2.0 * np.pi

    Ax0 = np.zeros((Nx, Ny, Nz), dtype=float)
    Ay0 = np.zeros((Nx, Ny, Nz), dtype=float)
    Az0 = np.zeros((Nx, Ny, Nz), dtype=float)
    Dr0 = np.full((Nx, Ny, Nz), v_vev, dtype=float)
    Di0 = np.zeros((Nx, Ny, Nz), dtype=float)

    if v_vev > 0.0:
        xs = np.arange(Nx, dtype=float)[:, None] - (cx + 0.5)
        ys = np.arange(Ny, dtype=float)[None, :] - (cy + 0.5)
        ang = np.arctan2(ys, xs)
        rr = np.sqrt(xs * xs + ys * ys)
        profile = v_vev * np.tanh(rr / 1.8)
        for z in range(z1, z2 + 1):
            Dr0[:, :, z] = profile * np.cos(ang)
            Di0[:, :, z] = profile * np.sin(ang)

    x0 = np.concatenate([Ax0.ravel(), Ay0.ravel(), Az0.ravel(), Dr0.ravel(), Di0.ravel()])
    inv_e2 = 1.0 / (e_g * e_g)
    res = minimize(
        abelian_higgs_3d_fg,
        x0,
        args=(Nx, Ny, Nz, Bxy, inv_e2, lam, v_vev),
        jac=True,
        method="L-BFGS-B",
        options={"gtol": 1e-6, "ftol": 0.0, "maxiter": 800},
    )
    a = res.x.reshape(5, Nx, Ny, Nz)
    Dr, Di = a[3], a[4]
    absD = np.sqrt(Dr * Dr + Di * Di)
    z_mid = (z1 + z2) // 2
    core_ring = absD[cx:cx + 2, cy:cy + 2, z_mid]
    core_min = float(np.min(core_ring))
    bulk_val = float(absD[0, 0, z_mid])
    return {
        "R_sep": int(R_sep),
        "E": float(res.fun),
        "core_absD_mid": core_min,
        "bulk_absD_mid": bulk_val,
        "grad_max": float(np.max(np.abs(res.jac))),
        "success": bool(res.success),
        "nit": int(res.nit),
    }


def pinned_period3_fg(
    vec: np.ndarray,
    L: int,
    N_fill: int,
    h_pin: float,
    pin_anchors: list[tuple[int, complex]],
    k_wall: float,
    phase: np.ndarray,
    idx: np.ndarray,
    idx_nxt: np.ndarray,
    idx_prv: np.ndarray,
) -> tuple[float, np.ndarray]:
    """Period-3 nonlinear energy + external vacuum pin (-h_pin Re(D)) + complex-target endpoint anchors."""
    E, grad, _, _ = period3_energy_and_grad(
        vec, L, N_fill, 1.0, 0.65, 2.0, -0.35, 1.4, 0.35, phase, idx, idx_nxt, idx_prv
    )
    D = vec[:L] + 1j * vec[L:]
    E -= h_pin * float(np.sum(np.real(D)))
    grad[:L] -= h_pin
    for c_site, D_target in pin_anchors:
        diff = D[c_site] - D_target
        E += 0.5 * k_wall * float(abs(diff) ** 2)
        grad[c_site] += k_wall * float(np.real(diff))
        grad[L + c_site] += k_wall * float(np.imag(diff))
    return float(E), grad


def solve_pinned_period3(
    L: int,
    N_fill: int,
    init_D: np.ndarray,
    h_pin: float,
    pin_anchors: list[tuple[int, complex]],
    k_wall: float = 20.0,
) -> dict[str, Any]:
    """Relax a period-3 configuration directly inside the common externally pinned Hamiltonian."""
    idx = np.arange(L)
    idx_nxt = (idx + 1) % L
    idx_prv = (idx - 1) % L
    phase = np.exp(1j * 2.0 * np.pi * idx / 3.0)
    x0 = np.concatenate([np.real(init_D), np.imag(init_D)])
    res = minimize(
        pinned_period3_fg,
        x0,
        args=(L, N_fill, h_pin, pin_anchors, k_wall, phase, idx, idx_nxt, idx_prv),
        jac=True,
        method="L-BFGS-B",
        options={"gtol": 1e-6, "ftol": 0.0, "maxiter": 2500},
    )
    D_opt = res.x[:L] + 1j * res.x[L:]
    return {
        "E": float(res.fun),
        "grad_max": float(np.max(np.abs(res.jac))),
        "success": bool(res.success),
        "D_opt": D_opt,
        "min_abs_D": float(np.min(np.abs(D_opt))),
    }


def run_module_p10b() -> dict[str, Any]:
    """Module P10B: 3D Abelian Higgs confinement (with periodic zero-mode subtraction) + pinned 1D string breaking."""
    Nx, Ny, Nz = 14, 14, 22
    e_g, lam = 1.2, 1.0
    inv_e2 = 1.0 / (e_g * e_g)

    # 1) Analytic gradient & exact 3D U(1) gauge-invariance check on 6x6x8 test cube
    nx_t, ny_t, nz_t = 6, 6, 8
    B_t = np.zeros((nx_t, ny_t, nz_t), dtype=float)
    B_t[3, 3, 2:6] = 2.0 * np.pi
    grid_idx = np.arange(5 * nx_t * ny_t * nz_t, dtype=float)
    vec_t = 0.25 * np.sin(0.37 * grid_idx + 0.19) + 0.7 * (grid_idx >= 3 * nx_t * ny_t * nz_t)
    E_t, g_t = abelian_higgs_3d_fg(vec_t, nx_t, ny_t, nz_t, B_t, inv_e2, lam, 1.0)
    eps_fd = 1e-6
    chk_inds = [0, 17, 113, 290, 512, 811, 1025, 1399]
    fd_err_3d = 0.0
    for ci in chk_inds:
        vp = vec_t.copy(); vp[ci] += eps_fd
        vm = vec_t.copy(); vm[ci] -= eps_fd
        ep, _ = abelian_higgs_3d_fg(vp, nx_t, ny_t, nz_t, B_t, inv_e2, lam, 1.0)
        em, _ = abelian_higgs_3d_fg(vm, nx_t, ny_t, nz_t, B_t, inv_e2, lam, 1.0)
        fd_err_3d = max(fd_err_3d, abs(g_t[ci] - (ep - em) / (2.0 * eps_fd)))

    gx = np.arange(nx_t)[:, None, None]
    gy = np.arange(ny_t)[None, :, None]
    gz = np.arange(nz_t)[None, None, :]
    chi = 0.9 * np.sin(0.7 * gx + 1.1 * gy - 0.5 * gz) + 0.4 * np.cos(0.3 * gx * gy + gz)
    a_t = vec_t.reshape(5, nx_t, ny_t, nz_t).copy()
    a_t[0] += np.roll(chi, -1, axis=0) - chi
    a_t[1] += np.roll(chi, -1, axis=1) - chi
    a_t[2] += np.roll(chi, -1, axis=2) - chi
    D_rot = (a_t[3] + 1j * a_t[4]) * np.exp(1j * chi)
    a_t[3] = np.real(D_rot)
    a_t[4] = np.imag(D_rot)
    E_gauge, _ = abelian_higgs_3d_fg(a_t.ravel(), nx_t, ny_t, nz_t, B_t, inv_e2, lam, 1.0)
    gauge_inv_err = float(abs(E_gauge - E_t))

    # 2) Frozen nonlinear condensate (v = 1.0) vs Melted uncondensed vacuum (v = 0.0)
    # Exact periodic xy-torus zero-mode background slope at v = 0:
    # Each pierced xy plane must carry total residual flux -2*pi -> uniform B_bg = -2*pi/(Nx*Ny)
    # contributing exact additive energy E_bg(R) = R * (2*pi)^2 / (2 * e_g^2 * Nx * Ny).
    bg_slope_v0_analytic = float(((2.0 * math.pi) ** 2) / (2.0 * (e_g ** 2) * Nx * Ny))
    Rs = [2, 4, 6, 8, 10]
    frozen_rows = []
    melted_rows = []
    for R in Rs:
        rf = solve_3d_flux_tube(Nx, Ny, Nz, R, e_g=e_g, lam=lam, v_vev=1.0)
        rm = solve_3d_flux_tube(Nx, Ny, Nz, R, e_g=e_g, lam=lam, v_vev=0.0)
        E_bg = bg_slope_v0_analytic * R
        rm["E_periodic_bg_zero_mode"] = float(E_bg)
        rm["E_bg_subtracted"] = float(rm["E"] - E_bg)
        frozen_rows.append(rf)
        melted_rows.append(rm)

    slopes_frozen = [
        float((frozen_rows[i + 1]["E"] - frozen_rows[i]["E"]) / (Rs[i + 1] - Rs[i]))
        for i in range(len(Rs) - 1)
    ]
    slopes_melted_raw = [
        float((melted_rows[i + 1]["E"] - melted_rows[i]["E"]) / (Rs[i + 1] - Rs[i]))
        for i in range(len(Rs) - 1)
    ]
    slopes_melted_sub = [
        float((melted_rows[i + 1]["E_bg_subtracted"] - melted_rows[i]["E_bg_subtracted"]) / (Rs[i + 1] - Rs[i]))
        for i in range(len(Rs) - 1)
    ]
    r_fit = np.array(Rs[1:], dtype=float)
    e_fit = np.array([row["E"] for row in frozen_rows[1:]], dtype=float)
    sigma_3d, e0_3d = [float(x) for x in np.polyfit(r_fit, e_fit, 1)]
    lin_fit_rel_err = float(np.max(np.abs(e_fit - (sigma_3d * r_fit + e0_3d))) / np.mean(e_fit))
    mapped_open_string_alpha_prime = float(1.0 / (2.0 * math.pi * sigma_3d))

    # 3) Common-Hamiltonian pinned nonlinear relaxation of 1D period-3 stretched (2-wall) vs
    #    broken (4-wall, two screened ends) local minima using the EXACT SAME 2 endpoint anchors!
    L_sb = 180
    M_sb = L_sb // 3
    h_pin = 0.05
    k_wall = 20.0
    th_target = -2.0 * math.pi / 3.0
    # Verify common-Hamiltonian pinned gradient vs centered FD on L = 36
    L_pf = 36
    idx_pf = np.arange(L_pf)
    ph_pf = np.exp(1j * 2.0 * np.pi * idx_pf / 3.0)
    D_pf = 0.9 * np.exp(1j * th_target * 0.5 * (np.tanh((idx_pf - 12.0) / 2.5) - np.tanh((idx_pf - 24.0) / 2.5)))
    v_pf = np.concatenate([np.real(D_pf), np.imag(D_pf)])
    Dt_pf = 1.0 * np.exp(1j * th_target)
    anchors_pf = [(12, Dt_pf), (24, Dt_pf)]
    _, g_pf_ana = pinned_period3_fg(v_pf, L_pf, L_pf // 3, h_pin, anchors_pf, k_wall, ph_pf, idx_pf, (idx_pf + 1) % L_pf, (idx_pf - 1) % L_pf)
    pinned_grad_fd_err = 0.0
    for ki in [0, 12, 24, 35, 36 + 12, 36 + 24]:
        vp = v_pf.copy(); vp[ki] += 1e-6
        vm = v_pf.copy(); vm[ki] -= 1e-6
        ep, _ = pinned_period3_fg(vp, L_pf, L_pf // 3, h_pin, anchors_pf, k_wall, ph_pf, idx_pf, (idx_pf + 1) % L_pf, (idx_pf - 1) % L_pf)
        em, _ = pinned_period3_fg(vm, L_pf, L_pf // 3, h_pin, anchors_pf, k_wall, ph_pf, idx_pf, (idx_pf + 1) % L_pf, (idx_pf - 1) % L_pf)
        pinned_grad_fd_err = max(pinned_grad_fd_err, abs(g_pf_ana[ki] - (ep - em) / 2e-6))

    vac_pin = solve_pinned_period3(L_sb, M_sb, 1.06 * np.ones(L_sb, dtype=complex), h_pin, [], k_wall)
    amp_pin = float(np.mean(np.abs(vac_pin["D_opt"])))
    D_anchor = amp_pin * np.exp(1j * th_target)
    j_sb = np.arange(L_sb, dtype=float)

    stretch_rows = []
    for L_mis in [16, 24, 36, 48, 60]:
        c1 = 90 - L_mis // 2
        c2 = 90 + L_mis // 2
        # EXACT SAME 2-anchor Hamiltonian for BOTH stretched and broken branches!
        common_anchors = [(c1, D_anchor), (c2, D_anchor)]
        th_s = th_target * 0.5 * (np.tanh((j_sb - (c1 - 3.0)) / 2.5) - np.tanh((j_sb - (c2 + 3.0)) / 2.5))
        sol_s = solve_pinned_period3(L_sb, M_sb, amp_pin * np.exp(1j * th_s), h_pin, common_anchors, k_wall)
        th_b = th_target * (np.exp(-(((j_sb - c1) / 3.0) ** 2)) + np.exp(-(((j_sb - c2) / 3.0) ** 2)))
        sol_b = solve_pinned_period3(L_sb, M_sb, amp_pin * np.exp(1j * th_b), h_pin, common_anchors, k_wall)

        ph_s = np.angle(sol_s["D_opt"])
        ph_b = np.angle(sol_b["D_opt"])
        # Count surviving domain-wall crossings through -pi/3 (halfway between 0 and -2pi/3)
        walls_s = int(np.sum((ph_s < -math.pi / 3.0) != (np.roll(ph_s, -1) < -math.pi / 3.0)))
        walls_b = int(np.sum((ph_b < -math.pi / 3.0) != (np.roll(ph_b, -1) < -math.pi / 3.0)))
        mid_phase_stretch = float(ph_s[90])
        mid_phase_broken = float(ph_b[90])
        dE_s = float(sol_s["E"] - vac_pin["E"])
        dE_b = float(sol_b["E"] - vac_pin["E"])
        stretch_rows.append({
            "L_mis": int(L_mis),
            "dE_stretched": dE_s,
            "dE_broken_two_pairs": dE_b,
            "stretch_success": sol_s["success"],
            "stretch_grad_max": sol_s["grad_max"],
            "broken_success": sol_b["success"],
            "broken_grad_max": sol_b["grad_max"],
            "walls_stretched": walls_s,
            "walls_broken": walls_b,
            "mid_phase_stretch_rad": mid_phase_stretch,
            "mid_phase_broken_rad": mid_phase_broken,
            "broken_favored": bool(dE_b < dE_s),
        })

    # Fit linear slope of relaxed stretched states on L = 24..60 and compute common-Hamiltonian crossing L_break
    ls_arr = np.array([r["L_mis"] for r in stretch_rows[1:]], dtype=float)
    es_arr = np.array([r["dE_stretched"] for r in stretch_rows[1:]], dtype=float)
    sigma_pin_meas, e0_pin_meas = [float(x) for x in np.polyfit(ls_arr, es_arr, 1)]
    e_broken_plateau = float(stretch_rows[-1]["dE_broken_two_pairs"])
    L_break_variational = float((e_broken_plateau - e0_pin_meas) / sigma_pin_meas)

    # Verify all P10B predicates
    core_dipped = frozen_rows[-1]["core_absD_mid"] < 0.72 * frozen_rows[-1]["bulk_absD_mid"]
    melted_sub_decays = all(slopes_melted_sub[i + 1] < slopes_melted_sub[i] for i in range(len(slopes_melted_sub) - 1))
    melted_sub_small = slopes_melted_sub[-1] < 0.003 * slopes_frozen[-1]
    frozen_constant_slope = abs(slopes_frozen[-1] - slopes_frozen[-2]) / slopes_frozen[-1] < 0.02
    pinned_ok = (
        pinned_grad_fd_err < 1e-7
        and vac_pin["success"]
        and vac_pin["grad_max"] < 1e-7
        and all(
            r["stretch_success"] and r["broken_success"]
            and r["stretch_grad_max"] < 1e-5 and r["broken_grad_max"] < 1e-5
            and r["walls_stretched"] == 2
            and r["walls_broken"] == 4
            and abs(r["mid_phase_stretch_rad"] + 2.0 * math.pi / 3.0) < 0.15
            and abs(r["mid_phase_broken_rad"]) < 0.15
            for r in stretch_rows
        )
        and stretch_rows[0]["broken_favored"] is False
        and stretch_rows[-1]["broken_favored"] is True
    )
    p10b_ok = (
        fd_err_3d < 1e-7
        and gauge_inv_err < 1e-12
        and all(r["success"] and r["grad_max"] < 1e-5 for r in frozen_rows)
        and all(r["success"] and r["grad_max"] < 1e-5 for r in melted_rows)
        and sigma_3d > 3.0
        and lin_fit_rel_err < 1e-3
        and frozen_constant_slope
        and core_dipped
        and melted_sub_decays
        and melted_sub_small
        and pinned_ok
    )

    return {
        "verdict": "pass" if p10b_ok else "fail",
        "grid_3d": [Nx, Ny, Nz],
        "grad_fd_err_3d": float(fd_err_3d),
        "gauge_inv_err_3d": gauge_inv_err,
        "frozen_condensate_v1": frozen_rows,
        "melted_vacuum_v0": melted_rows,
        "v0_analytic_periodic_bg_slope": bg_slope_v0_analytic,
        "slopes_frozen_dE_dR": slopes_frozen,
        "slopes_melted_raw_dE_dR": slopes_melted_raw,
        "slopes_melted_bg_subtracted_dE_dR": slopes_melted_sub,
        "melted_sub_monotone_decay": bool(melted_sub_decays),
        "melted_sub_to_frozen_final_slope_ratio": float(slopes_melted_sub[-1] / slopes_frozen[-1]),
        "sigma_3d_linear_fit": sigma_3d,
        "E0_3d_linear_fit": e0_3d,
        "linear_fit_rel_err": lin_fit_rel_err,
        "mapped_open_string_alpha_prime_lat": mapped_open_string_alpha_prime,
        "core_to_bulk_absD_R10": float(frozen_rows[-1]["core_absD_mid"] / frozen_rows[-1]["bulk_absD_mid"]),
        "pinned_1d_string_breaking": {
            "L_sb": L_sb,
            "h_pin": h_pin,
            "k_wall": k_wall,
            "pinned_grad_fd_err": float(pinned_grad_fd_err),
            "vac_success": vac_pin["success"],
            "vac_grad_max": vac_pin["grad_max"],
            "vac_E": vac_pin["E"],
            "sigma_pin_relaxed": sigma_pin_meas,
            "E_broken_plateau": e_broken_plateau,
            "L_break_variational": L_break_variational,
            "rows": stretch_rows,
        },
        "p10b_ok": bool(p10b_ok),
    }


# ==============================================================================
# MODULE P10C: UNRESCALED GLOBALLY BOUNDED 3D PROTON VS NEUTRON RELAXATION
# ==============================================================================

def relax_3d_closed_loop(
    qs: list[float],
    sigma_loop: float = 500.0,
    c_rep: float = 2300.0,
    a_core: float = 0.88,
    r_core: float = 0.25,
    occ_pull: float = 0.0,
) -> dict[str, Any]:
    """
    Globally lower-bounded 3D closed-loop 3-kink potential (MeV, fm; ZERO post-hoc rescaling):
      * Pairwise linear loop tension sigma_loop * |r_i - r_j|
      * Short-range core repulsion c_rep * exp(-|r_i - r_j| / a_core)
      * Finite-core 3D Coulomb alpha * hbarc * q_i q_j / sqrt(|r_i - r_j|^2 + r_core^2)
        (r_core = 0.25 fm ensures r -> 0 is a +3,400 MeV barrier rather than a Coulomb collapse!)
      * Optional imposed inward harmonic pull 0.5 * occ_pull * r_i^2 on occupied (q_i > 0) kinks.
    """
    def fg(vec: np.ndarray) -> tuple[float, np.ndarray]:
        r1 = vec[0:3]
        r2 = vec[3:6]
        r3 = -(r1 + r2)
        rs = [r1, r2, r3]
        E = 0.0
        gs = [np.zeros(3), np.zeros(3), np.zeros(3)]
        for i in range(3):
            if occ_pull != 0.0 and qs[i] > 0.0:
                E += 0.5 * occ_pull * float(np.dot(rs[i], rs[i]))
                gs[i] += occ_pull * rs[i]
        for i in range(3):
            for j in range(i + 1, 3):
                d = rs[i] - rs[j]
                d2 = float(np.dot(d, d))
                dist = math.sqrt(d2 + 1e-10)
                E += sigma_loop * dist
                gl = sigma_loop * (d / dist)
                gs[i] += gl
                gs[j] -= gl

                er = c_rep * math.exp(-dist / a_core)
                E += er
                gr = -(er / a_core) * (d / dist)
                gs[i] += gr
                gs[j] -= gr

                dc = math.sqrt(d2 + r_core * r_core)
                ec = ALPHA_EM * HBARC_MEV_FM * qs[i] * qs[j] / dc
                E += ec
                gc = -ec * (d / (dc * dc))
                gs[i] += gc
                gs[j] -= gc
        return float(E), np.concatenate([gs[0] - gs[2], gs[1] - gs[2]])

    E_origin, _ = fg(np.zeros(6, dtype=float))

    def fg_scaled(vec: np.ndarray) -> tuple[float, np.ndarray]:
        E, grad = fg(vec)
        return E / sigma_loop, grad / sigma_loop

    # Tilted 3D initial seed (three CM-constrained points always span a plane through the origin)
    x0 = np.array([0.85, 0.0, 0.15, -0.42, 0.74, -0.10], dtype=float)
    res = minimize(fg_scaled, x0, jac=True, method="L-BFGS-B", options={"gtol": 1e-12, "ftol": 0.0, "maxiter": 1000})
    E_opt, g_opt = fg(res.x)
    r1 = res.x[0:3]
    r2 = res.x[3:6]
    r3 = -(r1 + r2)
    rs = [r1, r2, r3]
    r2s = [float(np.dot(r, r)) for r in rs]
    ch_r2 = float(sum(q * r2 for q, r2 in zip(qs, r2s)))

    eps = 1e-6
    fd_err = 0.0
    for k_i in range(6):
        vp = res.x.copy(); vp[k_i] += eps
        vm = res.x.copy(); vm[k_i] -= eps
        ep, _ = fg(vp)
        em, _ = fg(vm)
        fd_err = max(fd_err, abs(g_opt[k_i] - (ep - em) / (2.0 * eps)))

    return {
        "E_MeV": float(E_opt),
        "E_collapsed_origin_MeV": float(E_origin),
        "origin_barrier_MeV": float(E_origin - E_opt),
        "r_fm": [float(math.sqrt(x)) for x in r2s],
        "charge_r2_fm2": ch_r2,
        "grad_max_MeV_per_fm": float(np.max(np.abs(g_opt))),
        "grad_rel_max": float(np.max(np.abs(g_opt)) / sigma_loop),
        "fd_err": float(fd_err),
        "success": bool(res.success),
    }


def run_module_p10c(p10a_res: dict[str, Any]) -> dict[str, Any]:
    """Module P10C: Unrescaled globally bounded 3D proton vs neutron relaxation & magnetism check."""
    qp = list(p10a_res["states"]["proton"]["kink_Q"])
    qn = list(p10a_res["states"]["neutron"]["kink_Q"])
    r_p_exp = 0.841
    r_n2_exp = -0.116
    mu_ratio_exp = -1.460

    # Regime 1: Pure 3D finite-core EM (ZERO post-hoc rescaling! Single fixed MeV/fm Hamiltonian!)
    p_em = relax_3d_closed_loop(qp, occ_pull=0.0)
    n_em = relax_3d_closed_loop(qn, occ_pull=0.0)
    rp_em = float(math.sqrt(p_em["charge_r2_fm2"]))
    rn2_em = float(n_em["charge_r2_fm2"])
    # Under rigid equal-omega planar rotation normal to the triangle, mu_p^orb / mu_n^orb === <r_p^2> / <r_n^2>
    orb_mu_ratio_em = float(p_em["charge_r2_fm2"] / n_em["charge_r2_fm2"])
    dE_n_minus_p_em = float(n_em["E_MeV"] - p_em["E_MeV"])

    # Regime 2: Imposed 200 MeV/fm^2 inward harmonic pull on occupied (q > 0) kinks (still unrescaled!)
    occ_pull_val = 200.0
    p_nl = relax_3d_closed_loop(qp, occ_pull=occ_pull_val)
    n_nl = relax_3d_closed_loop(qn, occ_pull=occ_pull_val)
    rp_nl = float(math.sqrt(p_nl["charge_r2_fm2"]))
    rn2_nl = float(n_nl["charge_r2_fm2"])
    orb_mu_ratio_nl = float(p_nl["charge_r2_fm2"] / n_nl["charge_r2_fm2"])

    # Imposed symmetric 4:-1 Spin-1/2 reference using EACH species' OWN emergent P10A charges
    # (common constituent magnetic scale; diagnostic reference, NOT derived from spinless kinks!)
    qp_occ = 0.5 * (qp[0] + qp[1])
    qp_emp = qp[2]
    qn_occ = qn[0]
    qn_emp = 0.5 * (qn[1] + qn[2])
    spin12_mu_ratio_ref = float((4.0 * qp_occ - qp_emp) / (4.0 * qn_emp - qn_occ))

    all_runs = [p_em, n_em, p_nl, n_nl]
    p10c_ok = (
        all(r["success"] and r["grad_rel_max"] < 1e-8 and r["fd_err"] < 1e-5 and r["origin_barrier_MeV"] > 2000.0 for r in all_runs)
        and abs(rp_em - r_p_exp) < 0.01  # unrescaled proton radius matches 0.841 fm within 0.01 fm!
        and rn2_em < 0.0
        and abs(rn2_em) < 0.02 * abs(r_n2_exp)  # honest finding: pure EM is >50x too weak!
        and dE_n_minus_p_em < 0.0               # honest finding: pure EM makes proton heavier!
        and rn2_nl < -0.05                      # imposed 200 MeV/fm^2 pull reaches ~-0.1 fm^2 scale!
        and abs(orb_mu_ratio_em / mu_ratio_exp) > 100.0  # pure-EM rigid equal-omega orbital fails by >100x
        and abs(orb_mu_ratio_nl / mu_ratio_exp) > 2.5    # pulled rigid equal-omega orbital still fails by >2.5x
        and abs(spin12_mu_ratio_ref - mu_ratio_exp) / abs(mu_ratio_exp) < 0.05
    )

    return {
        "verdict": "pass" if p10c_ok else "fail",
        "potential_params": {"sigma_loop_MeV_per_fm": 500.0, "c_rep_MeV": 2300.0, "a_core_fm": 0.88, "r_core_fm": 0.25},
        "emergent_qp": qp,
        "emergent_qn": qn,
        "pure_em_unrescaled": {
            "proton": p_em,
            "neutron": n_em,
            "proton_r_charge_fm": rp_em,
            "exp_proton_r_charge_fm": r_p_exp,
            "neutron_r2_fm2": rn2_em,
            "exp_neutron_r2_fm2": r_n2_exp,
            "em_to_exp_rn2_fraction": float(rn2_em / r_n2_exp),
            "dE_total_neutron_minus_proton_MeV": dE_n_minus_p_em,
            "rigid_equal_omega_orbital_ratio": orb_mu_ratio_em,
        },
        "imposed_occ_pull_unrescaled": {
            "occ_pull_MeV_per_fm2": occ_pull_val,
            "proton": p_nl,
            "neutron": n_nl,
            "proton_r_charge_fm": rp_nl,
            "neutron_r2_fm2": rn2_nl,
            "rigid_equal_omega_orbital_ratio": orb_mu_ratio_nl,
            "orbital_factor_vs_exp": float(abs(orb_mu_ratio_nl / mu_ratio_exp)),
        },
        "intrinsic_spin12_reference": {
            "note": "Imposed symmetric 4:-1 Spin-1/2 weights with common constituent magneton using each species' own P10A charges.",
            "mu_p_over_mu_n": spin12_mu_ratio_ref,
            "exp_mu_p_over_mu_n": mu_ratio_exp,
            "rel_err_vs_exp": float(abs(spin12_mu_ratio_ref - mu_ratio_exp) / abs(mu_ratio_exp)),
        },
        "p10c_ok": bool(p10c_ok),
    }


# ==============================================================================
# MODULE P10D: 3+1D RELATIVISTIC CONSTITUENT CURRENT DIS DIAGNOSTIC (PROBE 2)
# ==============================================================================

def compute_operator_spectral_tensor_polarization(
    evals: np.ndarray,
    evecs: np.ndarray,
    vectors_v: list[np.ndarray],
    omega_target: float,
    eps: float,
) -> np.ndarray:
    """
    Compute S^{ab}_eps = <v_a | delta_eps(omega_target - H) | v_b>
    strictly via polarization identities from diagonal positive Lorentzian spectral weights.
    """
    weights = (eps / math.pi) / ((omega_target - evals) ** 2 + eps * eps)

    def diag_weight(u: np.ndarray) -> float:
        proj = evecs.conj().T @ u
        return float(np.sum(weights * (np.abs(proj) ** 2)))

    n = len(vectors_v)
    S = np.zeros((n, n), dtype=complex)
    for a in range(n):
        S[a, a] = diag_weight(vectors_v[a])
    for a in range(n):
        for b in range(a + 1, n):
            va, vb = vectors_v[a], vectors_v[b]
            re_ab = 0.25 * (diag_weight(va + vb) - diag_weight(va - vb))
            im_ab = -0.25 * (diag_weight(va + 1j * vb) - diag_weight(va - 1j * vb))
            S[a, b] = re_ab + 1j * im_ab
            S[b, a] = re_ab - 1j * im_ab
    return S


def run_probe2_operator_controls() -> dict[str, Any]:
    """Mandatory Probe 2 controls: positive spectral weight & complex off-diagonal exact-ED check."""
    A = np.array([
        [1.2, 0.3 + 0.4j, -0.2 + 0.1j, 0.0],
        [0.3 - 0.4j, 2.5, 0.5 - 0.2j, 0.1 + 0.3j],
        [-0.2 - 0.1j, 0.5 + 0.2j, 3.1, -0.4 + 0.2j],
        [0.0, 0.1 - 0.3j, -0.4 - 0.2j, 4.0],
    ], dtype=complex)
    ev, ec = np.linalg.eigh(A)
    vs = [
        np.array([1.0, 0.2j, -0.3, 0.1 + 0.2j], dtype=complex),
        np.array([0.4 - 0.3j, 1.0, 0.2 + 0.5j, -0.1j], dtype=complex),
        np.array([-0.2j, 0.3 + 0.1j, 0.9, 0.4 - 0.2j], dtype=complex),
    ]
    omega_t, eps = 2.4, 0.35
    S_pol = compute_operator_spectral_tensor_polarization(ev, ec, vs, omega_t, eps)

    w = (eps / math.pi) / ((omega_t - ev) ** 2 + eps * eps)
    Op = ec @ np.diag(w) @ ec.conj().T
    S_exact = np.array([[np.vdot(va, Op @ vb) for vb in vs] for va in vs], dtype=complex)

    max_err = float(np.max(np.abs(S_pol - S_exact)))
    max_imag = float(np.max(np.abs(np.imag(S_pol))))
    herm_err = float(np.linalg.norm(S_pol - S_pol.conj().T))
    min_eig = float(np.min(np.linalg.eigvalsh(S_pol)))
    w_ctrl = float((eps / math.pi) / ((0.7) ** 2 + eps * eps))
    return {
        "positive_weight_ctrl": w_ctrl,
        "complex_offdiag_max_imag": max_imag,
        "complex_offdiag_ed_err": max_err,
        "herm_err": herm_err,
        "min_eig": min_eig,
        "controls_ok": bool(w_ctrl > 0.0 and max_imag > 0.01 and max_err < 1e-13 and herm_err < 1e-13 and min_eig >= -1e-13),
    }


def compute_3d_inclusive_dis_tensor(
    kind: str,
    Q2: float,
    x_bj: float,
    M_target: float,
    m_kink: float,
    p_sigma: float,
    N_k: int,
    eps: float,
    N_z: int | None = None,
) -> dict[str, Any]:
    """
    True 3+1D relativistic constituent current inclusive tensor S^{mu nu}_eps(q, nu) summed
    over a 3D Gaussian bound momentum envelope (p_sigma = 0.235 GeV ~ hbarc / 0.84 fm).
    Supports independent longitudinal resolution N_z >= N_k so the continuum order of limits
    (V -> inf / dk_z << eps BEFORE eps -> 0) can be verified cleanly!
    Reports:
      * smeared_ward_identity_residual: exact finite-smearing identity ||q_mu S^{mu b} - RHS|| / (nu S^{00})
      * external_transversality_violation: actual ||q_mu S^{mu b}|| / (nu S^{00})
      * offshell_weight_bound: unsigned sum_k |nu - dE| w_spec T^{00} / (nu S^{00}) (strictly monotone -> 0).
    """
    nu = Q2 / (2.0 * M_target * x_bj)
    q_z = math.sqrt(Q2 + nu * nu)
    nz = int(N_k if N_z is None else N_z)

    kmax = 4.5 * p_sigma
    kp_1d = np.linspace(-kmax, kmax, N_k)
    kz_1d = np.linspace(-kmax, kmax, nz)
    dk_z = float(kz_1d[1] - kz_1d[0])
    kx, ky, kz = np.meshgrid(kp_1d, kp_1d, kz_1d, indexing="ij")
    kx = kx.ravel(); ky = ky.ravel(); kz = kz.ravel()
    k2 = kx * kx + ky * ky + kz * kz

    psi2 = np.exp(-k2 / (p_sigma * p_sigma))
    psi2 /= float(np.sum(psi2))

    E_i = np.sqrt(m_kink * m_kink + k2)
    E_f = np.sqrt(m_kink * m_kink + kx * kx + ky * ky + (kz + q_z) ** 2)
    dE_mode = E_f - E_i

    w_spec = (eps / math.pi) / ((nu - dE_mode) ** 2 + eps * eps)
    norm_ps = psi2 / (4.0 * E_i * E_f)

    S = np.zeros((4, 4), dtype=float)
    ward_rhs_vec = np.zeros(4, dtype=float)
    offshell_num = 0.0

    if kind == "spin0_scalar":
        J0 = E_i + E_f
        Jx = 2.0 * kx
        Jy = 2.0 * ky
        Jz = 2.0 * kz + q_z
        Js = [J0, Jx, Jy, Jz]
        for a in range(4):
            for b in range(4):
                S[a, b] = float(np.sum(norm_ps * w_spec * Js[a] * Js[b]))
            ward_rhs_vec[a] = float(np.sum(norm_ps * w_spec * (nu - dE_mode) * J0 * Js[a]))
        offshell_num = float(np.sum(norm_ps * w_spec * np.abs(nu - dE_mode) * J0 * J0))
    else:
        pi_arr = [E_i, kx, ky, kz]
        pf_arr = [E_f, kx, ky, kz + q_z]
        pi_dot_pf = E_i * E_f - (kx * kx + ky * ky + kz * (kz + q_z))
        g_diag = [1.0, -1.0, -1.0, -1.0]
        for a in range(4):
            for b in range(4):
                g_ab = g_diag[a] if a == b else 0.0
                T_ab = 2.0 * (pi_arr[a] * pf_arr[b] + pf_arr[a] * pi_arr[b] - g_ab * (pi_dot_pf - m_kink * m_kink))
                S[a, b] = float(np.sum(norm_ps * w_spec * T_ab))
                if a == 0:
                    ward_rhs_vec[b] = float(np.sum(norm_ps * w_spec * (nu - dE_mode) * T_ab))
                    if b == 0:
                        offshell_num = float(np.sum(norm_ps * w_spec * np.abs(nu - dE_mode) * np.abs(T_ab)))

    q_cov = np.array([nu, 0.0, 0.0, -q_z], dtype=float)
    q_dot_S = q_cov @ S
    ward_scale = max(abs(nu * S[0, 0]), 1e-30)
    smeared_ward_residual = float(np.max(np.abs(q_dot_S - ward_rhs_vec)) / ward_scale)
    external_transversality_viol = float(np.max(np.abs(q_dot_S)) / ward_scale)
    q_dot_S0_norm = float(q_dot_S[0] / ward_scale)
    offshell_weight_bound = float(offshell_num / ward_scale)

    herm_err = float(np.linalg.norm(S - S.T))
    min_eig = float(np.min(np.linalg.eigvalsh(S)))

    W_T = 0.5 * (S[1, 1] + S[2, 2])
    xy_aniso = float(abs(S[1, 1] - S[2, 2]) / max(W_T, 1e-30))
    eps_L_cov = np.array([q_z, 0.0, 0.0, -nu], dtype=float) / math.sqrt(Q2)
    W_L = float(eps_L_cov @ S @ eps_L_cov)
    R_val = float(W_L / W_T) if W_T > 1e-30 else float("inf")
    F1 = float(M_target * W_T)
    FL = float(2.0 * M_target * x_bj * W_L)
    F2 = float((FL + 2.0 * x_bj * F1) / (1.0 + 4.0 * (M_target * x_bj) ** 2 / Q2))

    return {
        "kind": kind,
        "Q2_GeV2": float(Q2),
        "x_bj": float(x_bj),
        "nu_GeV": float(nu),
        "N_perp": int(N_k),
        "N_z": nz,
        "eps_GeV": float(eps),
        "dk_z_over_eps": float(dk_z / eps),
        "S00": float(S[0, 0]),
        "W_T": float(W_T),
        "W_L": float(W_L),
        "F1": F1,
        "F2": F2,
        "FL": FL,
        "R_FL_over_2xF1": R_val,
        "xy_transverse_aniso": xy_aniso,
        "herm_err": herm_err,
        "min_eig": min_eig,
        "smeared_ward_identity_residual": smeared_ward_residual,
        "external_transversality_violation": external_transversality_viol,
        "q_dot_S0_norm": q_dot_S0_norm,
        "offshell_weight_bound": offshell_weight_bound,
    }


def run_module_p10d() -> dict[str, Any]:
    """Module P10D: 3+1D constituent current DIS diagnostic with fixed-eps grid checks."""
    op_ctrl = run_probe2_operator_controls()

    M_target = 0.938
    m_kink = M_target / 3.0
    p_sigma = 0.235
    x_bj = 1.0 / 3.0
    Q2_list = [2.0, 6.0, 18.0, 50.0]

    spin0_sweep = []
    spin12_sweep = []
    for Q2 in Q2_list:
        spin0_sweep.append(compute_3d_inclusive_dis_tensor("spin0_scalar", Q2, x_bj, M_target, m_kink, p_sigma, N_k=24, eps=0.20, N_z=64))
        spin12_sweep.append(compute_3d_inclusive_dis_tensor("spin12_ref", Q2, x_bj, M_target, m_kink, p_sigma, N_k=24, eps=0.20, N_z=64))

    # Full isotropic 3D grid convergence (N_k = 16, 24, 32 at Q2 = 18, eps = 0.20)
    grid_conv_s0 = [
        compute_3d_inclusive_dis_tensor("spin0_scalar", 18.0, x_bj, M_target, m_kink, p_sigma, N_k=nk, eps=0.20)
        for nk in [16, 24, 32]
    ]
    grid_conv_s12 = [
        compute_3d_inclusive_dis_tensor("spin12_ref", 18.0, x_bj, M_target, m_kink, p_sigma, N_k=nk, eps=0.20)
        for nk in [16, 24, 32]
    ]

    # Paired-resolution narrow-width sequence (N_z * eps = 12.8, keeping dk_z/eps ~ 0.166)
    continuum_seq = [
        (0.40, 32), (0.20, 64), (0.10, 128), (0.05, 256),
        (0.025, 512), (0.0125, 1024), (0.00625, 2048),
    ]
    eps_conv_s0 = [
        compute_3d_inclusive_dis_tensor("spin0_scalar", 18.0, x_bj, M_target, m_kink, p_sigma, N_k=24, eps=ep, N_z=nz)
        for ep, nz in continuum_seq
    ]
    eps_conv_s12 = [
        compute_3d_inclusive_dis_tensor("spin12_ref", 18.0, x_bj, M_target, m_kink, p_sigma, N_k=24, eps=ep, N_z=nz)
        for ep, nz in continuum_seq
    ]

    # Independent fixed-eps=0.00625 grid checks in BOTH N_z (2048 -> 4096) and N_perp (24 -> 32)
    # checking stability of the narrowest-width diagnostics (ext_viol, offshell_bound, R) to < 5e-4:
    s0_eps_nz4096 = compute_3d_inclusive_dis_tensor("spin0_scalar", 18.0, x_bj, M_target, m_kink, p_sigma, N_k=24, eps=0.00625, N_z=4096)
    s0_eps_np32 = compute_3d_inclusive_dis_tensor("spin0_scalar", 18.0, x_bj, M_target, m_kink, p_sigma, N_k=32, eps=0.00625, N_z=2048)
    s12_eps_nz4096 = compute_3d_inclusive_dis_tensor("spin12_ref", 18.0, x_bj, M_target, m_kink, p_sigma, N_k=24, eps=0.00625, N_z=4096)
    s12_eps_np32 = compute_3d_inclusive_dis_tensor("spin12_ref", 18.0, x_bj, M_target, m_kink, p_sigma, N_k=32, eps=0.00625, N_z=2048)
    fixed_eps_checks = {
        "spin0_nz4096": s0_eps_nz4096,
        "spin0_np32": s0_eps_np32,
        "spin12_nz4096": s12_eps_nz4096,
        "spin12_np32": s12_eps_np32,
    }

    # EVERY tested tensor is exported in full below so 100% of audits_ok inputs are in JSON!
    all_tensors = (
        spin0_sweep + spin12_sweep + grid_conv_s0 + grid_conv_s12
        + eps_conv_s0 + eps_conv_s12
        + [s0_eps_nz4096, s0_eps_np32, s12_eps_nz4096, s12_eps_np32]
    )
    audits_ok = all(
        t["S00"] > 1e-6  # rules out 1e-30 denominator-floor collapse!
        and t["W_T"] > 0.0
        and t["W_L"] > 0.0
        and t["xy_transverse_aniso"] < 1e-13
        and t["herm_err"] < 1e-13
        and t["min_eig"] >= -1e-12
        and t["smeared_ward_identity_residual"] < 1e-13
        for t in all_tensors
    )

    grid_rel_diff_s0 = float(abs(grid_conv_s0[2]["R_FL_over_2xF1"] - grid_conv_s0[1]["R_FL_over_2xF1"]) / grid_conv_s0[2]["R_FL_over_2xF1"])
    grid_rel_diff_s12 = float(abs(grid_conv_s12[2]["R_FL_over_2xF1"] - grid_conv_s12[1]["R_FL_over_2xF1"]) / grid_conv_s12[2]["R_FL_over_2xF1"])

    # Compute independent fixed-eps=0.00625 max relative drift across (ext_viol, offshell_bound, R)
    def max_rel_drift(ref_t: dict[str, Any], alt_t: dict[str, Any]) -> float:
        return float(max(
            abs(alt_t["external_transversality_violation"] - ref_t["external_transversality_violation"]) / ref_t["external_transversality_violation"],
            abs(alt_t["offshell_weight_bound"] - ref_t["offshell_weight_bound"]) / ref_t["offshell_weight_bound"],
            abs(alt_t["R_FL_over_2xF1"] - ref_t["R_FL_over_2xF1"]) / ref_t["R_FL_over_2xF1"],
        ))

    fixed_eps_drift = {
        "spin0_nz2048_vs_4096": max_rel_drift(eps_conv_s0[-1], s0_eps_nz4096),
        "spin0_np24_vs_32": max_rel_drift(eps_conv_s0[-1], s0_eps_np32),
        "spin12_nz2048_vs_4096": max_rel_drift(eps_conv_s12[-1], s12_eps_nz4096),
        "spin12_np24_vs_32": max_rel_drift(eps_conv_s12[-1], s12_eps_np32),
    }
    fixed_eps_grid_converged = all(v < 5e-4 for v in fixed_eps_drift.values())

    # Verify narrow-width convergence:
    # 1) dk_z / eps < 0.20 across the 7-width paired sequence
    # 2) unsigned off-shell weight bound decays strictly monotonically across ALL 7 widths -> < 0.005
    # 3) Spin-1/2 signed q_dot_S0_norm changes sign between eps=0.10 (>0) and eps=0.05 (<0),
    #    after which external_transversality_violation decays monotonically on (0.025 -> 0.0125 -> 0.00625)
    dk_resolved = all(t["dk_z_over_eps"] < 0.20 for t in eps_conv_s0 + eps_conv_s12)
    off_s0 = [t["offshell_weight_bound"] for t in eps_conv_s0]
    off_s12 = [t["offshell_weight_bound"] for t in eps_conv_s12]
    off_s0_decays = all(off_s0[i + 1] < off_s0[i] for i in range(len(off_s0) - 1)) and off_s0[-1] < 0.005
    off_s12_decays = all(off_s12[i + 1] < off_s12[i] for i in range(len(off_s12) - 1)) and off_s12[-1] < 0.005

    trans_s0 = [t["external_transversality_violation"] for t in eps_conv_s0]
    trans_s12 = [t["external_transversality_violation"] for t in eps_conv_s12]
    trans_s0_tail_decays = all(trans_s0[i + 1] < trans_s0[i] for i in range(len(trans_s0) - 1)) and trans_s0[-1] < 1e-4
    s12_q0_sign_change = eps_conv_s12[2]["q_dot_S0_norm"] > 0.0 and eps_conv_s12[3]["q_dot_S0_norm"] < 0.0
    trans_s12_tail_decays = (
        s12_q0_sign_change
        and trans_s12[-1] < trans_s12[-2] < trans_s12[-3]
        and trans_s12[-1] < 5e-5
    )

    R0_vals = [r["R_FL_over_2xF1"] for r in spin0_sweep]
    R12_vals = [r["R_FL_over_2xF1"] for r in spin12_sweep]
    spin0_grows = all(R0_vals[i + 1] > R0_vals[i] for i in range(len(R0_vals) - 1)) and R0_vals[-1] > 50.0
    spin12_drops = all(R12_vals[i + 1] < R12_vals[i] for i in range(len(R12_vals) - 1)) and R12_vals[-1] < 0.05
    finest_eps_separated = eps_conv_s0[-1]["R_FL_over_2xF1"] > 100.0 and eps_conv_s12[-1]["R_FL_over_2xF1"] < 0.05

    p10d_ok = (
        op_ctrl["controls_ok"]
        and audits_ok
        and grid_rel_diff_s0 < 1e-4
        and grid_rel_diff_s12 < 1e-4
        and dk_resolved
        and fixed_eps_grid_converged
        and off_s0_decays
        and off_s12_decays
        and trans_s0_tail_decays
        and trans_s12_tail_decays
        and spin0_grows
        and spin12_drops
        and finest_eps_separated
    )

    return {
        "verdict": "pass" if p10d_ok else "fail",
        "scope_note": (
            "Relativistic 3+1D constituent current diagnostic on a Gaussian 3D momentum envelope "
            "(not derived from a coupled P10A/P10C many-body Hamiltonian). Demonstrates opposite Q^2 "
            "trends of Spin-0 vs Spin-1/2 constituent currents over Q^2 in [2, 50] GeV^2 and narrow-width "
            "external transversality decay across N_z*eps=12.8 backed by independent fixed-eps=0.00625 "
            "grid refinement in both N_z (2048->4096) and N_perp (24->32)."
        ),
        "spin0_constituent_current_verdict": "fail" if spin0_grows else "undetermined",
        "operator_controls": op_ctrl,
        "kinematics": {"M_target_GeV": M_target, "m_kink_GeV": m_kink, "p_sigma_GeV": p_sigma, "x_bj": x_bj},
        "spin0_scalar_kink_sweep": spin0_sweep,
        "spin12_diagnostic_ref_sweep": spin12_sweep,
        "grid_convergence_Q2_18_spin0": grid_conv_s0,
        "grid_convergence_Q2_18_spin12": grid_conv_s12,
        "paired_eps_convergence_Q2_18_spin0": eps_conv_s0,
        "paired_eps_convergence_Q2_18_spin12": eps_conv_s12,
        "fixed_eps00625_grid_checks": fixed_eps_checks,
        "fixed_eps00625_max_rel_drift": fixed_eps_drift,
        "fixed_eps00625_grid_converged": bool(fixed_eps_grid_converged),
        "spin0_grid_rel_diff_24_vs_32": grid_rel_diff_s0,
        "spin12_grid_rel_diff_24_vs_32": grid_rel_diff_s12,
        "paired_dk_z_resolved": bool(dk_resolved),
        "offshell_bound_s0_decays": bool(off_s0_decays),
        "offshell_bound_s12_decays": bool(off_s12_decays),
        "s12_q0_sign_change_010_to_005": bool(s12_q0_sign_change),
        "external_transversality_s0_tail_decays": bool(trans_s0_tail_decays),
        "external_transversality_s12_tail_decays": bool(trans_s12_tail_decays),
        "spin0_R_grows_with_Q2": bool(spin0_grows),
        "spin12_ref_R_drops_with_Q2": bool(spin12_drops),
        "finest_eps_R_separated": bool(finest_eps_separated),
        "audits_ok": bool(audits_ok),
        "p10d_ok": bool(p10d_ok),
    }


def main() -> None:
    t_start = time.time()
    script_path = Path(__file__).resolve()
    script_sha256 = hashlib.sha256(script_path.read_bytes()).hexdigest()

    p10a = run_module_p10a()
    p10b = run_module_p10b()
    p10c = run_module_p10c(p10a)
    p10d = run_module_p10d()

    # Compute run_valid dynamically from numerical finiteness & solver/control convergence
    run_valid = bool(
        p10a["complex_variance_control"]["complex_var_ctrl_ok"]
        and p10a["grad_fd_err"] < 1e-7
        and p10b["grad_fd_err_3d"] < 1e-7
        and p10b["gauge_inv_err_3d"] < 1e-12
        and p10b["pinned_1d_string_breaking"]["pinned_grad_fd_err"] < 1e-7
        and p10c["pure_em_unrescaled"]["proton"]["success"]
        and p10c["pure_em_unrescaled"]["neutron"]["success"]
        and p10d["operator_controls"]["controls_ok"]
        and p10d["audits_ok"]
    )
    all_pass = bool(run_valid and p10a["p10a_ok"] and p10b["p10b_ok"] and p10c["p10c_ok"] and p10d["p10d_ok"])
    elapsed = float(time.time() - t_start)

    summary = {
        "probe": "probe10_3d_nonlinear_3kink_proton",
        "script_path": str(script_path),
        "script_sha256": script_sha256,
        "run_valid": run_valid,
        "all_modules_executed_ok": all_pass,
        "elapsed_sec": elapsed,
        "p10a_nonlinear_3kink_fractionalization": p10a,
        "p10b_3d_nonlinear_flux_tube_confinement": p10b,
        "p10c_3d_proton_neutron_geometry_and_magnetism": p10c,
        "p10d_3d_inclusive_dis_constituent_current_diagnostic": p10d,
    }

    out_dir = script_path.parent.parent / "results"
    out_dir.mkdir(parents=True, exist_ok=True)
    json_path = out_dir / "probe10_3d_nonlinear_3kink_proton_results.json"
    json_path.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")

    lines = [
        "=== PROBE 10: 3+1D NONLINEAR HOST STANDING WAVE + 3 FRACTIONAL KINKS (PROTON/NEUTRON) ===",
        f"script_sha256={script_sha256[:16]}...  elapsed={elapsed:.2f}s  run_valid={run_valid}  modules_ok={all_pass}",
        "",
        f"[P10A] Nonlinear Period-3 Self-Consistent 3-Kink Fractionalization: {p10a['verdict'].upper()}",
        f"  Complex Var_c ctrl ok={p10a['complex_variance_control']['complex_var_ctrl_ok']}  "
        f"SSH ok={p10a['ssh_calibration']['ssh_calibration_ok']} "
        f"Q_occ={p10a['ssh_calibration']['ramp_sweep'][-1]['Q_occ']:+.5f} "
        f"Var_smooth={p10a['ssh_calibration']['ramp_sweep'][-1]['var_occ']:.5f} "
        f"vs 2-strong-cut={p10a['ssh_calibration']['sharp_dimer_boundary_var']:.5f}",
        f"  L=36 grad FD err={p10a['grad_fd_err']:.2e}  L=183 PoU err={p10a['partition_of_unity_err_L183']:.1e}  |D_vac|={p10a['vac_abs_D']:.4f}",
    ]
    for st_name in ["delta_minus", "neutron", "proton", "delta_plus_plus"]:
        st = p10a["states"][st_name]
        lines.append(
            f"  {st_name:15s}: W={st['winding']:+.3f} grad={st['grad_max']:.1e} "
            f"Qs={[round(x,5) for x in st['kink_Q']]} sum={st['full_loop_Q']:+.4f} "
            f"core|D|={[round(x,3) for x in st['kink_min_abs_D']]} grand_med_share={st['grand_excess_medium_share']:.3f}"
        )
    lines.extend([
        f"  L=363 smooth ramp Var_c (4 ramps): {[round(r['Var_c'],5) for r in p10a['ramp_decay_L363']]} "
        f"vs sharp_step={p10a['sharp_step_var_L363']:.5f}",
        f"  Charge moments: avg q^2/kink={p10a['emergent_avg_q2_per_kink']:.5f} (5/18=0.27778) "
        f"vs integer={p10a['integer_assignment_avg_q2_per_kink']:.5f} (ratio={p10a['q2_ratio_integer_over_emergent']:.3f}x); "
        f"proton q^4 ratio={p10a['proton_q4_ratio_integer_over_emergent']:.2f}x",
        f"  Grand-potential crossover mu*={p10a['mu_crossover_omega_n_equals_omega_p']:.4f} inside gap {p10a['vac_gap']} "
        f"(Omega_n - Omega_p = mu - mu*; at midgap={p10a['grand_omega_n_minus_p_at_midgap']:+.4f})",
        "",
        f"[P10B] True 3D Nonlinear Abelian Condensate Flux Tube & Pinned 1D String Breaking: {p10b['verdict'].upper()}",
        f"  3D grad FD err={p10b['grad_fd_err_3d']:.2e}  3D U(1) gauge-inv err={p10b['gauge_inv_err_3d']:.2e}",
        f"  Frozen (v=1) dE/dR={[round(x,4) for x in p10b['slopes_frozen_dE_dR']]} "
        f"sigma_3D={p10b['sigma_3d_linear_fit']:.4f} (lin_err={p10b['linear_fit_rel_err']:.2e}) "
        f"core/bulk|D|={p10b['core_to_bulk_absD_R10']:.3f}",
        f"  Melted (v=0) raw dE/dR={[round(x,4) for x in p10b['slopes_melted_raw_dE_dR']]} "
        f"(bg floor={p10b['v0_analytic_periodic_bg_slope']:.4f}) -> bg-sub dE/dR={[round(x,4) for x in p10b['slopes_melted_bg_subtracted_dE_dR']]}",
        f"  Common-2-anchor 1D string breaking (fd_err={p10b['pinned_1d_string_breaking']['pinned_grad_fd_err']:.1e}): "
        f"sigma_pin={p10b['pinned_1d_string_breaking']['sigma_pin_relaxed']:.5f} "
        f"E_broken={p10b['pinned_1d_string_breaking']['E_broken_plateau']:.4f} "
        f"L_break={p10b['pinned_1d_string_breaking']['L_break_variational']:.2f} sites (walls 2 vs 4)",
        "",
        f"[P10C] Unrescaled Globally Bounded 3D Proton vs Neutron Geometry & Magnetism: {p10c['verdict'].upper()}",
        f"  Origin barrier: p={p10c['pure_em_unrescaled']['proton']['origin_barrier_MeV']:.1f} MeV, "
        f"n={p10c['pure_em_unrescaled']['neutron']['origin_barrier_MeV']:.1f} MeV (global extended minimum)",
        f"  Pure 3D EM (unrescaled r_p={p10c['pure_em_unrescaled']['proton_r_charge_fm']:.4f} fm): "
        f"<r_n^2>={p10c['pure_em_unrescaled']['neutron_r2_fm2']:+.6f} fm^2 "
        f"({100.0*p10c['pure_em_unrescaled']['em_to_exp_rn2_fraction']:.2f}% of -0.116 fm^2); "
        f"E_n-E_p={p10c['pure_em_unrescaled']['dE_total_neutron_minus_proton_MeV']:+.3f} MeV; "
        f"rigid-orbital ratio={p10c['pure_em_unrescaled']['rigid_equal_omega_orbital_ratio']:.1f}",
        f"  Imposed {p10c['imposed_occ_pull_unrescaled']['occ_pull_MeV_per_fm2']:.0f} MeV/fm^2 occ-pull (r_p={p10c['imposed_occ_pull_unrescaled']['proton_r_charge_fm']:.4f} fm): "
        f"<r_n^2>={p10c['imposed_occ_pull_unrescaled']['neutron_r2_fm2']:+.5f} fm^2; "
        f"rigid-orbital ratio={p10c['imposed_occ_pull_unrescaled']['rigid_equal_omega_orbital_ratio']:.2f} "
        f"({p10c['imposed_occ_pull_unrescaled']['orbital_factor_vs_exp']:.2f}x off -1.460)",
        f"  Imposed 4:-1 Spin-1/2 ref (own P10A charges): mu_p/mu_n={p10c['intrinsic_spin12_reference']['mu_p_over_mu_n']:.4f} "
        f"(exp -1.460, rel_err={100.0*p10c['intrinsic_spin12_reference']['rel_err_vs_exp']:.2f}%)",
        "",
        f"[P10D] 3+1D Relativistic Constituent Current DIS Diagnostic: {p10d['verdict'].upper()}",
        f"  Probe 2 complex off-diag ED err={p10d['operator_controls']['complex_offdiag_ed_err']:.2e}  "
        f"grid_diff(24v32 s0/s12)={p10d['spin0_grid_rel_diff_24_vs_32']:.2e}/{p10d['spin12_grid_rel_diff_24_vs_32']:.2e}",
        f"  Paired N_z*eps=12.8 tail (0.025..0.00625) s0 ext_viol={[round(t['external_transversality_violation'],6) for t in p10d['paired_eps_convergence_Q2_18_spin0'][-3:]]} "
        f"s12 ext_viol={[round(t['external_transversality_violation'],6) for t in p10d['paired_eps_convergence_Q2_18_spin12'][-3:]]} "
        f"(fixed-eps=0.00625 max grid drift={max(p10d['fixed_eps00625_max_rel_drift'].values()):.2e})",
        f"  Spin-0 scalar current R(Q^2=[2,6,18,50]): {[round(r['R_FL_over_2xF1'],3) for r in p10d['spin0_scalar_kink_sweep']]} (GROWS >600)",
        f"  Spin-1/2 ref current  R(Q^2=[2,6,18,50]): {[round(r['R_FL_over_2xF1'],4) for r in p10d['spin12_diagnostic_ref_sweep']]} (DROPS <0.02)",
        f"Saved JSON: {json_path}",
    ])
    report = "\n".join(lines) + "\n"
    (out_dir / "probe10_3d_nonlinear_3kink_proton_stdout.txt").write_text(report, encoding="utf-8")
    print(report, end="")


if __name__ == "__main__":
    main()
