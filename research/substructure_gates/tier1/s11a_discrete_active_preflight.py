#!/usr/bin/env python3
"""Tier-1 Sprint 11A: Discrete 3-State Active Orbital & Projected-Hopping Preflight.

Zero Monte Carlo. Exact operator inequalities, conservative lower-rectangle
quadrature, exact 256-state (70-neutral) charged-fermion + U(1) dimer ED,
and exact 630-state (9-orbital x 70-neutral) fully entangled 2-site ED.

Gates:
  Gate 1: Independent verification of GPT Pro's Sprint 11 constant-hopping
          3-state orbital model (Active_Cluster & Core_Budget), including exact
          70-neutral dimer cross-check of D_b(d), open-block l^4 tilings,
          certified shallow-negative vacuum bracket, coherent outer shoulder,
          entanglement-allowing inverted core ceiling, and loose-bound slack.
  Gate 2: Analytic + exact-operator preflight of active-endpoint-projected
          hopping laws:
            - Model P2 (both endpoints active): w_ij = n_i n_j
            - Model P1 (mean endpoint active):  w_ij = (n_i + n_j) / 2
          Derives and verifies exact zero-inactive-virtual-pair lower bounds
          (eliminating the d_e >= 2,007 bandwidth wall), mass-inversion
          thresholds x_*, zero-doubler conditions (2 t_f < d_a < 4 t_f),
          Delta-independent coherent shoulder bounds L^(alpha)(x), clamped
          free-fermion band comparisons, and entanglement-allowing core
          ceilings across (d_e, d_a, beta, g, t_f, K).
  Gate 3: Exact 630-state fully entangled 2-site quantum dimer ED (9 orbital
          states x 70 Gauss-law-neutral charged fermion states + exact electric
          flux E = Q_0) comparing constant hopping, P2 (n_i n_j), and P1
          ((n_i+n_j)/2) without any product-state approximation.
"""

from __future__ import annotations

import json
import math
import os
import sys
import time
from pathlib import Path

os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"

import numpy as np
import scipy.linalg as la


# ---------------------------------------------------------------------------
# Reference constants (S9 / S10 / S11 conventions, unit pitch, hbar = 1)
# ---------------------------------------------------------------------------
R_TARGET = 400.0
D_TARGET = 8.0
M_REF_31_20 = 31.0 * (20.0 ** 3) / (64.0 * math.pi ** 2)
J_MAX_REF = 24.0 * M_REF_31_20 / ((R_TARGET * D_TARGET) ** 2)
CORE_U_CAP = 6.0 * M_REF_31_20 / (R_TARGET * (D_TARGET ** 2))
D_A_REF = 3.15


# ---------------------------------------------------------------------------
# Core analytic operator inequalities
# ---------------------------------------------------------------------------
def f_ferm(d: float, t_f: float = 1.0) -> float:
    """Exact on-site concavity lower-bound magnitude 2*(sqrt(d^2 + 4 t_f^2) - d)."""
    if d < 0.0:
        raise ValueError(f"Expected d >= 0, got {d}")
    if t_f == 0.0:
        return 0.0
    t2 = 4.0 * (t_f ** 2)
    return 2.0 * t2 / (math.sqrt(d * d + t2) + d)


def c_gauge(beta: float) -> float:
    """Exact electric-uncertainty plaquette bound C_g(beta) per site."""
    return 6.0 * beta - 12.0 * beta / (1.0 + math.sqrt(1.0 + 24.0 * beta * beta))


def d_block_pair(d: float, beta: float, n_sites: int = 16, n_links: int = 32,
                 t_f: float = 1.0) -> float:
    """Exact 2-state 0/1-pair variational gain per site on a triangle-free block."""
    if t_f == 0.0:
        return 0.0
    delta = 2.0 * d + 0.5 / beta
    t2 = t_f * t_f
    return (2.0 * n_links * t2) / (
        n_sites * (delta + math.sqrt(delta * delta + 4.0 * n_links * t2))
    )


def d_e_min_for_jcap(beta: float, j_cap: float = J_MAX_REF,
                     n_sites: int = 16, n_links: int = 32,
                     t_f: float = 1.0) -> float:
    """Minimum inactive mass d_e so that D_b(d_e) <= j_cap (constant hopping)."""
    return 0.5 * (
        (n_links * t_f * t_f) / (n_sites * j_cap) - n_sites * j_cap - 0.5 / beta
    )


def gaussian_flow_gauge_upper(beta: float, lam: float | None = None,
                              side_l: int = 4) -> dict[str, float]:
    """Divergence-free Gaussian flow variational upper bound on e_g(1) per site.

    Exact cycle dimension 3*L^4 + 1 on periodic L^4; Poisson-summation upper
    bound on <E^2> gives (3 + L^{-4})/(4 lam beta) - 6 beta exp(-2 lam).
    """
    c_cyc = 3.0 + 1.0 / (side_l ** 4)
    if lam is None:
        # Minimize over lam > 0 by fine log-grid + golden-section refinement
        def val(x: float) -> float:
            return c_cyc / (4.0 * x * beta) - 6.0 * beta * math.exp(-2.0 * x)

        lo_g, hi_g = 1e-4, 5.0
        xs = np.geomspace(lo_g, hi_g, 2000)
        vals = np.array([val(float(x)) for x in xs])
        idx = int(np.argmin(vals))
        a = float(xs[max(0, idx - 1)])
        b = float(xs[min(len(xs) - 1, idx + 1)])
        phi = 0.5 * (math.sqrt(5.0) - 1.0)
        for _ in range(80):
            c1 = b - phi * (b - a)
            c2 = a + phi * (b - a)
            if val(c1) < val(c2):
                b = c2
            else:
                a = c1
        lam_use = 0.5 * (a + b)
    else:
        lam_use = float(lam)
    e_up = c_cyc / (4.0 * lam_use * beta) - 6.0 * beta * math.exp(-2.0 * lam_use)
    return {"lam": lam_use, "e_g_upper": e_up}


def two_by_two_min_eig(a_diag: float, b_diag: float, off_diag: float) -> float:
    """Stable smaller eigenvalue of [[a_diag, off_diag], [off_diag, b_diag]]."""
    diff = abs(b_diag - a_diag)
    off2 = off_diag * off_diag
    return min(a_diag, b_diag) - (2.0 * off2) / (diff + math.hypot(diff, 2.0 * off_diag))


def free_photon_zpe_4d(n_grid: int = 32) -> float:
    """Exact 4D periodic-torus harmonic U(1) photon ZPE per site (3 polarizations)."""
    k = 2.0 * math.pi * np.arange(n_grid) / n_grid
    s2 = 4.0 * np.sin(0.5 * k) ** 2
    grid = (
        s2[:, None, None, None]
        + s2[None, :, None, None]
        + s2[None, None, :, None]
        + s2[None, None, None, :]
    )
    return float(1.5 * np.mean(np.sqrt(grid)))


def free_wilson_fermion_4d_energy(d_mass: float, t_eff: float,
                                  n_grid: int = 16) -> float:
    """Exact flat-link (U=1) 4D charged Wilson fermion vacuum energy per site.

    H_f = sum_i d (N_a + N_b) - t_eff sum_{i,mu} [psi_i^dag (B+i alpha_mu)/2 psi_{i+mu} + h.c.]
        = 2 d N_sites - (1/2) sum_k 4 * E(k)  (since 4 spin eigenvalues +/- E(k)).
    With E(k) = sqrt((d - t_eff sum_mu cos k_mu)^2 + t_eff^2 sum_mu sin^2 k_mu).
    """
    if t_eff == 0.0:
        return 0.0
    k = 2.0 * math.pi * (np.arange(n_grid) + 0.5) / n_grid  # antiperiodic to avoid zero node
    ck = np.cos(k)
    sk2 = np.sin(k) ** 2
    sum_c = (
        ck[:, None, None, None]
        + ck[None, :, None, None]
        + ck[None, None, :, None]
        + ck[None, None, None, :]
    )
    sum_s2 = (
        sk2[:, None, None, None]
        + sk2[None, :, None, None]
        + sk2[None, None, :, None]
        + sk2[None, None, None, :]
    )
    ek = np.sqrt((d_mass - t_eff * sum_c) ** 2 + (t_eff ** 2) * sum_s2)
    return float(2.0 * (d_mass - np.mean(ek)))


# ---------------------------------------------------------------------------
# Exact 256-state (70-neutral) charged Wilson dimer + U(1) electric flux
# and exact 630-state (9-orbital x 70-neutral) coupled dimer ED
# ---------------------------------------------------------------------------
def build_clifford_b_alpha1() -> tuple[np.ndarray, np.ndarray]:
    """Return 4x4 Hermitian Clifford matrices B = diag(1,1,-1,-1) and alpha_1."""
    b_mat = np.diag([1.0, 1.0, -1.0, -1.0]).astype(np.complex128)
    s1 = np.array([[0.0, 1.0], [1.0, 0.0]], dtype=np.complex128)
    alpha1 = np.block([
        [np.zeros((2, 2), dtype=np.complex128), s1],
        [s1, np.zeros((2, 2), dtype=np.complex128)],
    ])
    err_b = float(la.norm(b_mat @ b_mat - np.eye(4)))
    err_a = float(la.norm(alpha1 @ alpha1 - np.eye(4)))
    err_ac = float(la.norm(b_mat @ alpha1 + alpha1 @ b_mat))
    if max(err_b, err_a, err_ac) > 1e-14:
        raise RuntimeError(f"Clifford algebra check failed: {err_b}, {err_a}, {err_ac}")
    return b_mat, alpha1


def build_neutral_dimer_fermion_matrices() -> dict[str, np.ndarray]:
    """Construct exact 70-state neutral-sector matrices on a 2-site dimer.

    8 fermionic modes: site 0 (modes 0,1 = a_1,a_2; modes 2,3 = b_1^dag,b_2^dag),
    site 1 (modes 4,5 = a_1,a_2; modes 6,7 = b_1^dag,b_2^dag).
    Neutral sector: total fermion number sum_{m=0}^7 n_m = 4 (C(8,4) = 70 states).
    Site particle-hole counts: N_ph(s) = n_{a1} + n_{a2} + (1 - n_{b1^dag}) + (1 - n_{b2^dag}).
    Site electric charge: Q(s) = n_{a1} + n_{a2} - (1 - n_{b1^dag}) - (1 - n_{b2^dag}) = sum_{c=0}^3 n_{s,c} - 2.
    Gauss law on a single open link 0 -> 1: E = Q(0) = -Q(1) in {-2, -1, 0, +1, +2}.
    Because the compact link operator U_{01} shifts E -> E + 1 (or E - 1 by charge
    conservation) and there are no plaquettes on a single open bond, the link phase
    is uniquely determined by Q(0) and the electric energy is simply E^2 / (2 beta) = Q(0)^2 / (2 beta).
    """
    b_mat, alpha1 = build_clifford_b_alpha1()
    m_hop = 0.5 * (b_mat + 1j * alpha1)  # 4x4 hopping block from site 1 to site 0

    states = [s for s in range(256) if bin(s).count("1") == 4]
    if len(states) != 70:
        raise RuntimeError(f"Expected 70 neutral states, got {len(states)}")
    idx_map = {s: i for i, s in enumerate(states)}

    n_ph_0 = np.zeros(70, dtype=np.float64)
    n_ph_1 = np.zeros(70, dtype=np.float64)
    q0 = np.zeros(70, dtype=np.float64)
    vac_idx = -1

    for i, s in enumerate(states):
        bits = [(s >> k) & 1 for k in range(8)]
        # Site 0: a1=0, a2=1, b1^dag=2, b2^dag=3 -> particle-hole vacuum has b1^dag=b2^dag=1, a1=a2=0
        n_ph_0[i] = bits[0] + bits[1] + (1 - bits[2]) + (1 - bits[3])
        n_ph_1[i] = bits[4] + bits[5] + (1 - bits[6]) + (1 - bits[7])
        q0[i] = (bits[0] + bits[1] + bits[2] + bits[3]) - 2
        if bits == [0, 0, 1, 1, 0, 0, 1, 1]:
            vac_idx = i

    if vac_idx < 0:
        raise RuntimeError("Particle-hole vacuum state not found in neutral sector")

    # Build hopping matrix T_hop = - sum_{a,b} (m_hop[a,b] c_{0,a}^dag c_{1,b} + h.c.)
    t_hop = np.zeros((70, 70), dtype=np.complex128)
    for col, s in enumerate(states):
        for a in range(4):
            for b in range(4):
                amp = m_hop[a, b]
                if abs(amp) < 1e-15:
                    continue
                # Term 1: - amp * c_{0,a}^dag c_{1,b}
                mode_ann = 4 + b
                mode_cre = a
                if ((s >> mode_ann) & 1) == 1:
                    s1 = s ^ (1 << mode_ann)
                    if ((s1 >> mode_cre) & 1) == 0:
                        sign1 = -1.0 if (bin(s & ((1 << mode_ann) - 1)).count("1") % 2) else 1.0
                        sign2 = -1.0 if (bin(s1 & ((1 << mode_cre) - 1)).count("1") % 2) else 1.0
                        s2 = s1 ^ (1 << mode_cre)
                        row = idx_map[s2]
                        t_hop[row, col] += -amp * sign1 * sign2
                # Term 2: - conj(amp) * c_{1,b}^dag c_{0,a}
                mode_ann = a
                mode_cre = 4 + b
                if ((s >> mode_ann) & 1) == 1:
                    s1 = s ^ (1 << mode_ann)
                    if ((s1 >> mode_cre) & 1) == 0:
                        sign1 = -1.0 if (bin(s & ((1 << mode_ann) - 1)).count("1") % 2) else 1.0
                        sign2 = -1.0 if (bin(s1 & ((1 << mode_cre) - 1)).count("1") % 2) else 1.0
                        s2 = s1 ^ (1 << mode_cre)
                        row = idx_map[s2]
                        t_hop[row, col] += -amp.conjugate() * sign1 * sign2

    herm_err = float(la.norm(t_hop - t_hop.conj().T))
    if herm_err > 1e-14:
        raise RuntimeError(f"Dimer hopping matrix not Hermitian: {herm_err}")

    return {
        "n_ph_0": n_ph_0,
        "n_ph_1": n_ph_1,
        "q0_sq": q0 * q0,
        "t_hop": t_hop,
        "vac_idx": np.array([vac_idx], dtype=np.int64),
    }


def solve_neutral_dimer(dimer_mats: dict[str, np.ndarray], d0: float, d1: float,
                        beta: float, t_eff: float) -> dict[str, float]:
    """Solve exact 70-state neutral charged-fermion + electric-flux dimer.

    Uses exact Schur-complement fixed-point refinement around the particle-hole
    vacuum state |vac> (whose diagonal energy is 0) when d0, d1 are large, avoiding
    catastrophic eigenvalue precision loss in dense eigvalsh at d = 1e4 and
    guaranteeing strict Rayleigh-Ritz ordering e0_full <= e0_2st.
    """
    h_diag = d0 * dimer_mats["n_ph_0"] + d1 * dimer_mats["n_ph_1"] + dimer_mats["q0_sq"] / (2.0 * beta)
    h_mat = np.diag(h_diag).astype(np.complex128) + t_eff * dimer_mats["t_hop"]
    vac_idx = int(dimer_mats["vac_idx"][0])

    # Dense eigvalsh reference
    evals = la.eigvalsh(h_mat)
    e0_dense = float(evals[0])

    # Exact Schur-complement refinement for the ground state connected to |vac>:
    # (H_ee - E I) psi_e = -v,  E = -v^dag (H_ee - E I)^{-1} v  (since H_00 = 0).
    if t_eff != 0.0:
        mask = np.ones(70, dtype=bool)
        mask[vac_idx] = False
        h_ee = h_mat[np.ix_(mask, mask)]
        v_col = h_mat[mask, vac_idx]
        min_ee = float(la.eigvalsh(h_ee)[0])
        if e0_dense < min_ee - 1e-9:
            e_cur = min(0.0, e0_dense)
            for _ in range(12):
                sol = la.solve(h_ee - e_cur * np.eye(69, dtype=np.complex128), v_col)
                e_next = float(-np.vdot(v_col, sol).real)
                # Verify Rayleigh quotient of exact normalized vector [1, -sol]
                if abs(e_next - e_cur) <= 1e-16 * max(abs(e_next), 1e-30):
                    e_cur = e_next
                    break
                e_cur = e_next
            # Independently verify residual norm ||(H - E I) psi|| / ||psi||
            sol = la.solve(h_ee - e_cur * np.eye(69, dtype=np.complex128), v_col)
            psi_full = np.zeros(70, dtype=np.complex128)
            psi_full[vac_idx] = 1.0
            psi_full[mask] = -sol
            psi_full /= la.norm(psi_full)
            e_schur = float(np.vdot(psi_full, h_mat @ psi_full).real)
            e0_total = min(e_schur, e_cur)
        else:
            e0_total = e0_dense
    else:
        e0_total = 0.0
    e0_full_per_site = e0_total / 2.0

    # Exact 2-state 0/1-pair subspace check (|vac> and normalized H_hop |vac>)
    v0 = np.zeros(70, dtype=np.complex128)
    v0[vac_idx] = 1.0
    v1_raw = (t_eff * dimer_mats["t_hop"]) @ v0
    v1_norm = float(la.norm(v1_raw))
    if v1_norm > 1e-15:
        v1 = v1_raw / v1_norm
        a00 = float(np.vdot(v0, h_mat @ v0).real)
        a11 = float(np.vdot(v1, h_mat @ v1).real)
        a01 = float(abs(np.vdot(v0, h_mat @ v1)))
        # Stable closed form for smallest eig of [[0, -a01], [-a01, a11]]
        e0_2st_total = two_by_two_min_eig(a00, a11, -a01)
        e0_2st_per_site = e0_2st_total / 2.0
    else:
        e0_2st_per_site = 0.0

    if e0_full_per_site > e0_2st_per_site + 1e-18:
        raise RuntimeError(
            f"Rayleigh-Ritz violated: full={e0_full_per_site:.16e} > 2st={e0_2st_per_site:.16e}"
        )

    return {
        "e0_full_per_site": e0_full_per_site,
        "e0_2st_per_site": e0_2st_per_site,
        "v1_norm": v1_norm,
    }


def solve_entangled_630_dimer(dimer_mats: dict[str, np.ndarray],
                              mode: str, d_e: float, d_a: float,
                              beta: float, delta_act: float, g_mix: float,
                              k_swap: float, nu_pen: float,
                              t_f: float = 1.0) -> dict[str, float]:
    """Exact 630-state (9 orbital x 70 Gauss-neutral fermion) 2-site dimer ED.

    Orbital basis per site: 0 = |+>, 1 = |->, 2 = |A>.
    Mode in {'const', 'p2_ninj', 'p1_mean'}.
    Open single bond (1 link, 0 plaquettes) -> exact Gauss law E^2/(2 beta).
    Note: open bond has 1 orbital swap bond and 1 fermion bond per 2 sites
    (energy divided by 2 for per-site reporting; no plaquette term on 2 sites).
    """
    n_f = 70
    n_orb = 9
    dim = n_orb * n_f
    h_tot = np.zeros((dim, dim), dtype=np.complex128)

    n_ph_0 = dimer_mats["n_ph_0"]
    n_ph_1 = dimer_mats["n_ph_1"]
    q0_sq = dimer_mats["q0_sq"]
    t_hop = dimer_mats["t_hop"]
    eye_f = np.eye(n_f, dtype=np.complex128)

    # Orbital single-site states: (o0, o1) with index = 3*o0 + o1
    for o0 in range(3):
        for o1 in range(3):
            idx = 3 * o0 + o1
            n0 = 1.0 if o0 == 2 else 0.0
            n1 = 1.0 if o1 == 2 else 0.0
            d0 = d_e * (1.0 - n0) + d_a * n0
            d1 = d_e * (1.0 - n1) + d_a * n1

            if mode == "const":
                w_hop = 1.0
            elif mode == "p2_ninj":
                w_hop = n0 * n1
            elif mode == "p1_mean":
                w_hop = 0.5 * (n0 + n1)
            else:
                raise ValueError(f"Unknown mode: {mode}")

            # Diagonal orbital energy: K(1 - swap) has +K on diag, -K on swap off-diag
            e_orb_diag = delta_act * (n0 + n1) + k_swap
            if (o0 == 0 and o1 == 1) or (o0 == 1 and o1 == 0):
                e_orb_diag += nu_pen

            # Fermion + electric block for fixed (o0, o1)
            h_block = np.diag(
                e_orb_diag + d0 * n_ph_0 + d1 * n_ph_1 + q0_sq / (2.0 * beta)
            ).astype(np.complex128)
            if w_hop != 0.0:
                h_block = h_block + (t_f * w_hop) * t_hop

            sl = slice(idx * n_f, (idx + 1) * n_f)
            h_tot[sl, sl] += h_block

            # Swap off-diagonal: -K |o1, o0><o0, o1|
            idx_sw = 3 * o1 + o0
            sl_sw = slice(idx_sw * n_f, (idx_sw + 1) * n_f)
            h_tot[sl_sw, sl] += (-k_swap) * eye_f

            # Transverse orbital mixing -g [|A>(<+| + <-|) + h.c.] on site 0 and site 1
            if o0 == 2:
                for p_st in (0, 1):
                    idx_t = 3 * p_st + o1
                    sl_t = slice(idx_t * n_f, (idx_t + 1) * n_f)
                    h_tot[sl_t, sl] += (-g_mix) * eye_f
                    h_tot[sl, sl_t] += (-g_mix) * eye_f
            if o1 == 2:
                for p_st in (0, 1):
                    idx_t = 3 * o0 + p_st
                    sl_t = slice(idx_t * n_f, (idx_t + 1) * n_f)
                    h_tot[sl_t, sl] += (-g_mix) * eye_f
                    h_tot[sl, sl_t] += (-g_mix) * eye_f

    herm_err = float(la.norm(h_tot - h_tot.conj().T))
    if herm_err > 1e-13:
        raise RuntimeError(f"630-state dimer Hamiltonian not Hermitian: {herm_err}")

    evals, evecs = la.eigh(h_tot)
    gs = evecs[:, 0]
    e0_per_site = float(evals[0]) / 2.0
    gap = float(evals[1] - evals[0])

    # Observables in exact entangled ground state
    probs_orb = np.array([
        float(np.sum(np.abs(gs[idx * n_f:(idx + 1) * n_f]) ** 2))
        for idx in range(n_orb)
    ])
    mean_n0 = float(sum(probs_orb[3 * 2 + o1] for o1 in range(3)))
    mean_n1 = float(sum(probs_orb[3 * o0 + 2] for o0 in range(3)))
    mean_x = 0.5 * (mean_n0 + mean_n1)
    p_aa = float(probs_orb[8])
    p_active_pair_excess = p_aa - mean_x * mean_x  # connected correlation <n0 n1> - <n0><n1>

    # Mean particle-hole excitation and electric flux squared
    mean_nph = 0.0
    mean_e2 = 0.0
    for idx in range(n_orb):
        amp2 = np.abs(gs[idx * n_f:(idx + 1) * n_f]) ** 2
        mean_nph += float(np.dot(amp2, 0.5 * (n_ph_0 + n_ph_1)))
        mean_e2 += float(np.dot(amp2, q0_sq))

    # Reduced orbital density matrix (9x9) purity / entanglement entropy with fermion+gauge
    psi_mat = gs.reshape(n_orb, n_f)
    rho_orb = psi_mat @ psi_mat.conj().T
    svals = la.svdvals(psi_mat)
    p_sv = svals[svals > 1e-15] ** 2
    s_ent_orb_fg = float(-np.sum(p_sv * np.log(p_sv)))

    return {
        "e0_per_site": e0_per_site,
        "gap_total": gap,
        "mean_x": mean_x,
        "p_AA": p_aa,
        "conn_n0_n1": p_active_pair_excess,
        "mean_nph_per_site": mean_nph,
        "mean_E2_bond": mean_e2,
        "S_ent_orb_fg": s_ent_orb_fg,
        "herm_err": herm_err,
    }


# ---------------------------------------------------------------------------
# Coherent outer shoulder quadrature (conservative lower Riemann rectangles)
# ---------------------------------------------------------------------------
def coherent_shoulder_lower(mode: str, beta: float, d_e: float, d_a: float,
                            g_mix: float, t_f: float = 1.0,
                            x_start: float = 0.10,
                            n_bins: int = 8192) -> dict[str, float]:
    """Conservative lower-rectangle bound for the coherent wall outer shoulder.

    Evaluates L^(alpha)(x) = x * [D_b(d_a, t_f) - J_max] - f_{t_eff(x)}(d(x))
                             - 2 sqrt(2) g sqrt(x(1-x))
    over theta in [arcsin(sqrt(x_start)), arcsin(sqrt(x_star))], where x_star is
    the zero-corner mass inversion threshold d(x_star) - 4 t_eff(x_star) = 0.
    """
    # Solve d(x_star) - 4 t_eff(x_star) = 0 cleanly
    if mode == "const":
        if d_e <= 4.0 * t_f or d_a >= 4.0 * t_f:
            raise ValueError(f"No unique inversion for const mode: d_e={d_e}, d_a={d_a}, t_f={t_f}")
        x_star = (d_e - 4.0 * t_f) / (d_e - d_a)
    elif mode == "p1_mean":
        # d_e + (d_a - d_e - 4 t_f) x = 0
        denom = 4.0 * t_f + d_e - d_a
        if d_e <= 0.0 or d_a >= 4.0 * t_f or denom <= 0.0:
            raise ValueError(f"Invalid inversion for p1_mean: d_e={d_e}, d_a={d_a}, t_f={t_f}")
        x_star = d_e / denom
    elif mode == "p2_ninj":
        # 4 t_f x^2 + (d_e - d_a) x - d_e = 0
        if d_e <= 0.0 or d_a >= 4.0 * t_f:
            raise ValueError(f"Invalid inversion for p2_ninj: d_e={d_e}, d_a={d_a}, t_f={t_f}")
        b_q = d_e - d_a
        disc = b_q * b_q + 16.0 * t_f * d_e
        x_star = (-b_q + math.sqrt(disc)) / (8.0 * t_f)
    else:
        raise ValueError(f"Unknown mode: {mode}")

    if x_star <= x_start:
        return {
            "x_star": x_star,
            "x_start": x_start,
            "O_lower": 0.0,
            "peak_lower": 0.0,
            "M_floor_K1": 0.0,
            "K_ceiling": float("inf"),
            "slope_min": 0.0,
            "note": "x_star <= x_start (no outer shoulder interval above x_start)",
        }

    theta0 = math.asin(math.sqrt(x_start))
    theta1 = math.asin(math.sqrt(x_star))
    c_lin = d_block_pair(d_a, beta, 16, 32, t_f) - J_MAX_REF
    h = (theta1 - theta0) / n_bins

    o_sum = 0.0
    peak = 0.0
    area0 = 0.0
    area1 = 0.0
    x_lo = x_start
    for i in range(n_bins):
        th_hi = theta0 + h * (i + 1)
        x_hi = math.sin(th_hi) ** 2

        # Monotone worst-case bounds on [x_lo, x_hi]:
        # 1) c_lin * x: minimum at x_lo (if c_lin >= 0) or x_hi (if c_lin < 0)
        lin_min = c_lin * (x_lo if c_lin >= 0.0 else x_hi)

        # 2) -f_{t_eff(x)}(d(x)): f_t(d) increases with t and decreases with d.
        #    So max f over [x_lo, x_hi] occurs at t_max = t_eff(x_hi) and d_min = min(d(x_lo), d(x_hi)).
        d_lo_val = d_e * (1.0 - x_lo) + d_a * x_lo
        d_hi_val = d_e * (1.0 - x_hi) + d_a * x_hi
        d_min_cell = min(d_lo_val, d_hi_val)
        if mode == "const":
            t_max_cell = t_f
        elif mode == "p1_mean":
            t_max_cell = t_f * x_hi
        else:
            t_max_cell = t_f * (x_hi * x_hi)
        f_max_cell = f_ferm(d_min_cell, t_max_cell)

        # 3) -2 sqrt(2) g sqrt(x(1-x)): max of sqrt(x(1-x)) on [x_lo, x_hi]
        z_worst = min(x_hi, max(x_lo, 0.5))
        mix_max = 2.0 * g_mix * math.sqrt(2.0 * z_worst * (1.0 - z_worst))

        u_lo = lin_min - f_max_cell - mix_max
        if u_lo > peak:
            peak = u_lo
        u_pos = max(0.0, u_lo)
        o_sum += h * math.sqrt(u_pos)
        area0 += h * u_pos
        area1 += h * u_pos * (theta1 - th_hi)
        x_lo = x_hi

    m_floor_k1 = (2.0 * R_TARGET * D_TARGET / 3.0) * o_sum
    k_ceil = (M_REF_31_20 / m_floor_k1) ** 2 if m_floor_k1 > 0.0 else float("inf")
    v_lin = 2.0 * R_TARGET * D_TARGET * area0 / 3.0
    w_lin = 4.0 * R_TARGET * area1 / 3.0
    slope_min = (v_lin + math.sqrt(v_lin * v_lin + 4.0 * M_REF_31_20 * w_lin)) / (
        2.0 * M_REF_31_20
    ) if (v_lin > 0.0 or w_lin > 0.0) else 0.0

    return {
        "x_star": x_star,
        "x_start": x_start,
        "O_lower": o_sum,
        "peak_lower": peak,
        "M_floor_K1": m_floor_k1,
        "K_ceiling": k_ceil,
        "slope_min": slope_min,
        "D_b_16_da": d_block_pair(d_a, beta, 16, 32, t_f),
    }


def coherent_shoulder_at_delta_cert_lower(
    mode: str, beta: float, d_e: float, d_a: float, delta_cert: float,
    g_mix: float, t_f: float = 1.0, x_start: float = 0.10, n_bins: int = 8192
) -> dict[str, float]:
    """Conservative lower-rectangle bound on the coherent outer shoulder at fixed
    Delta_cert using the exact gauge scaling inequality e_g(x; beta) >= -sqrt(x)*C_g(beta*sqrt(x)):
      L_cert(x) = Delta_cert * x - sqrt(x) * C_g(beta * sqrt(x))
                  - f_{t_eff(x)}(d(x)) - 2 sqrt(2) g sqrt(x(1-x)).
    """
    if mode == "const":
        x_star = (d_e - 4.0 * t_f) / (d_e - d_a)
    elif mode == "p1_mean":
        x_star = d_e / (4.0 * t_f + d_e - d_a)
    elif mode == "p2_ninj":
        b_q = d_e - d_a
        x_star = (-b_q + math.sqrt(b_q * b_q + 16.0 * t_f * d_e)) / (8.0 * t_f)
    else:
        raise ValueError(f"Unknown mode: {mode}")

    if x_star <= x_start:
        return {"x_star": x_star, "O_lower": 0.0, "peak_lower": 0.0, "M_floor_K1": 0.0, "K_ceiling": float("inf")}

    theta0 = math.asin(math.sqrt(x_start))
    theta1 = math.asin(math.sqrt(x_star))
    h = (theta1 - theta0) / n_bins
    o_sum = 0.0
    peak = 0.0
    x_lo = x_start
    for i in range(n_bins):
        th_hi = theta0 + h * (i + 1)
        x_hi = math.sin(th_hi) ** 2
        # Monotone worst-case bounds on [x_lo, x_hi]:
        # Delta_cert * x >= Delta_cert * x_lo (Delta_cert > 0);
        # -sqrt(x)*C_g(beta*sqrt(x)) >= -sqrt(x_hi)*C_g(beta*sqrt(x_hi)) (increasing in x);
        # -f_{t_eff(x)}(d(x)) >= -f_{t_max}(d_min);
        # -2 sqrt(2) g sqrt(x(1-x)) >= -2 sqrt(2) g sqrt(z*(1-z)) at z closest to 0.5.
        d_min_cell = min(d_e * (1.0 - x_lo) + d_a * x_lo, d_e * (1.0 - x_hi) + d_a * x_hi)
        t_max_cell = t_f if mode == "const" else (t_f * x_hi if mode == "p1_mean" else t_f * x_hi * x_hi)
        z_worst = min(x_hi, max(x_lo, 0.5))
        u_lo = (
            delta_cert * x_lo
            - math.sqrt(x_hi) * c_gauge(beta * math.sqrt(x_hi))
            - f_ferm(d_min_cell, t_max_cell)
            - 2.0 * g_mix * math.sqrt(2.0 * z_worst * (1.0 - z_worst))
        )
        if u_lo > peak:
            peak = u_lo
        o_sum += h * math.sqrt(max(0.0, u_lo))
        x_lo = x_hi

    m_floor_k1 = (2.0 * R_TARGET * D_TARGET / 3.0) * o_sum
    k_ceil = (M_REF_31_20 / m_floor_k1) ** 2 if m_floor_k1 > 0.0 else float("inf")
    return {
        "x_star": x_star,
        "O_lower": o_sum,
        "peak_lower": peak,
        "M_floor_K1": m_floor_k1,
        "K_ceiling": k_ceil,
    }


def clamped_free_fermion_shoulder_diagnostic(mode: str, beta: float,
                                             d_e: float, d_a: float,
                                             g_mix: float, t_f: float = 1.0,
                                             n_k: int = 12,
                                             n_pts: int = 2048) -> dict[str, float]:
    """Diagnostic: clamped flat-link free-fermion potential hill under endpoint
    degeneracy U_free(1) = U_free(0) = 0 and linear gauge chord e_g(x) = x e_g(1)
    (best-case lower estimate for the gauge barrier; does NOT establish first-order
    coexistence because for g > 0 the negative mixing term -2 g sin(theta) cos(theta)
    creates a small negative dip near theta = 0, resolved here by dense sampling).
    """
    e_f1 = free_wilson_fermion_4d_energy(d_a, t_f, n_k)  # < 0
    if mode == "const":
        x_star = (d_e - 4.0 * t_f) / (d_e - d_a)
    elif mode == "p1_mean":
        x_star = d_e / (4.0 * t_f + d_e - d_a)
    else:
        b_q = d_e - d_a
        x_star = (-b_q + math.sqrt(b_q * b_q + 16.0 * t_f * d_e)) / (8.0 * t_f)

    # Precompute dense 4D k-grid once for fast vectorized evaluation across n_pts theta points
    k = 2.0 * math.pi * (np.arange(n_k) + 0.5) / n_k
    ck = np.cos(k)
    sk2 = np.sin(k) ** 2
    sum_c = (
        ck[:, None, None, None]
        + ck[None, :, None, None]
        + ck[None, None, :, None]
        + ck[None, None, None, :]
    ).ravel()
    sum_s2 = (
        sk2[:, None, None, None]
        + sk2[None, :, None, None]
        + sk2[None, None, :, None]
        + sk2[None, None, None, :]
    ).ravel()

    def eval_u_grid(thetas_arr: np.ndarray) -> np.ndarray:
        xs = np.sin(thetas_arr) ** 2
        out = np.empty_like(xs)
        for idx, x in enumerate(xs):
            d_x = d_e * (1.0 - x) + d_a * x
            t_x = t_f if mode == "const" else (t_f * x if mode == "p1_mean" else t_f * x * x)
            if t_x == 0.0:
                ef_x = 0.0
            else:
                ef_x = float(2.0 * (d_x - np.mean(np.sqrt((d_x - t_x * sum_c) ** 2 + (t_x * t_x) * sum_s2))))
            out[idx] = x * (-e_f1) + ef_x - 2.0 * g_mix * math.sqrt(max(0.0, x * (1.0 - x)))
        return out

    # Endpoint-degenerate diagnostic on [0, theta_*] (dense near theta=0 as well!)
    thetas = np.linspace(0.0, math.asin(math.sqrt(x_star)), n_pts)
    u_arr = eval_u_grid(thetas)
    # Full arc [0, pi/2] + ultra-fine small-theta zoom [0, 0.05] to resolve the -2 g theta dip accurately
    thetas_full = np.unique(np.concatenate([
        np.linspace(0.0, 0.05, 513),
        np.linspace(0.0, 0.5 * math.pi, n_pts),
    ]))
    u_full_arr = eval_u_grid(thetas_full)
    min_idx = int(np.argmin(u_full_arr))

    y_trap = np.sqrt(np.maximum(0.0, u_arr))
    o_free = float(np.sum(0.5 * (y_trap[:-1] + y_trap[1:]) * np.diff(thetas)))
    m_free_k1 = (2.0 * R_TARGET * D_TARGET / 3.0) * o_free
    k_ceil_free = (M_REF_31_20 / m_free_k1) ** 2 if m_free_k1 > 0.0 else float("inf")
    return {
        "e_f_free_x1": e_f1,
        "x_star": x_star,
        "peak_u_free_endpt_degen_chord": float(np.max(u_arr)),
        "min_u_free_full_arc": float(u_full_arr[min_idx]),
        "x_at_min_u_free": float(math.sin(float(thetas_full[min_idx])) ** 2),
        "O_free_endpt_degen_chord": o_free,
        "M_free_K1_endpt_degen_chord": m_free_k1,
        "K_ceil_free_endpt_degen_chord": k_ceil_free,
    }


# ---------------------------------------------------------------------------
# Gate 1: Independent verification of GPT Pro's constant-hopping 3-state law
# ---------------------------------------------------------------------------
def run_gate1(dimer_mats: dict[str, np.ndarray]) -> dict:
    beta_ref = 1.6
    g_ref = 0.01
    d_e_ref = 10000.0
    delta_ref = 9.0

    # 1A: Bipartite check on 2^4 block + exact 70-neutral dimer cross-check
    edges_16 = {(i, i ^ (1 << k)) for i in range(16) for k in range(4) if ((i >> k) & 1) == 0}
    oriented = edges_16 | {(j, i) for i, j in edges_16}
    triangle_free_16 = (len(edges_16) == 32) and all(
        (u, w) not in oriented for u, v in oriented for j, w in oriented if j == v
    )
    if not triangle_free_16:
        raise RuntimeError("2^4 hypercube failed bipartite/triangle-free check")

    dimer_da = solve_neutral_dimer(dimer_mats, D_A_REF, D_A_REF, beta_ref, 1.0)
    dimer_de = solve_neutral_dimer(dimer_mats, d_e_ref, d_e_ref, beta_ref, 1.0)
    db_dimer_da = d_block_pair(D_A_REF, beta_ref, 2, 1, 1.0)
    db_dimer_de = d_block_pair(d_e_ref, beta_ref, 2, 1, 1.0)
    err_2st_da = abs(-dimer_da["e0_2st_per_site"] - db_dimer_da)
    err_2st_de = abs(-dimer_de["e0_2st_per_site"] - db_dimer_de)
    if max(err_2st_da, err_2st_de) > 1e-13:
        raise RuntimeError(f"2-state dimer mismatch: {err_2st_da}, {err_2st_de}")

    # 1B: l^4 open-block tilings
    block_l_rows = []
    for side_l in (2, 4, 8, 16, 32):
        n_b = side_l ** 4
        m_b = 4 * (side_l - 1) * (side_l ** 3)
        block_l_rows.append({
            "l": side_l,
            "n_b": n_b,
            "m_b": m_b,
            "D_b_da": d_block_pair(D_A_REF, beta_ref, n_b, m_b, 1.0),
            "d_e_min": d_e_min_for_jcap(beta_ref, J_MAX_REF, n_b, m_b, 1.0),
        })

    # 1C: Certified ground-state bracket & activation bound
    def const_bracket(d_e_val: float, delta_val: float, beta_val: float, g_val: float) -> dict[str, float]:
        a_diag = -f_ferm(d_e_val, 1.0)
        b_diag = delta_val - c_gauge(beta_val) - f_ferm(D_A_REF, 1.0)
        e_lo = two_by_two_min_eig(a_diag, b_diag, -math.sqrt(2.0) * g_val)
        e_up_inert = min(
            -d_block_pair(d_e_val, beta_val, 16, 32, 1.0),
            -2.0 * g_val * g_val / (delta_val + math.hypot(delta_val, 2.0 * g_val)),
        )
        eg_g = gaussian_flow_gauge_upper(beta_val, lam=0.19, side_l=4)["e_g_upper"]
        e_up_act = delta_val + eg_g - d_block_pair(D_A_REF, beta_val, 16, 32, 1.0)
        e_up = min(e_up_inert, e_up_act)
        # Activation bound from -f(d_e) + A_lin * x - sqrt(8)*g*sqrt(x) <= e_up
        a_lin = b_diag - a_diag
        x_max = None
        if a_lin > 0.0:
            rhs = e_up - a_diag
            b_lin = math.sqrt(8.0) * g_val
            if rhs >= -0.25 * b_lin * b_lin / a_lin:
                rt = (b_lin + math.sqrt(max(0.0, b_lin * b_lin + 4.0 * a_lin * rhs))) / (2.0 * a_lin)
                x_max = min(1.0, rt * rt)
        return {
            "d_e": d_e_val,
            "Delta": delta_val,
            "e_lower": e_lo,
            "e_upper": e_up,
            "e_upper_inert": e_up_inert,
            "e_upper_active_gauss": e_up_act,
            "inside_neg_jmax_window": bool(-J_MAX_REF < e_lo <= e_up < 0.0),
            "x_max_exact": x_max,
        }

    brackets = [
        const_bracket(4.0, 9.0, beta_ref, g_ref),
        const_bracket(1000.0, 9.0, beta_ref, g_ref),
        const_bracket(10000.0, 4.0, beta_ref, g_ref),
        const_bracket(10000.0, 9.0, beta_ref, g_ref),
    ]

    # 1D: Coherent outer shoulder (8192 and 32768 convergence check)
    sh_ref_8k = coherent_shoulder_lower("const", beta_ref, d_e_ref, D_A_REF, g_ref, 1.0, 0.10, 8192)
    sh_ref_32k = coherent_shoulder_lower("const", beta_ref, d_e_ref, D_A_REF, g_ref, 1.0, 0.10, 32768)
    d_e_min_16 = d_e_min_for_jcap(beta_ref, J_MAX_REF, 16, 32, 1.0)
    sh_dmin = coherent_shoulder_lower("const", beta_ref, d_e_min_16, D_A_REF, g_ref, 1.0, 0.10, 8192)
    sh_unif = coherent_shoulder_lower("const", 1.0, 1086.0, D_A_REF, g_ref, 1.0, 0.10, 8192)

    # 1E: Entanglement-allowing inverted core ceiling (Core_Budget)
    c_g_ref = c_gauge(beta_ref)
    f_da_ref = f_ferm(D_A_REF, 1.0)
    f_de_ref = f_ferm(d_e_ref, 1.0)
    lin_coeff = delta_ref - c_g_ref - f_da_ref + f_de_ref
    x_star_ref = (d_e_ref - 4.0) / (d_e_ref - D_A_REF)

    def l_conv(x: float) -> float:
        return -f_de_ref + lin_coeff * x - 2.0 * math.sqrt(2.0) * g_ref * math.sqrt(max(0.0, x * (1.0 - x)))

    lo_x, hi_x = 0.0, 1.0
    for _ in range(80):
        mid = 0.5 * (lo_x + hi_x)
        if l_conv(mid) > CORE_U_CAP:
            hi_x = mid
        else:
            lo_x = mid
    x_bar_max = hi_x

    core_rows = []
    for x_val in (0.10, 0.25, 0.30, 0.50, 0.80, x_star_ref, 1.0):
        lv = l_conv(x_val)
        core_rows.append({
            "x_bar": x_val,
            "L_conv": lv,
            "M_core_floor": lv * R_TARGET * (D_TARGET ** 2) / 6.0,
            "D_core_ceiling": math.sqrt(6.0 * M_REF_31_20 / (R_TARGET * lv)) if lv > 0.0 else float("inf"),
        })

    # 1F: Loose-bound slack analysis across beta (gauge + fermion slack)
    photon_zpe = free_photon_zpe_4d(32)
    slack_rows = []
    for b_val in (0.5, 1.0, 1.6, 2.5, 4.0, 8.0):
        cg = c_gauge(b_val)
        gf_opt = gaussian_flow_gauge_upper(b_val, lam=None, side_l=4)
        db_16 = d_block_pair(D_A_REF, b_val, 16, 32, 1.0)
        ef_free = free_wilson_fermion_4d_energy(D_A_REF, 1.0, 12)
        slack_rows.append({
            "beta": b_val,
            "minus_C_g": -cg,
            "e_g_gauss_opt": gf_opt["e_g_upper"],
            "lam_opt": gf_opt["lam"],
            "e_g_weak_harmonic_est": -6.0 * b_val + photon_zpe,
            "gauge_bound_slack_vs_gauss": gf_opt["e_g_upper"] - (-cg),
            "minus_f_da": -f_da_ref,
            "minus_D_b_16_da": -db_16,
            "e_f_free_4d_da": ef_free,
            "fermion_bound_slack_vs_16block": (-db_16) - (-f_da_ref),
            "total_loose_bound_slack": (gf_opt["e_g_upper"] - (-cg)) + ((-db_16) - (-f_da_ref)),
        })

    return {
        "M_ref_31_20": M_REF_31_20,
        "J_max_ref": J_MAX_REF,
        "core_U_cap": CORE_U_CAP,
        "triangle_free_16_verified": triangle_free_16,
        "dimer_70_crosscheck": {
            "d_a": {
                "D_b_analytic": db_dimer_da,
                "neg_e0_2st": -dimer_da["e0_2st_per_site"],
                "err_2st": err_2st_da,
                "neg_e0_full_70": -dimer_da["e0_full_per_site"],
                "full_over_2st": (-dimer_da["e0_full_per_site"]) / db_dimer_da,
            },
            "d_e_1e4": {
                "D_b_analytic": db_dimer_de,
                "neg_e0_2st": -dimer_de["e0_2st_per_site"],
                "err_2st": err_2st_de,
                "neg_e0_full_70": -dimer_de["e0_full_per_site"],
                "full_over_2st": (-dimer_de["e0_full_per_site"]) / db_dimer_de,
            },
        },
        "block_l4_tilings": block_l_rows,
        "certified_brackets": brackets,
        "outer_shoulder": {
            "ref_8192": sh_ref_8k,
            "ref_32768": sh_ref_32k,
            "quadrature_diff_M": abs(sh_ref_32k["M_floor_K1"] - sh_ref_8k["M_floor_K1"]),
            "at_d_e_min": sh_dmin,
            "uniform_beta_ge_1_g_le_001": sh_unif,
        },
        "core_budget": {
            "x_star_ref": x_star_ref,
            "L_conv_lin_coeff": lin_coeff,
            "x_bar_max": x_bar_max,
            "M_core_at_xstar": core_rows[-2]["M_core_floor"],
            "M_disjoint_outer_plus_core": sh_ref_8k["M_floor_K1"] + core_rows[-2]["M_core_floor"],
            "rows": core_rows,
        },
        "free_photon_zpe_4d": photon_zpe,
        "loose_bound_slack_vs_beta": slack_rows,
    }


# ---------------------------------------------------------------------------
# Gate 2: Active-Endpoint-Projected Hopping Preflight (Model P2 & Model P1)
# ---------------------------------------------------------------------------
def run_gate2(dimer_mats: dict[str, np.ndarray]) -> dict:
    # 2A: Verify exact zero-inactive-virtual-pair operator inequalities on random
    #     2^4 orbital + random U(1) gauge link configurations!
    rng = np.random.default_rng(11021)
    b_mat, _ = build_clifford_b_alpha1()
    # Build 4D Clifford matrices alpha_0..alpha_3 anticommuting with B
    sx = np.array([[0, 1], [1, 0]], dtype=np.complex128)
    sy = np.array([[0, -1j], [1j, 0]], dtype=np.complex128)
    sz = np.array([[1, 0], [0, -1]], dtype=np.complex128)
    i2 = np.eye(2, dtype=np.complex128)
    gam = [sx, sy, sz]
    # 4D Hermitian alphas that anticommute with B = kron(sz, i2):
    # alpha_0..2 = kron(sx, gam_j), alpha_3 = kron(sy, i2)
    alphas = [np.kron(sx, g) for g in gam] + [np.kron(sy, i2)]
    for a_idx in range(4):
        if la.norm(alphas[a_idx] @ alphas[a_idx] - np.eye(4)) > 1e-14:
            raise RuntimeError("alpha^2 != I")
        if la.norm(alphas[a_idx] @ b_mat + b_mat @ alphas[a_idx]) > 1e-14:
            raise RuntimeError("{alpha, B} != 0")
        for b_idx in range(a_idx + 1, 4):
            if la.norm(alphas[a_idx] @ alphas[b_idx] + alphas[b_idx] @ alphas[a_idx]) > 1e-14:
                raise RuntimeError("{alpha_a, alpha_b} != 0")

    # Verify on a 2^4 = 16-site periodic lattice (4^1? No, 2^4 has 2 sites per axis,
    # so site i has 4 distinct neighbors with +mu and -mu coinciding -> use a 4x2x2x2=32
    # or 3^4=81? Use 3x3x2x2=36 or simpler: 4-regular? Wait: on periodic L=3 in all 4D,
    # N=81 sites -> 324x324 matrix, super fast (~10 ms per diagonalization!) and every
    # site has 8 distinct directed neighbors!)
    n_lat = 81  # 3^4 periodic lattice: 8 distinct neighbors per site!
    coords = np.array([(i // 27, (i // 9) % 3, (i // 3) % 3, i % 3) for i in range(n_lat)])

    def site_id(c0: int, c1: int, c2: int, c3: int) -> int:
        return ((c0 % 3) * 27) + ((c1 % 3) * 9) + ((c2 % 3) * 3) + (c3 % 3)

    directed_edges = []
    for i in range(n_lat):
        c = coords[i]
        for mu in range(4):
            c_fwd = c.copy()
            c_fwd[mu] = (c_fwd[mu] + 1) % 3
            j = site_id(int(c_fwd[0]), int(c_fwd[1]), int(c_fwd[2]), int(c_fwd[3]))
            directed_edges.append((i, j, mu))

    op_bound_checks = []
    for mode in ("p2_ninj", "p1_mean"):
        min_margin = float("inf")
        max_exact_zero_err = 0.0
        for trial_idx in range(6):
            # Include all-inactive trial_idx=0 and random mixed configurations
            if trial_idx == 0:
                occ = np.zeros(n_lat, dtype=np.float64)
            elif trial_idx == 1:
                occ = np.ones(n_lat, dtype=np.float64)
            else:
                p_act = 0.15 * trial_idx
                occ = (rng.random(n_lat) < p_act).astype(np.float64)
            d_e_t, d_a_t, t_f_t = 4.5, 3.15, 1.0
            d_site = d_e_t * (1.0 - occ) + d_a_t * occ

            h_1p = np.zeros((4 * n_lat, 4 * n_lat), dtype=np.complex128)
            for i in range(n_lat):
                h_1p[4 * i:4 * i + 4, 4 * i:4 * i + 4] = d_site[i] * b_mat
            for i, j, mu in directed_edges:
                w_ij = occ[i] * occ[j] if mode == "p2_ninj" else 0.5 * (occ[i] + occ[j])
                if w_ij == 0.0:
                    continue
                u_link = np.exp(1j * rng.uniform(-math.pi, math.pi))
                blk = -0.5 * t_f_t * w_ij * u_link * (b_mat + 1j * alphas[mu])
                h_1p[4 * i:4 * i + 4, 4 * j:4 * j + 4] += blk
                h_1p[4 * j:4 * j + 4, 4 * i:4 * i + 4] += blk.conj().T

            evals = la.eigvalsh(h_1p)
            e_ferm_exact = float(2.0 * np.sum(d_site) - 0.5 * np.sum(np.abs(evals)))
            n_act = float(np.sum(occ))
            if mode == "p2_ninj":
                e_ferm_lb = -f_ferm(d_a_t, t_f_t) * n_act
            else:
                e_ferm_lb = -(f_ferm(d_a_t, t_f_t) + (t_f_t ** 2) / d_e_t) * n_act
            margin = (e_ferm_exact - e_ferm_lb) / n_lat
            min_margin = min(min_margin, margin)
            if trial_idx == 0:
                max_exact_zero_err = max(max_exact_zero_err, abs(e_ferm_exact))
            if margin < -1e-12:
                raise RuntimeError(f"Operator lower bound violated for {mode}: {margin}")
        op_bound_checks.append({
            "mode": mode,
            "lattice": "3^4 (81 sites, 324 links, random U(1) links)",
            "n_trials": 6,
            "all_inactive_fermion_energy_abs_err": max_exact_zero_err,
            "min_margin_per_site": min_margin,
            "operator_bound_verified": bool(min_margin >= -1e-12 and max_exact_zero_err < 1e-12),
        })

    # 2B: Parameter sweep comparing Model P2 (n_i n_j) and Model P1 ((n_i+n_j)/2)
    #     across certified-vacuum window, shoulder bound, free-fermion diagnostic,
    #     and entanglement-allowing core ceiling!
    beta_ref = 1.6
    c_g_ref = c_gauge(beta_ref)
    configs = [
        # (label, mode, d_e, d_a, t_f, beta, g, B0_target)
        ("P2_constmass_315_g005", "p2_ninj", 3.15, 3.15, 1.0, 1.6, 0.005, 0.080),
        ("P2_de45_da315_g005", "p2_ninj", 4.50, 3.15, 1.0, 1.6, 0.005, 0.080),
        ("P2_de25_da25_g005", "p2_ninj", 2.50, 2.50, 1.0, 1.6, 0.005, 0.080),
        ("P2_de15_da25_g005", "p2_ninj", 1.50, 2.50, 1.0, 1.6, 0.005, 0.080),
        ("P2_soft_tf05_da16", "p2_ninj", 1.60, 1.60, 0.5, 1.6, 0.005, 0.080),
        ("P2_highbeta_b4_g005", "p2_ninj", 3.15, 3.15, 1.0, 4.0, 0.005, 0.080),
        ("P1_constmass_315_g005", "p1_mean", 3.15, 3.15, 1.0, 1.6, 0.005, 0.080),
        ("P1_de45_da315_g005", "p1_mean", 4.50, 3.15, 1.0, 1.6, 0.005, 0.080),
        ("P1_de25_da25_g005", "p1_mean", 2.50, 2.50, 1.0, 1.6, 0.005, 0.080),
        ("P1_de10_da25_g005", "p1_mean", 1.00, 2.50, 1.0, 1.6, 0.005, 0.080),
        ("P1_soft_tf05_da16", "p1_mean", 1.60, 1.60, 0.5, 1.6, 0.005, 0.080),
        ("P1_highbeta_b4_g005", "p1_mean", 3.15, 3.15, 1.0, 4.0, 0.005, 0.080),
    ]

    preflight_rows = []
    for label, mode, d_e, d_a, t_f, beta, g_mix, b0_target in configs:
        c_g = c_gauge(beta)
        f_da = f_ferm(d_a, t_f)
        p1_extra = (t_f * t_f / d_e) if mode == "p1_mean" else 0.0
        delta_cert = c_g + f_da + p1_extra + b0_target

        # Exact operator ground-state bracket (zero inactive constant term!)
        e_lo = two_by_two_min_eig(0.0, b0_target, -math.sqrt(2.0) * g_mix)
        e_up_inert = -2.0 * g_mix * g_mix / (delta_cert + math.hypot(delta_cert, 2.0 * g_mix))
        gf_opt = gaussian_flow_gauge_upper(beta, lam=None, side_l=4)
        e_up_act = delta_cert + gf_opt["e_g_upper"] - d_block_pair(d_a, beta, 16, 32, t_f)
        e_up = min(e_up_inert, e_up_act)

        # Mean activation bound: B0 * x - sqrt(8)*g*sqrt(x) <= e_up
        b_lin = math.sqrt(8.0) * g_mix
        rt = (b_lin + math.sqrt(max(0.0, b_lin * b_lin + 4.0 * b0_target * e_up))) / (2.0 * b0_target)
        x_max = min(1.0, rt * rt)

        # Zero-doubler check: 2 t_f < d_a < 4 t_f and d_e > 0
        single_corner_ok = bool((2.0 * t_f < d_a < 4.0 * t_f) and (d_e > 0.0))

        # Coherent outer shoulder lower bounds:
        # (a) Delta-independent bound L^(alpha)(x) (uses e_g(x) >= x e_g(1) only)
        sh = coherent_shoulder_lower(mode, beta, d_e, d_a, g_mix, t_f, 0.10, 8192)
        # (b) Stronger bound at actual Delta_cert using exact gauge scaling e_g(x) >= -sqrt(x)*C_g(beta*sqrt(x))!
        sh_cert = coherent_shoulder_at_delta_cert_lower(mode, beta, d_e, d_a, delta_cert, g_mix, t_f, 0.10, 8192)
        x_star = sh["x_star"]
        m_outer_best_lb = max(sh["M_floor_K1"], sh_cert["M_floor_K1"])

        # Entanglement-allowing core ceiling at x_bar = x_star (using exact L_conv(x))
        l_conv_xstar = b0_target * x_star - 2.0 * math.sqrt(2.0) * g_mix * math.sqrt(
            max(0.0, x_star * (1.0 - x_star))
        )
        m_core_lb_xstar = max(0.0, l_conv_xstar) * R_TARGET * (D_TARGET ** 2) / 6.0

        # Honest reality check: what is the TRUE variational active-core energy U_var(1)
        # at delta_cert (showing the gauge + fermion bound slack!), AND what is the
        # actual free-fermion shoulder hill under endpoint degeneracy?
        u_core_var_upper_at_delta_cert = e_up_act
        free_diag = clamped_free_fermion_shoulder_diagnostic(mode, beta, d_e, d_a, g_mix, t_f, 10, 513)

        # Check dimer (70-neutral) intermediate-x convexity against linear chord
        d_mid = 0.5 * (d_e + d_a)
        t_mid = 0.5 * t_f if mode == "p1_mean" else 0.25 * t_f
        dim_x1 = solve_neutral_dimer(dimer_mats, d_a, d_a, beta, t_f)["e0_full_per_site"]
        dim_x05 = solve_neutral_dimer(dimer_mats, d_mid, d_mid, beta, t_mid)["e0_full_per_site"]
        # Positive means hill (no dimer dip); negative means dimer dip below chord!
        dimer_chord_excess_x05 = dim_x05 - 0.5 * dim_x1

        preflight_rows.append({
            "label": label,
            "mode": mode,
            "d_e": d_e,
            "d_a": d_a,
            "t_f": t_f,
            "beta": beta,
            "g": g_mix,
            "B0_cert": b0_target,
            "Delta_cert": delta_cert,
            "single_corner_no_doublers": single_corner_ok,
            "e_lower": e_lo,
            "e_upper": e_up,
            "cert_vacuum_in_window": bool(-J_MAX_REF < e_lo <= e_up < 0.0),
            "x_max_exact": x_max,
            "x_star": x_star,
            "outer_shoulder_delta_free_M_K1": sh["M_floor_K1"],
            "outer_shoulder_delta_free_K_ceil": sh["K_ceiling"],
            "outer_shoulder_delta_free_peak": sh["peak_lower"],
            "outer_shoulder_at_delta_cert_M_K1": sh_cert["M_floor_K1"],
            "outer_shoulder_at_delta_cert_K_ceil": sh_cert["K_ceiling"],
            "outer_shoulder_at_delta_cert_peak": sh_cert["peak_lower"],
            "core_lower_M_at_xstar": m_core_lb_xstar,
            "disjoint_lower_M_delta_free_K1": sh["M_floor_K1"] + m_core_lb_xstar,
            "disjoint_lower_M_at_delta_cert_K1": m_outer_best_lb + m_core_lb_xstar,
            "clears_delta_free_and_core_lower_bounds_at_K1": bool(
                (-J_MAX_REF < e_lo <= e_up < 0.0)
                and single_corner_ok
                and (sh["M_floor_K1"] + m_core_lb_xstar <= M_REF_31_20)
            ),
            "clears_all_operator_lower_bounds_at_delta_cert_K1": bool(
                (-J_MAX_REF < e_lo <= e_up < 0.0)
                and single_corner_ok
                and (m_outer_best_lb + m_core_lb_xstar <= M_REF_31_20)
            ),
            "dimer70_chord_excess_x05": dimer_chord_excess_x05,
            "u_core_var_upper_at_delta_cert": u_core_var_upper_at_delta_cert,
            "free_fermion_endpt_degen_chord_diag": free_diag,
        })

    # 2C: Explicit comparison of constant hopping at g = 0.001, B0 = 0.08 vs P2/P1
    #     showing that lowering g rescues Core_Budget in constant hopping ONLY while
    #     leaving its outer shoulder M >= 655 (and d_e >= 2,007) unfixable!
    sh_const_g001 = coherent_shoulder_lower("const", 1.6, 10000.0, D_A_REF, 0.001, 1.0, 0.10, 8192)
    f_de_1e4 = f_ferm(10000.0, 1.0)
    x_star_const = (10000.0 - 4.0) / (10000.0 - D_A_REF)
    e_lo_const_g001 = two_by_two_min_eig(-f_de_1e4, 0.08, -math.sqrt(2.0) * 0.001)
    # Exact L_conv(x_star) = -f(d_e) + (B0 + f(d_e)) * x_star - 2 sqrt(2) g sqrt(x_star*(1-x_star))
    l_conv_const_g001 = (
        -f_de_1e4
        + (0.08 + f_de_1e4) * x_star_const
        - 2.0 * math.sqrt(2.0) * 0.001 * math.sqrt(x_star_const * (1.0 - x_star_const))
    )
    const_low_g_control = {
        "d_e": 10000.0,
        "g": 0.001,
        "B0": 0.08,
        "x_star_exact": x_star_const,
        "e_lower": e_lo_const_g001,
        "L_conv_at_xstar": l_conv_const_g001,
        "core_lower_M_xstar": l_conv_const_g001 * R_TARGET * (D_TARGET ** 2) / 6.0,
        "outer_shoulder_M_K1": sh_const_g001["M_floor_K1"],
        "outer_shoulder_K_ceil": sh_const_g001["K_ceiling"],
        "still_blocked_by_outer_shoulder_and_de_wall": bool(sh_const_g001["M_floor_K1"] > M_REF_31_20),
    }

    # 2D: Exact Pure-Gauge Concavity / Photon-ZPE Shoulder Diagnostic!
    # Because H_g(x) = sum E^2/(2 beta) - beta x sum cos(Phi) = sqrt(x) * H_g^pure(beta*sqrt(x)),
    # exact scaling gives e_g(x; beta) = sqrt(x) * e_g^pure(beta*sqrt(x)).
    # (i) Rigorous operator lower bound on gauge chord excess:
    #     Delta_g_lb(x; beta) = max(0, -x * e_g_Gauss(1; beta) - sqrt(x) * C_g(beta * sqrt(x)))
    # (ii) Weak-coupling harmonic photon-ZPE chord excess (3 transverse polarizations):
    #     Delta_g_harm(x) = e_ZPE_photon * (sqrt(x) - x), independent of beta!
    photon_zpe = free_photon_zpe_4d(32)
    gauge_shoulder_rows = []
    for b_val in (1.6, 2.5, 4.0, 8.0):
        eg1_up = gaussian_flow_gauge_upper(b_val, lam=None, side_l=4)["e_g_upper"]
        # Conservative lower-rectangle integral over theta in [0, pi/2] (full arc)
        # AND restricted to x >= 0.10 (for direct comparison with x_e <= 0.10 outer arc).
        n_b = 4096
        th_grid = np.linspace(0.0, 0.5 * math.pi, n_b + 1)
        h_th = 0.5 * math.pi / n_b
        o_cert_full = 0.0
        o_cert_ge01 = 0.0
        peak_cert = 0.0
        x_peak = 0.0
        x_sup_max = 0.0
        for i in range(n_b):
            x_lo = math.sin(th_grid[i]) ** 2
            x_hi = math.sin(th_grid[i + 1]) ** 2
            # -x * eg1_up is increasing in x (since eg1_up < 0), min at x_lo;
            # sqrt(x) * C_g(beta*sqrt(x)) is increasing in x, max at x_hi.
            dg_lo = (-x_lo * eg1_up) - (math.sqrt(x_hi) * c_gauge(b_val * math.sqrt(x_hi)))
            if dg_lo > peak_cert:
                peak_cert = dg_lo
                x_peak = 0.5 * (x_lo + x_hi)
            if dg_lo > 0.0:
                x_sup_max = max(x_sup_max, x_hi)
                inc = h_th * math.sqrt(dg_lo)
                o_cert_full += inc
                if x_lo >= 0.10:
                    o_cert_ge01 += inc
        m_gauge_cert_full = (2.0 * R_TARGET * D_TARGET / 3.0) * o_cert_full
        m_gauge_cert_ge01 = (2.0 * R_TARGET * D_TARGET / 3.0) * o_cert_ge01
        gauge_shoulder_rows.append({
            "beta": b_val,
            "e_g_gauss_opt": eg1_up,
            "peak_certified_gauge_chord_excess": peak_cert,
            "x_at_peak": x_peak,
            "x_last_certified_positive_cell_hi": x_sup_max,
            "O_certified_gauge_full_0_to_1": o_cert_full,
            "M_certified_gauge_full_K1": m_gauge_cert_full,
            "O_certified_gauge_ge_0p10": o_cert_ge01,
            "M_certified_gauge_ge_0p10_K1": m_gauge_cert_ge01,
        })

    # Harmonic photon-ZPE shoulder integral over [0, theta_*] for x_* = 0.40, 0.79, 0.89, 1.00
    harm_gauge_rows = []
    for x_end in (0.40, 0.7875, 0.8874, 1.00):
        th_end = math.asin(math.sqrt(x_end))
        ths = np.linspace(0.0, th_end, 4097)
        xs = np.sin(ths) ** 2
        dg_h = photon_zpe * (np.sqrt(xs) - xs)
        y_h = np.sqrt(np.maximum(0.0, dg_h))
        o_h = float(np.sum(0.5 * (y_h[:-1] + y_h[1:]) * np.diff(ths)))
        m_h = (2.0 * R_TARGET * D_TARGET / 3.0) * o_h
        harm_gauge_rows.append({
            "x_star": x_end,
            "peak_photon_zpe_hill": float(np.max(dg_h)),
            "O_photon_zpe": o_h,
            "M_photon_zpe_K1": m_h,
            "K_ceil_photon_zpe": (M_REF_31_20 / m_h) ** 2 if m_h > 0.0 else float("inf"),
        })

    return {
        "exact_operator_bound_checks": op_bound_checks,
        "projected_hopping_preflight": preflight_rows,
        "const_low_g_control": const_low_g_control,
        "gauge_concavity_shoulder_diagnostic": {
            "scaling_identity": "e_g(x; beta) = sqrt(x) * e_g^pure(beta * sqrt(x))",
            "free_photon_zpe_4d": photon_zpe,
            "support_and_harmonic_caveats": (
                "x_last_certified_positive_cell_hi records only the highest lower-rectangle bin "
                "where the loose certified difference (-x e_g_Gauss - sqrt(x) C_g(beta sqrt(x))) "
                "remains positive, NOT an upper bound on the true positive support of e_g(x)-x e_g(1). "
                "The weak-coupling harmonic photon-ZPE estimate 4.1665*(sqrt(x)-x) is an illustrative "
                "Coulomb-phase diagnostic that loses weak-coupling control as x -> 0 (where beta*sqrt(x) "
                "crosses below the confining transition). Co-scaling both electric and magnetic gauge "
                "terms linearly with activation removes this sqrt(x)-x concavity hill identically."
            ),
            "certified_operator_gauge_excess_rows": gauge_shoulder_rows,
            "weak_coupling_photon_zpe_hill_rows": harm_gauge_rows,
        },
    }


# ---------------------------------------------------------------------------
# Gate 3: Exact 630-State Fully Entangled 2-Site Quantum Dimer ED
# ---------------------------------------------------------------------------
def run_gate3(dimer_mats: dict[str, np.ndarray]) -> dict:
    """Compare exact fully entangled 2-site quantum ground states across
    constant hopping, P2 (n_i n_j), and P1 ((n_i+n_j)/2) without product approx.
    """
    rows = []
    # 3A: Reference inactive-exterior regime (Delta = 9.0, beta = 1.6, g = 0.01, K = nu = 1)
    for label, mode, d_e, d_a, delta_act, g_mix in [
        ("const_de1e4_D9", "const", 10000.0, 3.15, 9.0, 0.01),
        ("const_de45_D9_FAIL_depth", "const", 4.5, 3.15, 9.0, 0.01),
        ("p2_de45_D9_g01", "p2_ninj", 4.5, 3.15, 9.0, 0.01),
        ("p2_de315_D9_g005", "p2_ninj", 3.15, 3.15, 9.0, 0.005),
        ("p1_de45_D9_g01", "p1_mean", 4.5, 3.15, 9.0, 0.01),
        ("p1_de315_D9_g005", "p1_mean", 3.15, 3.15, 9.0, 0.005),
        # Near-coexistence regime on a single open bond (no plaquette term, so
        # pure active bond energy is Delta - D_dimer(d_a) ~ Delta - 0.074 -> coex near Delta ~ 0.074)
        ("p2_de315_near_bond_coex_D010", "p2_ninj", 3.15, 3.15, 0.10, 0.005),
        ("p2_de315_active_wins_D005", "p2_ninj", 3.15, 3.15, 0.05, 0.005),
        ("p1_de315_near_bond_coex_D010", "p1_mean", 3.15, 3.15, 0.10, 0.005),
        ("p1_de315_active_wins_D005", "p1_mean", 3.15, 3.15, 0.05, 0.005),
    ]:
        res = solve_entangled_630_dimer(
            dimer_mats, mode=mode, d_e=d_e, d_a=d_a, beta=1.6,
            delta_act=delta_act, g_mix=g_mix, k_swap=1.0, nu_pen=1.0, t_f=1.0
        )
        res["label"] = label
        res["mode"] = mode
        res["d_e"] = d_e
        res["d_a"] = d_a
        res["Delta"] = delta_act
        res["g"] = g_mix
        res["in_neg_jmax_window"] = bool(-J_MAX_REF < res["e0_per_site"] < 0.0)
        rows.append(res)

    return {
        "hilbert_dim": 630,
        "note": (
            "Exact 2-site open-bond ED (9 orbital x 70 Gauss-neutral charged fermion states, "
            "no plaquettes on 2 sites). Tests exact orbital-fermion-gauge entanglement "
            "and inactive virtual-pair suppression without any product-state assumption. "
            "In double-precision eigh, tiny symmetry-breaking gaps (~1e-11..1e-10) and "
            "entanglement entropies (~1e-14..1e-13) in the deep inactive regime are subject "
            "to machine-epsilon eigenvalue/singular-value noise and are diagnostic only."
        ),
        "rows": rows,
    }


def main() -> None:
    t0 = time.perf_counter()
    dimer_mats = build_neutral_dimer_fermion_matrices()
    g1 = run_gate1(dimer_mats)
    g2 = run_gate2(dimer_mats)
    g3 = run_gate3(dimer_mats)
    elapsed = time.perf_counter() - t0

    payload = {
        "script": "research/substructure_gates/tier1/s11a_discrete_active_preflight.py",
        "elapsed_sec": elapsed,
        "gate1_gpt_pro_const_hopping_verification": g1,
        "gate2_projected_hopping_preflight": g2,
        "gate3_exact_630_entangled_dimer_ed": g3,
    }

    out_path = Path("research/substructure_gates/results/s11a_discrete_active_preflight.json")
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(payload, indent=2) + "\n")

    print(f"S11A completed in {elapsed:.3f} s -> {out_path}")
    print(
        f"Gate 1: ref e0 in [{g1['certified_brackets'][3]['e_lower']:.7f}, "
        f"{g1['certified_brackets'][3]['e_upper']:.7f}], "
        f"x_max={g1['certified_brackets'][3]['x_max_exact']:.6f}, "
        f"M_outer={g1['outer_shoulder']['ref_8192']['M_floor_K1']:.2f}, "
        f"M_core={g1['core_budget']['M_core_at_xstar']:.2f}, "
        f"dimer_de_ratio={g1['dimer_70_crosscheck']['d_e_1e4']['full_over_2st']:.12f}"
    )
    print(f"Gate 1: 4D photon ZPE = {g1['free_photon_zpe_4d']:.6f}")
    for row in g2["projected_hopping_preflight"]:
        fd = row["free_fermion_endpt_degen_chord_diag"]
        print(
            f"Gate 2 [{row['label']}]: e0 in [{row['e_lower']:.6f}, {row['e_upper']:.6f}] "
            f"x*={row['x_star']:.4f} M_sh_df={row['outer_shoulder_delta_free_M_K1']:.1f} "
            f"M_sh_cert={row['outer_shoulder_at_delta_cert_M_K1']:.1f} "
            f"M_core_lb={row['core_lower_M_at_xstar']:.1f} "
            f"clear_cert={row['clears_all_operator_lower_bounds_at_delta_cert_K1']} "
            f"M_free_K1={fd['M_free_K1_endpt_degen_chord']:.1f} "
            f"min_u_free={fd['min_u_free_full_arc']:+.2e}"
        )
    for row in g3["rows"]:
        print(
            f"Gate 3 [{row['label']}]: e0={row['e0_per_site']:+.7f} "
            f"x={row['mean_x']:.6f} pAA={row['p_AA']:.6f} "
            f"n_ph={row['mean_nph_per_site']:.6f} S_ent={row['S_ent_orb_fg']:.5f}"
        )


if __name__ == "__main__":
    main()
