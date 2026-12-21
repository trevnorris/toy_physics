#!/usr/bin/env python3
"""
Frontier A Stage 9 — Sprint 10 Active Quantum Transfer Preflight (`S10A-quantum-preflight`).

Independently verifies GPT Pro's Sprint 10 analytic exclusion of a negative-bare-energy
GROUND STATE with mean mobile weight x <= 0.10 for the 4+1D compact-gauge + quantum-rotor +
charged-Wilson-fermion transfer Hamiltonian (zero Monte Carlo, sub-15s), AND adds a
non-circular variational upper-bound diagnostic separating:
  (A) the uncanceled flat bosonic rotor zero-point energy A(K) ~ 1 relative to the classical
      L = 0 bottom (compared against the 4D harmonic spin-wave BZ integral and independent
      1D Schwinger-Bessel integral),
  (B) the upper-bound equality beta_Ueq (U_mobile == U_inert_trial) and one-sided exclusion
      threshold beta_excl (U_mobile < L_inert), which do not bracket a physical coexistence
      transition, and
  (C) the shift-invariant variational upper-bound comparison between an independently width-
      optimized intermediate-z product rotor + 1-pair dimer trial and the <z> <= 0.10 inert
      product trial across K (at K = 83 both select equal width, isolating pure rotation +
      dimer gain; at small K, width relaxation also contributes; even L or thermodynamic limit;
      does not establish superiority over the optimized entangled inert sector).

Scope and conventions:
  - Continuous physical time, periodic L^4 cubic spatial lattice (L >= 3), hbar = c = 1,
    unit pitch, I = K, g_E^2 = 1/beta, d = 4, t = 4/3.15, 1 <= s <= t, |j| <= 0.02.
  - Energy reference: empty particle-hole state at zero hopping and classical L = 0 bottom
    has E = 0 (no hand-fitted subtraction).
  - Reference neutral gravity supply M_{31,20} = 31 * 20^3 / (64 pi^2) = 392.6196 is loaded
    from Sprint 9's audited JSON (conditional on N = 31, r_sub = 20; not an independently
    measured neutral M_5^3).
"""

from __future__ import annotations

import json
import math
import os
import sys
import time
from pathlib import Path
from typing import Any

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("OMP_NUM_THREADS", "1")

import numpy as np
from scipy.integrate import quad
from scipy.linalg import eigh, eigh_tridiagonal
from scipy.optimize import brentq
from scipy.special import i0e

ROOT = Path(__file__).resolve().parents[3]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

S9A_JSON_PATH = ROOT / "research" / "substructure_gates" / "results" / "s9a_active_closure_verification.json"
RESULT_PATH = ROOT / "research" / "substructure_gates" / "results" / "s10a_quantum_transfer_preflight.json"

D_MASS = 4.0
T_HOP = 4.0 / 3.15
ETA_FERM = 4.0 * T_HOP * T_HOP / D_MASS
MAX_J = 0.020
R_WALL = 400.0
D_WALL = 8.0
N_FLOW_PER_SITE_L3 = 3.0 + 1.0 / 81.0  # (3 n + 1) / n at L = 3 (n = 81); decreasing for L > 3


# ==============================================================================
# 1. Exact Analytic Bounds & Independent Fourier / Fock / Cycle-Space Checks
# ==============================================================================

def h_plaq(beta: float) -> float:
    """Plaquette uncertainty lower-bound gain h(beta) = (sqrt(1 + 24 beta^2) - 1) / (2 beta)."""
    return 12.0 * beta / (math.sqrt(1.0 + 24.0 * beta * beta) + 1.0)


def pair_rotor_lower(K: float) -> float:
    """Four-bond rotor uncertainty lower bound A(K) = sqrt(1 + 1/(64 K^2)) - 1/(8 K)."""
    return 1.0 / (math.sqrt(1.0 + 1.0 / (64.0 * K * K)) + 1.0 / (8.0 * K))


def single_site_lower(K: float, x: float) -> float:
    """Single-site sin(2 theta) uncertainty lower bound (1 - 2x)^2 / (8 K x (1 - x)) for 0 < x <= 1/2."""
    return (1.0 - 2.0 * x) ** 2 / (8.0 * K * x * (1.0 - x))


def b0_threshold(K: float) -> float:
    """Proof boundary beta_0(K) = 1.46 / min(K, 1) + 0.05."""
    return 1.46 / min(K, 1.0) + 0.05


def inactive_lower(K: float, beta: float, j_abs: float, x0: float) -> float:
    """Uniform exact many-body lower bound L(K, beta, x0) over all Gauss states with mean z <= x0 <= 1/2."""
    rot_lb = max(pair_rotor_lower(K), single_site_lower(K, x0))
    return rot_lb - abs(j_abs) - (6.0 * beta - h_plaq(beta) + ETA_FERM) * x0


def mobile_upper(K: float, beta: float, j_abs: float) -> dict[str, float]:
    """Explicit Gauss-law divergence-free flow + |cos(theta/2)|^p variational upper bound."""
    p = 24.0 * max(K, 1.0)
    y = (p * p + p + 1.0) / ((p + 1.0) * (p + 2.0))
    rotor_kin = (p * p) / (8.0 * K * (2.0 * p - 1.0))
    rotor_align = 4.0 * K * (2.0 * p + 1.0) / ((p + 1.0) ** 2)
    elec_ub = N_FLOW_PER_SITE_L3 / beta
    plaq_gain = 6.0 * beta * (y ** 4) * math.exp(-0.5)
    total = rotor_kin + rotor_align + abs(j_abs) + elec_ub - plaq_gain
    return {
        "p": float(p),
        "trial_x": float(y),
        "rotor_kin": float(rotor_kin),
        "rotor_align": float(rotor_align),
        "rotor_total": float(rotor_kin + rotor_align),
        "elec_ub": float(elec_ub),
        "plaq_gain": float(plaq_gain),
        "total_upper": float(total),
    }


def fourier_mathieu_ground(A_kin: float, B_cos: float, n_cut: int) -> float:
    """Exact truncated Fourier Rayleigh-Ritz ground state of H = A_kin * l^2 - B_cos * cos(theta)."""
    diag = A_kin * (np.arange(-n_cut, n_cut + 1, dtype=np.float64) ** 2)
    off = np.full(2 * n_cut, -0.5 * B_cos, dtype=np.float64)
    vals = eigh_tridiagonal(diag, off, select="i", select_range=(0, 0), eigvals_only=True)
    return float(vals[0])


def single_site_constrained_ed(K: float, x_target: float, n_cut: int = 96) -> dict[str, float]:
    """
    Independent Fourier ED check of the single-site uncertainty bound:
      min_{<cos^2(theta)> = x_target} <L^2 / (2 K)> >= (1 - 2 x_target)^2 / (8 K x_target (1 - x_target)).
    Solved via exact Legendre dual: maximize_mu [ E_0(L^2/(2K) + mu cos^2(theta)) - mu x_target ].
    In the Fourier basis |l>, cos^2(theta) = 1/2 + (1/4)(e^{2i theta} + e^{-2i theta}).
    """
    ls = np.arange(-n_cut, n_cut + 1, dtype=np.float64)
    m_dim = len(ls)
    H_kin = np.diag((ls * ls) / (2.0 * K))
    Z_op = 0.5 * np.eye(m_dim, dtype=np.float64)
    for idx in range(m_dim - 2):
        Z_op[idx, idx + 2] = 0.25
        Z_op[idx + 2, idx] = 0.25

    def mean_z_at_mu(mu: float) -> tuple[float, float, float]:
        evals, evecs = eigh(H_kin + mu * Z_op, subset_by_index=[0, 0])
        psi = evecs[:, 0]
        z_val = float(psi @ (Z_op @ psi))
        kin_val = float(psi @ (H_kin @ psi))
        return z_val, kin_val, float(evals[0])

    # Bracket mu > 0 (pushes <z> below 1/2 toward x_target)
    lo, hi = 0.0, 1.0
    while mean_z_at_mu(hi)[0] > x_target:
        hi *= 2.0
    mu_star = float(brentq(lambda mu: mean_z_at_mu(mu)[0] - x_target, lo, hi, xtol=1e-12))
    z_star, kin_star, _ = mean_z_at_mu(mu_star)
    lb = single_site_lower(K, x_target)
    return {
        "K": float(K),
        "x_target": float(x_target),
        "x_achieved": z_star,
        "exact_ed_kin": kin_star,
        "uncertainty_lower": float(lb),
        "margin": float(kin_star - lb),
        "bound_holds": bool(kin_star >= lb - 1e-12),
    }


def verify_exact_fock_dimer(z_val: float, beta_list: list[float], j_val: float, s_val: float) -> dict[str, Any]:
    """
    Construct the FULL 256-state two-site charged-fermion Fock space (8 fermionic modes =
    4 modes/site = 2 particle + 2 hole modes per site) restricted to its 70-dimensional neutral
    dimer sector C(8, 4) = 70, coupled to an explicit integer electric link flux E obeying
    Gauss's law on the dimer: E = N_a(0) - N_b(0) = -(N_a(1) - N_b(1)), so flux is uniquely
    fixed by the left site's charge.

    Independently verify that the exact full 70-state neutral-dimer ground energy per site
    E_dimer / 2 is <= the analytic 2-state variational upper bound (and check exact agreement
    on the 0-pair + 1-pair truncated subspace). Complete lattice dimer matching requires
    even L (or thermodynamic limit).
    """
    # Explicit 4x4 anticommuting Hermitian Clifford matrices B and alpha_1
    B_mat = np.diag([1.0, 1.0, -1.0, -1.0]).astype(np.complex128)
    alpha1 = np.kron(np.array([[0.0, 1.0], [1.0, 0.0]], dtype=np.complex128), np.eye(2, dtype=np.complex128))
    cliff_anticomm_err = float(np.max(np.abs(B_mat @ alpha1 + alpha1 @ B_mat)))
    B_sq_err = float(np.max(np.abs(B_mat @ B_mat - np.eye(4))))
    a1_sq_err = float(np.max(np.abs(alpha1 @ alpha1 - np.eye(4))))

    # Single-link hopping matrix M_hop = (t B + i s alpha_1) / 2 in (a1, a2, b1^dag, b2^dag) basis
    # On two sites, 8 fermionic operators c_0..c_3 (site 0) and c_4..c_7 (site 1):
    #   c_0, c_1 = a_1(0), a_2(0)  [charge +1, particle]
    #   c_2, c_3 = b_1^dag(0), b_2^dag(0) [hole creation => occupied c_2 means NO b_1 hole! Wait:
    #     N_b = b^dag b = 1 - c^dag c, so N_a - N_b = (n0 + n1) - ((1-n2) + (1-n3)) = (n0+n1+n2+n3) - 2!
    #     And d (N_a + N_b) = d (n0 + n1 + 2 - n2 - n3) = d (c^dag B c + 2)! Matches text identically!]
    # Build exact 256-state 8-mode Fock space, restrict to total N_occ = 4 (neutral dimer: q0 + q1 = 0).
    neutral_states = [st for st in range(256) if bin(st).count("1") == 4]
    st_to_idx = {st: i for i, st in enumerate(neutral_states)}
    n_st = len(neutral_states)  # C(8, 4) = 70 neutral dimer Fock states!

    M_hop = 0.5 * (T_HOP * B_mat + 1.0j * s_val * alpha1)
    pair_weight = float(np.sum(np.abs(M_hop[:2, 2:]) ** 2) + np.sum(np.abs(M_hop[2:, :2]) ** 2))
    # Empty state: site 0 has modes 2,3 occupied (no particles, no holes => n0=n1=0, n2=n3=1), same on site 1
    empty_st = (1 << 2) | (1 << 3) | (1 << 6) | (1 << 7)
    empty_idx = st_to_idx[empty_st]

    H_diag_mass = np.zeros(n_st, dtype=np.float64)
    q_left = np.zeros(n_st, dtype=np.float64)
    H_hop_unit = np.zeros((n_st, n_st), dtype=np.complex128)

    for col, st in enumerate(neutral_states):
        bits = [(st >> k) & 1 for k in range(8)]
        n_a0, n_b0 = bits[0] + bits[1], (1 - bits[2]) + (1 - bits[3])
        n_a1, n_b1 = bits[4] + bits[5], (1 - bits[6]) + (1 - bits[7])
        H_diag_mass[col] = D_MASS * (n_a0 + n_b0 + n_a1 + n_b1)
        q_left[col] = float(n_a0 - n_b0)
        # Apply - c_p^dag (M_hop)_{p, q-4} c_q  (from site 1 to site 0) and h.c.
        for p_orb in range(4):
            for q_orb in range(4):
                amp = M_hop[p_orb, q_orb]
                if abs(amp) < 1e-15:
                    continue
                # Term 1: - amp * c_{p}^dag c_{4+q}
                src, dst = 4 + q_orb, p_orb
                if ((st >> src) & 1) == 1 and ((st >> dst) & 1) == 0:
                    # Jordan-Wigner sign: count bits strictly between min and max
                    sign_src = -1.0 if (bin(st & ((1 << src) - 1)).count("1") % 2) else 1.0
                    st1 = st ^ (1 << src)
                    sign_dst = -1.0 if (bin(st1 & ((1 << dst) - 1)).count("1") % 2) else 1.0
                    st2 = st1 ^ (1 << dst)
                    row = st_to_idx[st2]
                    H_hop_unit[row, col] += -amp * sign_src * sign_dst
                # Term 2 (h.c.): - amp.conj() * c_{4+q}^dag c_{p}
                src2, dst2 = p_orb, 4 + q_orb
                if ((st >> src2) & 1) == 1 and ((st >> dst2) & 1) == 0:
                    sign_src = -1.0 if (bin(st & ((1 << src2) - 1)).count("1") % 2) else 1.0
                    st1 = st ^ (1 << src2)
                    sign_dst = -1.0 if (bin(st1 & ((1 << dst2) - 1)).count("1") % 2) else 1.0
                    st2 = st1 ^ (1 << dst2)
                    row = st_to_idx[st2]
                    H_hop_unit[row, col] += -amp.conjugate() * sign_src * sign_dst

    herm_err = float(np.max(np.abs(H_hop_unit - H_hop_unit.conj().T)))
    # Check 1-pair creation vector from empty_idx
    v1 = H_hop_unit[:, empty_idx]
    v1_norm2 = float(np.vdot(v1, v1).real)

    rows = []
    for beta in beta_list:
        H_full = np.diag(H_diag_mass + (q_left * q_left) / (2.0 * beta)) + z_val * H_hop_unit
        evals_full = eigh(H_full, eigvals_only=True)
        e_full_per_site = float(evals_full[0]) / 2.0 + 2.0 * j_val * z_val

        # Exact 2-state variational subspace span{|empty>, H_hop |empty>}
        u0 = np.zeros(n_st, dtype=np.complex128)
        u0[empty_idx] = 1.0
        u1 = v1 / math.sqrt(v1_norm2)
        H_2x2 = np.array([
            [float(np.vdot(u0, H_full @ u0).real), float(np.vdot(u0, H_full @ u1).real)],
            [float(np.vdot(u1, H_full @ u0).real), float(np.vdot(u1, H_full @ u1).real)],
        ], dtype=np.float64)
        e_2st_per_site = float(eigh(H_2x2, eigvals_only=True)[0]) / 2.0 + 2.0 * j_val * z_val

        delta = 2.0 * D_MASS + 1.0 / (2.0 * beta)
        e_analytic = 2.0 * j_val * z_val - (s_val * z_val) ** 2 / (delta + math.sqrt(delta * delta + 4.0 * (s_val * z_val) ** 2))
        rows.append({
            "beta": float(beta),
            "analytic_2state_upper": float(e_analytic),
            "fock_2state_subspace": float(e_2st_per_site),
            "fock_2state_err": float(abs(e_2st_per_site - e_analytic)),
            "fock_full_70state_per_site": float(e_full_per_site),
            "full_below_or_eq_2state": bool(e_full_per_site <= e_analytic + 1e-13),
            "negative_overshoot": bool(e_analytic < 0.0),
        })

    # Sufficient 2-state variational threshold where analytic U_cl(z) + j = 0:
    beta_crit_2state = 0.5 / (s_val * s_val * z_val / (4.0 * j_val) - 4.0 * j_val * z_val - 2.0 * D_MASS)
    # Exact 70-state full-dimer crossing threshold (slightly earlier due to higher pair sectors):
    def full_dimer_energy(beta_val: float) -> float:
        H_f = np.diag(H_diag_mass + (q_left * q_left) / (2.0 * beta_val)) + z_val * H_hop_unit
        return float(eigh(H_f, eigvals_only=True)[0]) / 2.0 + 2.0 * j_val * z_val
    beta_crit_full = float(brentq(full_dimer_energy, 0.5 * beta_crit_2state, 1.5 * beta_crit_2state, xtol=1e-13))
    return {
        "z": float(z_val),
        "j": float(j_val),
        "s": float(s_val),
        "clifford_anticomm_err": cliff_anticomm_err,
        "clifford_sq_err": max(B_sq_err, a1_sq_err),
        "fock_herm_err": herm_err,
        "full_fock_dim": 256,
        "neutral_dimer_dim": n_st,
        "pair_weight_normalized_to_s2": float(pair_weight / (s_val * s_val)),
        "v1_norm2_over_s2": float(v1_norm2 / (s_val * s_val)),
        "beta_overshoot_2state_sufficient_threshold": float(beta_crit_2state),
        "beta_overshoot_full_70state_threshold": beta_crit_full,
        "lattice_scope": "Complete dimer covering requires even L (or thermodynamic limit).",
        "rows": rows,
    }


def verify_small_cycle_flow_gaussian() -> dict[str, Any]:
    """
    Independent exact enumeration check of the Gauss-law divergence-free integer flow
    Gaussian wavefunction psi(E) ~ exp(-lambda/2 * sum E^2) on a small 2D periodic 2x2
    torus (4 sites, 8 links => cycle-space dimension = 8 - 4 + 1 = 5):
      - Verifies <sum E^2> <= (dim_flow) / (2 lambda) (Poisson summation inequality!)
      - Verifies <cos Phi_p> = exp(-2 lambda) <exp(-lambda E . v_p)> >= exp(-2 lambda)
        for a plaquette loop v_p of squared norm 4.
    """
    # 2x2 periodic square lattice: sites (x, y) in {0,1}^2, links: 4 horizontal + 4 vertical
    # Integer basis for divergence-free flows (dimension 5):
    #   3 independent elementary plaquettes + 2 global winding loops (x-winding, y-winding)
    # Index links: 0..3 horizontal from (x,y) to (x+1,y); 4..7 vertical from (x,y) to (x,y+1)
    def sid(x: int, y: int) -> int:
        return (x % 2) * 2 + (y % 2)

    B_inc = np.zeros((4, 8), dtype=np.int64)
    for x in range(2):
        for y in range(2):
            i = sid(x, y)
            eh = i
            ev = 4 + i
            B_inc[sid(x + 1, y), eh] += 1
            B_inc[i, eh] -= 1
            B_inc[sid(x, y + 1), ev] += 1
            B_inc[i, ev] -= 1

    # 3 elementary plaquettes at (0,0), (1,0), (0,1) + 2 winding loops (row y=0, col x=0)
    loops = []
    for px, py in [(0, 0), (1, 0), (0, 1)]:
        v = np.zeros(8, dtype=np.int64)
        v[sid(px, py)] += 1
        v[4 + sid(px + 1, py)] += 1
        v[sid(px, py + 1)] -= 1
        v[4 + sid(px, py)] -= 1
        loops.append(v)
    # Winding x at y=0
    wx = np.zeros(8, dtype=np.int64)
    wx[sid(0, 0)] = 1
    wx[sid(1, 0)] = 1
    loops.append(wx)
    # Winding y at x=0
    wy = np.zeros(8, dtype=np.int64)
    wy[4 + sid(0, 0)] = 1
    wy[4 + sid(0, 1)] = 1
    loops.append(wy)

    G_basis = np.stack(loops, axis=0)  # (5, 8)
    div_err = int(np.max(np.abs(B_inc @ G_basis.T)))
    rank_basis = int(np.linalg.matrix_rank(G_basis))
    v_plaq = loops[0]
    v_plaq_norm2 = int(np.dot(v_plaq, v_plaq))

    # Exact truncated sum over integer coordinates c in {-R..R}^5 (lambda = 0.25 => exp(-0.25 * E^2) tiny at |c|=5)
    lam = 0.25
    rng_c = np.arange(-5, 6, dtype=np.int64)
    # Vectorized in chunks over c0
    Z_tot = 0.0
    E2_num = 0.0
    plaq_num = 0.0
    g1, g2, g3, g4 = np.meshgrid(rng_c, rng_c, rng_c, rng_c, indexing="ij")
    c_rest = np.stack([g1.ravel(), g2.ravel(), g3.ravel(), g4.ravel()], axis=1)
    E_rest = c_rest @ G_basis[1:]  # (11^4, 8)
    for c0 in rng_c:
        E = E_rest + c0 * G_basis[0:1]
        E2 = np.sum(E * E, axis=1, dtype=np.float64)
        w = np.exp(-lam * E2)  # |psi(E)|^2 = exp(-lambda E^2)
        Z_tot += float(np.sum(w))
        E2_num += float(np.sum(w * E2))
        Ev = E @ v_plaq
        # <psi| cos Phi_p |psi> = sum_E psi(E) psi(E + v) / Z = exp(-0.5*lam*|v|^2) * sum_E |psi|^2 exp(-lam E.v) / Z
        plaq_num += float(np.sum(w * np.exp(-0.5 * lam * v_plaq_norm2 - lam * Ev)))

    mean_E2 = E2_num / Z_tot
    bound_E2 = 5.0 / (2.0 * lam)
    mean_cos = plaq_num / Z_tot
    bound_cos = math.exp(-0.5 * lam * v_plaq_norm2)  # exp(-2 lambda) for |v|^2 = 4
    return {
        "lattice": "2x2_periodic_2D_torus",
        "cycle_dim": 5,
        "basis_div_err": div_err,
        "basis_rank": rank_basis,
        "plaq_norm2": v_plaq_norm2,
        "lambda": lam,
        "truncation_note": "Truncated [-5, 5]^5 sum approximates the infinite integer cycle-space Gaussian expectation (shifted E+v_p amplitudes extend beyond the coefficient box).",
        "mean_E2": float(mean_E2),
        "poisson_upper_E2": float(bound_E2),
        "E2_bound_holds": bool(mean_E2 <= bound_E2 + 1e-12),
        "mean_cos_plaq": float(mean_cos),
        "jensen_lower_cos_plaq": float(bound_cos),
        "cos_bound_holds": bool(mean_cos >= bound_cos - 1e-12),
    }


def verify_illustrative_slab_speed() -> dict[str, Any]:
    """Verify the illustrative wide-slab chiral zero-mode velocity identity t <z>_v = d/4 + (t/8)||Delta(uv)||^2."""
    x = np.arange(-90, 91, dtype=np.float64)
    z = 0.5 * (np.tanh((x + 32.0) / 4.0) - np.tanh((x - 32.0) / 4.0))
    u = np.sqrt(np.maximum(0.0, z))

    def eval_s(s_val: float) -> dict[str, float]:
        hop = u[1:] * u[:-1]
        H = np.diag(D_MASS - 3.0 * T_HOP * z) - np.diag(0.5 * (T_HOP + s_val) * hop, 1) - np.diag(0.5 * (T_HOP - s_val) * hop, -1)
        _, svals, Vt = np.linalg.svd(H)
        v = Vt[-1]
        zv = float(z @ (v * v))
        uv_pad = np.pad(u * v, 1)
        id_rhs = D_MASS / 4.0 + (T_HOP / 8.0) * float(np.sum(np.diff(uv_pad) ** 2))
        return {
            "s": float(s_val),
            "c_f": float(s_val * zv),
            "z_v": zv,
            "zero_mode_sv": float(svals[-1]),
            "first_gap_sv": float(svals[-2]),
            "identity_err": float(abs(T_HOP * zv - id_rhs)),
        }

    s_star = float(brentq(lambda s_val: eval_s(s_val)["c_f"] - 1.0, 1.0, T_HOP, xtol=1e-13))
    return {
        "scope_note": "Illustrative fixed wide-slab ramp only; renormalized interacting pole speeds remain open.",
        "s_star_unit_speed": s_star,
        "points": [eval_s(1.0), eval_s(s_star), eval_s(T_HOP)],
    }


# ==============================================================================
# 2. Gate 2 — Zero-Point Reference vs. True Physical Coexistence & Shoulder Diagnostic
# ==============================================================================

def compute_4d_harmonic_spinwave_zpe() -> dict[str, float]:
    """
    4D Brillouin-zone harmonic spin-wave zero-point energy per site of
      H_rot_harm = sum_i L_i^2 / (2 K) + (K / 2) sum_{<ij>} (theta_i - theta_j)^2:
    Dispersion is omega(k) = sqrt(2 sum_{mu=1}^4 (1 - cos k_mu)) (independent of K),
    and e_sw_4d = (1/2) * (1/(2pi)^4) int d^4k omega(k).
    Cross-checks 4D midpoint quadrature (N = 24, 32, 48; algebraically convergent due to the
    |k| cusp at the origin) against the independent 1D Schwinger-Bessel integral
      e_sw_4d = (1 / (4 sqrt(pi))) int_0^inf (1 - e^{-8u} I_0(2u)^4) / u^{3/2} du.
    """
    vals = {}
    for nq in (24, 32, 48):
        k1 = (np.arange(nq, dtype=np.float64) + 0.5) * (math.pi / nq)
        c1 = 1.0 - np.cos(k1)
        c2 = (c1[:, None] + c1[None, :]).ravel()
        tot = 0.0
        for start in range(0, len(c2), 256):
            blk = c2[start:start + 256, None] + c2[None, :]
            tot += float(np.sum(np.sqrt(2.0 * blk)))
        vals[nq] = 0.5 * tot / (float(nq) ** 4)

    # Independent 1D Schwinger-Bessel integral using exponentially scaled i0e(2u) = e^{-2u} I_0(2u)
    def integrand(u: float) -> float:
        if u < 1e-10:
            # Small-u expansion: e^{-8u} I_0(2u)^4 = (1 - 8u + 32 u^2)(1 + 4 u^2) + O(u^3) = 1 - 8u + 36 u^2 + O(u^3)
            return (8.0 * u - 36.0 * u * u) / (u * math.sqrt(u))
        return (1.0 - (float(i0e(2.0 * u)) ** 4)) / (u * math.sqrt(u))

    val_bessel, err_bessel = quad(integrand, 0.0, np.inf, epsabs=1e-12, epsrel=1e-12, limit=200)
    e_bessel = float(val_bessel / (4.0 * math.sqrt(math.pi)))
    return {
        "e_sw_4d_n24": vals[24],
        "e_sw_4d_n32": vals[32],
        "e_sw_4d_n48": vals[48],
        "e_sw_4d_bessel_1d": e_bessel,
        "bessel_quad_est_err": float(err_bessel / (4.0 * math.sqrt(math.pi))),
        "diff_n48_vs_bessel": abs(vals[48] - e_bessel),
        "quad_diff_32_48": abs(vals[48] - vals[32]),
        "note": "Large-K 4D bosonic rotor spin-wave zero-point energy (1/2)<omega(k)>_BZ (independent of K); 4D midpoint quadrature (origin cusp limits to algebraic convergence) cross-checked against 1D Schwinger-Bessel integral.",
    }


def compute_inert_and_mid_quantum_trials(
    K_list: list[float],
    beta_list: list[float],
    j_val: float,
    e_sw_4d: float,
) -> dict[str, Any]:
    """
    Non-circular variational upper-bound diagnostic:
      1. Compute an explicit inert-sector product upper bound U_inert_trial(K) using the
         shifted periodic kernel psi_in(theta) ~ ((1 + cos(theta - pi/2)) / 2)^{p/2} peaked at
         theta_0 = pi/2 (exact moment <cos^2(theta)> = (2p + 1) / [(p + 1)(p + 2)] <= 0.10,
         <cos theta> = 0) with E = 0 strong-coupling gauge state and empty fermion vacuum.
      2. Compute an explicit intermediate-z quantum-rotor + 1-pair charged-fermion dimer
         variational upper bound U_mid(K, beta, z_0) using the equal-form shifted product kernel
         psi_mid(theta) ~ ((1 + cos(theta - theta_0)) / 2)^{p/2} peaked at theta_0 = arccos(sqrt(z_0)),
         coupled to the exact Gauss-law 2-state charged-fermion dimer (complete dimer covering
         requires even L or the thermodynamic limit).
      3. Compare U_mid - U_inert_trial (a shift-invariant variational upper-bound difference that
         survives any common additive energy shift) alongside the bare harmonic reference e_sw_4d
         and the mobile upper bound U_mobile. Does NOT bracket a physical coexistence transition
         or establish superiority over the optimized entangled inert sector.
    """
    # Exact Fourier-basis expectation helper for any localized periodic wavefunction
    n_grid = 2048
    th = np.linspace(0.0, 2.0 * math.pi, n_grid, endpoint=False)
    dth = 2.0 * math.pi / n_grid

    def eval_rotor_product_state(psi_raw: np.ndarray, K: float) -> dict[str, float]:
        norm = math.sqrt(float(np.sum(psi_raw * psi_raw) * dth))
        psi = psi_raw / norm
        # Exact derivative via FFT for <L^2> = int |d psi / d theta|^2 d theta
        psi_k = np.fft.rfft(psi)
        ks = np.arange(len(psi_k), dtype=np.float64)
        dpsi = np.fft.irfft(1.0j * ks * psi_k, n=n_grid)
        L2 = float(np.sum(dpsi * dpsi) * dth)
        c1 = float(np.sum(psi * psi * np.cos(th)) * dth)
        s1 = float(np.sum(psi * psi * np.sin(th)) * dth)
        z_mean = float(np.sum(psi * psi * (np.cos(th) ** 2)) * dth)
        # For identical product state on all sites:
        # <cos(theta_i - theta_j)> = <cos theta>^2 + <sin theta>^2
        align_cos = c1 * c1 + s1 * s1
        e_rot = L2 / (2.0 * K) + 4.0 * K * (1.0 - align_cos)
        return {
            "L2_over_2K": L2 / (2.0 * K),
            "align_4K": 4.0 * K * (1.0 - align_cos),
            "e_rot": e_rot,
            "mean_u": c1,
            "mean_z": z_mean,
            "align_cos": align_cos,
        }

    # Exact dimer gain for product angular state:
    # Each dimer (i, j) has <H_hop> = - <u_i><u_j> * s (off-diagonal in 2-state basis).
    # For |sin(theta)|^p (even/odd parity at pi/2), <cos theta> = 0!
    # Wait: if we peak at theta_0 = pi/2 (one well: |cos((theta - pi/2)/2)|^p = |(1 + sin theta)/2|^{p/2}),
    # it breaks Z_2 only along sin(theta), STILL has <cos theta> = 0!
    # For intermediate theta_0 in (0, pi/2), psi ~ (0.5*(1 + cos(theta - theta_0)))^{p/2} has <cos theta> > 0!
    def localized_trial(theta0: float, p_pow: float, K: float) -> dict[str, float]:
        # Smooth strictly positive periodic kernel ( (1 + cos(theta - theta0)) / 2 )^{p/2}
        # Note: exact for any p > 1; at theta0 = 0 reduces to |cos(theta/2)|^p!
        psi_raw = np.power(np.maximum(0.5 * (1.0 + np.cos(th - theta0)), 0.0), 0.5 * p_pow)
        return eval_rotor_product_state(psi_raw, K)

    def opt_inert_trial(K: float, beta: float) -> dict[str, float]:
        # Optimize p_in >= 4 at theta_0 = pi/2 so <cos^2(theta)> = (2p + 1) / [(p + 1)(p + 2)] <= 0.10
        best = None
        for p_in in np.geomspace(4.0, max(60.0 * K, 80.0), 40):
            st = localized_trial(0.5 * math.pi, float(p_in), K)
            if st["mean_z"] > 0.10:
                continue
            # Even with E = 0 gauge and empty fermion state: E_site = e_rot + j * (2 <z> - 1)
            e_tot = st["e_rot"] + j_val * (2.0 * st["mean_z"] - 1.0)
            if best is None or e_tot < best["e_inert_upper"]:
                best = {
                    "p_in": float(p_in),
                    "mean_z": st["mean_z"],
                    "e_rot": st["e_rot"],
                    "e_inert_upper": float(e_tot),
                }
        return best  # type: ignore[return-value]

    def opt_mid_dimer_trial(K: float, beta: float, z_target_angle: float) -> dict[str, float]:
        # Variational product state peaked at theta_0 = arccos(sqrt(z_target_angle)),
        # paired with exact 2-state Gauss-law charged-fermion dimer (1/2 dimer per site).
        # Note: For product state |Psi_rot> |Psi_dimer>, <H_F> = - <u_i><u_j> * s = - (<cos theta>)^2 * s!
        # (Zero plaquette cosine since dimer link has E in {0, +-1} and off-dimer links have E = 0.)
        theta0 = math.acos(math.sqrt(z_target_angle))
        delta = 2.0 * D_MASS + 1.0 / (2.0 * beta)
        best = None
        for p_mid in np.geomspace(4.0, max(60.0 * K, 80.0), 40):
            st = localized_trial(theta0, float(p_mid), K)
            u2 = st["mean_u"] ** 2
            # Dimer energy per site (with s = T_HOP; also evaluate s = 1.0)
            dimer_t = -((T_HOP * u2) ** 2) / (delta + math.sqrt(delta * delta + 4.0 * (T_HOP * u2) ** 2))
            dimer_1 = -((1.0 * u2) ** 2) / (delta + math.sqrt(delta * delta + 4.0 * (1.0 * u2) ** 2))
            e_t = st["e_rot"] + j_val * (2.0 * st["mean_z"] - 1.0) + dimer_t
            e_1 = st["e_rot"] + j_val * (2.0 * st["mean_z"] - 1.0) + dimer_1
            if best is None or e_t < best["e_mid_upper_s_eq_t"]:
                best = {
                    "p_mid": float(p_mid),
                    "theta0": float(theta0),
                    "mean_z": st["mean_z"],
                    "mean_u2": float(u2),
                    "e_rot": st["e_rot"],
                    "dimer_gain_s_eq_t": float(dimer_t),
                    "dimer_gain_s_eq_1": float(dimer_1),
                    "e_mid_upper_s_eq_t": float(e_t),
                    "e_mid_upper_s_eq_1": float(e_1),
                }
        return best  # type: ignore[return-value]

    rows = []
    for K in K_list:
        for beta in beta_list:
            lb_in = inactive_lower(K, beta, j_val, 0.10)
            ub_in = opt_inert_trial(K, beta)
            ub_mob = mobile_upper(K, beta, j_val)
            mid50 = opt_mid_dimer_trial(K, beta, 0.50)
            # Key shift-invariant diagnostic:
            # Does the intermediate-z quantum rotor + dimer state beat the INERT UPPER BOUND
            # (and even the INERT LOWER BOUND)?
            rows.append({
                "K": float(K),
                "beta": float(beta),
                "L_inert_x010": float(lb_in),
                "U_inert_trial": ub_in["e_inert_upper"],
                "inert_trial_z": ub_in["mean_z"],
                "inert_trial_rot_minus_sw4d": float(ub_in["e_rot"] - e_sw_4d),
                "U_mobile_trial": ub_mob["total_upper"],
                "U_mid_z050_s_eq_t": mid50["e_mid_upper_s_eq_t"],
                "U_mid_z050_s_eq_1": mid50["e_mid_upper_s_eq_1"],
                "mid_dimer_gain_t": mid50["dimer_gain_s_eq_t"],
                "mid_dimer_gain_1": mid50["dimer_gain_s_eq_1"],
                "mid_minus_inert_rotor_cost": float(mid50["e_rot"] - ub_in["e_rot"]),
                "shift_invariant_delta_mid_minus_inert_upper_t": float(mid50["e_mid_upper_s_eq_t"] - ub_in["e_inert_upper"]),
                "shift_invariant_delta_mid_minus_inert_upper_1": float(mid50["e_mid_upper_s_eq_1"] - ub_in["e_inert_upper"]),
                "shift_invariant_delta_mid_minus_inert_lower_t": float(mid50["e_mid_upper_s_eq_t"] - lb_in),
                "inert_beats_mobile_upper": bool(ub_in["e_inert_upper"] < ub_mob["total_upper"]),
                "mobile_beats_inert_lower": bool(ub_mob["total_upper"] < lb_in),
                "zpe_subtracted_L_inert": float(lb_in - e_sw_4d),
                "zpe_subtracted_U_inert": float(ub_in["e_inert_upper"] - e_sw_4d),
                "zpe_subtracted_U_mobile": float(ub_mob["total_upper"] - e_sw_4d),
            })

    # For K = 83, record two distinct diagnostic crossings (neither brackets a physical coexistence transition):
    #   (1) b_cross_ub_eq: upper-bound equality where U_mobile_trial == U_inert_trial;
    #   (2) b_cross_mob_beats_in_lb: one-sided exclusion threshold above which U_mobile_trial < L_inert(x<=0.10).
    K_flag = 83.0
    b_cross_mob_beats_in_lb = float(
        brentq(lambda b: mobile_upper(K_flag, b, j_val)["total_upper"] - inactive_lower(K_flag, b, j_val, 0.10), 0.5, 2.5)
    )
    b_cross_ub_eq = float(
        brentq(lambda b: mobile_upper(K_flag, b, j_val)["total_upper"] - opt_inert_trial(K_flag, b)["e_inert_upper"], 0.5, 2.5)
    )
    inert_at_ub_eq = opt_inert_trial(K_flag, b_cross_ub_eq)
    e_at_ub_eq = float(inert_at_ub_eq["e_inert_upper"])
    mid_at_ub_eq = opt_mid_dimer_trial(K_flag, b_cross_ub_eq, 0.50)

    return {
        "j_used": float(j_val),
        "e_sw_4d_ref": float(e_sw_4d),
        "K83_variational_crossing_diagnostic": {
            "beta_upper_bound_equality_U_mobile_eq_U_inert": b_cross_ub_eq,
            "beta_one_sided_exclusion_U_mobile_eq_L_inert": b_cross_mob_beats_in_lb,
            "bare_U_inert_at_upper_bound_equality": e_at_ub_eq,
            "U_inert_minus_sw4d_at_upper_bound_equality": float(e_at_ub_eq - e_sw_4d),
            "U_mid_z050_minus_sw4d_at_upper_bound_equality_s_eq_t": float(mid_at_ub_eq["e_mid_upper_s_eq_t"] - e_sw_4d),
            "mid_z050_minus_U_inert_at_U_eq_s_eq_t": float(mid_at_ub_eq["e_mid_upper_s_eq_t"] - e_at_ub_eq),
            "mid_z050_minus_U_inert_at_U_eq_s_eq_1": float(mid_at_ub_eq["e_mid_upper_s_eq_1"] - e_at_ub_eq),
            "mid_z050_dimer_gain_t": mid_at_ub_eq["dimer_gain_s_eq_t"],
            "mid_z050_rotor_cost_minus_inert": float(mid_at_ub_eq["e_rot"] - inert_at_ub_eq["e_rot"]),
            "lattice_scope": "Complete dimer covering requires even L (or thermodynamic limit).",
            "interpretation": (
                f"Variational upper-bound diagnostic (shift-invariant difference): the crossings "
                f"beta_Ueq = {b_cross_ub_eq:.4f} (upper-bound equality U_mobile == U_inert_trial) "
                f"and beta_excl = {b_cross_mob_beats_in_lb:.4f} (one-sided exclusion U_mobile < L_inert) "
                f"do NOT bracket a physical coexistence transition. Subtracting the harmonic spin-wave "
                f"reference e_sw_4d = {e_sw_4d:.6f} leaves U_inert_trial - e_sw_4d = "
                f"{e_at_ub_eq - e_sw_4d:+.6f} and U_mid(0.50, s=t) - e_sw_4d = "
                f"{mid_at_ub_eq['e_mid_upper_s_eq_t'] - e_sw_4d:+.6f} (both still positive, not -J_cap). "
                f"Separately, because the kinetic-plus-alignment rotor part H_rotor alone has exact "
                f"global U(1) symmetry (broken by j, weighted plaquettes, and fermion hopping), "
                f"at K = 83 both independently width-optimized trials select the same width "
                f"(rotor-cost difference = {mid_at_ub_eq['e_rot'] - inert_at_ub_eq['e_rot']:.1e}), "
                f"isolating pure rotation plus dimer gain {mid_at_ub_eq['dimer_gain_s_eq_t']:.5f} (s=t) / "
                f"{mid_at_ub_eq['dimer_gain_s_eq_1']:.5f} (s=1) and defeating U_inert_trial by "
                f"{mid_at_ub_eq['e_mid_upper_s_eq_t'] - e_at_ub_eq:+.5f} (s=t) / "
                f"{mid_at_ub_eq['e_mid_upper_s_eq_1'] - e_at_ub_eq:+.5f} (s=1) — a difference that "
                f"survives any common additive energy shift (even L or thermodynamic limit; note "
                f"that at small K such as K = 1 in the table, independent width relaxation also "
                f"contributes to mid_minus_inert_rotor_cost). This compares variational upper bounds "
                f"and does not establish superiority over the optimized entangled inert sector."
            ),
        },
        "table": rows,
    }


def main() -> None:
    t0 = time.perf_counter()

    # Load M_{31,20} directly from audited Sprint 9 JSON (no hardcoded gravity supply)
    s9a = json.loads(S9A_JSON_PATH.read_text())
    M_ref = float(s9a["theorem1_outer_tension"]["M_ref_31_r20"])
    M_formula = 31.0 * (20.0 ** 3) / (64.0 * math.pi * math.pi)
    j_cap = 24.0 * M_ref / ((R_WALL * D_WALL) ** 2)

    # 1. Exact overlap certificate (all K > 0, beta > 0, |j| <= 0.02, x <= 0.10)
    A_c = (24.0 ** 2) / (8.0 * 47.0)
    B_c = 8.0 / 24.0
    Y_c = 601.0 / 650.0
    v_slope = 6.0 * math.exp(-0.5) * (Y_c ** 4)
    L_big = pair_rotor_lower(1.0) - MAX_J - 0.10 * (6.0 * 1.51 + ETA_FERM - h_plaq(1.51))
    KL_small_intercept = 8.0 / 9.0 - 0.6 * 1.46
    KL_small_slope = 0.10 * (h_plaq(1.51) - ETA_FERM) - MAX_J - 0.6 * 0.05
    KU_small_0 = A_c - 1.46 * v_slope
    KU_small_1 = A_c + B_c + MAX_J + N_FLOW_PER_SITE_L3 / 1.51 - 1.51 * v_slope
    M_floor_high_beta = (-KU_small_1) * ((R_WALL * D_WALL) ** 2) / 24.0

    # Dense grid verification over (K, beta) confirming zero exceptions to the overlap theorem
    grid_K = np.geomspace(0.05, 120.0, 40)
    grid_b = np.geomspace(0.05, 4.0, 40)
    grid_violations = 0
    min_positive_margin_below = float("inf")
    min_beat_margin_above = float("inf")
    for K in grid_K:
        b_th = b0_threshold(float(K))
        for beta in grid_b:
            L_v = inactive_lower(float(K), float(beta), MAX_J, 0.10)
            U_v = mobile_upper(float(K), float(beta), MAX_J)["total_upper"]
            if beta <= b_th:
                min_positive_margin_below = min(min_positive_margin_below, L_v)
                if L_v <= 0.0:
                    grid_violations += 1
            else:
                min_beat_margin_above = min(min_beat_margin_above, L_v - U_v)
                if not (U_v < L_v and U_v < 0.0):
                    grid_violations += 1

    # 2. Fourier ED controls (pair rotor, single-site constrained, single-plaquette)
    ed_controls = []
    for K, beta in [(0.25, 0.25), (1.0, 0.75), (15.0, 1.5), (83.0, 1.6)]:
        pair_128 = 4.0 * (K + fourier_mathieu_ground(1.0 / (8.0 * K), K, 128))
        pair_192 = 4.0 * (K + fourier_mathieu_ground(1.0 / (8.0 * K), K, 192))
        pair_lb = pair_rotor_lower(K)
        pl_32 = fourier_mathieu_ground(1.0 / (3.0 * beta), beta, 32)
        pl_48 = fourier_mathieu_ground(1.0 / (3.0 * beta), beta, 48)
        pl_lb = -beta + h_plaq(beta) / 6.0
        ed_controls.append({
            "K": K,
            "beta": beta,
            "pair_ed_128": pair_128,
            "pair_ed_192": pair_192,
            "pair_conv_err": abs(pair_192 - pair_128),
            "pair_lower": pair_lb,
            "pair_bound_holds": bool(pair_192 > pair_lb),
            "plaq_ed_32": pl_32,
            "plaq_ed_48": pl_48,
            "plaq_conv_err": abs(pl_48 - pl_32),
            "plaq_lower": pl_lb,
            "plaq_bound_holds": bool(pl_48 > pl_lb),
        })

    single_site_ed_checks = [
        single_site_constrained_ed(K, x_t)
        for K in (0.25, 1.0, 10.0)
        for x_t in (0.05, 0.10, 0.20)
    ]

    # 3. Exact 70-state neutral Fock dimer check (s = t and s = 1.0)
    dimer_s_eq_t = verify_exact_fock_dimer(0.5, [0.001, 0.003, 0.1, 1.0, 1.6], j_cap, T_HOP)
    dimer_s_eq_1 = verify_exact_fock_dimer(0.5, [0.001, 0.003, 0.005, 0.1, 1.0, 1.6], j_cap, 1.0)

    # 4. Small 2x2 periodic cycle-space Gaussian flow check
    cycle_check = verify_small_cycle_flow_gaussian()

    # 5. Illustrative chiral slab velocity check
    slab_speed = verify_illustrative_slab_speed()

    # 6. Pointwise benchmark cases at |j| = j_cap, x <= 0.10
    pointwise = []
    for K, beta in [(0.1, 0.75), (0.25, 1.6), (1.0, 1.51), (5.0, 1.0), (83.0, 0.775), (83.0, 1.6), (83.0, 2.0)]:
        mob = mobile_upper(K, beta, j_cap)
        pointwise.append({
            "K": K,
            "beta": beta,
            "b0_threshold": b0_threshold(K),
            "inactive_lower_x010": inactive_lower(K, beta, j_cap, 0.10),
            "mobile_trial": mob,
        })
    x_zero_K83_b16 = float(brentq(lambda x: inactive_lower(83.0, 1.6, j_cap, x), 0.001, 0.5))

    # 7. Gate 2: Exact 4D harmonic spin-wave ZPE & shift-invariant coexistence/shoulder diagnostic
    sw4d = compute_4d_harmonic_spinwave_zpe()
    zpe_diag = compute_inert_and_mid_quantum_trials(
        K_list=[1.0, 5.0, 83.0],
        beta_list=[0.5, 0.775, 1.0, 1.25, 1.51, 1.6],
        j_val=j_cap,
        e_sw_4d=sw4d["e_sw_4d_n48"],
    )

    wall_s = time.perf_counter() - t0
    out = {
        "meta": {
            "script": "s10a_quantum_transfer_preflight.py",
            "wall_seconds": wall_s,
            "s9a_source_json": str(S9A_JSON_PATH.relative_to(ROOT)),
            "M_ref_31_20": M_ref,
            "M_ref_formula_diff": abs(M_ref - M_formula),
            "j_cap_monotone_R400_D8": j_cap,
            "bare_params": {
                "d": D_MASS,
                "t": T_HOP,
                "eta": ETA_FERM,
                "z_star": D_MASS / (4.0 * T_HOP),
                "max_j_certificate": MAX_J,
                "x0_inert_cutoff": 0.10,
                "L_min": 3,
                "ng_L3": N_FLOW_PER_SITE_L3,
            },
            "scope": (
                "Exact analytic exclusion of a negative-bare-energy GROUND STATE with mean mobile "
                "weight x <= 0.10 (negative-energy non-ground states with x <= 0.10 can still exist "
                "at very large beta where the mobile ground state lies lower) for the specified 4+1D "
                "cubic quantum transfer Hamiltonian (L >= 3, I=K, g_E^2=1/beta, classical L=0 energy "
                "zero, |j| <= 0.02, all K, beta > 0), plus exact 70-state neutral Fock dimer check "
                "(even L or thermodynamic limit), small-torus cycle-space Gaussian check, and "
                "variational upper-bound zero-point / shift-invariant dimer diagnostic. Does not "
                "establish gauge phase structure, physical coexistence, non-inert confining exteriors "
                "(x > 0.10), or two-mouth 0PN free fall."
            ),
        },
        "gate1_exact_exclusion_certificate": {
            "L_at_b0_K_ge_1": L_big,
            "KL_at_b0_K_le_1_intercept": KL_small_intercept,
            "KL_at_b0_K_le_1_slope": KL_small_slope,
            "KL_at_b0_K_eq_1": KL_small_intercept + KL_small_slope,
            "KU_at_b0_K_eq_0": KU_small_0,
            "U_at_b0_K_ge_1": KU_small_1,
            "mobile_decline_rate_min": v_slope,
            "inactive_decline_rate_max": 0.6,
            "high_beta_monotone_M_floor": M_floor_high_beta,
            "high_beta_M_over_M_ref": M_floor_high_beta / M_ref,
            "certificate_all_positive_and_overlapping": bool(
                min(L_big, KL_small_intercept, KL_small_intercept + KL_small_slope) > 0.0
                and max(KU_small_0, KU_small_1) < 0.0
                and v_slope > 0.6
            ),
            "dense_40x40_grid_violations": grid_violations,
            "dense_grid_min_L_below_b0": min_positive_margin_below,
            "dense_grid_min_L_minus_U_above_b0": min_beat_margin_above,
        },
        "gate1_independent_ed_and_fock_controls": {
            "fourier_pair_and_plaquette_ed": ed_controls,
            "all_fourier_bounds_hold": bool(all(r["pair_bound_holds"] and r["plaq_bound_holds"] for r in ed_controls)),
            "single_site_constrained_ed": single_site_ed_checks,
            "all_single_site_bounds_hold": bool(all(r["bound_holds"] for r in single_site_ed_checks)),
            "dimer_full_fock_s_eq_t": dimer_s_eq_t,
            "dimer_full_fock_s_eq_1": dimer_s_eq_1,
            "cycle_space_2x2_gaussian_flow": cycle_check,
            "illustrative_slab_speed": slab_speed,
            "pointwise_jcap_benchmarks": pointwise,
            "K83_beta16_L_positive_below_x": x_zero_K83_b16,
        },
        "gate2_zpe_and_shift_invariant_shoulder_diagnostic": {
            "harmonic_4d_spinwave_zpe": sw4d,
            "coexistence_and_mid_dimer_comparison": zpe_diag,
        },
    }

    RESULT_PATH.parent.mkdir(parents=True, exist_ok=True)
    RESULT_PATH.write_text(json.dumps(out, indent=2) + "\n")
    print(f"S10A completed in {wall_s:.2f}s -> {RESULT_PATH.relative_to(ROOT)}")
    print(
        f"  Certificate OK: {out['gate1_exact_exclusion_certificate']['certificate_all_positive_and_overlapping']} "
        f"(L>=+{L_big:.6f}, U<={KU_small_1:.6f}, M_floor={M_floor_high_beta:.1f}, grid_viol={grid_violations})"
    )
    print(
        f"  Fock 70-state dimer: beta_2st(s=t)={dimer_s_eq_t['beta_overshoot_2state_sufficient_threshold']:.6f} "
        f"(full={dimer_s_eq_t['beta_overshoot_full_70state_threshold']:.6f}), "
        f"beta_2st(s=1)={dimer_s_eq_1['beta_overshoot_2state_sufficient_threshold']:.6f} "
        f"(full={dimer_s_eq_1['beta_overshoot_full_70state_threshold']:.6f}), "
        f"MUST-FAIL beta=0.001 U+j={dimer_s_eq_t['rows'][0]['fock_full_70state_per_site']:+.6f}"
    )
    print(
        f"  4D spin-wave ZPE: e_sw_4d={sw4d['e_sw_4d_n48']:.6f} (bessel1d={sw4d['e_sw_4d_bessel_1d']:.6f}, diff={sw4d['diff_n48_vs_bessel']:.2e})"
    )
    k83 = zpe_diag["K83_variational_crossing_diagnostic"]
    print(
        f"  K=83 variational diag: beta_Ueq={k83['beta_upper_bound_equality_U_mobile_eq_U_inert']:.4f}, "
        f"beta_excl={k83['beta_one_sided_exclusion_U_mobile_eq_L_inert']:.4f} "
        f"(U_in-sw4d={k83['U_inert_minus_sw4d_at_upper_bound_equality']:+.5f}, "
        f"U_mid-U_in={k83['mid_z050_minus_U_inert_at_U_eq_s_eq_t']:+.5f} [s=t] / "
        f"{k83['mid_z050_minus_U_inert_at_U_eq_s_eq_1']:+.5f} [s=1])"
    )


if __name__ == "__main__":
    main()
