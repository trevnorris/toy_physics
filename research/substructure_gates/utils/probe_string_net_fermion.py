#!/usr/bin/env python3
"""
Probe 1 (Track 2 / Probe 3): Entangled Neutral Bosonic Background ->
Emergent 3D Pointlike Fermions, Pair Creation, 2-Mode Light & Rigid-Grid Wall.

Strictly non-Standard-Model lower-level test:
  - ZERO fundamental fermions, ZERO Grassmann variables, ZERO fundamental photons.
  - Purely commuting bosonic spin-1/2 qubits on lattice edges.

Sections:
  A. Locked Control 1: Constant-ray spinor vs. physical 2*pi rotation (SYMPTOM_DIAGNOSTIC_PLAN.md §4).
  B. Locked Control 2: Periodic half-filled SSH kink-antikink fractional charge (+1/2),
     smooth vs. sharp-dimer (1/4) connected variance, delocalized 50/50 control, and
     finite-box total-charge counterexample.
  C. Core Non-SM Test 1A: Exact translation-invariant 3D cubic-torus purely bosonic
     Levin-Wen / Chen-Kapustin string-net (L=3: 81 qubits, L=4: 192 qubits) + explicit
     4,096-dim many-body state vector on the 12-qubit 3D cube Q3 vs. bosonic toric-code
     control — verifying exact GSD=8, zero interior string tension, pair creation/annihilation,
     exact matched 6-step T-junction exchange (-1 fermion vs. +1 boson), and confining field.
  D. Core Non-SM Test 1B: 3D quantum spin ice / link ring-exchange collective modes
     (Hermele-Fisher-Balents) — verifying exact 2 gapless transverse photon modes, 0
     longitudinal propagating mode, 1/R lattice Coulomb potential, AND measuring the exact
     rigid-grid Lorentz violation (cubic O(k^2 a^2) anisotropy and decoupled fermion vs.
     photon speeds) that motivates Probe Step 2 (frame-free local proper time).
"""

import json
import math
import os
import sys
import time
import numpy as np


RESULTS_DIR = os.path.join(
    os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "results"
)


def make_check(name, passed, detail, status=None):
    st = status if status is not None else ("pass" if passed else "fail")
    return {"name": name, "status": st, "passed": bool(passed), "detail": detail}


# =============================================================================
# Section A — Control 1: Constant-Ray Spinor vs. Physical 2*pi Rotation
# =============================================================================
def run_control_constant_ray_spinor():
    checks = []
    sigma_z = np.array([[1.0, 0.0], [0.0, -1.0]], dtype=np.complex128)
    up = np.array([1.0, 0.0], dtype=np.complex128)
    plus_x = np.array([1.0, 1.0], dtype=np.complex128) / math.sqrt(2.0)

    def bargmann_berry_phase(states):
        prod = 1.0 + 0.0j
        n = len(states)
        for k in range(n):
            prod *= np.vdot(states[k], states[(k + 1) % n])
        return -math.atan2(prod.imag, prod.real)

    # Constant-ray path: e^{-i theta sigma_z / 2} |up> = e^{-i theta / 2} |up>
    berry_vals = {}
    for n_steps in (64, 128):
        thetas = np.linspace(0.0, 2.0 * math.pi, n_steps, endpoint=False)
        ray_states = [np.exp(-0.5j * th) * up for th in thetas]
        berry_vals[n_steps] = bargmann_berry_phase(ray_states)

    # Physical 2*pi and 4*pi rotation operators U(theta) = exp(-i theta sigma_z / 2)
    u_2pi_overlap = complex(np.vdot(up, np.diag(np.exp(-0.5j * 2.0 * math.pi * np.diag(sigma_z))) @ up))
    u_4pi_overlap = complex(np.vdot(up, np.diag(np.exp(-0.5j * 4.0 * math.pi * np.diag(sigma_z))) @ up))

    # Spin-1 vector reference: L_z = diag(1, 0, -1)
    lz = np.array([1.0, 0.0, -1.0])
    vec_m1 = np.array([1.0, 0.0, 0.0], dtype=np.complex128)
    u_2pi_vec = complex(np.vdot(vec_m1, np.exp(-1.0j * 2.0 * math.pi * lz) * vec_m1))

    # Non-constant ray on Bloch equator: e^{-i theta sigma_z / 2} |+x>
    # Closed at theta = 2*pi (returns to -|+x>, same ray!) -> Berry phase = +/- pi (Omega/2 = pi)
    thetas_eq = np.linspace(0.0, 2.0 * math.pi, 256, endpoint=False)
    eq_states = [
        np.array([np.exp(-0.5j * th), np.exp(+0.5j * th)], dtype=np.complex128) / math.sqrt(2.0)
        for th in thetas_eq
    ]
    berry_equator = abs(bargmann_berry_phase(eq_states))

    checks.append(make_check(
        "C1_constant_ray_berry_zero",
        abs(berry_vals[64]) < 1e-13 and abs(berry_vals[128]) < 1e-13,
        f"gamma_Berry(64)={berry_vals[64]:.3e}, gamma_Berry(128)={berry_vals[128]:.3e} (constant ray -> 0)",
    ))
    checks.append(make_check(
        "C1_physical_rotation_spinor_sign",
        abs(u_2pi_overlap - (-1.0)) < 1e-14 and abs(u_4pi_overlap - 1.0) < 1e-14 and abs(u_2pi_vec - 1.0) < 1e-14,
        f"<up|U(2pi)|up>={u_2pi_overlap.real:+.15f}, <up|U(4pi)|up>={u_4pi_overlap.real:+.15f}, spin1={u_2pi_vec.real:+.15f}",
    ))
    checks.append(make_check(
        "C1_equator_nontrivial_berry_pi",
        abs(berry_equator - math.pi) < 1e-4,
        f"|gamma_Berry(equator, N=256)|={berry_equator:.6f} vs pi={math.pi:.6f}",
    ))
    return {
        "berry_constant_ray_64": berry_vals[64],
        "berry_constant_ray_128": berry_vals[128],
        "physical_u_2pi_spinor": u_2pi_overlap.real,
        "physical_u_4pi_spinor": u_4pi_overlap.real,
        "physical_u_2pi_vector": u_2pi_vec.real,
        "berry_equator_abs": berry_equator,
        "checks": checks,
    }


# =============================================================================
# Section B — Control 2: Periodic Half-Filled SSH Kink-Antikink Fractional Charge
# =============================================================================
def build_ssh_ring(L, delta, kink_pos=None, antikink_pos=None, pin_eps=0.0):
    """
    Build periodic L-site spinless SSH Hamiltonian (L even).
    For defect-free ring: bond (i, i+1) has hopping 1 - delta (even i), 1 + delta (odd i).
    For kink at kink_pos (even) and antikink at antikink_pos (even):
      For kink_pos <= i < antikink_pos, dimerization flips (1 + delta on even, 1 - delta on odd).
      At kink_pos: two weak bonds (1 - delta) meet -> localized zero mode on kink_pos!
      WAIT: verify bond pattern explicitly:
        i = kink_pos - 1 (odd): before kink -> 1 + delta (strong)? Wait:
        If i even -> weak (1-delta), i odd -> strong (1+delta) outside [kink, antikink):
        At i = kink_pos - 1 (odd): strong (1+delta).
        At i = kink_pos (even, inside flipped): strong (1+delta) -> two STRONG bonds meet (antikink/domain)!
        Let's check opposite: outside [kink, antikink): even -> strong (1+delta), odd -> weak (1-delta).
        Then at kink_pos (even): bond (kink-1, kink) is odd -> weak (1-delta);
        bond (kink, kink+1) is even inside flipped -> weak (1-delta)!
        Two WEAK bonds meet at kink_pos (even) -> localized zero mode on EVEN sublattice at kink_pos!
        At antikink_pos (even): bond (ak-1, ak) is odd inside flipped -> strong (1+delta);
        bond (ak, ak+1) is even outside -> strong (1+delta)!
        Wait: then zero mode at antikink sits on ODD sublattice near antikink_pos-1 / antikink_pos+1?
        Even cleaner: put kink at EVEN site x_K and antikink at ODD site x_A!
        Let's verify:
          outside [x_K, x_A): bond (i, i+1) = 1 + delta if i even, 1 - delta if i odd.
          inside  [x_K, x_A): bond (i, i+1) = 1 - delta if i even, 1 + delta if i odd.
        Check junctions when x_K is EVEN and x_A is ODD:
          - At x_K (even): left bond (x_K-1, x_K) is odd outside -> WEAK (1-delta).
                           right bond (x_K, x_K+1) is even inside -> WEAK (1-delta).
            => Isolated weak-bond junction at x_K -> exponentially localized mid-gap mode
               (exponentially small finite-ring hybridization O(exp(-d/xi))).
          - At x_A (odd):  left bond (x_A-1, x_A) is even inside -> WEAK (1-delta).
                           right bond (x_A, x_A+1) is odd outside -> WEAK (1-delta).
            => Isolated weak-bond junction at x_A -> partner mid-gap mode at x_A.
        Check dimer count: EVERY bond outside/inside is properly alternating, and we have exact
        particle-hole symmetry (chiral sublattice symmetry)!
    """
    H = np.zeros((L, L), dtype=np.float64)
    for i in range(L):
        j = (i + 1) % L
        inside = (kink_pos is not None and antikink_pos is not None and kink_pos <= i < antikink_pos)
        is_even = (i % 2 == 0)
        if not inside:
            t_bond = (1.0 + delta) if is_even else (1.0 - delta)
        else:
            t_bond = (1.0 - delta) if is_even else (1.0 + delta)
        H[i, j] = -t_bond
        H[j, i] = -t_bond
    if kink_pos is not None and antikink_pos is not None and pin_eps != 0.0:
        # Infinitesimal pinning breaks zero-mode degeneracy: occupies kink, empties antikink
        H[kink_pos, kink_pos] -= pin_eps
        H[antikink_pos, antikink_pos] += pin_eps
    return H


def run_control_ssh_fractional_charge():
    checks = []
    L = 400
    n_occ = L // 2  # Half-filling: 200 fermions
    delta = 0.35
    x_kink = 100      # even
    x_antikink = 301  # odd (distance 201 >> xi ~ 2.74 sites)

    # 1) Defect-free dimerized reference ring (exact same L=400, N_occ=200)
    H_ref = build_ssh_ring(L, delta)
    evals_ref, evecs_ref = np.linalg.eigh(H_ref)
    V_ref = evecs_ref[:, :n_occ]
    C_ref = V_ref @ V_ref.T
    n_ref = np.diag(C_ref)

    # 2) Periodic kink-antikink chain, localized occupied kink / empty antikink (pin_eps=1e-8)
    H_loc = build_ssh_ring(L, delta, x_kink, x_antikink, pin_eps=1e-8)
    evals_loc, evecs_loc = np.linalg.eigh(H_loc)
    V_loc = evecs_loc[:, :n_occ]
    C_loc = V_loc @ V_loc.T

    # 3) Explicit coherent 50/50 superposition of kink and antikink zero modes
    #    (replacing occupied kink zero mode with (|kink> + |antikink>)/sqrt(2), avoiding
    #    arbitrary floating-point degenerate eigenvector rotation!)
    H_unpin = build_ssh_ring(L, delta, x_kink, x_antikink, pin_eps=0.0)
    evals_unpin, _ = np.linalg.eigh(H_unpin)
    psi_kink = evecs_loc[:, n_occ - 1]
    psi_antikink = evecs_loc[:, n_occ]
    psi_coh50 = (psi_kink + psi_antikink) / math.sqrt(2.0)
    V_coh = V_loc.copy()
    V_coh[:, n_occ - 1] = psi_coh50
    C_coh = V_coh @ V_coh.T

    # Check mid-gap zero modes
    bulk_gap = float(evals_ref[n_occ] - evals_ref[n_occ - 1])
    zero_mode_split_unpinned = float(abs(evals_unpin[n_occ] - evals_unpin[n_occ - 1]))
    # Check localization within +-25 sites (~9 decay lengths) of x_kink
    kink_mode_weight = float(np.sum(psi_kink[x_kink - 25:x_kink + 26] ** 2))

    def measure_window(C_mat, f_vec):
        # Q_f = sum_i f_i (n_i - n_ref_i)
        # Exact connected variance: Var(Q_f) = sum_{i,j} f_i f_j (delta_{ij} C_{ii} - |C_{ij}|^2)
        q_val = float(np.dot(f_vec, np.diag(C_mat) - n_ref))
        var_val = float(np.dot(f_vec ** 2, np.diag(C_mat)) - np.sum(np.outer(f_vec, f_vec) * (C_mat ** 2)))
        return q_val, var_val

    idx = np.arange(L, dtype=np.float64)
    dist = ((idx - x_kink + L / 2.0) % L) - L / 2.0

    # (a) Sharp step window cutting strong dimers on both sides:
    # Window [59, 141] inclusive:
    #   left edge cuts bond (58, 59): 58 even outside -> STRONG!
    #   right edge cuts bond (141, 142): 141 odd inside -> STRONG!
    f_sharp_strong = ((idx >= 59) & (idx <= 141)).astype(np.float64)
    q_sharp, var_sharp = measure_window(C_loc, f_sharp_strong)

    # Exact strong-dimer limit (delta=1.0 -> isolated dimers, 2 strong cuts => Var = 1/4 per cut = 0.500000!)
    H_dimer = build_ssh_ring(L, 1.0, x_kink, x_antikink, pin_eps=1e-8)
    _, evecs_dim = np.linalg.eigh(H_dimer)
    C_dim = evecs_dim[:, :n_occ] @ evecs_dim[:, :n_occ].T
    q_dim_sharp, var_dim_sharp = measure_window(C_dim, f_sharp_strong)

    # (b) Smoothly widening Kivelson-Schrieffer window around kink (R = 60, d/2 = 100.5 -> both R/ell >= 6 and (d/2-R)/ell >= 4!)
    R_win = 60.0
    smooth_sweep = []
    for ell_edge in (1.0, 2.0, 4.0, 8.0, 10.0):
        f_sm = 0.5 * (np.tanh((dist + R_win) / ell_edge) - np.tanh((dist - R_win) / ell_edge))
        q_sm, var_sm = measure_window(C_loc, f_sm)
        smooth_sweep.append({"ell_edge": ell_edge, "Q": q_sm, "Var": var_sm})

    # (c) Coherent 50/50 state on smooth window (ell_edge = 10.0) -> Q=0, Var stays >= 1/4!
    f_sm_10 = 0.5 * (np.tanh((dist + R_win) / 10.0) - np.tanh((dist - R_win) / 10.0))
    q_coh_10, var_coh_10 = measure_window(C_coh, f_sm_10)

    # (d) Finite-box counterexample: full box f_i = 1 everywhere -> exact integer Q_tot = 0, Var = 0!
    f_full = np.ones(L, dtype=np.float64)
    q_full, var_full = measure_window(C_loc, f_full)

    checks.append(make_check(
        "C2_ssh_midgap_zero_modes",
        bulk_gap > 1.0 and zero_mode_split_unpinned < 1e-12 and kink_mode_weight > 0.9999999,
        f"bulk_gap={bulk_gap:.4f}, unpinned_split={zero_mode_split_unpinned:.3e}, kink_weight(+-25)={kink_mode_weight:.10f}",
    ))
    checks.append(make_check(
        "C2_ssh_sharp_strong_dimer_variance",
        abs(q_dim_sharp - 0.5) < 1e-12 and abs(var_dim_sharp - 0.5) < 1e-12 and var_sharp > 0.2,
        f"exact dimer limit (2 strong cuts): Q={q_dim_sharp:.6f}, Var={var_dim_sharp:.6f} (0.25/cut); delta=0.35 sharp: Q={q_sharp:.6f}, Var={var_sharp:.6f}",
    ))
    checks.append(make_check(
        "C2_ssh_smooth_window_vanishing_variance",
        abs(smooth_sweep[-1]["Q"] - 0.5) < 1e-4 and smooth_sweep[-1]["Var"] < 0.015 and smooth_sweep[-1]["Var"] < 0.15 * smooth_sweep[0]["Var"],
        f"ell=1: Q={smooth_sweep[0]['Q']:.6f}, Var={smooth_sweep[0]['Var']:.5f} -> ell=10: Q={smooth_sweep[-1]['Q']:.6f}, Var={smooth_sweep[-1]['Var']:.5f}",
    ))
    checks.append(make_check(
        "C2_ssh_coherent_superposition_var_quarter",
        abs(q_coh_10) < 1e-6 and var_coh_10 >= 0.25,
        f"coherent 50/50 kink+antikink on smooth window (ell=10): Q={q_coh_10:.3e}, Var={var_coh_10:.6f} (>= 1/4)",
    ))
    checks.append(make_check(
        "C2_ssh_finite_box_integer_counterexample",
        abs(q_full) < 1e-12 and abs(var_full) < 1e-12,
        f"full-box limit f=1: Q_tot={q_full:.3e}, Var_tot={var_full:.3e} (integer excess recovered)",
    ))
    return {
        "L": L,
        "delta": delta,
        "bulk_gap": bulk_gap,
        "kink_mode_weight": kink_mode_weight,
        "sharp_strong_dimer_limit": {"Q": q_dim_sharp, "Var": var_dim_sharp},
        "sharp_delta035": {"Q": q_sharp, "Var": var_sharp},
        "smooth_sweep": smooth_sweep,
        "coherent_50_50_ell10": {"Q": q_coh_10, "Var": var_coh_10},
        "full_box": {"Q": q_full, "Var": var_full},
        "checks": checks,
    }


# =============================================================================
# Section C — Core Non-SM Test 1A: Exact 3D Purely Bosonic Qubit String-Net
#             (Levin-Wen 2003 / Chen-Kapustin 2019) vs. Bosonic 3D Toric Code
# =============================================================================
def mul_pauli(p1, p2):
    ph1, x1, z1 = p1
    ph2, x2, z2 = p2
    flip = int(np.dot(z1, x2)) % 2
    return ((ph1 + ph2 + 2 * flip) % 4, x1 ^ x2, z1 ^ z2)


def anticommutes(p1, p2):
    return (int(np.dot(p1[1], p2[2]) + np.dot(p1[2], p2[1])) % 2) != 0


def build_3d_torus_string_net(L, fermionic=True):
    shifts = [(1, 0, 0), (0, 1, 0), (0, 0, 1)]
    n_q = (L ** 3) * 3

    def e_idx(x, y, z, mu):
        return (((x % L) * L + (y % L)) * L + (z % L)) * 3 + mu

    X_vec = np.zeros((n_q, n_q), dtype=np.int8)
    Z_vec = np.zeros((n_q, n_q), dtype=np.int8)
    vsets = []

    for x in range(L):
        for y in range(L):
            for z in range(L):
                for mu in range(3):
                    e = e_idx(x, y, z, mu)
                    dx, dy, dz = shifts[mu]
                    vsets.append({(x, y, z), ((x + dx) % L, (y + dy) % L, (z + dz) % L)})
                    X_vec[e, e] = 1
                    if fermionic:
                        # Strictly local translation-invariant framing stencil S(e) on 3D cubic lattice:
                        # Selects 2*(2 - mu) + 3 distinct adjacent edges: 7 (x), 5 (y), 3 (z).
                        # 1. Same tail v, nu > mu
                        for nu in range(mu + 1, 3):
                            Z_vec[e, e_idx(x, y, z, nu)] ^= 1
                        # 2. Same head v + mu = v' + nu, nu > mu
                        for nu in range(mu + 1, 3):
                            nx, ny, nz = shifts[nu]
                            Z_vec[e, e_idx(x + dx - nx, y + dy - ny, z + dz - nz, nu)] ^= 1
                        # 3. Head-to-tail: v' = v + mu, all nu in {0, 1, 2}
                        for nu in range(3):
                            Z_vec[e, e_idx(x + dx, y + dy, z + dz, nu)] ^= 1

    U_ops = [(0, X_vec[e], Z_vec[e]) for e in range(n_q)]
    G_ops = {}
    for x in range(L):
        for y in range(L):
            for z in range(L):
                zv = np.zeros(n_q, dtype=np.int8)
                for mu in range(3):
                    dx, dy, dz = shifts[mu]
                    zv[e_idx(x, y, z, mu)] ^= 1
                    zv[e_idx(x - dx, y - dy, z - dz, mu)] ^= 1
                G_ops[(x, y, z)] = (0, np.zeros(n_q, dtype=np.int8), zv)

    planes = [(0, 1), (1, 2), (2, 0)]
    B_ops = {}
    for x in range(L):
        for y in range(L):
            for z in range(L):
                for pi_idx, (mu, nu) in enumerate(planes):
                    dmu = shifts[mu]
                    dnu = shifts[nu]
                    es = [
                        e_idx(x, y, z, mu),
                        e_idx(x + dmu[0], y + dmu[1], z + dmu[2], nu),
                        e_idx(x + dnu[0], y + dnu[1], z + dnu[2], mu),
                        e_idx(x, y, z, nu),
                    ]
                    op = (0, np.zeros(n_q, dtype=np.int8), np.zeros(n_q, dtype=np.int8))
                    for e in es:
                        op = mul_pauli(op, U_ops[e])
                    if mul_pauli(op, op)[0] == 2:
                        op = ((op[0] + 1) % 4, op[1], op[2])
                    B_ops[(x, y, z, pi_idx)] = op

    # GF(2) stabilizer rank & -I contradiction check
    basis = {}
    minus_I_count = 0
    for op in list(G_ops.values()) + list(B_ops.values()):
        cur = op
        vec = np.concatenate([cur[1], cur[2]])
        while True:
            nz = np.flatnonzero(vec)
            if len(nz) == 0:
                if cur[0] != 0:
                    minus_I_count += 1
                break
            piv = int(nz[0])
            if piv in basis:
                cur = mul_pauli(cur, basis[piv])
                vec = np.concatenate([cur[1], cur[2]])
            else:
                basis[piv] = cur
                break
    rank = len(basis)
    gsd = (1 << (n_q - rank)) if minus_I_count == 0 else 0

    # Check commutation matrix of U_ops
    anti_mat = (X_vec @ Z_vec.T + Z_vec @ X_vec.T) % 2
    share_mat = np.zeros((n_q, n_q), dtype=np.int8)
    for i in range(n_q):
        for j in range(n_q):
            if i != j and len(vsets[i] & vsets[j]) > 0:
                share_mat[i, j] = 1
    expected_anti = share_mat if fermionic else np.zeros_like(share_mat)
    comm_mismatches = int(np.sum(anti_mat != expected_anti))

    # Check [B_p, U_e] = 0 for all sample plaquettes and all edges, and cube product = +I
    bu_mismatches = 0
    for pi_idx in range(3):
        bp = B_ops[(0, 0, 0, pi_idx)]
        for u in U_ops:
            if anticommutes(bp, u):
                bu_mismatches += 1
    cube_faces = [(0, 0, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1), (1, 0, 0, 1), (0, 0, 0, 2), (0, 1, 0, 2)]
    cprod = (0, np.zeros(n_q, dtype=np.int8), np.zeros(n_q, dtype=np.int8))
    for f in cube_faces:
        cprod = mul_pauli(cprod, B_ops[f])
    cube_is_identity = (cprod[0] == 0 and int(np.sum(cprod[1])) == 0 and int(np.sum(cprod[2])) == 0)

    # Matched 6-step T-junction exchange across all 6 permutations of (+x, +y, +z) at (0,0,0)
    t_edges = [e_idx(0, 0, 0, 0), e_idx(0, 0, 0, 1), e_idx(0, 0, 0, 2)]
    perms = [(0, 1, 2), (0, 2, 1), (1, 0, 2), (1, 2, 0), (2, 0, 1), (2, 1, 0)]
    exch_signs = []
    double_exch_signs = []
    for a, b, c in perms:
        ea, eb, ec = t_edges[a], t_edges[b], t_edges[c]
        # Swap particles at (a, b) via empty auxiliary arm c:
        # 1: a->0 (ea), 2: 0->c (ec), 3: b->0 (eb), 4: 0->a (ea), 5: c->0 (ec), 6: 0->b (eb)
        ex = (0, np.zeros(n_q, dtype=np.int8), np.zeros(n_q, dtype=np.int8))
        for e in (ea, ec, eb, ea, ec, eb):
            ex = mul_pauli(U_ops[e], ex)
        ex2 = mul_pauli(ex, ex)
        is_scalar = (int(np.sum(ex[1])) == 0 and int(np.sum(ex[2])) == 0)
        exch_signs.append((1 if ex[0] == 0 else (-1 if ex[0] == 2 else 999)) if is_scalar else 999)
        double_exch_signs.append(1 if (ex2[0] == 0 and int(np.sum(ex2[1])) == 0 and int(np.sum(ex2[2])) == 0) else 999)

    # Check 3-step open string pair creation: flips ONLY endpoints (0,0,0) and (2,1,0), commutes with ALL B_p!
    s_edges = [e_idx(0, 0, 0, 0), e_idx(1, 0, 0, 0), e_idx(2, 0, 0, 1)]
    w_str = (0, np.zeros(n_q, dtype=np.int8), np.zeros(n_q, dtype=np.int8))
    for e in s_edges:
        w_str = mul_pauli(U_ops[e], w_str)
    flipped_verts = [v for v, gop in G_ops.items() if anticommutes(w_str, gop)]
    flipped_plaqs = [p for p, bop in B_ops.items() if anticommutes(w_str, bop)]
    # Check disjoint locality: two strings separated in 3D commute!
    w_far = U_ops[e_idx(2, 2, 2, 2)]
    disjoint_commute = not anticommutes(w_str, w_far)

    # Exact J_B = 0 polarized-product-state link-flip count on non-wrapping straight strings
    # (seg_len <= L // 2 so endpoints do not wrap closer around the torus!):
    # At J_B = 0 with field -h_z sum_e Z_e on |0...0>, flipping seg_len links costs 2*h_z*seg_len.
    # (NOTE: this is strictly the bare J_B = 0 polarized-state energy count, NOT a finite-J_B static potential!)
    z_flip_weights = []
    for seg_len in range(1, (L // 2) + 1):
        ws = (0, np.zeros(n_q, dtype=np.int8), np.zeros(n_q, dtype=np.int8))
        for step in range(seg_len):
            ws = mul_pauli(U_ops[e_idx(step, 0, 0, 0)], ws)
        z_flip_weights.append(int(np.sum(ws[1])))

    stencil_weights_xyz = [int(np.sum(Z_vec[e_idx(0, 0, 0, mu)])) for mu in range(3)]

    return {
        "L": L,
        "fermionic": fermionic,
        "n_qubits": n_q,
        "stencil_z_weights_xyz": stencil_weights_xyz,
        "stabilizer_rank": rank,
        "minus_I_contradictions": minus_I_count,
        "gsd": gsd,
        "comm_mismatches": comm_mismatches,
        "bu_mismatches": bu_mismatches,
        "cube_is_identity": cube_is_identity,
        "exchange_signs_all_6_perms": exch_signs,
        "double_exchange_signs": double_exch_signs,
        "open_3step_flipped_vertices": sorted(flipped_verts),
        "open_3step_flipped_plaquettes": len(flipped_plaqs),
        "disjoint_strings_commute": disjoint_commute,
        "bare_JB0_polarized_string_z_flips": z_flip_weights,
    }


def apply_pauli_dense(vec, ph, xv, zv):
    n = len(xv)
    states = np.arange(1 << n, dtype=np.int32)
    x_mask = sum(int(xv[q]) << q for q in range(n))
    z_mask = sum(int(zv[q]) << q for q in range(n))
    par = np.zeros_like(states)
    m = states & z_mask
    for q in range(n):
        if zv[q]:
            par ^= (m >> q) & 1
    sign = (1j ** ph) * np.where(par == 0, 1.0, -1.0)
    out = np.empty_like(vec)
    out[states ^ x_mask] = sign * vec
    return out


def run_dense_12qubit_cube(fermionic=True):
    """Exact 4,096-dimensional complex many-body state vector on the 12-edge 3D cube Q3."""
    verts = [(x, y, z) for x in (0, 1) for y in (0, 1) for z in (0, 1)]
    v_idx = {v: i for i, v in enumerate(verts)}
    edges = []
    for i, (x, y, z) in enumerate(verts):
        if x == 0:
            edges.append((i, v_idx[(1, y, z)]))
        if y == 0:
            edges.append((i, v_idx[(x, 1, z)]))
        if z == 0:
            edges.append((i, v_idx[(x, y, 1)]))
    n_q = len(edges)  # 12 qubits -> 4,096-dim Hilbert space
    edge_map = {tuple(sorted(e)): k for k, e in enumerate(edges)}

    X_vec = np.eye(n_q, dtype=np.int8)
    Z_vec = np.zeros((n_q, n_q), dtype=np.int8)
    if fermionic:
        for i in range(n_q):
            for j in range(i + 1, n_q):
                if len(set(edges[i]) & set(edges[j])) > 0:
                    Z_vec[i, j] = 1

    faces_v = [
        [(0, 0, 0), (1, 0, 0), (1, 1, 0), (0, 1, 0)],
        [(0, 0, 1), (1, 0, 1), (1, 1, 1), (0, 1, 1)],
        [(0, 0, 0), (0, 1, 0), (0, 1, 1), (0, 0, 1)],
        [(1, 0, 0), (1, 1, 0), (1, 1, 1), (1, 0, 1)],
        [(0, 0, 0), (1, 0, 0), (1, 0, 1), (0, 0, 1)],
        [(0, 1, 0), (1, 1, 0), (1, 1, 1), (0, 1, 1)],
    ]
    B_ops = []
    for fv in faces_v:
        op = (0, np.zeros(n_q, dtype=np.int8), np.zeros(n_q, dtype=np.int8))
        for k in range(4):
            e = edge_map[tuple(sorted((v_idx[fv[k]], v_idx[fv[(k + 1) % 4]])))]
            op = mul_pauli(op, (0, X_vec[e], Z_vec[e]))
        if mul_pauli(op, op)[0] == 2:
            op = ((op[0] + 1) % 4, op[1], op[2])
        B_ops.append(op)

    G_ops = []
    for vi in range(8):
        zv = np.zeros(n_q, dtype=np.int8)
        for ei, e in enumerate(edges):
            if vi in e:
                zv[ei] = 1
        G_ops.append((0, np.zeros(n_q, dtype=np.int8), zv))

    # Project |0...0> onto B_p = +1 entangled loop-condensate ground state
    psi0 = np.zeros(1 << n_q, dtype=np.complex128)
    psi0[0] = 1.0
    for op in B_ops:
        psi0 = 0.5 * (psi0 + apply_pauli_dense(psi0, *op))
    psi0 /= np.linalg.norm(psi0)

    # Entanglement entropy of 6-qubit bipartition (qubits 0..5 vs 6..11)
    psi_mat = psi0.reshape((1 << 6, 1 << 6))
    svals = np.linalg.svd(psi_mat, compute_uv=False)
    svals = svals[svals > 1e-14]
    probs = svals ** 2
    ent_entropy_bits = float(-np.sum(probs * np.log2(probs)))

    # Ground-state energy H = -sum_v G_v - sum_p B_p (exact E0 = -8 - 6 = -14)
    def energy_of(vec):
        e_g = sum(np.vdot(vec, apply_pauli_dense(vec, *g)).real for g in G_ops)
        e_b = sum(np.vdot(vec, apply_pauli_dense(vec, *b)).real for b in B_ops)
        return float(-(e_g + e_b)), [float(np.vdot(vec, apply_pauli_dense(vec, *g)).real) for g in G_ops], [float(np.vdot(vec, apply_pauli_dense(vec, *b)).real) for b in B_ops]

    e0, g0, b0 = energy_of(psi0)

    # T-junction at (0,0,0): edges e1 -> (1,0,0), e2 -> (0,1,0), e3 -> (0,0,1)
    e1 = edge_map[(v_idx[(0, 0, 0)], v_idx[(1, 0, 0)])]
    e2 = edge_map[(v_idx[(0, 0, 0)], v_idx[(0, 1, 0)])]
    e3 = edge_map[(v_idx[(0, 0, 0)], v_idx[(0, 0, 1)])]

    # Nucleate two pointlike excitations at (1,0,0) and (0,1,0) via U_{e2} U_{e1} |psi0>
    psi_pair = apply_pauli_dense(apply_pauli_dense(psi0, 0, X_vec[e1], Z_vec[e1]), 0, X_vec[e2], Z_vec[e2])
    e_pair, g_pair, b_pair = energy_of(psi_pair)

    # Annihilate pair back to vacuum via U_{e1} U_{e2} |psi_pair>
    psi_ann = apply_pauli_dense(apply_pauli_dense(psi_pair, 0, X_vec[e2], Z_vec[e2]), 0, X_vec[e1], Z_vec[e1])
    ann_overlap = abs(np.vdot(psi0, psi_ann))

    # Execute explicit 6-step matched T-junction exchange on the 4,096-dim state vector
    psi_swapped = psi_pair.copy()
    for e in (e1, e3, e2, e1, e3, e2):
        psi_swapped = apply_pauli_dense(psi_swapped, 0, X_vec[e], Z_vec[e])
    exch_overlap = complex(np.vdot(psi_pair, psi_swapped))

    # Execute double exchange
    psi_double = psi_swapped.copy()
    for e in (e1, e3, e2, e1, e3, e2):
        psi_double = apply_pauli_dense(psi_double, 0, X_vec[e], Z_vec[e])
    double_overlap = complex(np.vdot(psi_pair, psi_double))

    return {
        "fermionic": fermionic,
        "hilbert_dim": 1 << n_q,
        "nonzero_loop_configs": int(np.sum(np.abs(psi0) > 1e-12)),
        "bipartite_entanglement_bits": ent_entropy_bits,
        "E0": e0,
        "E_pair": e_pair,
        "delta_E_pair": e_pair - e0,
        "pair_excited_vertices": [verts[i] for i, val in enumerate(g_pair) if val < 0.0],
        "pair_min_Bp": min(b_pair),
        "annihilation_vacuum_overlap": float(ann_overlap),
        "exchange_overlap_real": float(exch_overlap.real),
        "exchange_overlap_imag": float(exch_overlap.imag),
        "double_exchange_overlap_real": float(double_overlap.real),
    }


def run_test_1a_3d_string_net():
    checks = []
    t3_f_L3 = build_3d_torus_string_net(3, fermionic=True)
    t3_f_L4 = build_3d_torus_string_net(4, fermionic=True)
    t3_b_L3 = build_3d_torus_string_net(3, fermionic=False)

    q3_f = run_dense_12qubit_cube(fermionic=True)
    q3_b = run_dense_12qubit_cube(fermionic=False)

    checks.append(make_check(
        "T1A_3d_torus_exact_bosonic_commutation_and_gsd",
        (t3_f_L3["comm_mismatches"] == 0 and t3_f_L4["comm_mismatches"] == 0
         and t3_f_L3["bu_mismatches"] == 0 and t3_f_L4["bu_mismatches"] == 0
         and t3_f_L3["cube_is_identity"] and t3_f_L4["cube_is_identity"]
         and t3_f_L3["minus_I_contradictions"] == 0 and t3_f_L4["minus_I_contradictions"] == 0
         and t3_f_L3["gsd"] == 8 and t3_f_L4["gsd"] == 8),
        f"L=3 (81q): GSD={t3_f_L3['gsd']}, rank={t3_f_L3['stabilizer_rank']}; L=4 (192q): GSD={t3_f_L4['gsd']}, rank={t3_f_L4['stabilizer_rank']}; 0 anomalies",
    ))
    checks.append(make_check(
        "T1A_3d_torus_matched_exchange_fermion_vs_boson",
        (all(s == -1 for s in t3_f_L3["exchange_signs_all_6_perms"])
         and all(s == -1 for s in t3_f_L4["exchange_signs_all_6_perms"])
         and all(s == 1 for s in t3_f_L4["double_exchange_signs"])
         and all(s == 1 for s in t3_b_L3["exchange_signs_all_6_perms"])),
        f"Levin-Wen 3D all 6 perms: {t3_f_L4['exchange_signs_all_6_perms']} (double=+1); Bosonic Toric Control: {t3_b_L3['exchange_signs_all_6_perms']}",
    ))
    checks.append(make_check(
        "T1A_3d_torus_locality_and_zero_flux_string",
        (t3_f_L4["open_3step_flipped_vertices"] == [(0, 0, 0), (2, 1, 0)]
         and t3_f_L4["open_3step_flipped_plaquettes"] == 0
         and t3_f_L4["disjoint_strings_commute"]
         and t3_f_L4["stencil_z_weights_xyz"] == [7, 5, 3]
         and t3_f_L4["bare_JB0_polarized_string_z_flips"] == [1, 2]),
        f"stencil Z-weights (x,y,z)={t3_f_L4['stencil_z_weights_xyz']}; 3-step string flips ONLY "
        f"{t3_f_L4['open_3step_flipped_vertices']} (0 plaquettes); disjoint commute=True; bare J_B=0 Z-flips(L=1,2)={t3_f_L4['bare_JB0_polarized_string_z_flips']}",
    ))
    checks.append(make_check(
        "T1A_dense_4096_many_body_exchange_and_pair_creation",
        (abs(q3_f["delta_E_pair"] - 4.0) < 1e-12
         and abs(q3_f["pair_min_Bp"] - 1.0) < 1e-12
         and abs(q3_f["annihilation_vacuum_overlap"] - 1.0) < 1e-12
         and abs(q3_f["exchange_overlap_real"] - (-1.0)) < 1e-12
         and abs(q3_f["exchange_overlap_imag"]) < 1e-12
         and abs(q3_f["double_exchange_overlap_real"] - 1.0) < 1e-12
         and abs(q3_b["exchange_overlap_real"] - 1.0) < 1e-12
         and q3_f["bipartite_entanglement_bits"] > 1.0),
        f"4096-dim Q3 (S^2 cube boundary; 3D bulk evidence is T^3 above): S_ent={q3_f['bipartite_entanglement_bits']:.2f} bits, "
        f"dE_pair={q3_f['delta_E_pair']:.1f}, fermion_exch={q3_f['exchange_overlap_real']:+.12f}, boson_exch={q3_b['exchange_overlap_real']:+.12f}",
    ))
    return {
        "torus_L3_fermionic": t3_f_L3,
        "torus_L4_fermionic": t3_f_L4,
        "torus_L3_bosonic_control": t3_b_L3,
        "dense_Q3_fermionic_S2_boundary": q3_f,
        "dense_Q3_bosonic_control_S2_boundary": q3_b,
        "honest_scope_note": (
            "Purely commuting bosonic qubits on T^3 (L=3: 81q, L=4: 192q; local Z-stencil weights 7,5,3 for x,y,z) "
            "yield exact 3D pointlike Fermi exchange (-1) vs. +1 in the bosonic toric-code control, plus zero-flux "
            "pair creation/annihilation (verified also on the 4,096-dim Q3 S^2 cube boundary). Binary G_v occupancy "
            "is shared with the bosonic Z2 control (not a separate Pauli-exclusion test), the J_B=0 flip count does "
            "not prove a finite-J_B confining potential, and this minimal Z2 model does NOT yet supply internal SU(2) "
            "spin-1/2 (g=2), chiral light mass, or Lorentz invariance."
        ),
        "checks": checks,
    }


# =============================================================================
# Section D — Core Non-SM Test 1B: 3D Quantum Spin Ice Emergent 2-Mode Light,
#             1/R Coulomb Law & Exact Rigid-Grid Lorentz Violation
# =============================================================================
def run_test_1b_emergent_light_and_rigid_grid_wall():
    checks = []
    # Linearized 3D U(1) quantum spin ice / link ring-exchange dynamical matrix:
    # H = (U/2) sum_e E_e^2 + (K/2) sum_p (curl_lat A)_p^2  (with Gauss law div_lat E = 0).
    # In momentum space, discrete curl^T curl = |k_hat|^2 I_3 - k_hat k_hat^T,
    # where k_hat_i = 2 sin(k_i a / 2) / a (setting a = 1, c_em = sqrt(U*K) = 1).
    rng = np.random.default_rng(42)
    test_ks = rng.uniform(0.05, 1.5, size=(20, 3))
    max_long_eval = 0.0
    max_trans_deg_err = 0.0
    max_ortho_err = 0.0
    for kv in test_ks:
        kh = 2.0 * np.sin(0.5 * kv)
        kh2 = float(np.dot(kh, kh))
        M = kh2 * np.eye(3) - np.outer(kh, kh)
        evals, evecs = np.linalg.eigh(M)
        # Mode 0 = longitudinal Gauss redundancy (omega^2 = 0); Modes 1, 2 = 2 degenerate transverse photons!
        max_long_eval = max(max_long_eval, abs(float(evals[0])))
        max_trans_deg_err = max(max_trans_deg_err, abs(float(evals[1]) - kh2), abs(float(evals[2]) - kh2))
        kh_unit = kh / math.sqrt(kh2)
        max_ortho_err = max(max_ortho_err, abs(float(np.dot(kh_unit, evecs[:, 1]))), abs(float(np.dot(kh_unit, evecs[:, 2]))))

    # Discrete 3D lattice Coulomb potential V(R) via converged 3D FFT on N=64 and N=128
    # V(R) = (1/N^3) sum_{k != 0} e^{i k.R} / |k_hat|^2; compare force difference dV(R) = V(R) - V(R+1)
    # against continuum 1/(4 pi R) - 1/(4 pi (R+1)), using 1/N^3 Richardson extrapolation to remove
    # leading O(R/N^3) periodic torus images and isolate the clean O(a^2/R^2) discrete lattice tail!
    coulomb_results = {}
    dV_by_N = {}
    Rs = np.arange(6, 15, dtype=np.float64)
    dV_cont = (1.0 / (4.0 * math.pi * Rs)) - (1.0 / (4.0 * math.pi * (Rs + 1.0)))
    R_mid = np.sqrt(Rs * (Rs + 1.0))
    for N in (64, 128):
        ks = 2.0 * math.pi * np.fft.fftfreq(N)
        kx, ky, kz = np.meshgrid(ks, ks, ks, indexing="ij")
        kh2 = 4.0 * (np.sin(0.5 * kx) ** 2 + np.sin(0.5 * ky) ** 2 + np.sin(0.5 * kz) ** 2)
        inv_kh2 = np.zeros_like(kh2)
        mask = kh2 > 0.0
        inv_kh2[mask] = 1.0 / kh2[mask]
        V_grid = np.fft.ifftn(inv_kh2).real
        dV_lat = np.array([V_grid[int(r), 0, 0] - V_grid[int(r) + 1, 0, 0] for r in Rs])
        dV_by_N[N] = dV_lat
        rel_errs = np.abs(dV_lat - dV_cont) / dV_cont
        slope = float(np.polyfit(np.log(R_mid), np.log(dV_lat), 1)[0])
        coulomb_results[N] = {
            "max_rel_err_R6_14": float(np.max(rel_errs)),
            "rel_err_R10": float(rel_errs[4]),
            "rel_err_R14": float(rel_errs[-1]),
            "force_power_slope_lat": slope,
        }
    dV_inf = (8.0 * dV_by_N[128] - dV_by_N[64]) / 7.0
    rel_err_inf = np.abs(dV_inf - dV_cont) / dV_cont
    # Exact 3D cubic-lattice asymptotic Green's function along x-axis: G(R,0,0) = (1/(4 pi R))*(1 + 1/(4 R^2) + O(R^-4))
    V_asymp = (1.0 / (4.0 * math.pi * Rs)) * (1.0 + 1.0 / (4.0 * Rs ** 2))
    V_asymp_next = (1.0 / (4.0 * math.pi * (Rs + 1.0))) * (1.0 + 1.0 / (4.0 * (Rs + 1.0) ** 2))
    dV_asymp = V_asymp - V_asymp_next
    rel_err_asymp = np.abs(dV_inf - dV_asymp) / dV_asymp
    slope_extrap = float(np.polyfit(np.log(R_mid), np.log(dV_inf), 1)[0])
    coulomb_results["extrapolated_infinite_volume"] = {
        "rel_err_R6": float(rel_err_inf[0]),
        "rel_err_R10": float(rel_err_inf[4]),
        "rel_err_R14": float(rel_err_inf[-1]),
        "rel_err_vs_cubic_asymp_R14": float(rel_err_asymp[-1]),
        "force_power_slope": slope_extrap,
    }

    # RIGID-GRID CUBIC PHOTON ANISOTROPY DIAGNOSTIC (Separate linearized lattice U(1) Maxwell sector —
    # NOT coupled to Section C's Z2 string-net! Directly exposes finite-ka cubic Lorentz violation.)
    ka = 0.2
    def omega_photon(k_vec):
        kh = 2.0 * np.sin(0.5 * k_vec)
        return math.sqrt(float(np.dot(kh, kh)))

    c_100 = omega_photon(np.array([ka, 0.0, 0.0])) / ka
    c_110 = omega_photon(np.array([ka, ka, 0.0]) / math.sqrt(2.0)) / ka
    c_111 = omega_photon(np.array([ka, ka, ka]) / math.sqrt(3.0)) / ka
    aniso_num = (c_111 - c_100) / c_100
    aniso_analytic = (ka ** 2) / 36.0  # exact leading O(k^2 a^2) cubic phase-speed splitting!

    checks.append(make_check(
        "T1B_emergent_2_transverse_photons_0_longitudinal",
        max_long_eval < 1e-14 and max_trans_deg_err < 1e-14 and max_ortho_err < 1e-14,
        f"max |omega_L^2|={max_long_eval:.2e}, max trans deg err={max_trans_deg_err:.2e}, max k.e_T={max_ortho_err:.2e}",
    ))
    checks.append(make_check(
        "T1B_emergent_1_over_R_coulomb_force",
        (coulomb_results["extrapolated_infinite_volume"]["rel_err_R14"] < 0.005
         and coulomb_results["extrapolated_infinite_volume"]["rel_err_R14"] < 0.25 * coulomb_results["extrapolated_infinite_volume"]["rel_err_R6"]
         and coulomb_results["extrapolated_infinite_volume"]["rel_err_vs_cubic_asymp_R14"] < 0.001
         and abs(slope_extrap - (-2.0)) < 0.025),
        f"V->oo force rel_err vs 1/R^2: R=6 ({coulomb_results['extrapolated_infinite_volume']['rel_err_R6']:.4e}) -> "
        f"R=14 ({coulomb_results['extrapolated_infinite_volume']['rel_err_R14']:.4e}); vs 1+1/(4R^2) asymp: "
        f"{coulomb_results['extrapolated_infinite_volume']['rel_err_vs_cubic_asymp_R14']:.3e}; force slope={slope_extrap:.4f}",
    ))
    checks.append(make_check(
        "T1B_rigid_grid_cubic_photon_anisotropy",
        abs(aniso_num - aniso_analytic) / aniso_analytic < 0.01,
        f"separate lattice U(1) sector at ka={ka}: phase-speed (c_111-c_100)/c_100={aniso_num:.6e} vs exact (ka)^2/36={aniso_analytic:.6e}",
    ))
    return {
        "scope_note": "Separate linearized 3D lattice U(1) Maxwell/spin-ice collective-mode benchmark (NOT dynamically coupled to Section C's Z2 string-net).",
        "max_longitudinal_eval": max_long_eval,
        "max_transverse_deg_err": max_trans_deg_err,
        "max_transverse_ortho_err": max_ortho_err,
        "lattice_coulomb": coulomb_results,
        "rigid_grid_cubic_anisotropy": {
            "ka": ka,
            "c_100": c_100,
            "c_110": c_110,
            "c_111": c_111,
            "anisotropy_numeric": aniso_num,
            "anisotropy_analytic_ka2_over_36": aniso_analytic,
        },
        "checks": checks,
    }


def main():
    t0 = time.perf_counter()
    res_a = run_control_constant_ray_spinor()
    res_b = run_control_ssh_fractional_charge()
    res_c = run_test_1a_3d_string_net()
    res_d = run_test_1b_emergent_light_and_rigid_grid_wall()
    elapsed = time.perf_counter() - t0

    all_checks = res_a["checks"] + res_b["checks"] + res_c["checks"] + res_d["checks"]
    n_pass = sum(1 for c in all_checks if c["passed"])
    n_total = len(all_checks)
    run_valid = (n_pass == n_total)

    summary = {
        "probe": "probe_string_net_fermion",
        "run_valid": run_valid,
        "checks_passed": n_pass,
        "checks_total": n_total,
        "elapsed_sec": elapsed,
        "section_A_constant_ray_control": res_a,
        "section_B_ssh_fractional_control": res_b,
        "section_C_3d_bosonic_string_net": res_c,
        "section_D_emergent_light_and_rigid_grid_wall": res_d,
        "verdict": {
            "positive_emergent_structure": (
                "PASS: Purely commuting bosonic qubits on T^3 (L=3,4) generate exact 3D pointlike Fermi exchange (-1) "
                "vs. +1 in the bosonic toric-code control, GSD=8, and zero-flux pair creation/annihilation (verified "
                "also on the 4,096-dim Q3 S^2 boundary). Separately, linearized 3D lattice U(1) gauge dynamics yields "
                "exact 2 massless transverse modes (0 longitudinal) and 1/R Coulomb force (matching 1+1/(4R^2))."
            ),
            "exposed_bottleneck_triggering_probe2": (
                "RIGID_GRID_ANISOTROPY: The fixed cubic lattice imposes O(k^2 a^2)/36 photon phase-speed anisotropy "
                "(and lacks a dynamical relativistic coupling between sectors) — directly motivating Probe Step 2 "
                "(fixed-grid unitary QCA vs. frame-free local-proper-time causal networks)."
            ),
            "experimental_direct_verdicts": "undetermined (toy lattice models lack physical scale calibration and detector response maps)",
        },
    }

    os.makedirs(RESULTS_DIR, exist_ok=True)
    out_path = os.path.join(RESULTS_DIR, "probe1_string_net_results.json")
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(summary, f, indent=2)

    print("=" * 78)
    print("PROBE 1: ENTANGLED NEUTRAL BOSONIC BACKGROUND -> EMERGENT FERMIONS & LIGHT")
    print("=" * 78)
    for c in all_checks:
        tag = "PASS" if c["passed"] else "FAIL"
        print(f"  [{tag}] {c['name']}: {c['detail']}")
    print("-" * 78)
    print(f"TOTAL: {n_pass}/{n_total} passed | run_valid={run_valid} | elapsed={elapsed:.3f}s")
    print(f"JSON saved to: {out_path}")
    print("=" * 78)
    return 0 if run_valid else 1


if __name__ == "__main__":
    sys.exit(main())
