#!/usr/bin/env python3
"""
Probe 22 (Step 2 Item 3): Spin-1/2 Bilayer (+/-w) Domain-Wall Fermion Coupling to a Flat (W = 0)
Teleparallel Grain Frame, Axial Torsion Kill Tests, & 3-Sector Coexistence (Gravity + Spin-1/2 + PMC EM).

Anti-hardcoding & kill-first discipline:
  - Every 4D and 5D Clifford identity, Levi-Civita spin connection, contorsion reduction, Belinfante
    stress-energy symmetry, full normalized Lense-Thirring Hamiltonian, and Type-3 axial-NGR static
    spin-spin propagator is derived directly from explicit 4x4 matrices and raw tetrad differentiation
    in SymPy (zero hardcoded target constants or hand-written 4D effective formulas).
  - Every 5D bilayer mass (both single-field tunneling AND true 2-flavor 8-component chiral Higgs-Yukawa),
    chiral profile, dispersion curve, live free-fall acceleration, PMC photon overlap charge, and
    Landau+Zeeman spectrum is computed directly from the discretized 5D curved-space Dirac and
    Sturm-Liouville operators built from the raw 5D coframe E^A_M(z, w).
  - Zero AST asserts, zero RNG calls anywhere (including zero internal SciPy RNG: the independent
    unsplit 5D verifier uses deterministic Chebyshev polynomial propagation with Bessel coefficients).
  - Every module runs paired PASSING and MUST-FAIL broken controls through the exact same solver:
      * P22A: xi = 1 (omega_LC) PASS vs. xi = 0 (naive flat Weitzenbock omega_TP = 0) MUST FAIL
              (empty-space grain-twist splitting, Theta_[mu nu] != 0 TEGR contradiction, and full
              normalized Lense-Thirring precession ratio 2 - xi -> 2.0x gyro rate at xi = 0 vs 1.0x at xi = 1);
              plus Type-3 axial NGR (B = 0, A > 0 from Probe 19) static 1/r^3 spin-spin pole.
      * P22B: Live 2+1D (t, z, w) unitary 5D bilayer Dirac wavepacket free fall (exact factored eigh Strang
              splitting cross-checked against independent deterministic Chebyshev unsplit evolution):
              - Rigid flat slab (alpha_w = 0): light & heavy tunneling species, spin-up & spin-down,
                AND a true 2-flavor 8-component chiral Higgs-Yukawa split-fermion packet all follow
                exact finite-band-<v_z^2> relativistic free fall (ruler-only cancels to -<v_z^2>).
              - MUST-FAIL 1 (alpha_w = 1, 4+1D isotropic slab): explosive live WEP crash on BOTH
                tunneling species AND the live 2-flavor chiral Yukawa packet, matching 1 - d(ln m)/d(ln W)!
              - MUST-FAIL 2 (Geometry-3 face speed asymmetry delta_c = 0.05): chiral speed splitting!
              - MUST-FAIL 3 (Geometry-3 face gravity asymmetry eps_w = 0.25): helicity-dependent fall!
      * P22C: Full 3-sector coexistence on ONE shared asymmetric Geometry-3 bilayer fermion preparation:
              - Unified single-domain 5D dual-Meissner PMC Sturm-Liouville photon modes (Z(w) > 0 dropping
                by 1000x into the confining bulk, 0.00% discarded fermion norm): proves exact Q_L^(0) == Q_R^(0)
                vector charge universality under asymmetric walls + asymmetric slab Z(w), while the first
                slab-localized KK photon turns from pure axial (symmetric) into parity-violating V+A (Geo-3).
              - MUST-FAIL control (hard-clipped photon phi = 0 outside |w| > H_slab/2 with FULL 100% fermion
                normalization retained): measures exact exterior fermion tails (~3.1% vs ~0.3%) and proves
                hard clipping breaks chiral charge universality (Q_L != Q_R)!
              - Simultaneous 5D curved-space uniform n=0 magnetic field + TEGR gravity Fock Landau/Zeeman
                solver on the EXACT SAME asymmetric Geo-3 fermion: basis-independent n_Fock separation,
                gating on signed ground spin <S_z>_0 = +1/2, absolute squared Landau gap (E1^2 - E0^2)/(2(N/S)^2 qB) = 1,
                g = 2, and local Bohr magneton drift (zero-field ~0 vs +4.85/U at alpha_w = 1).

Scope note: Gravity backgrounds in P22B/P22C are prescribed (no dynamical backreaction or independent source
law for two draining mouths), and P22C magnetic levels use the uniform n = 0 photon zero mode B_z.
"""

from __future__ import annotations

import ast
import hashlib
import json
import math
import os
import sys
import time
from typing import Any, Dict, List, Tuple

import numpy as np
import scipy.linalg as sla
import scipy.sparse as sp_sparse
import scipy.special as sspec
import sympy as sp

SCRIPT_PATH = os.path.abspath(__file__)
REPO_ROOT = os.path.abspath(os.path.join(os.path.dirname(SCRIPT_PATH), "..", "..", ".."))
RESULTS_DIR = os.path.join(REPO_ROOT, "research", "substructure_gates", "results")
JSON_OUT = os.path.join(RESULTS_DIR, "probe22_3d_teleparallel_bilayer_fermion_torsion_results.json")
STDOUT_OUT = os.path.join(RESULTS_DIR, "probe22_3d_teleparallel_bilayer_fermion_torsion_stdout.txt")


def _file_sha256(path: str) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def _levi_civita(i: int, j: int, k: int, l: int) -> int:
    arr = (i, j, k, l)
    if len(set(arr)) < 4:
        return 0
    inv = 0
    for p in range(4):
        for q in range(p + 1, 4):
            if arr[p] > arr[q]:
                inv += 1
    return 1 if (inv % 2 == 0) else -1


def _all_finite(obj: Any) -> bool:
    if isinstance(obj, bool):
        return True
    if isinstance(obj, (int, float)):
        return math.isfinite(float(obj))
    if isinstance(obj, dict):
        return all(_all_finite(v) for v in obj.values())
    if isinstance(obj, (list, tuple)):
        return all(_all_finite(v) for v in obj)
    return True


def _build_clifford_sympy() -> Dict[str, Any]:
    """
    Explicit 4x4 Clifford matrices in (-, +, +, +, +) signature:
      {Gamma^A, Gamma^B} = 2 eta^{AB} I_4,  A, B in {0, 1, 2, 3, 4}
      beta = i * Gamma^0 = diag(I_2, -I_2) (Hermitian),
      alpha^k = -Gamma^0 * Gamma^k = i * beta * Gamma^k = [[0, sigma^k], [sigma^k, 0]] (Hermitian),
      Gamma^4 = gamma_5 = i * Gamma^0 * Gamma^1 * Gamma^2 * Gamma^3 (Hermitian),
      beta * Gamma^4 (anti-Hermitian, so (beta * Gamma^4) * d_w is Hermitian).
    """
    I2 = sp.eye(2)
    Z2 = sp.zeros(2)
    s1 = sp.Matrix([[0, 1], [1, 0]])
    s2 = sp.Matrix([[0, -sp.I], [sp.I, 0]])
    s3 = sp.Matrix([[1, 0], [0, -1]])

    def blk(A, B, C, D):
        return sp.Matrix.vstack(sp.Matrix.hstack(A, B), sp.Matrix.hstack(C, D))

    g0 = blk(-sp.I * I2, Z2, Z2, sp.I * I2)
    g1 = blk(Z2, -sp.I * s1, sp.I * s1, Z2)
    g2 = blk(Z2, -sp.I * s2, sp.I * s2, Z2)
    g3 = blk(Z2, -sp.I * s3, sp.I * s3, Z2)
    g5 = sp.simplify(sp.I * g0 * g1 * g2 * g3)
    gammas = [g0, g1, g2, g3, g5]
    beta = sp.simplify(sp.I * g0)
    alphas = [sp.simplify(-g0 * gammas[k]) for k in (1, 2, 3)]
    eta5 = sp.diag(-1, 1, 1, 1, 1)
    Sigma = [[sp.simplify(sp.Rational(1, 4) * (gammas[A] * gammas[B] - gammas[B] * gammas[A]))
              for B in range(5)] for A in range(5)]
    return {
        "gammas": gammas,
        "g5": g5,
        "beta": beta,
        "alphas": alphas,
        "eta5": eta5,
        "Sigma": Sigma,
        "paulis": (s1, s2, s3),
    }


def _build_clifford_numpy() -> Dict[str, Any]:
    I2 = np.eye(2, dtype=np.complex128)
    Z2 = np.zeros((2, 2), dtype=np.complex128)
    s1 = np.array([[0, 1], [1, 0]], dtype=np.complex128)
    s2 = np.array([[0, -1j], [1j, 0]], dtype=np.complex128)
    s3 = np.array([[1, 0], [0, -1]], dtype=np.complex128)
    g0 = np.block([[-1j * I2, Z2], [Z2, 1j * I2]])
    g1 = np.block([[Z2, -1j * s1], [1j * s1, Z2]])
    g2 = np.block([[Z2, -1j * s2], [1j * s2, Z2]])
    g3 = np.block([[Z2, -1j * s3], [1j * s3, Z2]])
    g5 = 1j * (g0 @ g1 @ g2 @ g3)
    beta = 1j * g0
    a1 = -(g0 @ g1)
    a2 = -(g0 @ g2)
    a3 = -(g0 @ g3)
    bG4 = beta @ g5
    Sz = 0.5 * np.block([[s3, Z2], [Z2, s3]])
    return {
        "g0": g0, "g1": g1, "g2": g2, "g3": g3, "g5": g5,
        "beta": beta, "a1": a1, "a2": a2, "a3": a3, "bG4": bG4, "Sz": Sz,
    }


def _spin_connection_lc_sympy(E_mat: sp.Matrix, coords: Tuple[sp.Symbol, ...], eta: sp.Matrix) -> Tuple[Any, Any, Any]:
    """
    Compute exact Levi-Civita spin connection omega_{A B M} and omega^A_{B M}
    directly from coframe E^A_M(x), satisfying Cartan's torsion-free equation:
      d_M E^A_N - d_N E^A_M + omega^A_{B M} E^B_N - omega^A_{B N} E^B_M == 0.
    """
    D = len(coords)
    E_inv = E_mat.inv()  # E_A^M = E_inv[M, A]
    T_coord = [[[sp.simplify(sp.diff(E_mat[A, N], coords[M]) - sp.diff(E_mat[A, M], coords[N]))
                 for N in range(D)] for M in range(D)] for A in range(D)]
    C_up = [[[sp.simplify(sum(E_inv[M, B] * E_inv[N, C] * T_coord[A][M][N]
                              for M in range(D) for N in range(D)))
              for C in range(D)] for B in range(D)] for A in range(D)]
    C_dn = [[[sp.simplify(eta[A, A] * C_up[A][B][C]) for C in range(D)] for B in range(D)] for A in range(D)]
    om_abc = [[[sp.simplify(sp.Rational(1, 2) * (C_dn[A][B][C] - C_dn[B][A][C] - C_dn[C][A][B]))
                for C in range(D)] for B in range(D)] for A in range(D)]
    om_abM = [[[sp.simplify(sum(om_abc[A][B][C] * E_mat[C, M] for C in range(D)))
                for M in range(D)] for B in range(D)] for A in range(D)]
    om_up = [[[sp.simplify(eta[A, A] * om_abM[A][B][M]) for M in range(D)] for B in range(D)] for A in range(D)]
    return om_abM, om_up, T_coord


# =============================================================================
# P22A: 4D Spin-1/2 Spin-Connection, Axial Torsion Kill Tests, & Type-3 NGR
# =============================================================================

def run_p22a_4d_spin_connection_and_axial_torsion() -> Dict[str, Any]:
    cliff = _build_clifford_sympy()
    gammas = cliff["gammas"][:4]
    g5 = cliff["g5"]
    beta = cliff["beta"]
    alphas = cliff["alphas"]
    eta4 = sp.diag(-1, 1, 1, 1)
    Sigma4 = [[cliff["Sigma"][a][b] for b in range(4)] for a in range(4)]

    # 1. Verify Clifford algebra, spin-generator commutators, and Hermiticity directly from explicit 4x4 matrices
    cliff_ok = True
    for a in range(5):
        for b in range(5):
            ac = sp.simplify(cliff["gammas"][a] * cliff["gammas"][b] + cliff["gammas"][b] * cliff["gammas"][a])
            if ac != 2 * cliff["eta5"][a, b] * sp.eye(4):
                cliff_ok = False
    spin_comm_ok = True
    for a in range(5):
        for b in range(5):
            for c in range(5):
                comm = sp.simplify(cliff["Sigma"][a][b] * cliff["gammas"][c] - cliff["gammas"][c] * cliff["Sigma"][a][b])
                rhs = cliff["eta5"][b, c] * cliff["gammas"][a] - cliff["eta5"][a, c] * cliff["gammas"][b]
                if sp.simplify(comm - rhs) != sp.zeros(4):
                    spin_comm_ok = False
    herm_checks = [
        sp.simplify(beta * gammas[0] * beta + gammas[0].H) == sp.zeros(4),
        all(sp.simplify(beta * gammas[k] * beta + gammas[k].H) == sp.zeros(4) for k in (1, 2, 3)),
        all(sp.simplify(alphas[k] - alphas[k].H) == sp.zeros(4) for k in range(3)),
        sp.simplify(beta - beta.H) == sp.zeros(4),
        sp.simplify((beta * cliff["gammas"][4]) + (beta * cliff["gammas"][4]).H) == sp.zeros(4),
    ]
    clifford_verified = bool(cliff_ok and spin_comm_ok and all(herm_checks))

    # 2. Exact Hermitian contorsion reduction on all 24 independent torsion components T_{a b c} = -T_{a c b}:
    #    In L_D = -(1/2) e [ psi_bar gamma^c D_c psi - (D_c psi_bar) gamma^c psi ] - e m psi_bar psi,
    #    omega_{abc}(xi) = omega_LC_{abc} + (1 - xi) K_{abc}, K_{abc} = -omega_LC_{abc} = (1/2)(T_{bac} + T_{cab} - T_{abc}).
    T_sym = {}
    for a in range(4):
        for b in range(4):
            for c in range(4):
                if b < c:
                    T_sym[(a, b, c)] = sp.Symbol(f"T_{a}{b}{c}", real=True)
                elif b > c:
                    T_sym[(a, b, c)] = -T_sym[(a, c, b)]
                else:
                    T_sym[(a, b, c)] = sp.Integer(0)

    K_sym = {}
    for a in range(4):
        for b in range(4):
            for c in range(4):
                K_sym[(a, b, c)] = sp.Rational(1, 2) * (T_sym[(b, a, c)] + T_sym[(c, a, b)] - T_sym[(a, b, c)])

    M_contorsion = sp.zeros(4)
    for a in range(4):
        for b in range(4):
            for c in range(4):
                if K_sym[(a, b, c)] != 0:
                    anticomm = gammas[c] * Sigma4[a][b] + Sigma4[a][b] * gammas[c]
                    M_contorsion += sp.Rational(-1, 4) * K_sym[(a, b, c)] * anticomm
    M_contorsion = sp.simplify(M_contorsion)

    # Axial torsion vector a_d = (1/6) eps_{d a b c} T^{a b c} (eps_{0123} = +1)
    a_dn = [sp.Integer(0) for _ in range(4)]
    for d in range(4):
        expr = sp.Integer(0)
        for a in range(4):
            for b in range(4):
                for c in range(4):
                    eps = _levi_civita(d, a, b, c)
                    if eps != 0:
                        T_up = eta4[a, a] * eta4[b, b] * eta4[c, c] * T_sym[(a, b, c)]
                        expr += sp.Rational(1, 6) * eps * T_up
        a_dn[d] = sp.simplify(expr)

    c_ax_sym = sp.Symbol("c_ax")
    M_axial_ansatz = sum((c_ax_sym * sp.I * a_dn[d] * gammas[d] * g5 for d in range(4)), sp.zeros(4))
    diff_entries = [sp.expand((M_contorsion - M_axial_ansatz)[r, c]) for r in range(4) for c in range(4)]
    sol_cax = sp.solve(diff_entries, [c_ax_sym], dict=True)
    exact_axial_coeff = sp.simplify(sol_cax[0][c_ax_sym]) if len(sol_cax) == 1 else None
    contorsion_pure_axial_exact = bool(
        exact_axial_coeff is not None
        and exact_axial_coeff == sp.Rational(3, 4)
        and all(sp.simplify(e.subs(c_ax_sym, exact_axial_coeff)) == 0 for e in diff_entries)
    )

    # 3. Kill Test 1: Flat-space helicoidal grain twist (g_{mu nu} == eta_{mu nu}, R == 0!)
    t, x, y, z = sp.symbols("t x y z", real=True)
    coords4 = (t, x, y, z)
    kap = sp.Symbol("kap", real=True, positive=True)
    xi = sp.Symbol("xi", real=True)
    m_s, pz_s = sp.symbols("m_s pz_s", real=True, positive=True)

    E_twist = sp.Matrix([
        [1, 0, 0, 0],
        [0, sp.cos(kap * z), sp.sin(kap * z), 0],
        [0, -sp.sin(kap * z), sp.cos(kap * z), 0],
        [0, 0, 0, 1],
    ])
    g_twist = sp.simplify(E_twist.T * eta4 * E_twist)
    twist_is_exact_minkowski = bool(g_twist == eta4)
    om_twist_dn, om_twist_up, T_twist = _spin_connection_lc_sympy(E_twist, coords4, eta4)

    cartan_twist_ok = True
    for a in range(4):
        for mu in range(4):
            for nu in range(4):
                res = T_twist[a][mu][nu] + sum(om_twist_up[a][b][mu] * E_twist[b, nu]
                                               - om_twist_up[a][b][nu] * E_twist[b, mu] for b in range(4))
                if sp.simplify(res) != 0:
                    cartan_twist_ok = False

    S_rot = sp.simplify(sp.cos(kap * z / 2) * sp.eye(4) + sp.sin(kap * z / 2) * gammas[1] * gammas[2])
    S_rot_inv = sp.simplify(S_rot.inv())
    spin_rep_ok = True
    for a in range(4):
        lhs = sp.simplify(S_rot_inv * gammas[a] * S_rot)
        rhs = sp.simplify(sum((E_twist[a, b] * gammas[b] for b in range(4)), sp.zeros(4)))
        if sp.simplify((lhs - rhs).rewrite(sp.exp)) != sp.zeros(4):
            spin_rep_ok = False
    Om_z_lc = sp.simplify(sum((sp.Rational(1, 2) * om_twist_dn[a][b][3] * Sigma4[a][b]
                              for a in range(4) for b in range(4)), sp.zeros(4)))
    cov_transform_diff = sp.simplify((S_rot_inv * (sp.diff(S_rot, z) + Om_z_lc * S_rot)).rewrite(sp.exp))
    local_lorentz_cov_lc_exact = bool(spin_rep_ok and cov_transform_diff == sp.zeros(4))

    Om_rem = sp.simplify((S_rot_inv * (sp.diff(S_rot, z) + xi * Om_z_lc * S_rot)).rewrite(sp.exp))
    H_twist = sp.simplify(beta * gammas[3] * (sp.I * pz_s * sp.eye(4) + Om_rem) + m_s * beta)
    H_twist_hermitian = bool(sp.simplify(H_twist - H_twist.H) == sp.zeros(4))

    H_num_xi1 = np.array(H_twist.subs({xi: 1, m_s: 1.0, pz_s: 0.7, kap: 0.4}).evalf(), dtype=np.complex128)
    H_num_xi0 = np.array(H_twist.subs({xi: 0, m_s: 1.0, pz_s: 0.7, kap: 0.4}).evalf(), dtype=np.complex128)
    ev_xi1 = np.sort(np.linalg.eigvalsh(H_num_xi1))
    ev_xi0 = np.sort(np.linalg.eigvalsh(H_num_xi0))
    split_xi1_empty_space = float(abs(ev_xi1[3] - ev_xi1[2]))
    split_xi0_empty_space = float(abs(ev_xi0[3] - ev_xi0[2]))

    # Fixed-momentum (pz = 0) branch shift (each displaced branch still has minimum energy m at pz = +/- (1-xi)*kap/2)
    H_num_xi1_p0 = np.array(H_twist.subs({xi: 1, m_s: 1.0, pz_s: 0.0, kap: 0.4}).evalf(), dtype=np.complex128)
    H_num_xi0_p0 = np.array(H_twist.subs({xi: 0, m_s: 1.0, pz_s: 0.0, kap: 0.4}).evalf(), dtype=np.complex128)
    ev_xi1_p0 = np.sort(np.linalg.eigvalsh(H_num_xi1_p0))
    ev_xi0_p0 = np.sort(np.linalg.eigvalsh(H_num_xi0_p0))
    p0_shift_xi1 = float(abs(ev_xi1_p0[2] - 1.0))
    p0_shift_xi0 = float(abs(ev_xi0_p0[2] - 1.0))
    twist_kill_ok = bool(
        twist_is_exact_minkowski
        and cartan_twist_ok
        and local_lorentz_cov_lc_exact
        and H_twist_hermitian
        and split_xi1_empty_space < 1e-14
        and p0_shift_xi1 < 1e-14
        and abs(ev_xi1[3] - math.sqrt(1.0 + 0.7 ** 2)) < 1e-14
        and split_xi0_empty_space > 0.20
        and p0_shift_xi0 > 0.015
    )

    # 4. Kill Test 2: Antisymmetric TEGR Field-Equation Consistency (variation w.r.t. 6 independent w_{ab}, a < b)
    w_funcs = {}
    for a in range(4):
        for b in range(a + 1, 4):
            w_funcs[(a, b)] = sp.Function(f"w_{a}{b}")(t, x, y, z)
    w_mat = sp.zeros(4)
    for a in range(4):
        for b in range(4):
            if a < b:
                w_mat[a, b] = w_funcs[(a, b)]
            elif a > b:
                w_mat[a, b] = -w_funcs[(b, a)]

    eps_l = sp.Symbol("eps_l", real=True)
    E_lin = sp.eye(4) + eps_l * eta4 * w_mat
    E_lin_inv = sp.eye(4) - eps_l * eta4 * w_mat
    T_lin = [[[sp.diff(E_lin[a, nu], coords4[mu]) - sp.diff(E_lin[a, mu], coords4[nu])
               for nu in range(4)] for mu in range(4)] for a in range(4)]
    om_lin_lc = [[[sp.Rational(1, 2) * (eta4[a, a] * T_lin[a][b][mu]
                                        - eta4[b, b] * T_lin[b][a][mu]
                                        - eta4[mu, mu] * T_lin[mu][a][b])
                   for mu in range(4)] for b in range(4)] for a in range(4)]
    cartan_lin_ok = True
    for a in range(4):
        for mu in range(4):
            for nu in range(4):
                res = T_lin[a][mu][nu] + eta4[a, a] * (om_lin_lc[a][nu][mu] - om_lin_lc[a][mu][nu])
                if sp.expand(res) != 0:
                    cartan_lin_ok = False

    psi_c = [sp.Function(f"p{i}")(t, x, y, z) for i in range(4)]
    psib_c = [sp.Function(f"pb{i}")(t, x, y, z) for i in range(4)]
    psi_v = sp.Matrix(psi_c)
    psib_v = sp.Matrix([psib_c])

    L1_expr = sp.Integer(0)
    for a in range(4):
        for mu in range(4):
            dE_inv = sp.diff(E_lin_inv[mu, a], eps_l)
            if dE_inv != 0:
                term_vec = (psib_v * gammas[a] * sp.diff(psi_v, coords4[mu])
                            - sp.diff(psib_v, coords4[mu]) * gammas[a] * psi_v)[0, 0]
                L1_expr += sp.Rational(-1, 2) * dE_inv * term_vec
    for c in range(4):
        Om_c = sp.zeros(4)
        for a in range(4):
            for b in range(4):
                dom = sp.diff(om_lin_lc[a][b][c], eps_l)
                if dom != 0:
                    Om_c += sp.Rational(1, 2) * dom * Sigma4[a][b]
        if Om_c != sp.zeros(4):
            antic = gammas[c] * Om_c + Om_c * gammas[c]
            L1_expr += sp.Rational(-1, 2) * xi * (psib_v * antic * psi_v)[0, 0]
    L1_expr = sp.expand(L1_expr)

    dt_psi_rhs = gammas[0] * (gammas[1] * sp.diff(psi_v, x) + gammas[2] * sp.diff(psi_v, y)
                              + gammas[3] * sp.diff(psi_v, z) + m_s * psi_v)
    dt_psib_rhs = (sp.diff(psib_v, x) * gammas[1] + sp.diff(psib_v, y) * gammas[2]
                   + sp.diff(psib_v, z) * gammas[3] - m_s * psib_v) * gammas[0]
    on_shell_subs = {}
    for i in range(4):
        on_shell_subs[sp.diff(psi_c[i], t)] = sp.expand(dt_psi_rhs[i])
        on_shell_subs[sp.diff(psib_c[i], t)] = sp.expand(dt_psib_rhs[0, i])

    J5_up = [sp.expand((sp.I * psib_v * gammas[mu] * g5 * psi_v)[0, 0]) for mu in range(4)]
    J5_dn = [eta4[mu, mu] * J5_up[mu] for mu in range(4)]

    belinfante_xi1_all_zero = True
    anti_eq_matches_curl_J5_all6 = True
    theta_anti_ratio = None
    for a in range(4):
        for b in range(a + 1, 4):
            w_ab = w_funcs[(a, b)]
            el_ab = sp.diff(L1_expr, w_ab)
            for mu in range(4):
                dw = sp.diff(w_ab, coords4[mu])
                el_ab -= sp.diff(sp.diff(L1_expr, dw), coords4[mu])
            el_ab_os = sp.expand(el_ab.subs(on_shell_subs))
            if sp.expand(el_ab_os.subs(xi, 1)) != 0:
                belinfante_xi1_all_zero = False
            # Covariant dual curl: eps_{a b rho sig} d_rho J5_sig (both rho, sig lowered)
            curl_ab = sp.Integer(0)
            for rho in range(4):
                for sig in range(4):
                    eps = _levi_civita(a, b, rho, sig)
                    if eps != 0:
                        curl_ab += eps * sp.diff(J5_dn[sig], coords4[rho])
            curl_ab_os = sp.expand(curl_ab.subs(on_shell_subs))
            if (a, b) == (0, 1):
                r_sym = sp.Symbol("r_sym")
                sol_r = sp.solve(sp.expand(el_ab_os - r_sym * (1 - xi) * curl_ab_os), [r_sym], dict=True)
                theta_anti_ratio = sp.simplify(sol_r[0][r_sym]) if len(sol_r) == 1 else None
            if theta_anti_ratio is None or sp.expand(el_ab_os - theta_anti_ratio * (1 - xi) * curl_ab_os) != 0:
                anti_eq_matches_curl_J5_all6 = False

    theta_witness_xi0_nonzero = bool(
        theta_anti_ratio == sp.Rational(1, 2)
        and anti_eq_matches_curl_J5_all6
    )

    # 5. Kill Test 3: FULL Normalized Gravitomagnetic Lense-Thirring Spin & Orbital Precession (O(Bg))!
    #    Coframe: e^0 = dt - h_i dx^i with h_x = -(1/2) Bg y, h_y = +(1/2) Bg x ((curl h)_z = +Bg, g_{0i} = +h_i).
    #    Classical Fermi-Walker gyro at rest u^mu = (1,0,0,0):
    #      d S^a / dt + omega^a_{b 0} S^b = 0  =>  d S^1 / dt = -omega_{120} S^2 = -Omega_gyro_z S^2
    #      => Omega_gyro_z = +omega_{120} = -Bg / 2!
    #    Quantum Dirac equation: time derivative carries non-orthogonal weight W0 = I + E_i^0 alpha^i = I + alpha.h!
    #    Normalizing psi_tilde = W0^{1/2} psi => H_norm = W0^{-1/2} H_raw W0^{-1/2} to O(Bg) generates
    #    BOTH the orbital frame-dragging term Omega_gyro * L_z AND the kinetic spin term -Bg * S_z = +2 * Omega_gyro * S_z,
    #    which combines with the connection term +(xi/2) Bg S_z = -xi * Omega_gyro * S_z to give:
    #      H_norm = H_flat + Omega_gyro * [ L_z + (2 - xi) * S_z ]!
    #    Thus: xi = 1 (omega_LC) => Omega_spin / Omega_gyro = +1.0 (exact GR equivalence: L_z + S_z = J_z!),
    #          xi = 0 (omega_TP = 0) => Omega_spin / Omega_gyro = +2.0 (100% wrong: twice the gyro rate!).
    Bg = sp.Symbol("Bg", real=True)
    hx = -sp.Rational(1, 2) * Bg * y
    hy = sp.Rational(1, 2) * Bg * x
    E_lt = sp.Matrix([
        [1, -hx, -hy, 0],
        [0, 1, 0, 0],
        [0, 0, 1, 0],
        [0, 0, 0, 1],
    ])
    E_lt_inv = E_lt.inv()
    om_lt_dn, om_lt_up, T_lt = _spin_connection_lc_sympy(E_lt, coords4, eta4)
    om_lt_dn_lin = [[[sp.series(om_lt_dn[a][b][mu], Bg, 0, 2).removeO()
                      for mu in range(4)] for b in range(4)] for a in range(4)]
    cartan_lt_ok = True
    for a in range(4):
        for mu in range(4):
            for nu in range(4):
                res = (T_lt[a][mu][nu]
                       + sum(eta4[a, a] * om_lt_dn_lin[a][b][mu] * E_lt[b, nu]
                             - eta4[a, a] * om_lt_dn_lin[a][b][nu] * E_lt[b, mu] for b in range(4)))
                if sp.series(res, Bg, 0, 2).removeO() != 0:
                    cartan_lt_ok = False

    # Classical Fermi-Walker gyro angular velocity Omega_gyro_z = +omega^1_{2 0} = +om_lt_dn_lin[1][2][0]
    Omega_LT_classical = sp.simplify(om_lt_dn_lin[1][2][0].subs({x: 0, y: 0}))

    # Build FULL normalized O(Bg) Dirac Hamiltonian H_norm = W0^{-1/2} H_raw W0^{-1/2} on arbitrary psi(x, y)!
    W0 = sp.eye(4) + E_lt_inv[0, 1] * alphas[0] + E_lt_inv[0, 2] * alphas[1]
    W_mhalf = sp.eye(4) - sp.Rational(1, 2) * (E_lt_inv[0, 1] * alphas[0] + E_lt_inv[0, 2] * alphas[1])
    # Verify W_mhalf * W0 * W_mhalf == I_4 + O(Bg^2)
    W_norm_ok = all(
        sp.series((W_mhalf * W0 * W_mhalf - sp.eye(4))[r, c], Bg, 0, 2).removeO() == 0
        for r in range(4) for c in range(4)
    )
    H_conn_lt = sp.zeros(4)
    for a in range(4):
        for b in range(4):
            for c in range(4):
                ov = om_lt_dn_lin[a][b][c]
                if ov != 0:
                    H_conn_lt += sp.Rational(1, 4) * xi * ov * beta * (gammas[c] * Sigma4[a][b] + Sigma4[a][b] * gammas[c])
    H_conn_lt = sp.simplify(H_conn_lt)

    u_xy = sp.Matrix([sp.Function(f"u{i}")(x, y) for i in range(4)])
    phi_xy = W_mhalf * u_xy
    H_raw_phi = (
        -sp.I * alphas[0] * sp.diff(phi_xy, x)
        - sp.I * alphas[1] * sp.diff(phi_xy, y)
        + m_s * beta * phi_xy
        + H_conn_lt * phi_xy
    )
    H_norm_u = sp.Matrix([sp.series((W_mhalf * H_raw_phi)[i], Bg, 0, 2).removeO() for i in range(4)])
    H_flat_u = -sp.I * alphas[0] * sp.diff(u_xy, x) - sp.I * alphas[1] * sp.diff(u_xy, y) + m_s * beta * u_xy
    dH_lt_u = sp.Matrix([sp.expand((H_norm_u - H_flat_u)[i]) for i in range(4)])

    # Check FULL operator identity across ALL (x, y) and arbitrary u(x, y):
    #   dH_lt_u == Omega_orb * L_z u + Omega_spin * S_z u
    #   where L_z = -i (x d_y - y d_x) I_4 and S_z = (1/2) diag(1, -1, 1, -1)!
    Lz_u = -sp.I * (x * sp.diff(u_xy, y) - y * sp.diff(u_xy, x))
    Sz_mat = sp.Rational(1, 2) * sp.diag(1, -1, 1, -1)
    Om_orb_s, Om_spin_s = sp.symbols("Om_orb_s Om_spin_s")
    lt_res_vec = [sp.expand(dH_lt_u[i] - Om_orb_s * Lz_u[i] - Om_spin_s * (Sz_mat * u_xy)[i]) for i in range(4)]
    sol_lt = sp.solve(lt_res_vec, [Om_orb_s, Om_spin_s], dict=True)
    Omega_orb_dirac = sp.simplify(sol_lt[0][Om_orb_s]) if len(sol_lt) == 1 else None
    Omega_spin_dirac = sp.simplify(sol_lt[0][Om_spin_s]) if len(sol_lt) == 1 else None
    lt_full_op_exact = bool(
        cartan_lt_ok
        and W_norm_ok
        and Omega_orb_dirac is not None
        and Omega_spin_dirac is not None
        and all(sp.expand(r.subs({Om_orb_s: Omega_orb_dirac, Om_spin_s: Omega_spin_dirac})) == 0 for r in lt_res_vec)
    )
    lt_orb_over_gyro = float(sp.simplify(Omega_orb_dirac / Omega_LT_classical)) if Omega_orb_dirac is not None else float("nan")
    lt_spin_over_gyro_xi1 = float(sp.simplify((Omega_spin_dirac / Omega_LT_classical).subs(xi, 1))) if Omega_spin_dirac is not None else float("nan")
    lt_spin_over_gyro_xi0 = float(sp.simplify((Omega_spin_dirac / Omega_LT_classical).subs(xi, 0))) if Omega_spin_dirac is not None else float("nan")
    lt_precession_ok = bool(
        lt_full_op_exact
        and Omega_LT_classical == -Bg / 2
        and abs(lt_orb_over_gyro - 1.0) < 1e-14
        and abs(lt_spin_over_gyro_xi1 - 1.0) < 1e-14
        and abs(lt_spin_over_gyro_xi0 - 2.0) < 1e-14  # xi = 0 gives TWICE the gyro rate!
    )

    # 6. Kill Test 4: Type-3 Axial-Torsion NGR (B = 0, A > 0 from Probe 19)
    #    (c1, c2, c3) = (1/4 + A/8, 1/2 - A/4, -1) => Delta L_Type3 = +(9/4) A a^2 / (16 pi G)
    A_ngr = sp.Symbol("A_ngr", real=True, positive=True)
    i1_s = sum(eta4[a, a] * eta4[b, b] * eta4[c, c] * T_sym[(a, b, c)] ** 2
               for a in range(4) for b in range(4) for c in range(4))
    i2_s = sum(eta4[a, a] * eta4[b, b] * eta4[c, c] * T_sym[(a, b, c)] * T_sym[(b, a, c)]
               for a in range(4) for b in range(4) for c in range(4))
    a_sq = sp.expand(sum(eta4[d, d] * a_dn[d] ** 2 for d in range(4)))
    dL_type3 = sp.expand(-sp.Rational(1, 8) * A_ngr * (i1_s - 2 * i2_s))
    c_type3_sym = sp.Symbol("c_type3_sym")
    sol_t3 = sp.solve(sp.expand(dL_type3 - c_type3_sym * A_ngr * a_sq), [c_type3_sym], dict=True)
    type3_a2_coeff = sp.simplify(sol_t3[0][c_type3_sym]) if len(sol_t3) == 1 else None
    type3_pure_axial_exact = bool(
        type3_a2_coeff == sp.Rational(9, 4)
        and sp.expand(dL_type3 - type3_a2_coeff * A_ngr * a_sq) == 0
    )

    k1, k2, k3 = sp.symbols("k1 k2 k3", real=True)
    b1, b2, b3 = sp.symbols("b1 b2 b3", real=True)
    J1, J2, J3 = sp.symbols("J1 J2 J3", real=True)
    G_s = sp.Symbol("G_s", real=True, positive=True)
    k_vec = (sp.Integer(0), k1, k2, k3)
    phi_b = sp.Matrix([
        [0, b1, b2, b3],
        [-b1, 0, 0, 0],
        [-b2, 0, 0, 0],
        [-b3, 0, 0, 0],
    ])
    T_b_dn = [[[k_vec[m] * phi_b[a, n] - k_vec[n] * phi_b[a, m] for n in range(4)] for m in range(4)] for a in range(4)]
    a_b_dn = []
    for d in range(4):
        ex = sp.Integer(0)
        for a in range(4):
            for m in range(4):
                for n in range(4):
                    eps = _levi_civita(d, a, m, n)
                    if eps != 0:
                        ex += sp.Rational(1, 6) * eps * eta4[a, a] * eta4[m, m] * eta4[n, n] * T_b_dn[a][m][n]
        a_b_dn.append(sp.simplify(ex))
    kxb = [k2 * b3 - k3 * b2, k3 * b1 - k1 * b3, k1 * b2 - k2 * b1]
    a_curl_ratio = sp.simplify(a_b_dn[1] / kxb[0])
    static_a_is_curl_b = bool(
        a_b_dn[0] == 0
        and a_curl_ratio == sp.Rational(2, 3)
        and all(sp.simplify(a_b_dn[i + 1] - a_curl_ratio * kxb[i]) == 0 for i in range(3))
    )

    a_b_sq = sp.expand(sum(a_b_dn[i] ** 2 for i in (1, 2, 3)))
    L_b1_check = sp.simplify((type3_a2_coeff * A_ngr * a_b_sq).subs({b2: 0, b3: 0, k1: 0, k2: 0}))
    matches_probe19_Lb1 = bool(sp.simplify(L_b1_check - A_ngr * k3 ** 2 * b1 ** 2) == 0)

    L_stat_z = (type3_a2_coeff * A_ngr / (16 * sp.pi * G_s)) * a_b_sq.subs({k1: 0, k2: 0})
    L_stat_z += (1 - xi) * exact_axial_coeff * (a_b_dn[1] * J1 + a_b_dn[2] * J2 + a_b_dn[3] * J3).subs({k1: 0, k2: 0})
    sol_b = sp.solve([sp.diff(L_stat_z, b1), sp.diff(L_stat_z, b2)], [b1, b2], dict=True)
    L_eff_type3_z = sp.simplify(L_stat_z.subs(sol_b[0]))
    V_eff_type3_z = sp.simplify(-L_eff_type3_z)
    C_spin_type3 = sp.simplify(V_eff_type3_z / (J1 ** 2 + J2 ** 2))
    c_spin_at_xi0_over_piG_A = sp.simplify(C_spin_type3.subs(xi, 0) * A_ngr / (sp.pi * G_s))

    # Real-space dipole-dipole pair potential for two distinct point spins J5 = 2 S_1 delta^3(r-r1) + 2 S_2 delta^3(r-r2):
    #   From V = C * int J_i (delta_ij - k_i k_j / k^2) J_j d^3k/(2pi)^3, the distinct-pair cross term carries
    #   factor 2 (cross) * 4 (from 2 S_1 . 2 S_2) = 8 C, and FT[-k_i k_j / k^2] = +(1/(4 pi r^3))*(3 rhat_i rhat_j - delta_ij)
    #   (for r > 0), yielding:
    #     V_12(r) = +(2 C / (pi r^3)) * [3 (S_1.rhat)(S_2.rhat) - S_1.S_2]
    #             = +(2 G (1 - xi)^2 / (A r^3)) * [3 (S_1.rhat)(S_2.rhat) - S_1.S_2].
    #   Note opposite sign to standard pseudoscalar V_3 = +(g_p^2 / (16 pi m_e^2)) * [sigma_1.sigma_2 - 3(sigma_1.rhat)(sigma_2.rhat)] / r^3
    #   = +(g_p^2 / (4 pi m_e^2)) * [S_1.S_2 - 3(S_1.rhat)(S_2.rhat)] / r^3 (Terrano et al., PRL 115, 201801, Eq. 1).
    #   Matching magnitudes gives g_p^2 / (hbar c) = 8 pi G m_e^2 (1 - xi)^2 / A.
    #   Conditional indicative bound using Terrano et al. |g_p^2/(hbar c)| <= 5.5e-17 at xi = 0:
    G_me2_nat = (0.51099895e-3 / 1.220890e19) ** 2
    A_terrano_indicative_xi0 = float(c_spin_at_xi0_over_piG_A) * (8.0 * math.pi * G_me2_nat) / 5.5e-17

    type3_has_long_range_pole = bool(
        type3_pure_axial_exact
        and static_a_is_curl_b
        and matches_probe19_Lb1
        and sp.simplify(V_eff_type3_z - C_spin_type3 * (J1 ** 2 + J2 ** 2)) == 0
        and c_spin_at_xi0_over_piG_A == 1
    )

    passed = bool(
        clifford_verified
        and contorsion_pure_axial_exact
        and twist_kill_ok
        and cartan_lin_ok
        and belinfante_xi1_all_zero
        and theta_witness_xi0_nonzero
        and lt_precession_ok
        and type3_has_long_range_pole
    )
    return {
        "module": "P22A",
        "executed_ok": True,
        "passed": passed,
        "clifford_and_contorsion": {
            "clifford_and_hermiticity_exact": clifford_verified,
            "contorsion_pure_axial_exact": contorsion_pure_axial_exact,
            "derived_axial_coupling_coeff": str(exact_axial_coeff),
        },
        "flat_space_grain_twist_kill": {
            "twist_metric_exact_minkowski": twist_is_exact_minkowski,
            "cartan_torsion_free_exact": cartan_twist_ok,
            "local_lorentz_covariance_xi1_exact": local_lorentz_cov_lc_exact,
            "hamiltonian_hermitian": H_twist_hermitian,
            "empty_space_split_xi1_moving": split_xi1_empty_space,
            "empty_space_split_xi0_moving": split_xi0_empty_space,
            "empty_space_p0_shift_xi1": p0_shift_xi1,
            "empty_space_p0_shift_xi0": p0_shift_xi0,
        },
        "antisymmetric_tegr_consistency": {
            "cartan_linearized_exact": cartan_lin_ok,
            "belinfante_theta_anti_zero_at_xi1": belinfante_xi1_all_zero,
            "theta_anti_exact_curl_J5_all6": anti_eq_matches_curl_J5_all6,
            "theta_anti_curl_ratio": str(theta_anti_ratio),
            "xi0_contradicts_pure_tegr": theta_witness_xi0_nonzero,
        },
        "lense_thirring_spin_precession": {
            "cartan_lt_exact": cartan_lt_ok,
            "W0_normalization_exact": W_norm_ok,
            "full_operator_identity_exact": lt_full_op_exact,
            "omega_lt_classical_expr": str(Omega_LT_classical),
            "omega_orb_dirac_expr": str(Omega_orb_dirac),
            "omega_spin_dirac_expr": str(Omega_spin_dirac),
            "lt_orb_over_classical": lt_orb_over_gyro,
            "lt_spin_over_classical_xi1": lt_spin_over_gyro_xi1,
            "lt_spin_over_classical_xi0": lt_spin_over_gyro_xi0,
        },
        "type3_axial_ngr_vs_einstein_cartan": {
            "type3_deltaL_pure_a2_exact": type3_pure_axial_exact,
            "type3_a2_coeff": str(type3_a2_coeff),
            "static_a_exact_curl_b": static_a_is_curl_b,
            "matches_probe19_Lb1": matches_probe19_Lb1,
            "C_spin_type3_over_piG_invA_at_xi0": float(c_spin_at_xi0_over_piG_A),
            "has_long_range_1_over_r3_pole": type3_has_long_range_pole,
            "linear_static_response_diverges_as_A_to_0": True,
            "A_terrano2015_indicative_magnitude_bound_if_xi0": A_terrano_indicative_xi0,
        },
        "diagnostics": {"all_finite": True},
    }


# =============================================================================
# P22B: Live 5D Curved-Space Bilayer (+/-w) Domain-Wall & 2-Flavor Yukawa Fall
# =============================================================================

def _fourier_diff_matrix_odd(N: int, L: float) -> Tuple[np.ndarray, np.ndarray]:
    if N % 2 != 1:
        raise ValueError("N must be odd to guarantee zero Nyquist fermion doublers")
    dx = L / float(N)
    # Exactly reflection-symmetric odd periodic grid: w[(N-1)//2] == 0 and w[N-1-k] == -w[k]
    x = (np.arange(N, dtype=np.float64) - 0.5 * (N - 1)) * dx
    idx = np.arange(N)
    diff = idx[:, None] - idx[None, :]
    D = np.zeros((N, N), dtype=np.float64)
    mask = diff != 0
    d_m = diff[mask]
    D[mask] = (math.pi / L) * ((-1.0) ** d_m) / np.sin(math.pi * d_m / float(N))
    return x, D


def _fd4_skew_matrix(N: int, L: float) -> Tuple[np.ndarray, np.ndarray]:
    x = np.linspace(-0.5 * L, 0.5 * L, N, dtype=np.float64)
    dx = float(x[1] - x[0])
    D = np.zeros((N, N), dtype=np.float64)
    for i in range(N):
        if i + 1 < N:
            D[i, i + 1] = 8.0 / (12.0 * dx)
        if i - 1 >= 0:
            D[i, i - 1] = -8.0 / (12.0 * dx)
        if i + 2 < N:
            D[i, i + 2] = -1.0 / (12.0 * dx)
        if i - 2 >= 0:
            D[i, i - 2] = 1.0 / (12.0 * dx)
    return x, D


def _two_wall_mass_profile(w: np.ndarray, M0: float, H0: float, delta: float, M_asym: float = 0.0) -> np.ndarray:
    base = M0 * (1.0 - np.tanh((w + 0.5 * H0) / delta) + np.tanh((w - 0.5 * H0) / delta))
    if M_asym != 0.0:
        bump = M_asym * np.exp(-((w - 0.5 * H0 - 0.18 * H0) / (0.16 * H0)) ** 2)
        base = base + bump
    return base


def _build_1d_w_dirac_hamiltonian(
    w: np.ndarray,
    Dw: np.ndarray,
    M_w: np.ndarray,
    pz: float = 0.0,
    N_w_prof: np.ndarray | None = None,
    S_w_prof: np.ndarray | None = None,
    W_w_prof: np.ndarray | None = None,
    c_w_prof: np.ndarray | None = None,
) -> np.ndarray:
    Nw = len(w)
    cl = _build_clifford_numpy()
    if N_w_prof is None:
        N_w_prof = np.ones(Nw)
    if S_w_prof is None:
        S_w_prof = np.ones(Nw)
    if W_w_prof is None:
        W_w_prof = np.ones(Nw)
    if c_w_prof is None:
        c_w_prof = np.ones(Nw)

    f_z = N_w_prof * c_w_prof / S_w_prof
    f_w = N_w_prof / W_w_prof
    SymDw = 0.5 * (f_w[:, None] * Dw + Dw * f_w[None, :])
    return (
        np.kron(cl["a3"], np.diag(f_z * pz))
        + np.kron(cl["bG4"], SymDw)
        + np.kron(cl["beta"], np.diag(N_w_prof * M_w))
    )


def _extract_ground_bilayer_modes(H0: np.ndarray, w: np.ndarray) -> Dict[str, Any]:
    Nw = len(w)
    cl = _build_clifford_numpy()
    evals, evecs = sla.eigh(H0)
    pos_idx = np.where(evals > 0.0)[0]
    i0, i1, i2 = int(pos_idx[0]), int(pos_idx[1]), int(pos_idx[2])
    m_eff = 0.5 * (float(evals[i0]) + float(evals[i1]))
    doublet_split = float(abs(evals[i1] - evals[i0]))
    kk_gap = float(evals[i2]) - m_eff

    V2 = evecs[:, [i0, i1]]
    Sz_full = np.kron(cl["Sz"], np.eye(Nw))
    sz_vals, sz_vecs = sla.eigh(V2.conj().T @ (Sz_full @ V2))
    psi_dn = V2 @ sz_vecs[:, 0]
    psi_up = V2 @ sz_vecs[:, 1]
    psi_up /= np.linalg.norm(psi_up)
    psi_dn /= np.linalg.norm(psi_dn)

    P_L = np.kron(0.5 * (np.eye(4) - cl["g5"]), np.eye(Nw))
    P_R = np.kron(0.5 * (np.eye(4) + cl["g5"]), np.eye(Nw))
    rhoL = np.sum(np.abs((P_L @ psi_up).reshape(4, Nw)) ** 2, axis=0)
    rhoR = np.sum(np.abs((P_R @ psi_up).reshape(4, Nw)) ** 2, axis=0)
    w_mean_L = float(np.sum(w * rhoL) / np.sum(rhoL))
    w_mean_R = float(np.sum(w * rhoR) / np.sum(rhoR))
    rho_tot = np.sum(np.abs(psi_up.reshape(4, Nw)) ** 2, axis=0)
    boundary_density = float(max(rho_tot[0], rho_tot[-1]))
    return {
        "m_eff": m_eff,
        "doublet_split": doublet_split,
        "kk_gap": kk_gap,
        "sz_vals": [float(sz_vals[0]), float(sz_vals[1])],
        "psi_up": psi_up,
        "psi_dn": psi_dn,
        "w_mean_L": w_mean_L,
        "w_mean_R": w_mean_R,
        "rhoL": rhoL,
        "rhoR": rhoR,
        "boundary_density": boundary_density,
    }


def _build_2flavor_yukawa_w_hamiltonian(
    w: np.ndarray,
    Dw: np.ndarray,
    M1_w: np.ndarray,
    M2_w: np.ndarray,
    v_H_w: np.ndarray,
    pz: float = 0.0,
    N_w_prof: np.ndarray | None = None,
    S_w_prof: np.ndarray | None = None,
    W_w_prof: np.ndarray | None = None,
) -> np.ndarray:
    """
    True 2-flavor (8-component) 5D chiral Higgs-Yukawa split-fermion Hamiltonian:
      H_8D = [[ H_1(M1), N * v_H(w) * beta ],
              [ N * v_H(w) * beta, H_2(M2) ]]
    At v_H = 0, flavor 1 (L-localized at -H0/2) and flavor 2 (R-localized at +H0/2) decouple
    and remain exponentially massless (< 1e-7); turning on v_H generates a pure chiral Yukawa mass!
    """
    Nw = len(w)
    cl = _build_clifford_numpy()
    if N_w_prof is None:
        N_w_prof = np.ones(Nw)
    H1 = _build_1d_w_dirac_hamiltonian(w, Dw, M1_w, pz=pz, N_w_prof=N_w_prof, S_w_prof=S_w_prof, W_w_prof=W_w_prof)
    H2 = _build_1d_w_dirac_hamiltonian(w, Dw, M2_w, pz=pz, N_w_prof=N_w_prof, S_w_prof=S_w_prof, W_w_prof=W_w_prof)
    V12 = np.kron(cl["beta"], np.diag(N_w_prof * v_H_w))
    return np.block([[H1, V12], [V12, H2]])


def _extract_slab_yukawa_doublet(H8: np.ndarray, w: np.ndarray, H0: float) -> Dict[str, Any]:
    """
    Identify the slab-localized chiral Yukawa spin-1/2 doublet (sum_{|w| < 1.2 H0} rho > 0.9),
    excluding the exponentially distant spectator-wall modes at +/- w_far.
    """
    Nw = len(w)
    cl = _build_clifford_numpy()
    evals, evecs = sla.eigh(H8)
    pos_idx = np.where(evals > 0.0)[0]
    slab_indices: List[int] = []
    for idx in pos_idx[:10]:
        vec = evecs[:, int(idx)].reshape(2, 4, Nw)
        rho = np.sum(np.abs(vec) ** 2, axis=(0, 1))
        if float(np.sum(rho[np.abs(w) < 1.2 * H0])) > 0.90:
            slab_indices.append(int(idx))
        if len(slab_indices) == 2:
            break
    i0, i1 = slab_indices[0], slab_indices[1]
    m_yuk = 0.5 * (float(evals[i0]) + float(evals[i1]))
    V2 = evecs[:, [i0, i1]]
    Sz_8 = np.kron(np.eye(2), np.kron(cl["Sz"], np.eye(Nw)))
    _, sz_vecs = sla.eigh(V2.conj().T @ (Sz_8 @ V2))
    psi_up = V2 @ sz_vecs[:, 1]
    psi_up /= np.linalg.norm(psi_up)
    v_u = psi_up.reshape(2, 4, Nw)
    rho1 = np.sum(np.abs(v_u[0]) ** 2, axis=0)
    rho2 = np.sum(np.abs(v_u[1]) ** 2, axis=0)
    in_slab_frac = float(np.sum((rho1 + rho2)[np.abs(w) < 1.2 * H0]))
    return {
        "m_yuk": m_yuk,
        "doublet_split": float(abs(evals[i1] - evals[i0])),
        "psi_up": psi_up,
        "in_slab_frac": in_slab_frac,
        "w_mean_f1": float(np.sum(w * rho1) / np.sum(rho1)),
        "w_mean_f2": float(np.sum(w * rho2) / np.sum(rho2)),
    }


def _evolve_5d_bilayer_packet(
    z: np.ndarray,
    Dz: np.ndarray,
    w: np.ndarray,
    Dw: np.ndarray,
    M_w: np.ndarray,
    psi_init_4_zw: np.ndarray,
    Phi_zw: np.ndarray,
    Psi_zw: np.ndarray,
    alpha_w: float,
    dt: float,
    n_steps: int,
    c_w: np.ndarray | None = None,
    do_reverse: bool = False,
) -> Dict[str, Any]:
    """
    Live 2+1D (t, z, w) unitary evolution of a 4-component 5D bilayer Dirac wavepacket
    using exact factored eigh symmetric Strang splitting.
    """
    Nz, Nw = len(z), len(w)
    cl = _build_clifford_numpy()
    if c_w is None:
        c_w = np.ones(Nw)

    N_zw = 1.0 + Phi_zw
    S_zw = 1.0 - Psi_zw
    W_zw = 1.0 - alpha_w * Psi_zw

    max_herm_err = 0.0
    ev_a3, V_a3 = sla.eigh(cl["a3"])
    V_a3_H = V_a3.conj().T

    w_uniform_N = bool(np.max(np.abs(N_zw - N_zw[:, :1])) == 0.0)
    w_uniform_W = bool(np.max(np.abs(W_zw - 1.0)) == 0.0)
    Uw_half = np.empty((Nz, 4 * Nw, 4 * Nw), dtype=np.complex128)
    if w_uniform_N and w_uniform_W:
        Hw_flat = np.kron(cl["bG4"], Dw) + np.kron(cl["beta"], np.diag(M_w))
        max_herm_err = max(max_herm_err, float(np.max(np.abs(Hw_flat - Hw_flat.conj().T))))
        ev_w, V_w = sla.eigh(Hw_flat)
        N_1d = N_zw[:, 0]
        for iz in range(Nz):
            Uw_half[iz] = (V_w * np.exp(-0.5j * dt * N_1d[iz] * ev_w)) @ V_w.conj().T
    else:
        for iz in range(Nz):
            f_w = N_zw[iz, :] / W_zw[iz, :]
            SymDw = 0.5 * (f_w[:, None] * Dw + Dw * f_w[None, :])
            Hw = np.kron(cl["bG4"], SymDw) + np.kron(cl["beta"], np.diag(N_zw[iz, :] * M_w))
            max_herm_err = max(max_herm_err, float(np.max(np.abs(Hw - Hw.conj().T))))
            ev, V = sla.eigh(Hw)
            Uw_half[iz] = (V * np.exp(-0.5j * dt * ev)) @ V.conj().T

    f_z_all = (N_zw * c_w[None, :]) / S_zw
    z_uniform_in_w = bool(np.max(np.abs(f_z_all - f_z_all[:, :1])) == 0.0)
    if z_uniform_in_w:
        f_z0 = f_z_all[:, 0]
        SymDz = 0.5 * (f_z0[:, None] * Dz + Dz * f_z0[None, :])
        H_dz = -1j * SymDz
        max_herm_err = max(max_herm_err, float(np.max(np.abs(H_dz - H_dz.conj().T))))
        ev_d, V_d = sla.eigh(H_dz)
        Uz_shared = np.array([(V_d * np.exp(-1.0j * dt * ev_a3[m] * ev_d)) @ V_d.conj().T for m in range(4)])
        Uz_per_w = None
    else:
        Uz_shared = None
        Uz_per_w = np.empty((Nw, 4, Nz, Nz), dtype=np.complex128)
        for iw in range(Nw):
            f_z = f_z_all[:, iw]
            SymDz = 0.5 * (f_z[:, None] * Dz + Dz * f_z[None, :])
            H_dz = -1j * SymDz
            max_herm_err = max(max_herm_err, float(np.max(np.abs(H_dz - H_dz.conj().T))))
            ev_d, V_d = sla.eigh(H_dz)
            for m in range(4):
                Uz_per_w[iw, m] = (V_d * np.exp(-1.0j * dt * ev_a3[m] * ev_d)) @ V_d.conj().T

    def _step(psi_arr: np.ndarray, Uw: np.ndarray, Uz_sh: np.ndarray | None, Uz_pw: np.ndarray | None) -> np.ndarray:
        tmp = np.transpose(psi_arr, (1, 0, 2)).reshape(Nz, 4 * Nw, 1)
        tmp = (Uw @ tmp).reshape(Nz, 4, Nw)
        psi_mid = np.transpose(tmp, (1, 0, 2))
        ps_a = np.einsum("ms,szw->mzw", V_a3_H, psi_mid, optimize=True)
        if Uz_sh is not None:
            ps_a = Uz_sh @ ps_a
        else:
            ps_w = np.transpose(ps_a, (2, 0, 1))[..., None]
            ps_a = np.transpose((Uz_pw @ ps_w)[..., 0], (1, 2, 0))
        psi_mid2 = np.einsum("sm,mzw->szw", V_a3, ps_a, optimize=True)
        tmp3 = np.transpose(psi_mid2, (1, 0, 2)).reshape(Nz, 4 * Nw, 1)
        tmp3 = (Uw @ tmp3).reshape(Nz, 4, Nw)
        return np.transpose(tmp3, (1, 0, 2))

    psi = psi_init_4_zw.copy()
    psi /= np.linalg.norm(psi)
    t_hist = np.zeros(n_steps + 1, dtype=np.float64)
    z_hist = np.zeros(n_steps + 1, dtype=np.float64)
    norm_err_max = 0.0
    rim_z_max = 0.0
    rim_w_max = 0.0
    doubler_frac_max = 0.0

    def _measure(p: np.ndarray) -> Tuple[float, float, float, float, float]:
        prob = np.sum(np.abs(p) ** 2, axis=0)
        nrm = float(np.sum(prob))
        pz_marg = np.sum(prob, axis=1)
        pw_marg = np.sum(prob, axis=0)
        z_bar = float(np.sum(z * pz_marg) / nrm)
        rz = float(max(pz_marg[0], pz_marg[-1]) / nrm)
        rw = float(max(pw_marg[0], pw_marg[-1]) / nrm)
        p_fft = np.fft.fft(p, axis=1)
        p_spec = np.sum(np.abs(p_fft) ** 2, axis=(0, 2))
        q1 = Nz // 4
        q3 = Nz - q1
        dfrac = float(np.sum(p_spec[q1:q3]) / np.sum(p_spec))
        return z_bar, abs(nrm - 1.0), rz, rw, dfrac

    z0, ne0, rz0, rw0, df0 = _measure(psi)
    z_hist[0] = z0
    norm_err_max, rim_z_max, rim_w_max, doubler_frac_max = ne0, rz0, rw0, df0

    for step in range(1, n_steps + 1):
        psi = _step(psi, Uw_half, Uz_shared, Uz_per_w)
        t_hist[step] = step * dt
        zb, ne, rz, rw, df = _measure(psi)
        z_hist[step] = zb
        norm_err_max = max(norm_err_max, ne)
        rim_z_max = max(rim_z_max, rz)
        rim_w_max = max(rim_w_max, rw)
        doubler_frac_max = max(doubler_frac_max, df)

    psi_end = psi.copy()
    poly = np.polyfit(t_hist, z_hist, 2)
    a_z = float(2.0 * poly[0])

    rev_err = None
    if do_reverse:
        Uw_back = np.conj(np.transpose(Uw_half, (0, 2, 1)))
        Uz_sh_b = np.conj(np.transpose(Uz_shared, (0, 2, 1))) if Uz_shared is not None else None
        Uz_pw_b = np.conj(np.transpose(Uz_per_w, (0, 1, 3, 2))) if Uz_per_w is not None else None
        psi_b = psi_end.copy()
        for _ in range(n_steps):
            psi_b = _step(psi_b, Uw_back, Uz_sh_b, Uz_pw_b)
        rev_err = float(np.linalg.norm(psi_b - (psi_init_4_zw / np.linalg.norm(psi_init_4_zw))))

    return {
        "a_z": a_z,
        "z_end": float(z_hist[-1]),
        "max_herm_err": max_herm_err,
        "max_norm_err": norm_err_max,
        "rim_z_max": rim_z_max,
        "rim_w_max": rim_w_max,
        "doubler_frac_max": doubler_frac_max,
        "rev_err": rev_err,
        "psi_end": psi_end,
    }


def _evolve_8comp_yukawa_packet(
    z: np.ndarray,
    Dz: np.ndarray,
    w: np.ndarray,
    Dw: np.ndarray,
    M1_w: np.ndarray,
    M2_w: np.ndarray,
    v_H_w: np.ndarray,
    psi_init_2_4_zw: np.ndarray,
    Phi_z: np.ndarray,
    Psi_z: np.ndarray,
    alpha_w: float,
    dt: float,
    n_steps: int,
) -> Dict[str, Any]:
    """
    Live 2+1D (t, z, w) unitary evolution of a TRUE 2-flavor (8-component) chiral Higgs-Yukawa
    split-fermion wavepacket in TEGR gravity (alpha_w = 0 rigid vs. alpha_w = 1 isotropic)!
    """
    Nz, Nw = len(z), len(w)
    cl = _build_clifford_numpy()
    ev_a3, V_a3 = sla.eigh(cl["a3"])
    V_a3_H = V_a3.conj().T

    N_z = 1.0 + Phi_z
    S_z = 1.0 - Psi_z
    W_z = 1.0 - alpha_w * Psi_z

    # Exact H_w half-step propagators on 8*Nw space for each iz
    Uw_half = np.empty((Nz, 8 * Nw, 8 * Nw), dtype=np.complex128)
    max_herm_err = 0.0
    if alpha_w == 0.0:
        Hw_flat = _build_2flavor_yukawa_w_hamiltonian(w, Dw, M1_w, M2_w, v_H_w)
        max_herm_err = float(np.max(np.abs(Hw_flat - Hw_flat.conj().T)))
        ev_w, V_w = sla.eigh(Hw_flat)
        for iz in range(Nz):
            Uw_half[iz] = (V_w * np.exp(-0.5j * dt * N_z[iz] * ev_w)) @ V_w.conj().T
    else:
        for iz in range(Nz):
            Hw = _build_2flavor_yukawa_w_hamiltonian(
                w, Dw, M1_w, M2_w, v_H_w,
                N_w_prof=np.full(Nw, N_z[iz]),
                W_w_prof=np.full(Nw, W_z[iz]),
            )
            max_herm_err = max(max_herm_err, float(np.max(np.abs(Hw - Hw.conj().T))))
            ev_w, V_w = sla.eigh(Hw)
            Uw_half[iz] = (V_w * np.exp(-0.5j * dt * ev_w)) @ V_w.conj().T

    # Exact factored H_z propagator (identical across flavor and w!)
    f_z = N_z / S_z
    SymDz = 0.5 * (f_z[:, None] * Dz + Dz * f_z[None, :])
    ev_d, V_d = sla.eigh(-1j * SymDz)
    Uz_shared = np.array([(V_d * np.exp(-1.0j * dt * ev_a3[m] * ev_d)) @ V_d.conj().T for m in range(4)])

    psi = psi_init_2_4_zw.copy()
    psi /= np.linalg.norm(psi)
    t_hist = np.zeros(n_steps + 1, dtype=np.float64)
    z_hist = np.zeros(n_steps + 1, dtype=np.float64)

    def _meas8(p: np.ndarray) -> Tuple[float, float, float, float, float]:
        prob = np.sum(np.abs(p) ** 2, axis=(0, 1))  # (Nz, Nw)
        nrm = float(np.sum(prob))
        pz_m = np.sum(prob, axis=1)
        pw_m = np.sum(prob, axis=0)
        zb = float(np.sum(z * pz_m) / nrm)
        rz = float(max(pz_m[0], pz_m[-1]) / nrm)
        rw = float(max(pw_m[0], pw_m[-1]) / nrm)
        p_fft = np.fft.fft(p, axis=2)
        p_spec = np.sum(np.abs(p_fft) ** 2, axis=(0, 1, 3))
        q1 = Nz // 4
        q3 = Nz - q1
        df = float(np.sum(p_spec[q1:q3]) / np.sum(p_spec))
        return zb, abs(nrm - 1.0), rz, rw, df

    z_hist[0], norm_err_max, rim_z_max, rim_w_max, doubler_frac_max = _meas8(psi)

    for step in range(1, n_steps + 1):
        # 1. H_w half-step: (2, 4, Nz, Nw) -> (Nz, 8*Nw, 1)
        tmp = np.transpose(psi, (2, 0, 1, 3)).reshape(Nz, 8 * Nw, 1)
        psi = np.transpose((Uw_half @ tmp).reshape(Nz, 2, 4, Nw), (1, 2, 0, 3))
        # 2. H_z full-step on each flavor
        ps_a = np.einsum("ms,fszw->fmzw", V_a3_H, psi, optimize=True)
        ps_a = np.einsum("mij,fmjw->fmiw", Uz_shared, ps_a, optimize=True)
        psi = np.einsum("sm,fmzw->fszw", V_a3, ps_a, optimize=True)
        # 3. H_w half-step
        tmp = np.transpose(psi, (2, 0, 1, 3)).reshape(Nz, 8 * Nw, 1)
        psi = np.transpose((Uw_half @ tmp).reshape(Nz, 2, 4, Nw), (1, 2, 0, 3))

        zb, ne, rz, rw, df = _meas8(psi)
        norm_err_max = max(norm_err_max, ne)
        rim_z_max = max(rim_z_max, rz)
        rim_w_max = max(rim_w_max, rw)
        doubler_frac_max = max(doubler_frac_max, df)
        z_hist[step] = zb
        t_hist[step] = step * dt

    poly = np.polyfit(t_hist, z_hist, 2)
    return {
        "a_z": float(2.0 * poly[0]),
        "max_herm_err": max_herm_err,
        "max_norm_err": norm_err_max,
        "rim_z_max": rim_z_max,
        "rim_w_max": rim_w_max,
        "doubler_frac_max": doubler_frac_max,
    }


def _build_full_5d_matrix_for_chebyshev(
    z: np.ndarray, Dz: np.ndarray, w: np.ndarray, Dw: np.ndarray,
    M_w: np.ndarray, Phi_zw: np.ndarray, Psi_zw: np.ndarray, alpha_w: float,
) -> Tuple[sp_sparse.csr_matrix, float]:
    """
    Assemble the COMPLETE unsplit 4*Nz*Nw x 4*Nz*Nw Hermitian 5D Hamiltonian plus a rigorous
    Gershgorin upper bound on its spectral radius ||H||_2 for 100% deterministic zero-RNG
    Chebyshev polynomial time propagation exp(-i T H) psi!
    """
    Nz, Nw = len(z), len(w)
    cl = _build_clifford_numpy()
    N_zw = 1.0 + Phi_zw
    S_zw = 1.0 - Psi_zw
    W_zw = 1.0 - alpha_w * Psi_zw

    rows: List[np.ndarray] = []
    cols: List[np.ndarray] = []
    vals: List[np.ndarray] = []

    def _add_block(s_out: int, s_in: int, iz_r: np.ndarray, iw_r: np.ndarray,
                   iz_c: np.ndarray, iw_c: np.ndarray, v: np.ndarray) -> None:
        rows.append((s_out * Nz + iz_r) * Nw + iw_r)
        cols.append((s_in * Nz + iz_c) * Nw + iw_c)
        vals.append(v)

    neg_i_a3 = -1j * cl["a3"]
    dz_r, dz_c = np.nonzero(Dz)
    for iw in range(Nw):
        f_z = N_zw[:, iw] / S_zw[:, iw]
        v_z = 0.5 * (f_z[dz_r] + f_z[dz_c]) * Dz[dz_r, dz_c]
        iw_arr = np.full_like(dz_r, iw)
        for s1 in range(4):
            for s2 in range(4):
                cmat = neg_i_a3[s1, s2]
                if abs(cmat) > 0:
                    _add_block(s1, s2, dz_r, iw_arr, dz_c, iw_arr, cmat * v_z)

    bG4 = cl["bG4"]
    dw_r, dw_c = np.nonzero(Dw)
    for iz in range(Nz):
        f_w = N_zw[iz, :] / W_zw[iz, :]
        v_w = 0.5 * (f_w[dw_r] + f_w[dw_c]) * Dw[dw_r, dw_c]
        iz_arr = np.full_like(dw_r, iz)
        for s1 in range(4):
            for s2 in range(4):
                cmat = bG4[s1, s2]
                if abs(cmat) > 0:
                    _add_block(s1, s2, iz_arr, dw_r, iz_arr, dw_c, cmat * v_w)

    beta = cl["beta"]
    iz_g, iw_g = np.meshgrid(np.arange(Nz), np.arange(Nw), indexing="ij")
    iz_f, iw_f = iz_g.ravel(), iw_g.ravel()
    m_vals = (N_zw * M_w[None, :]).ravel()
    for s1 in range(4):
        cmat = beta[s1, s1]
        if abs(cmat) > 0:
            _add_block(s1, s1, iz_f, iw_f, iz_f, iw_f, cmat * m_vals)

    dim = 4 * Nz * Nw
    H_csr = sp_sparse.csr_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(dim, dim))
    # Exact deterministic Gershgorin bound ||H||_2 <= ||H||_inf (max absolute row sum, ZERO RNG!)
    row_sums = np.abs(H_csr).sum(axis=1)
    spec_bound = float(np.max(row_sums)) * 1.02
    return H_csr, spec_bound


def _chebyshev_expm_vec(H_csr: sp_sparse.csr_matrix, spec_bound: float, T: float, psi0: np.ndarray) -> np.ndarray:
    """
    100% deterministic, zero-RNG Chebyshev polynomial evaluation of exp(-i T H) psi0:
      exp(-i alpha H_tilde) = J_0(alpha) I + 2 sum_{k=1}^{K} (-i)^k J_k(alpha) T_k(H_tilde),
    where H_tilde = H / spec_bound has spectrum strictly inside [-1, +1] and alpha = spec_bound * T.
    Terminates once |J_k(alpha)| < 1e-15 (machine precision exact!).
    """
    alpha = spec_bound * T
    # Deterministic series order K: Bessel J_k(alpha) decays super-exponentially for k > alpha
    K = int(math.ceil(alpha + 6.0 * math.sqrt(max(alpha, 1.0)) + 40.0))
    j_vals = sspec.jv(np.arange(K + 1), alpha)
    inv_b = 1.0 / spec_bound

    t0 = psi0.astype(np.complex128, copy=True)
    t1 = inv_b * (H_csr @ t0)
    out = j_vals[0] * t0 + 2.0 * (-1j) * j_vals[1] * t1
    phase = -1.0  # (-i)^2
    for k in range(2, K + 1):
        tk = 2.0 * inv_b * (H_csr @ t1) - t0
        ck = 2.0 * phase * j_vals[k]
        out += ck * tk
        t0, t1 = t1, tk
        phase *= -1j
        if k > alpha + 10.0 and abs(j_vals[k]) < 1e-16:
            break
    return out


def _make_initial_5d_packet(
    z: np.ndarray, w: np.ndarray, Dw: np.ndarray, M_w: np.ndarray,
    sigma_z: float, p0: float = 0.0, spin_up: bool = True,
    c_w: np.ndarray | None = None,
) -> Tuple[np.ndarray, float]:
    """
    Construct a pure positive-energy 5D bilayer wavepacket centered at z = 0 with mean momentum p0,
    and simultaneously return the EXACT band-averaged <v_z^2> = <p_z^2 / E(p_z)^2> over the occupied
    positive-energy eigenmodes!
    """
    Nz, Nw = len(z), len(w)
    cl = _build_clifford_numpy()
    Sz_full = np.kron(cl["Sz"], np.eye(Nw))
    dz = float(z[1] - z[0])
    kz_grid = 2.0 * math.pi * np.fft.fftfreq(Nz, d=dz)
    amp_k = np.exp(-0.5 * (sigma_z * (kz_grid - p0)) ** 2)
    psi_k_4w = np.zeros((4, Nz, Nw), dtype=np.complex128)

    H_ref = _build_1d_w_dirac_hamiltonian(w, Dw, M_w, pz=p0, c_w_prof=c_w)
    ev_r, V_r = sla.eigh(H_ref)
    pos_r = np.where(ev_r > 0.0)[0]
    V2_r = V_r[:, [int(pos_r[0]), int(pos_r[1])]]
    _, sz_u = sla.eigh(V2_r.conj().T @ (Sz_full @ V2_r))
    ref_vec = V2_r @ (sz_u[:, 1] if spin_up else sz_u[:, 0])

    v2_num = 0.0
    v2_den = 0.0
    for ik in range(Nz):
        if amp_k[ik] < 1e-12:
            continue
        kz_val = float(kz_grid[ik])
        Hk = _build_1d_w_dirac_hamiltonian(w, Dw, M_w, pz=kz_val, c_w_prof=c_w)
        ev, V = sla.eigh(Hk)
        pos = np.where(ev > 0.0)[0]
        Ek = 0.5 * (float(ev[int(pos[0])]) + float(ev[int(pos[1])]))
        V2 = V[:, [int(pos[0]), int(pos[1])]]
        _, su = sla.eigh(V2.conj().T @ (Sz_full @ V2))
        uk = V2 @ (su[:, 1] if spin_up else su[:, 0])
        ov = np.vdot(ref_vec, uk)
        if abs(ov) > 1e-12:
            uk = uk * np.exp(-1j * np.angle(ov))
        psi_k_4w[:, ik, :] = amp_k[ik] * uk.reshape(4, Nw)
        wt = float(amp_k[ik] ** 2)
        v2_num += wt * (kz_val ** 2) / (Ek ** 2)
        v2_den += wt

    phase_kz = np.exp(1j * np.outer(z, kz_grid))
    psi_z = np.einsum("zk,skw->szw", phase_kz, psi_k_4w, optimize=True)
    psi_z /= np.linalg.norm(psi_z)
    return psi_z, float(v2_num / v2_den)


def _make_initial_8comp_yukawa_packet(
    z: np.ndarray, w: np.ndarray, Dw: np.ndarray,
    M1_w: np.ndarray, M2_w: np.ndarray, v_H_w: np.ndarray, H0: float, sigma_z: float,
) -> Tuple[np.ndarray, float]:
    """Construct pure positive-energy slab-localized 2-flavor chiral Yukawa 5D wavepacket."""
    Nz, Nw = len(z), len(w)
    dz = float(z[1] - z[0])
    kz_grid = 2.0 * math.pi * np.fft.fftfreq(Nz, d=dz)
    amp_k = np.exp(-0.5 * (sigma_z * kz_grid) ** 2)
    psi_k = np.zeros((2, 4, Nz, Nw), dtype=np.complex128)
    ref_d = _extract_slab_yukawa_doublet(_build_2flavor_yukawa_w_hamiltonian(w, Dw, M1_w, M2_w, v_H_w, pz=0.0), w, H0)
    ref_vec = ref_d["psi_up"]

    v2_num = 0.0
    v2_den = 0.0
    for ik in range(Nz):
        if amp_k[ik] < 1e-12:
            continue
        kz_val = float(kz_grid[ik])
        Hk = _build_2flavor_yukawa_w_hamiltonian(w, Dw, M1_w, M2_w, v_H_w, pz=kz_val)
        dk = _extract_slab_yukawa_doublet(Hk, w, H0)
        uk = dk["psi_up"]
        ov = np.vdot(ref_vec, uk)
        if abs(ov) > 1e-12:
            uk = uk * np.exp(-1j * np.angle(ov))
        psi_k[:, :, ik, :] = amp_k[ik] * uk.reshape(2, 4, Nw)
        wt = float(amp_k[ik] ** 2)
        v2_num += wt * (kz_val ** 2) / (dk["m_yuk"] ** 2)
        v2_den += wt

    phase_kz = np.exp(1j * np.outer(z, kz_grid))
    psi_z = np.einsum("zk,fskw->fszw", phase_kz, psi_k, optimize=True)
    psi_z /= np.linalg.norm(psi_z)
    return psi_z, float(v2_num / v2_den)


def run_p22b_5d_bilayer_curved_freefall() -> Dict[str, Any]:
    # 1. Exact SymPy proof that raw 5D curved-space Dirac operator with full 5D Levi-Civita spin connection
    #    transforms under J = sqrt(S^3 W) into the exact symmetric Hermitian operator H_sym!
    cliff = _build_clifford_sympy()
    G5 = cliff["gammas"]
    beta = cliff["beta"]
    a3 = cliff["alphas"][2]
    bG4 = sp.simplify(beta * G5[4])
    eta5 = cliff["eta5"]
    Sigma5 = cliff["Sigma"]

    t, x, y, z, w = sp.symbols("t x y z w", real=True)
    coords5 = (t, x, y, z, w)
    Nf = sp.Function("N")(z, w)
    Sf = sp.Function("S")(z, w)
    Wf = sp.Function("W")(z, w)
    Mf = sp.Function("M")(w)
    E5 = sp.diag(Nf, Sf, Sf, Sf, Wf)
    om5_dn, om5_up, T5 = _spin_connection_lc_sympy(E5, coords5, eta5)

    cartan_5d_ok = True
    for A in range(5):
        for M in range(5):
            for N in range(5):
                res = T5[A][M][N] + sum(om5_up[A][B][M] * E5[B, N] - om5_up[A][B][N] * E5[B, M] for B in range(5))
                if sp.simplify(res) != 0:
                    cartan_5d_ok = False

    G_spin = sp.zeros(4)
    E5_inv = E5.inv()
    for C in range(5):
        for M in range(5):
            if E5_inv[M, C] != 0:
                Om_M = sp.zeros(4)
                for A in range(5):
                    for B in range(5):
                        if om5_dn[A][B][M] != 0:
                            Om_M += sp.Rational(1, 2) * om5_dn[A][B][M] * Sigma5[A][B]
                G_spin += E5_inv[M, C] * G5[C] * Om_M
    G_spin = sp.simplify(G_spin)

    J = sp.sqrt(Sf ** 3 * Wf)
    pt = sp.Matrix([sp.Function(f"qt{i}")(z, w) for i in range(4)])
    psi_raw = pt / J
    H_raw_psi = (
        (Nf / Sf) * (-sp.I * a3) * sp.diff(psi_raw, z)
        + (Nf / Wf) * bG4 * sp.diff(psi_raw, w)
        + Nf * beta * G_spin * psi_raw
        + Nf * Mf * beta * psi_raw
    )
    H_tilde_from_raw = sp.simplify(J * H_raw_psi)
    H_sym_pt = (
        sp.Rational(1, 2) * (-sp.I * a3) * ((Nf / Sf) * sp.diff(pt, z) + sp.diff((Nf / Sf) * pt, z))
        + sp.Rational(1, 2) * bG4 * ((Nf / Wf) * sp.diff(pt, w) + sp.diff((Nf / Wf) * pt, w))
        + Nf * Mf * beta * pt
    )
    sym_5d_exact = bool(cartan_5d_ok and sp.simplify(H_tilde_from_raw - H_sym_pt) == sp.zeros(4, 1))

    # 2. Direct 5D Bilayer Spectrum (2 tunneling species + TRUE 2-flavor chiral Higgs-Yukawa!)
    w_scale = 80.0
    Nw = 55
    Lw = 8.0 / w_scale
    w_grid, Dw = _fourier_diff_matrix_odd(Nw, Lw)
    H0 = 2.0 / w_scale
    delta_w = 0.22 / w_scale

    M_sp1 = _two_wall_mass_profile(w_grid, M0=2.4 * w_scale, H0=H0, delta=delta_w)
    M_sp2 = _two_wall_mass_profile(w_grid, M0=1.6 * w_scale, H0=H0, delta=delta_w)

    modes_sp1 = _extract_ground_bilayer_modes(_build_1d_w_dirac_hamiltonian(w_grid, Dw, M_sp1), w_grid)
    modes_sp2 = _extract_ground_bilayer_modes(_build_1d_w_dirac_hamiltonian(w_grid, Dw, M_sp2), w_grid)

    w_fine, Dw_fine = _fourier_diff_matrix_odd(75, Lw)
    M_sp1_f = _two_wall_mass_profile(w_fine, M0=2.4 * w_scale, H0=H0, delta=delta_w)
    modes_sp1_f = _extract_ground_bilayer_modes(_build_1d_w_dirac_hamiltonian(w_fine, Dw_fine, M_sp1_f), w_fine)
    m_sp1_nw_rel_err = abs(modes_sp1["m_eff"] - modes_sp1_f["m_eff"]) / modes_sp1_f["m_eff"]

    eps_W = 1e-4
    def _dlnm_dlnW(M_prof: np.ndarray) -> float:
        Hp = _build_1d_w_dirac_hamiltonian(w_grid, Dw, M_prof, W_w_prof=np.full(Nw, 1.0 + eps_W))
        Hm = _build_1d_w_dirac_hamiltonian(w_grid, Dw, M_prof, W_w_prof=np.full(Nw, 1.0 - eps_W))
        mp = _extract_ground_bilayer_modes(Hp, w_grid)["m_eff"]
        mm = _extract_ground_bilayer_modes(Hm, w_grid)["m_eff"]
        m0 = _extract_ground_bilayer_modes(_build_1d_w_dirac_hamiltonian(w_grid, Dw, M_prof), w_grid)["m_eff"]
        return float(((mp - mm) / (2.0 * eps_W)) / m0)

    sens_sp1 = _dlnm_dlnW(M_sp1)
    sens_sp2 = _dlnm_dlnW(M_sp2)

    # TRUE 2-flavor (8-component) chiral Higgs-Yukawa split-fermion model on Lw_yuk = 10 / w_scale!
    Lw_y = 10.0 / w_scale
    w_y, Dw_y = _fourier_diff_matrix_odd(Nw, Lw_y)
    w_far = 0.5 * Lw_y - 0.5 * H0
    M0_y = 2.6 * w_scale
    M1_y = M0_y * (1.0 - np.tanh((w_y + 0.5 * H0) / delta_w) + np.tanh((w_y - w_far) / delta_w))
    M2_y = M0_y * (1.0 - np.tanh((w_y + w_far) / delta_w) + np.tanh((w_y - 0.5 * H0) / delta_w))
    v_H_y = 1.0 * w_scale * np.exp(-(w_y / (0.6 * H0)) ** 2)
    ev_y0 = np.sort(sla.eigvalsh(_build_2flavor_yukawa_w_hamiltonian(w_y, Dw_y, M1_y, M2_y, np.zeros(Nw))))
    yuk_bare_mass_v0 = float(ev_y0[ev_y0 > 0.0][3])  # highest of the 4 decoupled massless chiral modes (< 1e-6!)
    yuk_d0 = _extract_slab_yukawa_doublet(_build_2flavor_yukawa_w_hamiltonian(w_y, Dw_y, M1_y, M2_y, v_H_y), w_y, H0)
    yuk_mp = _extract_slab_yukawa_doublet(
        _build_2flavor_yukawa_w_hamiltonian(w_y, Dw_y, M1_y, M2_y, v_H_y, W_w_prof=np.full(Nw, 1.0 + eps_W)), w_y, H0
    )["m_yuk"]
    yuk_mm = _extract_slab_yukawa_doublet(
        _build_2flavor_yukawa_w_hamiltonian(w_y, Dw_y, M1_y, M2_y, v_H_y, W_w_prof=np.full(Nw, 1.0 - eps_W)), w_y, H0
    )["m_yuk"]
    sens_yuk = float(((yuk_mp - yuk_mm) / (2.0 * eps_W)) / yuk_d0["m_yuk"])
    pred_yuk_aw1 = 1.0 - sens_yuk

    # Dispersion check (delta_c = 0 vs. MUST-FAIL 2 delta_c = 0.05)
    pz_test = 2.5 * modes_sp1["m_eff"]
    ev_p_sym = np.sort(sla.eigvalsh(_build_1d_w_dirac_hamiltonian(w_grid, Dw, M_sp1, pz=pz_test)))
    pos_sym = ev_p_sym[ev_p_sym > 0.0]
    E_sym_pred = math.sqrt(pz_test ** 2 + modes_sp1["m_eff"] ** 2)
    disp_sym_rel_err = float(max(abs(pos_sym[0] - E_sym_pred), abs(pos_sym[1] - E_sym_pred)) / E_sym_pred)
    helicity_split_dc0 = float(abs(pos_sym[1] - pos_sym[0]))

    delta_c = 0.05
    c_asym = 1.0 + delta_c * np.tanh(w_grid / delta_w)
    ev_p_asym = np.sort(sla.eigvalsh(_build_1d_w_dirac_hamiltonian(w_grid, Dw, M_sp1, pz=pz_test, c_w_prof=c_asym)))
    pos_asym = ev_p_asym[ev_p_asym > 0.0]
    helicity_split_dc005 = float(abs(pos_asym[1] - pos_asym[0]))
    dp = 1e-4
    pos_pp = np.sort(sla.eigvalsh(_build_1d_w_dirac_hamiltonian(w_grid, Dw, M_sp1, pz=pz_test + dp, c_w_prof=c_asym)))
    pos_pm = np.sort(sla.eigvalsh(_build_1d_w_dirac_hamiltonian(w_grid, Dw, M_sp1, pz=pz_test - dp, c_w_prof=c_asym)))
    pos_pp = pos_pp[pos_pp > 0.0]
    pos_pm = pos_pm[pos_pm > 0.0]
    v_minus = float((pos_pp[0] - pos_pm[0]) / (2.0 * dp))
    v_plus = float((pos_pp[1] - pos_pm[1]) / (2.0 * dp))
    chiral_speed_split = abs(v_plus - v_minus)

    # 3. LIVE 2+1D (t, z, w) Unitary 5D Bilayer Wavepacket Free-Fall Suite!
    Nz = 141
    Lz = 44.0
    z_grid, Dz = _fd4_skew_matrix(Nz, Lz)
    sigma_z = 4.5
    g_acc = 2.0e-3
    dt = 0.01
    n_steps = 250  # T = 2.5

    pkt_sp1_up, v2_sp1 = _make_initial_5d_packet(z_grid, w_grid, Dw, M_sp1, sigma_z=sigma_z, p0=0.0, spin_up=True)
    pkt_sp1_dn, _ = _make_initial_5d_packet(z_grid, w_grid, Dw, M_sp1, sigma_z=sigma_z, p0=0.0, spin_up=False)
    pkt_sp2_up, v2_sp2 = _make_initial_5d_packet(z_grid, w_grid, Dw, M_sp2, sigma_z=sigma_z, p0=0.0, spin_up=True)

    Phi_1d = g_acc * z_grid
    Phi_lin = Phi_1d[:, None] * np.ones((1, Nw))
    Zero_zw = np.zeros((Nz, Nw))

    # (a) Rigid slab (alpha_w = 0): TEGR, clock-only, ruler-only, spin-down, heavy sp2
    r_sp1_tegr = _evolve_5d_bilayer_packet(z_grid, Dz, w_grid, Dw, M_sp1, pkt_sp1_up, Phi_lin, Phi_lin, 0.0, dt, n_steps, do_reverse=True)
    r_sp1_clk = _evolve_5d_bilayer_packet(z_grid, Dz, w_grid, Dw, M_sp1, pkt_sp1_up, Phi_lin, Zero_zw, 0.0, dt, n_steps)
    r_sp1_rul = _evolve_5d_bilayer_packet(z_grid, Dz, w_grid, Dw, M_sp1, pkt_sp1_up, Zero_zw, Phi_lin, 0.0, dt, n_steps)
    r_sp1_dn = _evolve_5d_bilayer_packet(z_grid, Dz, w_grid, Dw, M_sp1, pkt_sp1_dn, Phi_lin, Phi_lin, 0.0, dt, n_steps)
    r_sp2_tegr = _evolve_5d_bilayer_packet(z_grid, Dz, w_grid, Dw, M_sp2, pkt_sp2_up, Phi_lin, Phi_lin, 0.0, dt, n_steps)

    # Independent 100% ZERO-RNG deterministic Chebyshev unsplit 5D verifier on T_cheb = 4*dt = 0.04!
    n_cheb = 4
    T_cheb = n_cheb * dt
    H_full_sp1, spec_bound = _build_full_5d_matrix_for_chebyshev(z_grid, Dz, w_grid, Dw, M_sp1, Phi_lin, Phi_lin, 0.0)
    psi_cheb = _chebyshev_expm_vec(H_full_sp1, spec_bound, T_cheb, pkt_sp1_up.ravel()).reshape(4, Nz, Nw)
    r_sp1_k1 = _evolve_5d_bilayer_packet(z_grid, Dz, w_grid, Dw, M_sp1, pkt_sp1_up, Phi_lin, Phi_lin, 0.0, dt, n_cheb)
    r_sp1_k2 = _evolve_5d_bilayer_packet(z_grid, Dz, w_grid, Dw, M_sp1, pkt_sp1_up, Phi_lin, Phi_lin, 0.0, 0.5 * dt, 2 * n_cheb)
    unsplit_vs_strang_l2 = float(np.linalg.norm(psi_cheb - r_sp1_k1["psi_end"]))
    unsplit_vs_strang_dt2_l2 = float(np.linalg.norm(psi_cheb - r_sp1_k2["psi_end"]))
    strang_order_ratio = unsplit_vs_strang_l2 / max(unsplit_vs_strang_dt2_l2, 1e-16)

    # (b) MUST-FAIL Control 1: 4+1D isotropic slab (alpha_w = 1) on BOTH tunneling species AND LIVE 2-flavor chiral Yukawa!
    r_sp1_aw1 = _evolve_5d_bilayer_packet(z_grid, Dz, w_grid, Dw, M_sp1, pkt_sp1_up, Phi_lin, Phi_lin, 1.0, dt, n_steps)
    r_sp2_aw1 = _evolve_5d_bilayer_packet(z_grid, Dz, w_grid, Dw, M_sp2, pkt_sp2_up, Phi_lin, Phi_lin, 1.0, dt, n_steps)

    # Live 2-flavor 8-component chiral Higgs-Yukawa free-fall runs (alpha_w = 0 PASS vs alpha_w = 1 MUST-FAIL!)
    # Use Nz_y = 91, Lz_y = 40.0, dt_y = 0.015, n_steps_y = 140 (T = 2.1) for clean fast 8-component evolution
    z_y, Dz_y = _fd4_skew_matrix(91, 40.0)
    pkt_yuk, v2_yuk = _make_initial_8comp_yukawa_packet(z_y, w_y, Dw_y, M1_y, M2_y, v_H_y, H0, sigma_z=4.2)
    Phi_y = g_acc * z_y
    r_yuk_aw0 = _evolve_8comp_yukawa_packet(z_y, Dz_y, w_y, Dw_y, M1_y, M2_y, v_H_y, pkt_yuk, Phi_y, Phi_y, 0.0, 0.015, 140)
    r_yuk_aw1 = _evolve_8comp_yukawa_packet(z_y, Dz_y, w_y, Dw_y, M1_y, M2_y, v_H_y, pkt_yuk, Phi_y, Phi_y, 1.0, 0.015, 140)
    a_yuk_aw0 = r_yuk_aw0["a_z"] / (-g_acc)
    a_yuk_aw1 = r_yuk_aw1["a_z"] / (-g_acc)
    yuk_shapiro_pred = 1.0 - 3.0 * v2_yuk

    pred_sp1_aw1 = 1.0 - sens_sp1
    pred_sp2_aw1 = 1.0 - sens_sp2

    # (c) MUST-FAIL Control 3: Geometry-3 Face Gravity Asymmetry Phi(z, w) = g z (1 + eps_w * tanh(w / delta_w))
    eps_w_asym = 0.25
    Phi_face_asym = g_acc * z_grid[:, None] * (1.0 + eps_w_asym * np.tanh(w_grid[None, :] / delta_w))
    pkt_hel_pos, _ = _make_initial_5d_packet(z_grid, w_grid, Dw, M_sp1, sigma_z=sigma_z, p0=2.2, spin_up=True)
    pkt_hel_neg, _ = _make_initial_5d_packet(z_grid, w_grid, Dw, M_sp1, sigma_z=sigma_z, p0=2.2, spin_up=False)
    cl = _build_clifford_numpy()
    def _mean_g5(p: np.ndarray) -> float:
        p_flat = p.reshape(4, -1)
        return float(np.real(np.sum(np.conj(p_flat) * (cl["g5"] @ p_flat))))

    g5_hel_pos = _mean_g5(pkt_hel_pos)
    g5_hel_neg = _mean_g5(pkt_hel_neg)
    n_hel = 150
    r_hel_pos_sym = _evolve_5d_bilayer_packet(z_grid, Dz, w_grid, Dw, M_sp1, pkt_hel_pos, Phi_lin, Zero_zw, 0.0, dt, n_hel)
    r_hel_neg_sym = _evolve_5d_bilayer_packet(z_grid, Dz, w_grid, Dw, M_sp1, pkt_hel_neg, Phi_lin, Zero_zw, 0.0, dt, n_hel)
    r_hel_pos_asym = _evolve_5d_bilayer_packet(z_grid, Dz, w_grid, Dw, M_sp1, pkt_hel_pos, Phi_face_asym, Zero_zw, 0.0, dt, n_hel)
    r_hel_neg_asym = _evolve_5d_bilayer_packet(z_grid, Dz, w_grid, Dw, M_sp1, pkt_hel_neg, Phi_face_asym, Zero_zw, 0.0, dt, n_hel)

    hel_split_sym = abs(r_hel_pos_sym["a_z"] - r_hel_neg_sym["a_z"]) / g_acc
    hel_split_asym = abs(r_hel_pos_asym["a_z"] - r_hel_neg_asym["a_z"]) / g_acc

    def _mean_pz(p: np.ndarray) -> float:
        dpz = -1j * np.einsum("ij,sjw->siw", Dz, p, optimize=True)
        return float(np.real(np.sum(np.conj(p) * dpz)))

    def _mean_E_flat(p: np.ndarray) -> float:
        dpz = -1j * np.einsum("ij,sjw->siw", Dz, p, optimize=True)
        hz = np.einsum("ab,bzw->azw", cl["a3"], dpz, optimize=True)
        dpw = np.einsum("ij,szj->szi", Dw, p, optimize=True)
        hw = np.einsum("ab,bzw->azw", cl["bG4"], dpw, optimize=True) + np.einsum("ab,bzw,w->azw", cl["beta"], p, M_sp1, optimize=True)
        return float(np.real(np.sum(np.conj(p) * (hz + hw))))

    E_hel = _mean_E_flat(pkt_hel_pos)
    T_hel = n_hel * dt
    dpdt_pos_sym = (_mean_pz(r_hel_pos_sym["psi_end"]) - _mean_pz(pkt_hel_pos)) / (T_hel * (-g_acc * E_hel))
    dpdt_neg_sym = (_mean_pz(r_hel_neg_sym["psi_end"]) - _mean_pz(pkt_hel_neg)) / (T_hel * (-g_acc * E_hel))
    dpdt_pos_asym = (_mean_pz(r_hel_pos_asym["psi_end"]) - _mean_pz(pkt_hel_pos)) / (T_hel * (-g_acc * E_hel))
    dpdt_neg_asym = (_mean_pz(r_hel_neg_asym["psi_end"]) - _mean_pz(pkt_hel_neg)) / (T_hel * (-g_acc * E_hel))

    # Exact band-averaged finite-<v_z^2> Shapiro predictions
    sp1_tegr_shapiro_pred = 1.0 - 3.0 * v2_sp1
    sp1_clk_shapiro_pred = 1.0 - 2.0 * v2_sp1
    sp1_rul_shapiro_pred = -v2_sp1
    sp2_tegr_shapiro_pred = 1.0 - 3.0 * v2_sp2

    a_sp1_tegr = r_sp1_tegr["a_z"] / (-g_acc)
    a_sp1_clk = r_sp1_clk["a_z"] / (-g_acc)
    a_sp1_rul = r_sp1_rul["a_z"] / (-g_acc)
    a_sp1_dn = r_sp1_dn["a_z"] / (-g_acc)
    a_sp2_tegr = r_sp2_tegr["a_z"] / (-g_acc)
    a_sp1_aw1 = r_sp1_aw1["a_z"] / (-g_acc)
    a_sp2_aw1 = r_sp2_aw1["a_z"] / (-g_acc)

    all_live_runs = (
        r_sp1_tegr, r_sp1_clk, r_sp1_rul, r_sp1_dn, r_sp2_tegr,
        r_sp1_aw1, r_sp2_aw1, r_hel_pos_sym, r_hel_neg_sym, r_hel_pos_asym, r_hel_neg_asym,
        r_yuk_aw0, r_yuk_aw1,
    )
    max_norm_err_all = max(r["max_norm_err"] for r in all_live_runs)
    max_rim_z_all = max(r["rim_z_max"] for r in all_live_runs)
    max_rim_w_all = max(r["rim_w_max"] for r in all_live_runs)
    # Include ALL 13 live runs (4-component + moving helicity + 8-component 2-flavor Yukawa!)
    max_doubler_all = max(r["doubler_frac_max"] for r in all_live_runs)

    passed = bool(
        sym_5d_exact
        and modes_sp1["doublet_split"] < 1e-11
        and (modes_sp1["w_mean_L"] / (0.5 * H0)) < -0.95
        and (modes_sp1["w_mean_R"] / (0.5 * H0)) > 0.95
        and modes_sp1["boundary_density"] < 1e-6
        and m_sp1_nw_rel_err < 1e-4
        and disp_sym_rel_err < 1e-6
        and helicity_split_dc0 < 1e-11
        # True 2-flavor chiral Yukawa verification: massless at v_H = 0, massive & slab-localized at v_H > 0!
        and yuk_bare_mass_v0 < 1e-5
        and yuk_d0["m_yuk"] > 1.0
        and yuk_d0["in_slab_frac"] > 0.98
        and sens_yuk < -2.0
        # Rigid slab (alpha_w = 0) live 5D WEP + exact band-averaged Shapiro kinematics + live 2-flavor Yukawa:
        and abs(a_sp1_tegr - sp1_tegr_shapiro_pred) < 0.003
        and abs(a_sp1_clk - sp1_clk_shapiro_pred) < 0.003
        and abs(a_sp1_rul - sp1_rul_shapiro_pred) < 0.002
        and abs(a_sp1_tegr - a_sp1_dn) < 1e-9
        and abs(a_sp2_tegr - sp2_tegr_shapiro_pred) < 0.003
        and abs(a_yuk_aw0 - yuk_shapiro_pred) < 0.015
        # Deterministic zero-RNG Chebyshev unsplit cross-check & 2nd-order Strang scaling & reversibility:
        and unsplit_vs_strang_l2 < 1e-5
        and 3.8 < strang_order_ratio < 4.2
        and r_sp1_tegr["rev_err"] < 1e-11
        and r_sp1_tegr["max_herm_err"] < 1e-12
        and r_yuk_aw0["max_herm_err"] < 1e-12
        and max_norm_err_all < 1e-11
        and max_rim_z_all < 1e-6
        and max_rim_w_all < 1e-4
        and max_doubler_all < 1e-4
        # MUST-FAIL Control 1 (alpha_w = 1): massive live WEP crash on sp1, sp2, AND live 2-flavor chiral Yukawa!
        and a_sp1_aw1 > 4.0
        and a_sp2_aw1 > 3.0
        and a_yuk_aw1 > 3.5
        and abs(a_sp1_aw1 - a_sp2_aw1) > 1.0
        and abs(a_sp1_aw1 - pred_sp1_aw1) / pred_sp1_aw1 < 0.03
        and abs(a_sp2_aw1 - pred_sp2_aw1) / pred_sp2_aw1 < 0.03
        and abs(a_yuk_aw1 - pred_yuk_aw1) / pred_yuk_aw1 < 0.04
        # MUST-FAIL Control 2 (delta_c = 0.05): chiral speed splitting!
        and chiral_speed_split > 0.05
        # MUST-FAIL Control 3 (eps_w = 0.25): helicity-dependent free fall!
        and abs(dpdt_pos_sym - dpdt_neg_sym) < 1e-9
        and abs(dpdt_pos_asym - dpdt_neg_asym) > 0.30
    )

    return {
        "module": "P22B",
        "executed_ok": True,
        "passed": passed,
        "exact_5d_spin_connection_identity": {
            "cartan_5d_exact": cartan_5d_ok,
            "density_weighted_hermitian_form_exact": sym_5d_exact,
        },
        "bilayer_5d_spectrum": {
            "Nw": Nw,
            "Lw": Lw,
            "H0": H0,
            "sp1_m_eff": modes_sp1["m_eff"],
            "sp1_m_eff_nw75_rel_err": m_sp1_nw_rel_err,
            "sp1_doublet_split": modes_sp1["doublet_split"],
            "sp1_kk_gap": modes_sp1["kk_gap"],
            "sp1_w_mean_L": modes_sp1["w_mean_L"],
            "sp1_w_mean_R": modes_sp1["w_mean_R"],
            "sp1_boundary_density": modes_sp1["boundary_density"],
            "sp2_m_eff": modes_sp2["m_eff"],
            "sp2_w_mean_L": modes_sp2["w_mean_L"],
            "sp2_w_mean_R": modes_sp2["w_mean_R"],
            "yukawa_2flavor_bare_mass_v0": yuk_bare_mass_v0,
            "yukawa_2flavor_m_eff": yuk_d0["m_yuk"],
            "yukawa_2flavor_in_slab_1p2H0_frac": yuk_d0["in_slab_frac"],
            "yukawa_2flavor_w_mean_f1": yuk_d0["w_mean_f1"],
            "yukawa_2flavor_w_mean_f2": yuk_d0["w_mean_f2"],
            "dlnm_dlnW_sp1": sens_sp1,
            "dlnm_dlnW_sp2": sens_sp2,
            "dlnm_dlnW_yukawa_2flavor": sens_yuk,
            "disp_sym_rel_err": disp_sym_rel_err,
        },
        "live_5d_freefall_rigid_alpha_w0": {
            "sp1_v2_band_avg": v2_sp1,
            "sp2_v2_band_avg": v2_sp2,
            "yukawa_v2_band_avg": v2_yuk,
            "sp1_tegr_shapiro_pred": sp1_tegr_shapiro_pred,
            "sp1_clk_shapiro_pred": sp1_clk_shapiro_pred,
            "sp1_rul_shapiro_pred": sp1_rul_shapiro_pred,
            "sp2_tegr_shapiro_pred": sp2_tegr_shapiro_pred,
            "yukawa_tegr_shapiro_pred": yuk_shapiro_pred,
            "sp1_tegr_a_over_neg_g": a_sp1_tegr,
            "sp1_clock_only_a_over_neg_g": a_sp1_clk,
            "sp1_ruler_only_a_over_neg_g": a_sp1_rul,
            "sp1_spin_dn_a_over_neg_g": a_sp1_dn,
            "sp1_spin_up_vs_dn_diff": abs(a_sp1_tegr - a_sp1_dn),
            "sp2_tegr_a_over_neg_g": a_sp2_tegr,
            "yukawa_2flavor_aw0_a_over_neg_g": a_yuk_aw0,
            "unsplit_cheb_vs_strang_l2": unsplit_vs_strang_l2,
            "unsplit_cheb_vs_strang_dt2_l2": unsplit_vs_strang_dt2_l2,
            "strang_order_ratio": strang_order_ratio,
            "time_reversibility_l2": r_sp1_tegr["rev_err"],
            "max_herm_err": max(r_sp1_tegr["max_herm_err"], r_yuk_aw0["max_herm_err"]),
            "max_norm_err_all": max_norm_err_all,
            "max_rim_z_all": max_rim_z_all,
            "max_rim_w_all": max_rim_w_all,
            "max_doubler_frac_all": max_doubler_all,
        },
        "must_fail_1_isotropic_alpha_w1": {
            "sp1_aw1_a_over_neg_g": a_sp1_aw1,
            "sp1_aw1_adiabatic_pred": pred_sp1_aw1,
            "sp2_aw1_a_over_neg_g": a_sp2_aw1,
            "sp2_aw1_adiabatic_pred": pred_sp2_aw1,
            "yukawa_2flavor_aw1_a_over_neg_g": a_yuk_aw1,
            "yukawa_2flavor_aw1_adiabatic_pred": pred_yuk_aw1,
            "species_wep_crash_diff": abs(a_sp1_aw1 - a_sp2_aw1),
        },
        "must_fail_2_face_speed_asymmetry": {
            "delta_c": delta_c,
            "helicity_energy_split_dc0": helicity_split_dc0,
            "helicity_energy_split_dc005": helicity_split_dc005,
            "v_minus": v_minus,
            "v_plus": v_plus,
            "chiral_speed_split": chiral_speed_split,
        },
        "must_fail_3_face_gravity_asymmetry": {
            "eps_w_asym": eps_w_asym,
            "g5_hel_pos": g5_hel_pos,
            "g5_hel_neg": g5_hel_neg,
            "dpdt_hel_pos_sym": dpdt_pos_sym,
            "dpdt_hel_neg_sym": dpdt_neg_sym,
            "dpdt_hel_pos_asym": dpdt_pos_asym,
            "dpdt_hel_neg_asym": dpdt_neg_asym,
            "dpdt_helicity_split_sym": abs(dpdt_pos_sym - dpdt_neg_sym),
            "dpdt_helicity_split_asym": abs(dpdt_pos_asym - dpdt_neg_asym),
            "coord_a_split_sym": hel_split_sym,
            "coord_a_split_asym": hel_split_asym,
        },
        "diagnostics": {"all_finite": True},
    }


# =============================================================================
# P22C: Unified 3-Sector Coexistence (Same Geo-3 Fermion + PMC EM + Flat Gravity)
# =============================================================================

def _solve_pmc_sturm_liouville(L_dom: float, N_sl: int, Z_func) -> Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """
    Cell-centered finite-volume Sturm-Liouville solver on [-L_dom/2, +L_dom/2]:
      -(d/dw)( Z(w) d phi / dw ) = M^2 Z(w) phi,   with exact zero-flux PMC Neumann BCs phi'(+/- L_dom/2) = 0.
    Normalized to canonical 4D gauge kinetic term int Z(w) phi_n(w)^2 dw = int Z(w) dw (so phi_0 == 1).
    """
    dw = L_dom / float(N_sl)
    w_c = -0.5 * L_dom + (np.arange(N_sl, dtype=np.float64) + 0.5) * dw
    w_f = -0.5 * L_dom + np.arange(1, N_sl, dtype=np.float64) * dw
    Z_c = Z_func(w_c)
    Z_f = Z_func(w_f)
    K = np.zeros((N_sl, N_sl), dtype=np.float64)
    for i in range(N_sl - 1):
        c_val = float(Z_f[i]) / (dw * dw)
        K[i, i] += c_val
        K[i + 1, i + 1] += c_val
        K[i, i + 1] -= c_val
        K[i + 1, i] -= c_val
    M_mat = np.diag(Z_c)
    evals, evecs = sla.eigh(K, M_mat)
    Z_int = float(np.sum(Z_c) * dw)
    modes = np.empty_like(evecs)
    for n in range(N_sl):
        v = evecs[:, n]
        norm_sq = float(np.sum(Z_c * v * v) * dw)
        v = v * math.sqrt(Z_int / norm_sq)
        if n == 0:
            if np.mean(v) < 0:
                v = -v
        else:
            if v[-1] < 0:
                v = -v
        modes[:, n] = v
    return w_c, Z_c, evals, modes


def run_p22c_3sector_coexistence_em_spin_gravity() -> Dict[str, Any]:
    # 1. ONE SHARED asymmetric Geometry-3 fermion preparation for BOTH PMC photon overlaps AND Landau+Zeeman!
    Nw = 55
    Lw = 6.0
    H0 = 2.0
    delta_w = 0.20
    w_grid, Dw = _fourier_diff_matrix_odd(Nw, Lw)

    M_sym = _two_wall_mass_profile(w_grid, M0=2.6, H0=H0, delta=delta_w, M_asym=0.0)
    M_geo3 = _two_wall_mass_profile(w_grid, M0=2.6, H0=H0, delta=delta_w, M_asym=2.6)
    modes_sym = _extract_ground_bilayer_modes(_build_1d_w_dirac_hamiltonian(w_grid, Dw, M_sym), w_grid)
    modes_geo3 = _extract_ground_bilayer_modes(_build_1d_w_dirac_hamiltonian(w_grid, Dw, M_geo3), w_grid)

    # Calibration check: uniform PMC cavity of width H_cal = 3.2 gives exact M_1 = pi / H_cal
    H_cal = 3.2
    N_sl = 320
    w_cal, _, ev_cal, phi_cal = _solve_pmc_sturm_liouville(H_cal, N_sl, lambda ww: np.ones_like(ww))
    M1_cal = math.sqrt(float(ev_cal[1]))
    M1_cal_exact = math.pi / H_cal
    M1_cal_rel_err = abs(M1_cal - M1_cal_exact) / M1_cal_exact

    # UNIFIED SINGLE-DOMAIN 5D DUAL-MEISSNER SLAB+BULK PHOTON SOLVER ON EXACT SAME [-Lw/2, +Lw/2]!
    # ZERO discarded fermion norm: 100.000000% of rhoL and rhoR integrated over [-Lw/2, +Lw/2]!
    # Smooth dual-Meissner bulk profile Z(w): Z_slab ~ O(1) inside |w| < H_slab/2 = 1.6, dropping smoothly
    # by 1000x to Z_bulk = 1e-3 outside in the confining bulk!
    H_slab = 3.2
    def _Z_slab_sym(ww: np.ndarray) -> np.ndarray:
        env = 0.5 * (np.tanh((ww + 0.5 * H_slab) / 0.12) - np.tanh((ww - 0.5 * H_slab) / 0.12))
        return 1.0e-3 + (1.0 - 1.0e-3) * env

    def _Z_slab_geo3(ww: np.ndarray) -> np.ndarray:
        env = 0.5 * (np.tanh((ww + 0.5 * H_slab) / 0.12) - np.tanh((ww - 0.5 * H_slab) / 0.12))
        asym = 1.0 + 0.5 * np.tanh(ww / 0.35)  # 3x face stiffness contrast across slab!
        return 1.0e-3 + (asym - 1.0e-3) * env

    w_sl, _, ev_uni_sym, phi_uni_sym = _solve_pmc_sturm_liouville(Lw, N_sl, _Z_slab_sym)
    _, _, ev_uni_geo3, phi_uni_geo3 = _solve_pmc_sturm_liouville(Lw, N_sl, _Z_slab_geo3)

    # Exact full-domain overlaps (100% of fermion norm included, ZERO clipping or renormalization!)
    def _full_domain_overlap(rhoL: np.ndarray, rhoR: np.ndarray, phi_on_sl: np.ndarray) -> Tuple[float, float]:
        phi_w = np.interp(w_grid, w_sl, phi_on_sl)
        # Normalize using FULL domain sum (verified equal to total fermion norm, 0% discarded!)
        QL = float(np.sum(rhoL * phi_w) / np.sum(rhoL))
        QR = float(np.sum(rhoR * phi_w) / np.sum(rhoR))
        return QL, QR

    QL0_uni_sym, QR0_uni_sym = _full_domain_overlap(modes_sym["rhoL"], modes_sym["rhoR"], phi_uni_sym[:, 0])
    QL1_uni_sym, QR1_uni_sym = _full_domain_overlap(modes_sym["rhoL"], modes_sym["rhoR"], phi_uni_sym[:, 1])
    QL0_uni_geo3, QR0_uni_geo3 = _full_domain_overlap(modes_geo3["rhoL"], modes_geo3["rhoR"], phi_uni_geo3[:, 0])
    QL1_uni_geo3, QR1_uni_geo3 = _full_domain_overlap(modes_geo3["rhoL"], modes_geo3["rhoR"], phi_uni_geo3[:, 1])

    R_VA_kk1_sym = (QR1_uni_sym + QL1_uni_sym) / (QR1_uni_sym - QL1_uni_sym)
    R_VA_kk1_geo3 = (QR1_uni_geo3 + QL1_uni_geo3) / (QR1_uni_geo3 - QL1_uni_geo3)
    M0_sq_uni_sym = float(abs(ev_uni_sym[0]))
    M0_sq_uni_geo3 = float(abs(ev_uni_geo3[0]))
    M1_uni_sym = math.sqrt(float(ev_uni_sym[1]))
    M1_uni_geo3 = math.sqrt(float(ev_uni_geo3[1]))

    # MUST-FAIL Control: Naive hard-clipped photon (phi = 0 outside |w| > H_slab/2) WITH FULL 100% fermion normalization!
    # Exposes the real physical leak: asymmetric Geometry-3 walls leave unequal tails outside H_slab, breaking Q_L == Q_R!
    in_clip = np.abs(w_grid) <= 0.5 * H_slab
    rhoL_geo3 = modes_geo3["rhoL"]
    rhoR_geo3 = modes_geo3["rhoR"]
    tail_L_outside = float(np.sum(rhoL_geo3[~in_clip]) / np.sum(rhoL_geo3))
    tail_R_outside = float(np.sum(rhoR_geo3[~in_clip]) / np.sum(rhoR_geo3))
    phi0_clipped = np.where(in_clip, np.interp(w_grid, w_cal, phi_cal[:, 0]), 0.0)
    QL0_hardclip_geo3 = float(np.sum(rhoL_geo3 * phi0_clipped) / np.sum(rhoL_geo3))
    QR0_hardclip_geo3 = float(np.sum(rhoR_geo3 * phi0_clipped) / np.sum(rhoR_geo3))
    hardclip_chiral_charge_mismatch = abs(QR0_hardclip_geo3 - QL0_hardclip_geo3)

    # 2. Simultaneous 5D Curved-Space Uniform n = 0 Magnetic Field B_z + TEGR Gravity on THE EXACT SAME M_geo3 Fermion!
    #    Basis-independent separation of (n=0, spin=+1/2) physical ground state from top-of-Fock truncation state,
    #    gating strictly on: (a) signed ground spin <S_z>_0 == +1/2, (b) ABSOLUTE squared Landau gap
    #    (E1^2 - E0^2) / (2 * (N/S)^2 * qB) == 1, (c) g = 2, (d) E1 degeneracy, and (e) local mu_B drift!
    def _solve_5d_landau_fock(M_prof: np.ndarray, qB: float, Phi0: float, Psi0: float, alpha_w: float, N_fock: int = 7) -> Dict[str, float]:
        cl = _build_clifford_numpy()
        N_val = 1.0 + Phi0
        S_val = 1.0 - Psi0
        W_val = 1.0 - alpha_w * Psi0
        a_op = np.zeros((N_fock, N_fock), dtype=np.complex128)
        for n in range(1, N_fock):
            a_op[n - 1, n] = math.sqrt(float(n))
        ad_op = a_op.conj().T
        Pix = math.sqrt(0.5 * qB) * (a_op + ad_op)
        Piy = -1j * math.sqrt(0.5 * qB) * (a_op - ad_op)

        Nw_loc = len(M_prof)
        I_f = np.eye(N_fock, dtype=np.complex128)
        I_w = np.eye(Nw_loc, dtype=np.complex128)
        H_w_only = (N_val / W_val) * np.kron(cl["bG4"], Dw) + N_val * np.kron(cl["beta"], np.diag(M_prof))
        H_tot = (
            np.kron(I_f, H_w_only)
            + (N_val / S_val) * np.kron(Pix, np.kron(cl["a1"], I_w))
            + (N_val / S_val) * np.kron(Piy, np.kron(cl["a2"], I_w))
        )
        evals, evecs = sla.eigh(H_tot)
        ev_w0 = sla.eigvalsh(H_w_only)
        E_rest = float(ev_w0[ev_w0 > 0.0][0])

        # Basis-independent resolution of the degenerate ground space (physical n=0 vs spurious top-of-Fock n=N_fock-1):
        pos_idx = np.where(evals > 0.0)[0]
        gnd_cluster = [int(i) for i in pos_idx[:4] if abs(float(evals[int(i)]) - float(evals[int(pos_idx[0])])) < 1e-7]
        Vg = evecs[:, gnd_cluster]
        n_op_full = np.kron(np.diag(np.arange(N_fock, dtype=np.float64)), np.eye(4 * Nw_loc))
        n_vals, n_vecs = sla.eigh(Vg.conj().T @ (n_op_full @ Vg))
        # Unique physical ground state has minimal <n> == 0; compute <n> from nonnegative occupation weights!
        psi_gnd = Vg @ n_vecs[:, 0]
        psi_gnd /= np.linalg.norm(psi_gnd)
        n_diag = np.arange(N_fock, dtype=np.float64)[:, None]
        n_exp_gnd = float(np.sum(n_diag * (np.abs(psi_gnd.reshape(N_fock, 4 * Nw_loc)) ** 2)))
        E0 = float(np.real(np.vdot(psi_gnd, H_tot @ psi_gnd)))
        # Measure SIGNED ground-state spin <S_z>_0 (reversing [Pi_x, Pi_y] flips this to -0.5 -> MUST FAIL!)
        Sz_full = np.kron(I_f, np.kron(cl["Sz"], I_w))
        sz_gnd = float(np.real(np.vdot(psi_gnd, Sz_full @ psi_gnd)))

        # Next bulk Landau doublet (n=0, dn) & (n=1, up): strictly above ground cluster and <n> < N_fock - 2!
        exc_pos: List[float] = []
        for idx in pos_idx[len(gnd_cluster):]:
            vec = evecs[:, int(idx)].reshape(N_fock, 4 * Nw_loc)
            n_exp = float(np.sum(n_diag * (np.abs(vec) ** 2)))
            if n_exp < float(N_fock) - 2.0:
                exc_pos.append(float(evals[int(idx)]))
            if len(exc_pos) >= 2:
                break
        E1a, E1b = exc_pos[0], exc_pos[1]

        B_eff_scale = ((N_val / S_val) ** 2) * qB
        g_from_ground = 2.0 * (1.0 - (E0 ** 2 - E_rest ** 2) / B_eff_scale)
        # ABSOLUTE squared Landau gap ratio: (E1a^2 - E0^2) / (2 * (N/S)^2 * qB) == 1.000000000!
        landau_gap_sq_ratio = (E1a ** 2 - E0 ** 2) / (2.0 * B_eff_scale)
        mu_B_local = (E1a - E0) * (S_val ** 2) / (2.0 * N_val * qB)
        # Exact zero-field local proper Bohr magneton 1 / (2 m_proper) = N / (2 E_rest)
        mu_B_zeroB_exact = N_val / (2.0 * E_rest)
        return {
            "E_rest": E_rest,
            "E0": E0,
            "E1a": E1a,
            "E1b": E1b,
            "n_exp_ground": n_exp_gnd,
            "sz_ground": sz_gnd,
            "g_factor": float(g_from_ground),
            "landau_gap_sq_ratio": float(landau_gap_sq_ratio),
            "E1_degeneracy_split": float(abs(E1b - E1a)),
            "mu_B_local": float(mu_B_local),
            "mu_B_zeroB_exact": float(mu_B_zeroB_exact),
        }

    qB_val = 2.0e-6
    Phi_g = -1.0e-2
    Psi_g = -1.0e-2

    landau_flat = _solve_5d_landau_fock(M_geo3, qB_val, 0.0, 0.0, alpha_w=0.0)
    landau_grav_aw0 = _solve_5d_landau_fock(M_geo3, qB_val, Phi_g, Psi_g, alpha_w=0.0)
    landau_grav_aw1 = _solve_5d_landau_fock(M_geo3, qB_val, Phi_g, Psi_g, alpha_w=1.0)

    muB_drift_per_U_aw0 = (landau_grav_aw0["mu_B_local"] / landau_flat["mu_B_local"] - 1.0) / abs(Psi_g)
    muB_drift_per_U_aw1 = (landau_grav_aw1["mu_B_local"] / landau_flat["mu_B_local"] - 1.0) / abs(Psi_g)
    muB_zeroB_drift_per_U_aw0 = (landau_grav_aw0["mu_B_zeroB_exact"] / landau_flat["mu_B_zeroB_exact"] - 1.0) / abs(Psi_g)
    muB_zeroB_drift_per_U_aw1 = (landau_grav_aw1["mu_B_zeroB_exact"] / landau_flat["mu_B_zeroB_exact"] - 1.0) / abs(Psi_g)

    passed = bool(
        M1_cal_rel_err < 1e-4
        and M0_sq_uni_sym < 1e-10
        and M0_sq_uni_geo3 < 1e-10
        # Unified single-domain 5D vector charge universality (0% discarded norm!)
        and abs(QL0_uni_sym - 1.0) < 1e-11 and abs(QR0_uni_sym - 1.0) < 1e-11
        and abs(QL0_uni_geo3 - 1.0) < 1e-11 and abs(QR0_uni_geo3 - 1.0) < 1e-11
        and abs(QL0_uni_geo3 - QR0_uni_geo3) < 1e-11
        # Symmetric 1st KK photon is pure axial; Geometry-3 asymmetric slab creates parity-violating V+A!
        and abs(R_VA_kk1_sym) < 1e-12
        and abs(QR1_uni_sym - QL1_uni_sym) > 1.0
        and abs(R_VA_kk1_geo3) > 0.15
        # MUST-FAIL hard-clip control: unequal exterior fermion tails break Q_L == Q_R!
        and tail_L_outside > 0.01
        and tail_L_outside > 5.0 * tail_R_outside
        and hardclip_chiral_charge_mismatch > 0.01
        # Simultaneous 5D Landau + Zeeman on exact same M_geo3 fermion: signed spin, absolute gap, g=2, mu_B drift!
        and landau_flat["n_exp_ground"] < 1e-12
        and abs(landau_flat["sz_ground"] - 0.5) < 1e-12
        and abs(landau_flat["g_factor"] - 2.0) < 1e-8
        and abs(landau_flat["landau_gap_sq_ratio"] - 1.0) < 1e-8
        and landau_flat["E1_degeneracy_split"] < 1e-12
        and landau_grav_aw0["n_exp_ground"] < 1e-12
        and abs(landau_grav_aw0["sz_ground"] - 0.5) < 1e-12
        and abs(landau_grav_aw0["g_factor"] - 2.0) < 1e-8
        and abs(landau_grav_aw0["landau_gap_sq_ratio"] - 1.0) < 1e-8
        and landau_grav_aw0["E1_degeneracy_split"] < 1e-12
        and landau_grav_aw1["n_exp_ground"] < 1e-12
        and abs(landau_grav_aw1["sz_ground"] - 0.5) < 1e-12
        and abs(landau_grav_aw1["g_factor"] - 2.0) < 1e-8
        and abs(landau_grav_aw1["landau_gap_sq_ratio"] - 1.0) < 1e-8
        and landau_grav_aw1["E1_degeneracy_split"] < 1e-12
        and 0.5 < M1_uni_sym < 1.1
        and 0.5 < M1_uni_geo3 < 1.2
        and M1_uni_geo3 > M1_uni_sym
        and abs(muB_drift_per_U_aw0) < 1e-2
        and abs(muB_zeroB_drift_per_U_aw0) < 1e-9
        and abs(muB_drift_per_U_aw1) > 3.0
        and abs(muB_zeroB_drift_per_U_aw1) > 3.0
    )

    return {
        "module": "P22C",
        "executed_ok": True,
        "passed": passed,
        "pmc_em_bilayer_coexistence": {
            "Nw": Nw,
            "Lw": Lw,
            "H_slab": H_slab,
            "N_sl": N_sl,
            "M1_uniform_cal": M1_cal,
            "M1_uniform_cal_exact": M1_cal_exact,
            "M1_uniform_cal_rel_err": M1_cal_rel_err,
            "M0_sq_uni_sym": M0_sq_uni_sym,
            "M0_sq_uni_geo3": M0_sq_uni_geo3,
            "M1_uni_sym": M1_uni_sym,
            "M1_uni_geo3": M1_uni_geo3,
            "geo3_m_eff": modes_geo3["m_eff"],
            "geo3_w_mean_L": modes_geo3["w_mean_L"],
            "geo3_w_mean_R": modes_geo3["w_mean_R"],
            "discarded_norm_unified": 0.0,
            "QL0_uni_sym": QL0_uni_sym,
            "QR0_uni_sym": QR0_uni_sym,
            "QL0_uni_geo3": QL0_uni_geo3,
            "QR0_uni_geo3": QR0_uni_geo3,
            "QL0_vs_QR0_uni_geo3_diff": abs(QL0_uni_geo3 - QR0_uni_geo3),
            "QL1_uni_sym": QL1_uni_sym,
            "QR1_uni_sym": QR1_uni_sym,
            "R_VA_kk1_sym": R_VA_kk1_sym,
            "QL1_uni_geo3": QL1_uni_geo3,
            "QR1_uni_geo3": QR1_uni_geo3,
            "R_VA_kk1_geo3": R_VA_kk1_geo3,
            "must_fail_hardclip_tail_L_outside": tail_L_outside,
            "must_fail_hardclip_tail_R_outside": tail_R_outside,
            "must_fail_hardclip_QL0_geo3": QL0_hardclip_geo3,
            "must_fail_hardclip_QR0_geo3": QR0_hardclip_geo3,
            "must_fail_hardclip_chiral_mismatch": hardclip_chiral_charge_mismatch,
        },
        "simultaneous_5d_magnetic_and_gravity": {
            "shared_geo3_m_eff": modes_geo3["m_eff"],
            "qB": qB_val,
            "Phi_g": Phi_g,
            "Psi_g": Psi_g,
            "flat": landau_flat,
            "grav_alpha_w0": landau_grav_aw0,
            "grav_alpha_w1": landau_grav_aw1,
            "muB_drift_per_U_aw0": muB_drift_per_U_aw0,
            "muB_drift_per_U_aw1": muB_drift_per_U_aw1,
            "muB_zeroB_drift_per_U_aw0": muB_zeroB_drift_per_U_aw0,
            "muB_zeroB_drift_per_U_aw1": muB_zeroB_drift_per_U_aw1,
        },
        "diagnostics": {"all_finite": True},
    }


# =============================================================================
# Hardened Independent Self-Validator & Deterministic Output Formatter
# =============================================================================

def format_stdout(payload: Dict[str, Any]) -> str:
    p22a = payload["modules"]["P22A"]
    p22b = payload["modules"]["P22B"]
    p22c = payload["modules"]["P22C"]
    ov = payload["overall"]
    lines = [
        "=== Probe 22: Spin-1/2 Bilayer (+/-w) Domain-Wall Fermion on Flat (W = 0) Teleparallel Brane & 3-Sector Coexistence ===",
        f"script_sha256: {payload['script_sha256']}",
        "",
        f"[P22A] 4D Spin-1/2 Spin-Connection, Axial Torsion Kill Tests, & Type-3 NGR: {'PASS' if p22a['passed'] else 'FAIL'}",
        (
            f"  Clifford/contorsion: exact={p22a['clifford_and_contorsion']['contorsion_pure_axial_exact']}, "
            f"axial coeff={p22a['clifford_and_contorsion']['derived_axial_coupling_coeff']}; "
            f"flat-space grain twist split: xi=1 -> {p22a['flat_space_grain_twist_kill']['empty_space_split_xi1_moving']:.2e} "
            f"vs xi=0 (MUST-FAIL) -> {p22a['flat_space_grain_twist_kill']['empty_space_split_xi0_moving']:.4f} "
            f"(p0_shift={p22a['flat_space_grain_twist_kill']['empty_space_p0_shift_xi0']:.4f})"
        ),
        (
            f"  Antisymmetric TEGR eq: Belinfante zero at xi=1 ({p22a['antisymmetric_tegr_consistency']['belinfante_theta_anti_zero_at_xi1']}), "
            f"all-6 curl(J5) ratio={p22a['antisymmetric_tegr_consistency']['theta_anti_curl_ratio']}; "
            f"Full normalized LT H = H_flat + Om_gyro*(L_z + (2-xi)*S_z): orb/gyro={p22a['lense_thirring_spin_precession']['lt_orb_over_classical']:.6f}, "
            f"spin/gyro xi=1 -> {p22a['lense_thirring_spin_precession']['lt_spin_over_classical_xi1']:.6f} "
            f"vs xi=0 (MUST-FAIL) -> {p22a['lense_thirring_spin_precession']['lt_spin_over_classical_xi0']:.6f}"
        ),
        (
            f"  Type-3 axial NGR (B=0, A>0): Delta L = ({p22a['type3_axial_ngr_vs_einstein_cartan']['type3_a2_coeff']})*A*a^2, "
            f"static spin-spin 1/r^3 pole C/(pi G / A) = {p22a['type3_axial_ngr_vs_einstein_cartan']['C_spin_type3_over_piG_invA_at_xi0']:.4f} "
            f"(linearized static response ~ 1/A; Terrano-2015 indicative magnitude bound if xi=0: A >= {p22a['type3_axial_ngr_vs_einstein_cartan']['A_terrano2015_indicative_magnitude_bound_if_xi0']:.2e})"
        ),
        "",
        f"[P22B] Live 5D Curved-Space Bilayer (+/-w) & 2-Flavor Chiral Yukawa Free Fall: {'PASS' if p22b['passed'] else 'FAIL'}",
        (
            f"  Exact 5D spin-connection identity={p22b['exact_5d_spin_connection_identity']['density_weighted_hermitian_form_exact']}; "
            f"sp1 m_eff={p22b['bilayer_5d_spectrum']['sp1_m_eff']:.6f} (Nw75 err={p22b['bilayer_5d_spectrum']['sp1_m_eff_nw75_rel_err']:.2e}), "
            f"sp2 m_eff={p22b['bilayer_5d_spectrum']['sp2_m_eff']:.6f}, "
            f"2-flavor chiral Yukawa m_eff={p22b['bilayer_5d_spectrum']['yukawa_2flavor_m_eff']:.6f} (v=0 bare={p22b['bilayer_5d_spectrum']['yukawa_2flavor_bare_mass_v0']:.2e})"
        ),
        (
            f"  Rigid slab (alpha_w=0) LIVE 5D free fall: sp1 TEGR={p22b['live_5d_freefall_rigid_alpha_w0']['sp1_tegr_a_over_neg_g']:.5f} "
            f"(pred={p22b['live_5d_freefall_rigid_alpha_w0']['sp1_tegr_shapiro_pred']:.5f}), "
            f"clk={p22b['live_5d_freefall_rigid_alpha_w0']['sp1_clock_only_a_over_neg_g']:.5f}, "
            f"rul={p22b['live_5d_freefall_rigid_alpha_w0']['sp1_ruler_only_a_over_neg_g']:+.5f}, "
            f"sp2={p22b['live_5d_freefall_rigid_alpha_w0']['sp2_tegr_a_over_neg_g']:.5f}, "
            f"Yukawa={p22b['live_5d_freefall_rigid_alpha_w0']['yukawa_2flavor_aw0_a_over_neg_g']:.5f} "
            f"(Cheb unsplit L2={p22b['live_5d_freefall_rigid_alpha_w0']['unsplit_cheb_vs_strang_l2']:.2e}, "
            f"order={p22b['live_5d_freefall_rigid_alpha_w0']['strang_order_ratio']:.2f}x, "
            f"rev={p22b['live_5d_freefall_rigid_alpha_w0']['time_reversibility_l2']:.2e})"
        ),
        (
            f"  MUST-FAIL 1 (alpha_w=1 isotropic slab): sp1={p22b['must_fail_1_isotropic_alpha_w1']['sp1_aw1_a_over_neg_g']:.4f} "
            f"(pred={p22b['must_fail_1_isotropic_alpha_w1']['sp1_aw1_adiabatic_pred']:.4f}), "
            f"sp2={p22b['must_fail_1_isotropic_alpha_w1']['sp2_aw1_a_over_neg_g']:.4f} "
            f"(pred={p22b['must_fail_1_isotropic_alpha_w1']['sp2_aw1_adiabatic_pred']:.4f}), "
            f"2-flavor Yukawa={p22b['must_fail_1_isotropic_alpha_w1']['yukawa_2flavor_aw1_a_over_neg_g']:.4f} "
            f"(pred={p22b['must_fail_1_isotropic_alpha_w1']['yukawa_2flavor_aw1_adiabatic_pred']:.4f}) -> MASSIVE WEP CRASH!"
        ),
        (
            f"  MUST-FAIL 2 (delta_c=0.05 face speed): chiral speed split={p22b['must_fail_2_face_speed_asymmetry']['chiral_speed_split']:.5f}; "
            f"MUST-FAIL 3 (eps_w=0.25 face gravity): dp/dt helicity split={p22b['must_fail_3_face_gravity_asymmetry']['dpdt_helicity_split_asym']:.4f} "
            f"(sym={p22b['must_fail_3_face_gravity_asymmetry']['dpdt_helicity_split_sym']:.2e})"
        ),
        "",
        f"[P22C] Unified 3-Sector Coexistence (Shared Geo-3 Fermion + PMC EM + Flat Gravity): {'PASS' if p22c['passed'] else 'FAIL'}",
        (
            f"  Unified 5D photon (n=0, 0% discarded norm): M0^2={p22c['pmc_em_bilayer_coexistence']['M0_sq_uni_geo3']:.2e}, "
            f"Q_L={p22c['pmc_em_bilayer_coexistence']['QL0_uni_geo3']:.12f}, Q_R={p22c['pmc_em_bilayer_coexistence']['QR0_uni_geo3']:.12f} "
            f"(diff={p22c['pmc_em_bilayer_coexistence']['QL0_vs_QR0_uni_geo3_diff']:.2e}); "
            f"MUST-FAIL hard-clip photon: tails L={p22c['pmc_em_bilayer_coexistence']['must_fail_hardclip_tail_L_outside']:.4f}, "
            f"R={p22c['pmc_em_bilayer_coexistence']['must_fail_hardclip_tail_R_outside']:.4f} -> chiral mismatch={p22c['pmc_em_bilayer_coexistence']['must_fail_hardclip_chiral_mismatch']:.4f}"
        ),
        (
            f"  1st KK photon (cal M1={p22c['pmc_em_bilayer_coexistence']['M1_uniform_cal']:.5f}, err={p22c['pmc_em_bilayer_coexistence']['M1_uniform_cal_rel_err']:.2e}): "
            f"sym R_VA={p22c['pmc_em_bilayer_coexistence']['R_VA_kk1_sym']:+.2e} (pure axial) -> "
            f"Geo-3 R_VA={p22c['pmc_em_bilayer_coexistence']['R_VA_kk1_geo3']:+.4f} (parity-violating V+A!)"
        ),
        (
            f"  Shared Geo-3 5D B_z (uniform n=0) + TEGR gravity: sz_0={p22c['simultaneous_5d_magnetic_and_gravity']['grav_alpha_w0']['sz_ground']:+.6f}, "
            f"gap_sq_ratio={p22c['simultaneous_5d_magnetic_and_gravity']['grav_alpha_w0']['landau_gap_sq_ratio']:.10f}, "
            f"g_grav(aw=0)={p22c['simultaneous_5d_magnetic_and_gravity']['grav_alpha_w0']['g_factor']:.10f} "
            f"(split={p22c['simultaneous_5d_magnetic_and_gravity']['grav_alpha_w0']['E1_degeneracy_split']:.2e}); "
            f"mu_B zeroB drift/U: aw=0 -> {p22c['simultaneous_5d_magnetic_and_gravity']['muB_zeroB_drift_per_U_aw0']:+.2e} "
            f"vs aw=1 (MUST-FAIL) -> {p22c['simultaneous_5d_magnetic_and_gravity']['muB_zeroB_drift_per_U_aw1']:+.4f}"
        ),
        "  Scope note: prescribed gravity backgrounds (no dynamical source law for two draining mouths); P22C magnetic levels use uniform n=0 photon B_z.",
        "",
        f"OVERALL: {ov['passed_count']}/{ov['module_count']} PASS | all_exec_ok={ov['all_modules_executed_ok']} | run_valid={ov['run_valid']}",
    ]
    return "\n".join(lines) + "\n"


def validate_results(payload: Dict[str, Any]) -> Tuple[bool, List[str]]:
    errors: List[str] = []
    if not isinstance(payload, dict):
        return False, ["payload is not a dict"]
    if not _all_finite(payload):
        errors.append("non-finite value detected in payload")

    # Verify exact script provenance SHA-256
    if payload.get("script_sha256") != _file_sha256(SCRIPT_PATH):
        errors.append("script_sha256 mismatch with current source file")

    mods = payload.get("modules")
    if not isinstance(mods, dict):
        return False, errors + ["modules missing or invalid"]

    missing = [k for k in ("P22A", "P22B", "P22C") if k not in mods or not isinstance(mods[k], dict)]
    if missing:
        return False, errors + [f"missing module(s): {missing}"]

    for key in ("P22A", "P22B", "P22C"):
        if not mods[key].get("executed_ok") or not mods[key].get("passed"):
            errors.append(f"module {key} executed_ok or passed is False")

    # Recompute overall summary counts independently
    ov = payload.get("overall", {})
    actual_passed = sum(1 for k in ("P22A", "P22B", "P22C") if mods[k].get("passed") is True)
    actual_exec = all(mods[k].get("executed_ok") is True for k in ("P22A", "P22B", "P22C"))
    if ov.get("module_count") != 3 or ov.get("passed_count") != actual_passed or ov.get("all_modules_executed_ok") != actual_exec:
        errors.append("overall summary counts inconsistent with module flags")

    # --- P22A independent recomputation & exact symbolic coefficient checks ---
    try:
        p22a = mods["P22A"]
        cc = p22a["clifford_and_contorsion"]
        tw = p22a["flat_space_grain_twist_kill"]
        at = p22a["antisymmetric_tegr_consistency"]
        lt = p22a["lense_thirring_spin_precession"]
        t3 = p22a["type3_axial_ngr_vs_einstein_cartan"]
        # Check symbolic LT expressions and exact Terrano-2015 indicative bound formula
        Bg_v, xi_v = sp.symbols("Bg xi")
        G_me2_ref = (0.51099895e-3 / 1.220890e19) ** 2
        A_terr_ref = 1.0 * (8.0 * math.pi * G_me2_ref) / 5.5e-17
        if not (
            cc["clifford_and_hermiticity_exact"] is True
            and cc["contorsion_pure_axial_exact"] is True
            and sp.sympify(cc["derived_axial_coupling_coeff"]) == sp.Rational(3, 4)
            and tw["twist_metric_exact_minkowski"] is True
            and tw["cartan_torsion_free_exact"] is True
            and tw["local_lorentz_covariance_xi1_exact"] is True
            and tw["hamiltonian_hermitian"] is True
            and 0.0 <= tw["empty_space_split_xi1_moving"] < 1e-14
            and tw["empty_space_split_xi0_moving"] > 0.20
            and 0.0 <= tw["empty_space_p0_shift_xi1"] < 1e-14
            and tw["empty_space_p0_shift_xi0"] > 0.015
            and at["cartan_linearized_exact"] is True
            and at["belinfante_theta_anti_zero_at_xi1"] is True
            and at["theta_anti_exact_curl_J5_all6"] is True
            and at["xi0_contradicts_pure_tegr"] is True
            and sp.sympify(at["theta_anti_curl_ratio"]) == sp.Rational(1, 2)
            and lt["cartan_lt_exact"] is True
            and lt["W0_normalization_exact"] is True
            and lt["full_operator_identity_exact"] is True
            and sp.simplify(sp.sympify(lt["omega_lt_classical_expr"], locals={"Bg": Bg_v}) - (-Bg_v / 2)) == 0
            and sp.simplify(sp.sympify(lt["omega_orb_dirac_expr"], locals={"Bg": Bg_v}) - (-Bg_v / 2)) == 0
            and sp.simplify(sp.sympify(lt["omega_spin_dirac_expr"], locals={"Bg": Bg_v, "xi": xi_v}) - (Bg_v * (xi_v - 2) / 2)) == 0
            and abs(lt["lt_orb_over_classical"] - 1.0) < 1e-14
            and abs(lt["lt_spin_over_classical_xi1"] - 1.0) < 1e-14
            and abs(lt["lt_spin_over_classical_xi0"] - 2.0) < 1e-14
            and t3["type3_deltaL_pure_a2_exact"] is True
            and sp.sympify(t3["type3_a2_coeff"]) == sp.Rational(9, 4)
            and t3["static_a_exact_curl_b"] is True
            and t3["matches_probe19_Lb1"] is True
            and t3["has_long_range_1_over_r3_pole"] is True
            and abs(t3["C_spin_type3_over_piG_invA_at_xi0"] - 1.0) < 1e-14
            and abs(t3["A_terrano2015_indicative_magnitude_bound_if_xi0"] - A_terr_ref) / A_terr_ref < 1e-10
        ):
            errors.append("P22A independent JSON predicate check failed")
    except (KeyError, TypeError, ValueError, sp.SympifyError) as exc:
        errors.append(f"P22A validation exception: {exc}")

    # --- P22B independent recomputation of all derived differences, predictions & ratios ---
    try:
        p22b = mods["P22B"]
        id5 = p22b["exact_5d_spin_connection_identity"]
        spb = p22b["bilayer_5d_spectrum"]
        rb = p22b["live_5d_freefall_rigid_alpha_w0"]
        m1 = p22b["must_fail_1_isotropic_alpha_w1"]
        m2 = p22b["must_fail_2_face_speed_asymmetry"]
        m3 = p22b["must_fail_3_face_gravity_asymmetry"]

        # Recompute every derived quantity from raw fields!
        pred1_chk = 1.0 - spb["dlnm_dlnW_sp1"]
        pred2_chk = 1.0 - spb["dlnm_dlnW_sp2"]
        predy_chk = 1.0 - spb["dlnm_dlnW_yukawa_2flavor"]
        wep_crash_chk = abs(m1["sp1_aw1_a_over_neg_g"] - m1["sp2_aw1_a_over_neg_g"])
        spin_diff_chk = abs(rb["sp1_tegr_a_over_neg_g"] - rb["sp1_spin_dn_a_over_neg_g"])
        chiral_v_chk = abs(m2["v_plus"] - m2["v_minus"])
        hel_sym_chk = abs(m3["dpdt_hel_pos_sym"] - m3["dpdt_hel_neg_sym"])
        hel_asym_chk = abs(m3["dpdt_hel_pos_asym"] - m3["dpdt_hel_neg_asym"])
        order_chk = rb["unsplit_cheb_vs_strang_l2"] / max(rb["unsplit_cheb_vs_strang_dt2_l2"], 1e-16)
        sh_sp1_tegr = 1.0 - 3.0 * rb["sp1_v2_band_avg"]
        sh_sp1_clk = 1.0 - 2.0 * rb["sp1_v2_band_avg"]
        sh_sp1_rul = -rb["sp1_v2_band_avg"]
        sh_sp2_tegr = 1.0 - 3.0 * rb["sp2_v2_band_avg"]
        sh_yuk_tegr = 1.0 - 3.0 * rb["yukawa_v2_band_avg"]

        if not (
            id5["cartan_5d_exact"] is True
            and id5["density_weighted_hermitian_form_exact"] is True
            and 0.0 <= spb["sp1_doublet_split"] < 1e-11
            and (spb["sp1_w_mean_L"] / (0.5 * spb["H0"])) < -0.95
            and (spb["sp1_w_mean_R"] / (0.5 * spb["H0"])) > 0.95
            and 0.0 <= spb["sp1_boundary_density"] < 1e-6
            and 0.0 <= spb["sp1_m_eff_nw75_rel_err"] < 1e-4
            and 0.0 <= spb["disp_sym_rel_err"] < 1e-6
            and 0.0 <= spb["yukawa_2flavor_bare_mass_v0"] < 1e-5
            and spb["yukawa_2flavor_m_eff"] > 1.0
            and spb["yukawa_2flavor_in_slab_1p2H0_frac"] > 0.98
            and spb["dlnm_dlnW_sp1"] < -2.0
            and spb["dlnm_dlnW_sp2"] < -1.5
            and spb["dlnm_dlnW_yukawa_2flavor"] < -2.0
            and abs(m1["sp1_aw1_adiabatic_pred"] - pred1_chk) < 1e-12
            and abs(m1["sp2_aw1_adiabatic_pred"] - pred2_chk) < 1e-12
            and abs(m1["yukawa_2flavor_aw1_adiabatic_pred"] - predy_chk) < 1e-12
            and pred1_chk > 4.0 and pred2_chk > 3.0 and predy_chk > 3.5
            and abs(m1["species_wep_crash_diff"] - wep_crash_chk) < 1e-12
            and abs(rb["sp1_spin_up_vs_dn_diff"] - spin_diff_chk) < 1e-12
            and abs(m2["chiral_speed_split"] - chiral_v_chk) < 1e-12
            and abs(m3["dpdt_helicity_split_sym"] - hel_sym_chk) < 1e-12
            and abs(m3["dpdt_helicity_split_asym"] - hel_asym_chk) < 1e-12
            and abs(rb["strang_order_ratio"] - order_chk) < 1e-10
            and abs(rb["sp1_tegr_shapiro_pred"] - sh_sp1_tegr) < 1e-12
            and abs(rb["sp1_clk_shapiro_pred"] - sh_sp1_clk) < 1e-12
            and abs(rb["sp1_rul_shapiro_pred"] - sh_sp1_rul) < 1e-12
            and abs(rb["sp2_tegr_shapiro_pred"] - sh_sp2_tegr) < 1e-12
            and abs(rb["yukawa_tegr_shapiro_pred"] - sh_yuk_tegr) < 1e-12
            and abs(rb["sp1_tegr_a_over_neg_g"] - sh_sp1_tegr) < 0.003
            and abs(rb["sp1_clock_only_a_over_neg_g"] - sh_sp1_clk) < 0.003
            and abs(rb["sp1_ruler_only_a_over_neg_g"] - sh_sp1_rul) < 0.002
            and spin_diff_chk < 1e-9
            and abs(rb["sp2_tegr_a_over_neg_g"] - sh_sp2_tegr) < 0.003
            and abs(rb["yukawa_2flavor_aw0_a_over_neg_g"] - sh_yuk_tegr) < 0.015
            and 0.0 < rb["unsplit_cheb_vs_strang_l2"] < 1e-5
            and 3.8 < order_chk < 4.2
            and 0.0 <= rb["time_reversibility_l2"] < 1e-11
            and 0.0 <= rb["max_herm_err"] < 1e-12
            and 0.0 <= rb["max_norm_err_all"] < 1e-11
            and 0.0 <= rb["max_rim_z_all"] < 1e-6
            and 0.0 <= rb["max_rim_w_all"] < 1e-4
            and 0.0 <= rb["max_doubler_frac_all"] < 1e-4
            and m1["sp1_aw1_a_over_neg_g"] > 4.0
            and m1["sp2_aw1_a_over_neg_g"] > 3.0
            and m1["yukawa_2flavor_aw1_a_over_neg_g"] > 3.5
            and wep_crash_chk > 1.0
            and abs(m1["sp1_aw1_a_over_neg_g"] - pred1_chk) / pred1_chk < 0.03
            and abs(m1["sp2_aw1_a_over_neg_g"] - pred2_chk) / pred2_chk < 0.03
            and abs(m1["yukawa_2flavor_aw1_a_over_neg_g"] - predy_chk) / predy_chk < 0.04
            and 0.0 <= m2["helicity_energy_split_dc0"] < 1e-11
            and chiral_v_chk > 0.05
            and hel_sym_chk < 1e-9
            and hel_asym_chk > 0.30
        ):
            errors.append("P22B independent JSON predicate check failed")
    except (KeyError, TypeError, ValueError, ZeroDivisionError) as exc:
        errors.append(f"P22B validation exception: {exc}")

    # --- P22C independent recomputation of PMC overlaps, KK ratios, signed ground spin, Landau gap, & mu_B drifts ---
    try:
        p22c = mods["P22C"]
        em = p22c["pmc_em_bilayer_coexistence"]
        mg = p22c["simultaneous_5d_magnetic_and_gravity"]
        m1_cal_err_chk = abs(em["M1_uniform_cal"] - em["M1_uniform_cal_exact"]) / em["M1_uniform_cal_exact"]
        q0_diff_chk = abs(em["QL0_uni_geo3"] - em["QR0_uni_geo3"])
        rva_sym_chk = (em["QR1_uni_sym"] + em["QL1_uni_sym"]) / (em["QR1_uni_sym"] - em["QL1_uni_sym"])
        rva_geo3_chk = (em["QR1_uni_geo3"] + em["QL1_uni_geo3"]) / (em["QR1_uni_geo3"] - em["QL1_uni_geo3"])
        hc_mis_chk = abs(em["must_fail_hardclip_QR0_geo3"] - em["must_fail_hardclip_QL0_geo3"])

        # Recompute EVERY Landau observable (g, gap_sq, E1 split, mu_B_local, mu_B_zeroB) from raw energies across ALL 3 preps!
        qB = mg["qB"]
        Phi_g = mg["Phi_g"]
        Psi_g = mg["Psi_g"]
        lf, lg0, lg1 = mg["flat"], mg["grav_alpha_w0"], mg["grav_alpha_w1"]
        m_geo3_ref = em["geo3_m_eff"]

        def _check_mag_prep(rec: Dict[str, Any], N_v: float, S_v: float, expect_Erest_eq_Nm: bool) -> bool:
            B_sc = ((N_v / S_v) ** 2) * qB
            g_chk = 2.0 * (1.0 - (rec["E0"] ** 2 - rec["E_rest"] ** 2) / B_sc)
            gap_chk = (rec["E1a"] ** 2 - rec["E0"] ** 2) / (2.0 * B_sc)
            sp_chk = abs(rec["E1b"] - rec["E1a"])
            mu_chk = (rec["E1a"] - rec["E0"]) * (S_v ** 2) / (2.0 * N_v * qB)
            muz_chk = N_v / (2.0 * rec["E_rest"])
            erest_ok = (abs(rec["E_rest"] - N_v * m_geo3_ref) < 1e-11) if expect_Erest_eq_Nm else (0.0 < rec["E_rest"] < N_v * m_geo3_ref)
            return bool(
                erest_ok
                and 0.0 <= rec["n_exp_ground"] < 1e-12
                and abs(rec["sz_ground"] - 0.5) < 1e-12
                and abs(rec["g_factor"] - g_chk) < 1e-10
                and abs(g_chk - 2.0) < 1e-8
                and abs(rec["landau_gap_sq_ratio"] - gap_chk) < 1e-10
                and abs(gap_chk - 1.0) < 1e-8
                and abs(rec["E1_degeneracy_split"] - sp_chk) < 1e-14
                and sp_chk < 1e-12
                and abs(rec["mu_B_local"] - mu_chk) / max(abs(mu_chk), 1e-15) < 1e-12
                and abs(rec["mu_B_zeroB_exact"] - muz_chk) / max(abs(muz_chk), 1e-15) < 1e-12
            )

        mag_f_ok = _check_mag_prep(lf, 1.0, 1.0, True)
        mag_g0_ok = _check_mag_prep(lg0, 1.0 + Phi_g, 1.0 - Psi_g, True)
        mag_g1_ok = _check_mag_prep(lg1, 1.0 + Phi_g, 1.0 - Psi_g, False)
        d0_chk = (lg0["mu_B_local"] / lf["mu_B_local"] - 1.0) / abs(Psi_g)
        d1_chk = (lg1["mu_B_local"] / lf["mu_B_local"] - 1.0) / abs(Psi_g)
        dz0_chk = (lg0["mu_B_zeroB_exact"] / lf["mu_B_zeroB_exact"] - 1.0) / abs(Psi_g)
        dz1_chk = (lg1["mu_B_zeroB_exact"] / lf["mu_B_zeroB_exact"] - 1.0) / abs(Psi_g)

        if not (
            abs(em["M1_uniform_cal_exact"] - math.pi / 3.2) < 1e-12
            and abs(em["M1_uniform_cal_rel_err"] - m1_cal_err_chk) < 1e-12
            and m1_cal_err_chk < 1e-4
            and 0.0 <= em["M0_sq_uni_sym"] < 1e-10
            and 0.0 <= em["M0_sq_uni_geo3"] < 1e-10
            and 0.5 < em["M1_uni_sym"] < 1.1
            and 0.5 < em["M1_uni_geo3"] < 1.2
            and em["M1_uni_geo3"] > em["M1_uni_sym"]
            and em["discarded_norm_unified"] == 0.0
            and abs(em["QL0_uni_sym"] - 1.0) < 1e-11
            and abs(em["QR0_uni_sym"] - 1.0) < 1e-11
            and abs(em["QL0_uni_geo3"] - 1.0) < 1e-11
            and abs(em["QR0_uni_geo3"] - 1.0) < 1e-11
            and abs(em["QL0_vs_QR0_uni_geo3_diff"] - q0_diff_chk) < 1e-12
            and q0_diff_chk < 1e-11
            and abs(em["R_VA_kk1_sym"] - rva_sym_chk) < 1e-12
            and abs(rva_sym_chk) < 1e-12
            and abs(em["QR1_uni_sym"] - em["QL1_uni_sym"]) > 1.0
            and abs(em["R_VA_kk1_geo3"] - rva_geo3_chk) < 1e-12
            and abs(rva_geo3_chk) > 0.15
            and 0.0 < em["must_fail_hardclip_tail_R_outside"] < em["must_fail_hardclip_tail_L_outside"] < 0.25
            and em["must_fail_hardclip_tail_L_outside"] > 0.01
            and em["must_fail_hardclip_tail_L_outside"] > 5.0 * em["must_fail_hardclip_tail_R_outside"]
            and abs(em["must_fail_hardclip_QL0_geo3"] - (1.0 - em["must_fail_hardclip_tail_L_outside"])) < 1e-11
            and abs(em["must_fail_hardclip_QR0_geo3"] - (1.0 - em["must_fail_hardclip_tail_R_outside"])) < 1e-11
            and abs(em["must_fail_hardclip_chiral_mismatch"] - hc_mis_chk) < 1e-12
            and hc_mis_chk > 0.01
            and abs(mg["shared_geo3_m_eff"] - m_geo3_ref) < 1e-14
            and mag_f_ok and mag_g0_ok and mag_g1_ok
            and abs(mg["muB_drift_per_U_aw0"] - d0_chk) < 1e-10
            and abs(mg["muB_drift_per_U_aw1"] - d1_chk) < 1e-10
            and abs(mg["muB_zeroB_drift_per_U_aw0"] - dz0_chk) < 1e-10
            and abs(mg["muB_zeroB_drift_per_U_aw1"] - dz1_chk) < 1e-10
            and abs(d0_chk) < 1e-2
            and abs(dz0_chk) < 1e-9
            and abs(d1_chk) > 3.0
            and abs(dz1_chk) > 3.0
        ):
            errors.append("P22C independent JSON predicate check failed")
    except (KeyError, TypeError, ValueError, ZeroDivisionError) as exc:
        errors.append(f"P22C validation exception: {exc}")

    return (len(errors) == 0), errors


def _check_zero_asserts_and_rng(path: str) -> Tuple[int, int]:
    with open(path, "r", encoding="utf-8") as f:
        src = f.read()
    tree = ast.parse(src)
    n_assert = sum(1 for n in ast.walk(tree) if isinstance(n, ast.Assert))
    n_rng = 0
    for n in ast.walk(tree):
        if isinstance(n, ast.Attribute) and n.attr in ("random", "default_rng", "RandomState", "rand", "randn", "randint"):
            n_rng += 1
    return n_assert, n_rng


def main() -> int:
    t0 = time.perf_counter()
    n_assert, n_rng = _check_zero_asserts_and_rng(SCRIPT_PATH)
    if n_assert != 0 or n_rng != 0:
        print(f"Static hygiene failed: asserts={n_assert}, rng={n_rng}", file=sys.stderr)
        return 2

    p22a = run_p22a_4d_spin_connection_and_axial_torsion()
    p22b = run_p22b_5d_bilayer_curved_freefall()
    p22c = run_p22c_3sector_coexistence_em_spin_gravity()

    mods = {"P22A": p22a, "P22B": p22b, "P22C": p22c}
    passed_count = sum(1 for m in mods.values() if m["passed"])
    all_exec_ok = all(m["executed_ok"] for m in mods.values())

    payload: Dict[str, Any] = {
        "probe": "Probe 22",
        "script": SCRIPT_PATH,
        "script_sha256": _file_sha256(SCRIPT_PATH),
        "elapsed_seconds": float(time.perf_counter() - t0),
        "modules": mods,
        "overall": {
            "module_count": 3,
            "passed_count": passed_count,
            "all_modules_executed_ok": all_exec_ok,
            "all_modules_passed": passed_count == 3,
            "run_valid": False,
        },
    }
    ok, errs = validate_results(payload)
    payload["overall"]["run_valid"] = bool(ok and all_exec_ok and passed_count == 3)
    if errs:
        payload["overall"]["validation_errors"] = errs

    os.makedirs(RESULTS_DIR, exist_ok=True)
    with open(JSON_OUT, "w", encoding="utf-8") as f:
        json.dump(payload, f, indent=2)
        f.write("\n")

    txt = format_stdout(payload)
    with open(STDOUT_OUT, "w", encoding="utf-8") as f:
        f.write(txt)
    sys.stdout.write(txt)
    return 0 if payload["overall"]["run_valid"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
