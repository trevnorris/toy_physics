#!/usr/bin/env python3
"""
Probe 34 (Stage 3 — Open Pillar Q: Build & Kill Coupled Hybrid D + B, v3):
Constructs Concrete, Escalating Mechanical Coupled Door D + Door B Models
(Discrete Grain Excitation Quantum + Classical Splitter Transfer + Resting-Medium Hum +
Ultra-Fast Inviscid 4D Bulk Pulse — ZERO Imported Fock Space; ZERO Imported Born Rule in
Mechanical Models DB-1 & DB-2, while DB-3 is an Explicitly Stipulated Linear Born Benchmark)
and Subjects Them to First-Principles Kill-Tests (All Codex R1 & R2 Findings Closed):

  - P34A (Build DB-1 & DB-2 -> Equal-Arm Conditional Race, Propagated-Veto & Correlated-Hum
          Controls, Unequal-Arm High-Efficiency Bias, & Signed Bell Steering Contrasts):
      * DB-1 (Uniform Grain-Phase First-Passage + Bulk Drain): fails asymmetric Born/Malus
        (R=0.25 -> 16.67% [1.50x low], R=0.01 -> 0.505% [1.98x low]); on unequal 50/50 arms at
        eta=95% gives 72.4% efficiency, 1.90x near/far bias, and signed X-Z far-arm Bell contrast
        -22.56% (-eta^2/4).
      * DB-2 (Isotropic Gaussian Resting-Medium Hum E_k = |h_k|^2 ~ Exp(1) First-Passage +
        Global Winner Drain): CONDITIONAL on supplied classical beam-splitter transfer matrices
        U_BS, supplied inverse-intensity clock law T_i = E_i / I_i, equal detector couplings,
        synchronized equal-arm arrival, joint ratio law E_A/E_B (realized here by independent
        Exp(1) hums), and an instantaneous global winner (tau_drain = 0, imposing g^(2)=0),
        reproduces exact equal-arm P_A = R (50/50, 25/75, 1/99) and closed MZI (0/100 and 50/50)
        without importing Born's rule.
      * Explicit Assumption Controls on DB-2:
        (a) Propagated finite-speed veto (tau_drain = 0.2 at R=0.50): both detectors fire before
            suppression with exact probability 1 - exp(-tau_drain/2) = 9.52% > 0 (proving exact
            antibunching is imposed by tau_drain=0, not derived from a finite-speed drain).
        (b) Identical-clock counterexample (E_A == E_B at R=0.25): preserves both Exp(1)
            marginals yet gives P_A = 0.0% deterministically (showing marginal Exp(1) statistics
            alone are insufficient; the winner law depends on the joint ratio E_A/E_B, though
            certain dependent distributions preserving E_A/E_B can also work).
      * KILL-WALL 1 (Unequal-Arm Disjoint Gates at eta = 50%..99%): with disjoint gates and a
        veto delivered before the far gate, causal local DB-2 produces exact ratio
        P_near / P_far = (1 - eta)^(-1/2): 4.47x at eta=95% and 10.0x at eta=99% (vs ideal QM
        balanced target 1.00:1). Sequential linear trials without conditional renormalization
        drop balanced total efficiency to R + (1 - R)^2 = 75.0%.
      * KILL-WALL 2 (Bell Steering Contrast at Matched eta = 95%, Uniform Signed X - Z):
        Given supplied Bell steering ensembles (Alice Z -> |0>/|1>, Alice X -> |+>/|->; an
        operational FTL telegraph additionally requires spacelike arrival of that steering),
        DB-2 shows signed near-arm contrast X - Z = +(1 - sqrt(1 - eta))^2 / 2 = +30.14% at
        eta=95% (DB-1 shows far-arm X - Z = -22.56%).
      * Matched-Efficiency DB-3 Control (eta = 95%): implements the inefficient linear Born
        instrument's outcome probabilities (conditional far prob 19/21 -> 47.5% near & 47.5% far
        in both Z and X -> exact 0.00% X-Z contrast; note unequal-arm probabilities alone do not
        distinguish physical null-result renormalization from preselected-port + erasure, though
        preselection alone fails closed-MZI interference).

  - P34B (Two-Photon HOM Kill-Wall on 3D Single-Field Models vs Bosonic Two-Photon Benchmark):
      * Exact quarter-bound theorem (SymPy + live N=16,384 on BOTH DB-3a and live renewed-race
        DB-2): for uniform random relative phase phi and two conditionally independent
        Born-proportional draws on a balanced lossless splitter (general amplitudes A, B > 0),
            P(1,1) = 1/2 - A^2 B^2 / (A^2 + B^2)^2 = 1/4 + (A^2 - B^2)^2 / (4*(A^2 + B^2)^2) >= 1/4
        (V_HOM <= 50.0% vs 100% ideal; unequal A=2, B=1 -> 34.0%). Explicit scope note: single-
        click Born consistency alone does not force conditional independence, nor does source
        independence alone force uniform phase (e.g., discrete quadrature preparations).
      * Local 1-unit port drain DB-3b (clipped max(0, I - 1)): exact P(1,1) = 3/4 - 1/pi = 43.17%,
        with own-model distinguishable baseline P(1,1)_dist = 100.0% (live control) giving own-
        model visibility 1/4 + 1/pi = 56.83% (and 13.66% vs the external QM 50% baseline), plus
        mean weak-port energy shortfall (4 - pi)/(4*pi) = 0.06831 units/shot — failing BOTH ideal
        HOM endpoints (0% indistinguishable and 50% distinguishable) and local energy conservation.
      * Nonlinear DB-1 (outside the quarter-bound class, already dead on single-photon Malus &
        Bell steering): still gives P(1,1) ~ 19.8% vs 0% ideal.
      * Bosonic 6D two-photon benchmark: coherent exchange addition (r^2 + t^2 == 0) and Bose
        normalization |sqrt(2) r t|^2 == 1/2 are verified as an explicit quantum benchmark (not a
        uniqueness proof that a 6D ontology is uniquely forced).

  - P34C (Two Distinct Multipartite No-Go Theorems with Exact Primal & Dual Certificates + Matrix):
      * Theorem C1 — 65-Variable Finite-c_bulk Causal Fork LP (exact primal & dual verified):
        For classical common causes, free late settings at A & C, B's outcome fixed before A/C
        settings, and all relevant influences bounded by finite c_bulk = u > 0 in a preferred-
        frame metric (speed-indexed arrangement family: B finishes at d, L = u*d, bulk transit d,
        A/C start at 2.1*d, A-C transit 2*d > d), arbitrary B -> A, C broadcast is allowed and
        every such model satisfies |CHSH(A, C | b)| <= 2 and GHZ white-noise threshold
        v_max == 1/sqrt(2) (violated by GHZ 2*sqrt(2), v=1). Verified by BOTH HiGHS primal+dual
        vectors (duality gap < 1e-12, min reduced cost >= -1e-12) AND exact SymPy primal witness!
      * Theorem C2 — 205-Variable 3-Cut Svetlichny Bipartite-Signalling LP (stated SEPARATELY):
        Every convex mixture of arbitrary 2-way signalling inside one pair ({AB|C}, {AC|B},
        {BC|A}) with a local 3rd party obeys |S_3| <= 4 and v_max == 1/sqrt(2) vs GHZ 4*sqrt(2).
        Explicitly proved via SymPy counterexample (b = r^s, a = r^(xy), c = s^(yz)) that a
        causal Fork can lie OUTSIDE the 3-cut Svetlichny class (Fork not subset of S_2), which is
        precisely why Theorem C1 and Theorem C2 are separate theorems!
      * Paired 2-Party 1-Way (x, a)-Message Control (generic sampler, not Toner-Bacon 1-bit):
        reaches CHSH = 2*sqrt(2) with 0.0 operational signalling. Bulk-speed attribution explicitly
        qualified: c_bulk = oo conflicts with the finite-speed acoustic channel of our finite-
        compressibility 4D bulk (Probe 27, c_s^2 = 1/(rho*beta_S)) whenever collapse uses that
        acoustic carrier.
      * Honest 4-variant x 5-test matrix with explicit evidence_kind per cell, cell-independent
        predicates, dynamically generated basis/scope strings, and cryptographically tight offline
        validation of every count, absolute rate, repeated-trial identity, and LP primal/dual
        certificate.
"""

from __future__ import annotations

from fractions import Fraction
import hashlib
import itertools
import json
import math
import re
import time
import warnings
from pathlib import Path
from typing import Any, Dict, List, Tuple

import numpy as np
import scipy.optimize as spo
import sympy as sp

PROBE_VERSION = "probe34_v3"

ROOT = Path(__file__).resolve().parents[1]
RESULTS_DIR = ROOT / "results"
RESULTS_JSON = RESULTS_DIR / "probe34_3d_stage3_hybrid_db_build_and_kill_results.json"
STDOUT_TXT = RESULTS_DIR / "probe34_3d_stage3_hybrid_db_build_and_kill_stdout.txt"

C_LIGHT = 299792458.0
CHSH_LOCAL_MAX = 2.0
CHSH_TSIRELSON = 2.0 * math.sqrt(2.0)
SVETLICHNY_BIPARTITE_MAX = 4.0
SVETLICHNY_GHZ = 4.0 * math.sqrt(2.0)
N_SHOTS = 16384

ALLOWED_STATUSES = {"PASS_LIVE", "FAIL_KILLED", "FORCED_UPGRADE", "OPEN_CONDITIONAL"}
ALLOWED_EVIDENCE_KINDS = {"LIVE_MEASUREMENT", "STIPULATED_CONTROL", "THEOREM_INFERENCE"}
STATUS_SHORT = {
    "PASS_LIVE": "PASS",
    "FAIL_KILLED": "KILL",
    "FORCED_UPGRADE": "UPGR",
    "OPEN_CONDITIONAL": "COND",
}
VARIANT_KEYS = (
    "db1_uniform_phase_bulk_drain",
    "db2_gaussian_hum_exp_bulk_drain",
    "db3_3d_field_born_null_renorm",
    "db3_6d_config_finite_cbulk",
)
TEST_KEYS = (
    "equal_arm_bs1_malus_and_bs2",
    "unequal_arm_10m_48m_high_eff",
    "bell_no_ftl_telegraph",
    "two_photon_hom_0pct_coinc",
    "multipartite_finite_cbulk_fork_svet",
)


def compute_script_sha256() -> str:
    return hashlib.sha256(Path(__file__).read_bytes()).hexdigest()


def _to_finite_float(x: Any) -> Tuple[bool, float]:
    if isinstance(x, bool) or not isinstance(x, (int, float)):
        return False, 0.0
    try:
        val = float(x)
    except (OverflowError, ValueError, TypeError):
        return False, 0.0
    if not math.isfinite(val):
        return False, 0.0
    return True, val


def _is_finite_real(x: Any) -> bool:
    ok, _ = _to_finite_float(x)
    return ok


def _is_int(x: Any) -> bool:
    return type(x) is int


def _is_bool(x: Any, expected: Any = None) -> bool:
    if type(x) is not bool:
        return False
    if expected is not None and x is not expected:
        return False
    return True


def _exact_keys(d: Any, expected: set) -> bool:
    return isinstance(d, dict) and set(d.keys()) == expected


def _halton_seq(n_pts: int, base: int) -> np.ndarray:
    """Deterministic Van der Corput / Halton low-discrepancy sequence in (0, 1) (ZERO RNG)."""
    out = np.zeros(n_pts, dtype=np.float64)
    for i in range(1, n_pts + 1):
        f = 1.0
        r = 0.0
        idx = i
        while idx > 0:
            f /= float(base)
            r += f * (idx % base)
            idx //= base
        out[i - 1] = r
    return out


def _det_exp_unit(n_pts: int, base: int) -> np.ndarray:
    """Exact deterministic Exp(1) samples = |h|^2 / v_h of isotropic complex Gaussian hum (ZERO RNG)."""
    u = np.clip(_halton_seq(n_pts, base), 1.0e-12, 1.0 - 1.0e-12)
    return -np.log(u)


# =============================================================================
# SHARED EXACT LP PROBLEM CONSTRUCTORS (USED BY BOTH SOLVER AND VALIDATOR)
# =============================================================================

def _build_ghz_target_tables() -> Tuple[np.ndarray, np.ndarray]:
    I2 = np.eye(2, dtype=np.complex128)
    X = np.array([[0.0, 1.0], [1.0, 0.0]], dtype=np.complex128)
    Y = np.array([[0.0, -1.0j], [1.0j, 0.0]], dtype=np.complex128)
    Z = np.array([[1.0, 0.0], [0.0, -1.0]], dtype=np.complex128)
    ghz = np.zeros(8, dtype=np.complex128)
    ghz[0] = 1.0 / math.sqrt(2.0)
    ghz[7] = 1.0 / math.sqrt(2.0)

    def proj(op: np.ndarray, out_bit: int) -> np.ndarray:
        return 0.5 * (I2 + (1.0 if out_bit == 0 else -1.0) * op)

    def build_q_dist(A_ops: List[np.ndarray], B_ops: List[np.ndarray], C_ops: List[np.ndarray]) -> np.ndarray:
        P = np.zeros((2, 2, 2, 2, 2, 2), dtype=np.float64)
        for x, y, z in itertools.product((0, 1), repeat=3):
            for a, b, c in itertools.product((0, 1), repeat=3):
                M = np.kron(np.kron(proj(A_ops[x], a), proj(B_ops[y], b)), proj(C_ops[z], c))
                P[a, b, c, x, y, z] = float(np.real(ghz.conj() @ M @ ghz))
        return P

    P_fork = build_q_dist([Z, X], [X, Y], [(Z + X) / math.sqrt(2.0), (Z - X) / math.sqrt(2.0)])
    P_svet = build_q_dist([X, Y], [(X - Y) / math.sqrt(2.0), (X + Y) / math.sqrt(2.0)], [X, Y])
    return P_fork, P_svet


def _build_fork_lp_matrices(P_fork: np.ndarray) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Exact 65-variable LP for the finite-c_bulk Fork causal polytope (B first, A & C v-spacelike)."""
    strats_ac = list(itertools.product((0, 1), repeat=4))
    n_v = 65
    A_list: List[np.ndarray] = []
    b_list: List[float] = []
    for y in (0, 1):
        row = np.zeros(n_v, dtype=np.float64)
        for b in (0, 1):
            for l_i in range(16):
                row[y * 32 + b * 16 + l_i] = 1.0
        A_list.append(row)
        b_list.append(1.0)
    for a, b, c, x, y, z in itertools.product((0, 1), repeat=6):
        row = np.zeros(n_v, dtype=np.float64)
        for l_i, (a0, a1, c0, c1) in enumerate(strats_ac):
            if (a0 if x == 0 else a1) == a and (c0 if z == 0 else c1) == c:
                row[y * 32 + b * 16 + l_i] = 1.0
        row[64] = -(P_fork[a, b, c, x, y, z] - 0.125)
        A_list.append(row)
        b_list.append(0.125)
    c_vec = np.zeros(n_v, dtype=np.float64)
    c_vec[64] = -1.0
    return np.array(A_list, dtype=np.float64), np.array(b_list, dtype=np.float64), c_vec


def _build_svetlichny_lp_matrices(P_svet: np.ndarray) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Exact 205-variable LP for the 3-cut Svetlichny bipartite-signalling polytope ({AB|C}, {AC|B}, {BC|A})."""
    n_v = 205

    def idx_w(cid: int, k: int) -> int:
        return cid * 68 + k

    def idx_u(cid: int, k: int, pi: int, po: int) -> int:
        return cid * 68 + 4 + k * 16 + pi * 4 + po

    strats_1 = list(itertools.product((0, 1), repeat=2))
    A_list: List[np.ndarray] = []
    b_list: List[float] = []
    row_sum = np.zeros(n_v, dtype=np.float64)
    for cid in range(3):
        for k in range(4):
            row_sum[idx_w(cid, k)] = 1.0
    A_list.append(row_sum)
    b_list.append(1.0)
    for cid in range(3):
        for k in range(4):
            for pi in range(4):
                row = np.zeros(n_v, dtype=np.float64)
                row[idx_w(cid, k)] = -1.0
                for po in range(4):
                    row[idx_u(cid, k, pi, po)] = 1.0
                A_list.append(row)
                b_list.append(0.0)
    for a, b, c, x, y, z in itertools.product((0, 1), repeat=6):
        row = np.zeros(n_v, dtype=np.float64)
        for k, (o0, o1) in enumerate(strats_1):
            if (o0 if z == 0 else o1) == c:
                row[idx_u(0, k, x * 2 + y, a * 2 + b)] += 1.0
            if (o0 if y == 0 else o1) == b:
                row[idx_u(1, k, x * 2 + z, a * 2 + c)] += 1.0
            if (o0 if x == 0 else o1) == a:
                row[idx_u(2, k, y * 2 + z, b * 2 + c)] += 1.0
        row[204] = -(P_svet[a, b, c, x, y, z] - 0.125)
        A_list.append(row)
        b_list.append(0.125)
    c_vec = np.zeros(n_v, dtype=np.float64)
    c_vec[204] = -1.0
    return np.array(A_list, dtype=np.float64), np.array(b_list, dtype=np.float64), c_vec


def _exact_lp_cert_metrics(
    A_eq: np.ndarray,
    b_eq: np.ndarray,
    c_vec: np.ndarray,
    x_list: List[float],
    y_list: List[float],
) -> Tuple[float, float, float, float, float]:
    """Exact rational Fraction evaluation of LP primal/dual optimality (immune to float cancellation!)."""
    n_eq, n_var = A_eq.shape
    xf = [Fraction(float(v)) for v in x_list]
    yf = [Fraction(float(v)) for v in y_list]
    row_nz: List[List[Tuple[int, Fraction]]] = [[] for _ in range(n_eq)]
    col_nz: List[List[Tuple[int, Fraction]]] = [[] for _ in range(n_var)]
    for i in range(n_eq):
        for j in range(n_var):
            v = float(A_eq[i, j])
            if v != 0.0:
                fv = Fraction(v)
                row_nz[i].append((j, fv))
                col_nz[j].append((i, fv))
    p_res = max(abs(sum(fv * xf[j] for j, fv in row_nz[i]) - Fraction(float(b_eq[i]))) for i in range(n_eq))
    p_min = min(xf)
    d_min = min(Fraction(float(c_vec[j])) - sum(fv * yf[i] for i, fv in col_nz[j]) for j in range(n_var))
    cx = sum(Fraction(float(c_vec[j])) * xf[j] for j in range(n_var) if float(c_vec[j]) != 0.0)
    by = sum(Fraction(float(b_eq[i])) * yf[i] for i in range(n_eq) if float(b_eq[i]) != 0.0)
    gap = abs(cx - by)
    v_x = -cx
    return float(v_x), float(p_res), float(p_min), float(d_min), float(gap)


# =============================================================================
# CANONICAL TEXT CONSTRUCTORS (VALIDATED FOR EXACT MATCH — ZERO FREE-TEXT DRIFT)
# =============================================================================

def _canonical_p34b_scope_note(a_eq_p11: float, db2_p11: float, b_lo_p11: float, b_own_vis: float, db1_p11: float) -> str:
    return (
        f"Quarter-bound theorem P(1,1) >= 25% (V <= 50%) holds for uniform random relative phase and "
        f"two conditionally independent Born-proportional clicks on a 3D single-field intensity "
        f"(live DB-3a={100*a_eq_p11:.2f}%, renewed-race DB-2={100*db2_p11:.2f}%); single-click Born "
        f"consistency alone does not force conditional independence nor does source independence alone "
        f"force uniform phase. Local 1-unit drain DB-3b gives P(1,1)={100*b_lo_p11:.2f}% (own-model "
        f"visibility {100*b_own_vis:.2f}% vs P11_dist=100%, failing both ideal endpoints and first-drain "
        f"weak-port energy balance); nonlinear DB-1 (already dead on single-photon tests) gives {100*db1_p11:.2f}%. "
        f"The 6D two-boson calculation is a bosonic benchmark, not a uniqueness proof for 6D."
    )


def _canonical_2party_note(chsh_val: float, sig_err: float) -> str:
    return (
        f"Generic 2-party 1-way (x,a)-message sampler (not the 1-bit Toner-Bacon protocol): "
        f"reaches CHSH={chsh_val:.4f} with operational signalling error={sig_err:.1e} when the "
        f"message arrives before the second party fires (fixed-distance unsynchronized tests; a "
        f"speed-indexed 2-party separation can prevent arrival too, whereas Theorem C1 shows classical "
        f"common causes still fail at v_max=1/sqrt(2) even with arbitrary B->A,C broadcast)."
    )


def _canonical_final_diagnosis(
    db2_uneq_95: float,
    db2_ftl_95: float,
    db3a_p11: float,
    db3b_p11: float,
    fork_vmax: float,
    svet_vmax: float,
) -> str:
    return (
        f"DB-2 reproduces equal-arm P_A=R & MZI conditional on supplied U_BS, T_i=E_i/I_i hazard, "
        f"synchronized arrival, joint ratio law E_A/E_B (marginals alone insufficient), and imposed "
        f"tau_drain=0 antibunching (propagated finite-speed veto gives 1-exp(-tau/2)>0 coincidences), "
        f"but fails disjoint-gate unequal arms ({db2_uneq_95:.2f}x at eta=95% vs ideal 1.00x) and Bell "
        f"steering contrast (+{100*db2_ftl_95:.2f}% X-Z). Stipulated matched-efficiency DB-3 reproduces "
        f"0.00% exact X-Z contrast as a linear Born instrument, while uniform-phase cond-indep 3D HOM "
        f"stays >=25% (DB-3a={100*db3a_p11:.2f}%; local DB-3b={100*db3b_p11:.2f}% with P11_dist=100%). "
        f"Separately, Theorem C1 (Fork LP, exact rational primal+dual certified v_max={fork_vmax:.6f}) "
        f"excludes classical-common-cause finite-c_bulk models (obeying conditional A/C factorization "
        f"given lambda, y, b with free late settings and fixed early B outcome) across speed-indexed "
        f"Fork arrangements (a genuine quantum common cause reproduces GHZ without A-C messaging); "
        f"Theorem C2 (3-cut Svetlichny LP, v_max={svet_vmax:.6f}) separately bounds bipartite-signalling "
        f"mixtures (Fork not subset of S_2). Strictly infinite c_bulk conflicts with Probe 27's acoustic "
        f"channel c_s^2=1/(rho*beta_S) whenever collapse uses that acoustic carrier."
    )


# =============================================================================
# MODULE P34A: BUILD DB-1 & DB-2 -> UNEQUAL-ARM & SIGNED BELL STEERING KILLS
# =============================================================================

def _sympy_p34a_proofs() -> Dict[str, bool]:
    R, kap, eta, tau = sp.symbols("R kap eta tau", positive=True)
    x, y = sp.symbols("x y", nonnegative=True)

    # 1) DB-1 uniform race vs DB-2 independent Exp(1) race on equal-arm BS1
    r_small = sp.Rational(1, 4)
    p_unif_r25 = sp.integrate(sp.integrate(1, (x, 0, y * r_small / (1 - r_small))), (y, 0, 1))
    s_pos = sp.Symbol("s_pos", positive=True)
    p_exp_s = sp.simplify(sp.integrate(sp.exp(-y) * (1 - sp.exp(-y * s_pos)), (y, 0, sp.oo)))
    proof_race = bool(
        p_unif_r25 == sp.Rational(1, 6)
        and sp.simplify(p_exp_s - s_pos / (1 + s_pos)) == 0
    )

    # 2) Propagated finite-speed veto coincidence probability at R=1/2 (I_A = I_B = 1/2):
    #    E_A, E_B iid Exp(1), T_A = 2 E_A, T_B = 2 E_B -> P(|T_A - T_B| < tau) = 1 - exp(-tau/2) > 0!
    p_coinc_tau = sp.simplify(
        2 * sp.integrate(sp.exp(-x) * sp.integrate(sp.exp(-y), (y, x, x + tau / 2)), (x, 0, sp.oo))
    )
    proof_prop_veto = bool(sp.simplify(p_coinc_tau - (1 - sp.exp(-tau / 2))) == 0)

    # 3) Disjoint-gate unequal-arm DB-2 near/far ratio at R=1/2, efficiency eta = 1 - exp(-kap):
    p_near_k = 1 - sp.exp(-kap / 2)
    p_far_k = sp.exp(-kap / 2) * (1 - sp.exp(-kap / 2))
    eff_k = sp.simplify(p_near_k + p_far_k)
    ratio_k = sp.simplify(p_near_k / p_far_k)
    ratio_eta = sp.simplify(ratio_k.subs(kap, -sp.log(1 - eta)))
    proof_uneq_bias = bool(
        sp.simplify(eff_k - (1 - sp.exp(-kap))) == 0
        and sp.simplify(ratio_k - sp.exp(kap / 2)) == 0
        and sp.simplify(ratio_eta - 1 / sp.sqrt(1 - eta)) == 0
    )

    # 4) Sequential independent linear trials without conditional renormalization vs with renormalization:
    eff_no_null = sp.expand(R + (1 - R) ** 2)
    eff_with_null = sp.expand(R + (1 - R) * 1)
    proof_null_renorm = bool(
        sp.simplify(eff_no_null - (1 - R + R**2)) == 0
        and eff_no_null.subs(R, sp.Rational(1, 2)) == sp.Rational(3, 4)
        and eff_with_null == 1
    )

    # 5) Exact signed (X - Z) Bell steering contrasts for DB-1, DB-2, and matched-efficiency DB-3 for ANY eta:
    #    t_s = sqrt(1 - eta) in (0, 1) => eta = 1 - t_s^2
    t_s = sp.Symbol("t_s", positive=True)
    eta_sub = 1 - t_s**2
    # DB-2 near (X - Z): (1 - t_s) - eta/2 = +(1 - t_s)^2 / 2
    delta_db2_near = sp.simplify((1 - t_s) - eta_sub / 2)
    # DB-1 far (X - Z): (1 - eta/2)*(eta/2) - eta/2 = -eta^2 / 4
    delta_db1_far = sp.simplify((1 - eta / 2) * (eta / 2) - eta / 2)
    # Matched-efficiency DB-3 (inefficient linear Born instrument):
    #   Z: P_near = eta/2, P_far = eta/2
    #   X: P_near = eta/2, P_far = (1 - eta/2) * [(eta/2) / (1 - eta/2)] = eta/2 => BOTH X - Z == 0 for ALL eta!
    p3_near_X = eta / 2
    p3_far_cond = (eta / 2) / (1 - eta / 2)
    p3_far_X = sp.simplify((1 - p3_near_X) * p3_far_cond)
    delta_db3_near = sp.simplify(p3_near_X - eta / 2)
    delta_db3_far = sp.simplify(p3_far_X - eta / 2)
    proof_bell_signed = bool(
        sp.simplify(delta_db2_near - sp.Rational(1, 2) * (1 - t_s) ** 2) == 0
        and sp.simplify(delta_db1_far + eta**2 / 4) == 0
        and delta_db3_near == 0
        and delta_db3_far == 0
    )

    return {
        "db1_uniform_fails_malus_vs_db2_exp_exact_born": proof_race,
        "db2_propagated_veto_coincidence_1_minus_exp_half_tau": proof_prop_veto,
        "db2_unequal_arm_causal_near_far_bias_exact": proof_uneq_bias,
        "linear_click_requires_conditional_renorm_for_unit_eff": proof_null_renorm,
        "bell_steering_signed_X_minus_Z_contrasts_db1_db2_db3": proof_bell_signed,
    }


def _run_live_db1_db2_db3_single_photon() -> Dict[str, Any]:
    n_shots = N_SHOTS
    u_a = _halton_seq(n_shots, 2)
    u_b = _halton_seq(n_shots, 3)
    e_a = _det_exp_unit(n_shots, 2)
    e_b = _det_exp_unit(n_shots, 3)
    u_db3_eq = _halton_seq(n_shots, 13)

    # 1) Equal-arm BS1 Malus scan (R = 0.50, 0.25, 0.01) across DB-1, DB-2 (tau_drain=0), and DB-3 (stipulated linear Born)
    equal_arm_rows: List[Dict[str, Any]] = []
    for R_val in (0.50, 0.25, 0.01):
        u_bs1 = np.array(
            [[1.0j * math.sqrt(R_val), math.sqrt(1.0 - R_val)],
             [math.sqrt(1.0 - R_val), 1.0j * math.sqrt(R_val)]],
            dtype=np.complex128,
        )
        e_out = u_bs1 @ np.array([1.0 + 0.0j, 0.0 + 0.0j], dtype=np.complex128)
        ia = float(abs(e_out[0]) ** 2)
        ib = float(abs(e_out[1]) ** 2)

        tA_1 = u_a / ia
        tB_1 = u_b / ib
        nA_1 = int(np.sum(tA_1 < tB_1))
        nB_1 = int(np.sum(tB_1 < tA_1))
        pA_1 = nA_1 / float(n_shots)
        pA_1_exact = R_val / (2.0 * (1.0 - R_val))

        tA_2 = e_a / ia
        tB_2 = e_b / ib
        nA_2 = int(np.sum(tA_2 < tB_2))
        nB_2 = int(np.sum(tB_2 < tA_2))
        nC_2 = int(np.sum(tA_2 == tB_2))
        pA_2 = nA_2 / float(n_shots)

        # Stipulated DB-3 linear Born equal-arm control: port A fires iff u_db3_eq < I_A
        nA_3 = int(np.sum(u_db3_eq < ia))
        nB_3 = n_shots - nA_3
        pA_3 = nA_3 / float(n_shots)

        equal_arm_rows.append({
            "reflectance_R": float(R_val),
            "db1_n_a": nA_1,
            "db1_n_b": nB_1,
            "db1_p_a": float(pA_1),
            "db1_exact_p_a": float(pA_1_exact),
            "db1_abs_err_vs_born": float(abs(pA_1 - R_val)),
            "db2_n_a": nA_2,
            "db2_n_b": nB_2,
            "db2_n_coinc_instant_global_winner": nC_2,
            "db2_p_a": float(pA_2),
            "db2_abs_err_vs_born": float(abs(pA_2 - R_val)),
            "db3_n_a": nA_3,
            "db3_n_b": nB_3,
            "db3_p_a": float(pA_3),
            "db3_abs_err_vs_born": float(abs(pA_3 - R_val)),
        })

    # Explicit DB-2 assumption controls:
    # (a) Propagated finite-speed veto at R=0.50 (I_A = I_B = 0.5) with tau_drain = 0.2 -> P_coinc = 1 - exp(-0.1) = 9.52%!
    tau_drain = 0.20
    tA_50 = e_a / 0.5
    tB_50 = e_b / 0.5
    n_coinc_prop = int(np.sum(np.abs(tA_50 - tB_50) < tau_drain))
    p_coinc_prop = n_coinc_prop / float(n_shots)
    p_coinc_prop_exact = 1.0 - math.exp(-0.5 * tau_drain)
    # (b) Correlated-hum counterexample (E_A == E_B at R=0.25): preserves Exp(1) marginals but gives P_A = 0.0!
    n_a_corr_hum = int(np.sum((e_a / 0.25) < (e_a / 0.75)))
    db2_assumption_controls = {
        "propagated_veto_tau_drain": tau_drain,
        "propagated_veto_n_coinc": n_coinc_prop,
        "propagated_veto_p_coinc_sim": float(p_coinc_prop),
        "propagated_veto_p_coinc_exact": float(p_coinc_prop_exact),
        "correlated_hum_r25_n_a": n_a_corr_hum,
        "correlated_hum_r25_p_a": float(n_a_corr_hum / float(n_shots)),
    }

    # Matrix-propagated closed MZI (BS1 + phase phi + BS2) for BOTH DB-2 and DB-3 controls
    u_50 = (1.0 / math.sqrt(2.0)) * np.array([[1.0, 1.0j], [1.0j, 1.0]], dtype=np.complex128)
    e_mzi_0 = u_50 @ np.diag([1.0 + 0.0j, 1.0 + 0.0j]) @ u_50 @ np.array([1.0 + 0.0j, 0.0 + 0.0j])
    ia_mzi_0 = float(abs(e_mzi_0[0]) ** 2)
    ib_mzi_0 = float(abs(e_mzi_0[1]) ** 2)
    tA_mzi_0 = np.full(n_shots, np.inf) if ia_mzi_0 <= 1e-24 else (e_a / ia_mzi_0)
    tB_mzi_0 = np.full(n_shots, np.inf) if ib_mzi_0 <= 1e-24 else (e_b / ib_mzi_0)
    bs2_db2_n_a = int(np.sum(tA_mzi_0 < tB_mzi_0))
    bs2_db2_n_b = int(np.sum(tB_mzi_0 < tA_mzi_0))
    bs2_db3_n_a = int(np.sum(u_db3_eq < ia_mzi_0))
    bs2_db3_n_b = n_shots - bs2_db3_n_a

    e_mzi_q = u_50 @ np.diag([1.0 + 0.0j, 1.0j]) @ u_50 @ np.array([1.0 + 0.0j, 0.0 + 0.0j])
    ia_mzi_q = float(abs(e_mzi_q[0]) ** 2)
    ib_mzi_q = float(abs(e_mzi_q[1]) ** 2)
    bs2_q_n_a = int(np.sum((e_a / ia_mzi_q) < (e_b / ib_mzi_q)))
    bs2_q_n_b = int(np.sum((e_b / ib_mzi_q) < (e_a / ia_mzi_q)))
    bs2_db3_q_n_a = int(np.sum(u_db3_eq < ia_mzi_q))

    # 2) KILL-WALL 1: Disjoint-gate unequal arms (near gate strictly precedes far gate, veto before far gate) at R = 0.50
    uneq_rows: List[Dict[str, Any]] = []
    for eta_val in (0.50, 0.90, 0.95, 0.99):
        kap_v = -math.log(1.0 - eta_val)
        c_near = e_a < (0.5 * kap_v)
        c_far = (~c_near) & (e_b < (0.5 * kap_v))
        n_near = int(np.sum(c_near))
        n_far = int(np.sum(c_far))
        n_miss = n_shots - n_near - n_far
        p_near = n_near / float(n_shots)
        p_far = n_far / float(n_shots)
        ratio_sim = p_near / max(1e-12, p_far)
        ratio_exact = 1.0 / math.sqrt(1.0 - eta_val)
        uneq_rows.append({
            "detector_efficiency_eta": float(eta_val),
            "kappa": float(kap_v),
            "n_near_10m": n_near,
            "n_far_48m": n_far,
            "n_missed": n_miss,
            "p_near_10m": float(p_near),
            "p_far_48m": float(p_far),
            "near_over_far_ratio_sim": float(ratio_sim),
            "near_over_far_ratio_exact": float(ratio_exact),
            "ratio_rel_err": float(abs(ratio_sim - ratio_exact) / ratio_exact),
        })

    # Sequential independent linear trials P = I/I0 WITHOUT conditional renormalization at R = 0.50
    lin_near = u_a < 0.5
    lin_far = (~lin_near) & (u_b < 0.5)
    n_ln_near = int(np.sum(lin_near))
    n_ln_far = int(np.sum(lin_far))
    lin_no_null = {
        "n_near_10m": n_ln_near,
        "n_far_48m": n_ln_far,
        "n_missed": int(n_shots - n_ln_near - n_ln_far),
        "p_near_10m": float(n_ln_near / float(n_shots)),
        "p_far_48m": float(n_ln_far / float(n_shots)),
        "total_efficiency": float((n_ln_near + n_ln_far) / float(n_shots)),
        "exact_efficiency": 0.75,
        "near_over_far_ratio": float(n_ln_near / max(1, n_ln_far)),
    }

    # 3) KILL-WALL 2: Bell Steering Contrasts at Matched eta = 0.95 (UNIFORM SIGNED CONVENTION: X - Z!)
    #    Alice's equiprobable outcomes and steered Bob ensembles (Z -> |0>/|1>, X -> |+>/|->) are supplied inputs;
    #    an operational FTL telegraph additionally requires the steered preparation to reach Bob spacelike to Alice.
    eta_ftl = 0.95
    kap_ftl = -math.log(1.0 - eta_ftl)
    u_alice = _halton_seq(n_shots, 5)
    u_det_near = _halton_seq(n_shots, 7)
    u_det_far = _halton_seq(n_shots, 11)
    alice_bit = (u_alice < 0.5)

    # DB-1 at eta = 0.95: u < eta * I (far-arm signed X - Z contrast = -0.25 * eta^2 = -22.56%!)
    bob_Z_near_db1 = alice_bit & (u_a < eta_ftl)
    bob_Z_far_db1 = (~alice_bit) & (u_b < eta_ftl)
    bob_X_near_db1 = u_a < (0.5 * eta_ftl)
    bob_X_far_db1 = (~bob_X_near_db1) & (u_b < (0.5 * eta_ftl))
    n1nz, n1fz = int(np.sum(bob_Z_near_db1)), int(np.sum(bob_Z_far_db1))
    n1nx, n1fx = int(np.sum(bob_X_near_db1)), int(np.sum(bob_X_far_db1))
    p1fz, p1fx = n1fz / float(n_shots), n1fx / float(n_shots)
    ftl_contrast_db1_far_X_minus_Z_sim = float(p1fx - p1fz)
    ftl_contrast_db1_far_X_minus_Z_exact = float(-0.25 * eta_ftl * eta_ftl)
    db1_uneq_eff_eta95 = float((n1nx + n1fx) / float(n_shots))
    db1_uneq_ratio_eta95 = float(n1nx / max(1, n1fx))

    # DB-2 at eta = 0.95: near-arm signed X - Z contrast = +(1 - sqrt(1 - eta))^2 / 2 = +30.14%!
    # Note: Alice X uses the EXACT same trials & thresholds (e_a, e_b < 0.5*kap_ftl) as uneq_rows[2]!
    bob_Z_near_db2 = alice_bit & (e_a < kap_ftl)
    bob_Z_far_db2 = (~alice_bit) & (e_b < kap_ftl)
    bob_X_near_db2 = e_a < (0.5 * kap_ftl)
    bob_X_far_db2 = (~bob_X_near_db2) & (e_b < (0.5 * kap_ftl))
    n2nz, n2fz = int(np.sum(bob_Z_near_db2)), int(np.sum(bob_Z_far_db2))
    n2nx, n2fx = int(np.sum(bob_X_near_db2)), int(np.sum(bob_X_far_db2))
    p2nz, p2fz = n2nz / float(n_shots), n2fz / float(n_shots)
    p2nx, p2fx = n2nx / float(n_shots), n2fx / float(n_shots)
    ftl_contrast_db2_near_X_minus_Z_sim = float(p2nx - p2nz)
    ftl_contrast_db2_near_X_minus_Z_exact = float(0.5 * (1.0 - math.sqrt(1.0 - eta_ftl)) ** 2)

    # DB-3 Matched-Efficiency Linear Born Probability Control at eta = 0.95:
    bob_Z_near_db3 = alice_bit & (u_det_near < eta_ftl)
    bob_Z_far_db3 = (~alice_bit) & (u_det_far < eta_ftl)
    bob_X_near_db3 = u_a < (0.5 * eta_ftl)
    p_far_cond_db3 = (0.5 * eta_ftl) / (1.0 - 0.5 * eta_ftl)  # exact 19/21 at eta=0.95
    bob_X_far_db3 = (~bob_X_near_db3) & (u_det_far < p_far_cond_db3)
    n3nz, n3fz = int(np.sum(bob_Z_near_db3)), int(np.sum(bob_Z_far_db3))
    n3nx, n3fx = int(np.sum(bob_X_near_db3)), int(np.sum(bob_X_far_db3))
    p3nz, p3fz = n3nz / float(n_shots), n3fz / float(n_shots)
    p3nx, p3fx = n3nx / float(n_shots), n3fx / float(n_shots)
    db3_near_X_minus_Z = float(p3nx - p3nz)
    db3_far_X_minus_Z = float(p3fx - p3fz)
    db3_max_abs_contrast = float(max(abs(db3_near_X_minus_Z), abs(db3_far_X_minus_Z)))

    return {
        "n_shots": n_shots,
        "equal_arm_bs1_malus_comparison": equal_arm_rows,
        "db2_race_assumption_controls": db2_assumption_controls,
        "closed_bs1_bs2_mzi_controls": {
            "mzi_phi0_i_a": ia_mzi_0,
            "mzi_phi0_i_b": ib_mzi_0,
            "db2_n_a_dark_port": bs2_db2_n_a,
            "db2_n_b_bright_port": bs2_db2_n_b,
            "db2_p_a": float(bs2_db2_n_a / float(n_shots)),
            "db2_p_b": float(bs2_db2_n_b / float(n_shots)),
            "db2_mzi_phi_pi_over_2_n_a": bs2_q_n_a,
            "db2_mzi_phi_pi_over_2_n_b": bs2_q_n_b,
            "db2_mzi_phi_pi_over_2_p_a": float(bs2_q_n_a / float(n_shots)),
            "db3_n_a_dark_port": bs2_db3_n_a,
            "db3_n_b_bright_port": bs2_db3_n_b,
            "db3_mzi_phi_pi_over_2_n_a": bs2_db3_q_n_a,
            "db3_mzi_phi_pi_over_2_p_a": float(bs2_db3_q_n_a / float(n_shots)),
        },
        "unequal_arm_10m_48m_db2_kill_scan": uneq_rows,
        "unequal_arm_linear_without_null_renorm_50_50": lin_no_null,
        "bell_steering_contrast_eta95": {
            "eta": eta_ftl,
            "db1_n_bob_near_given_alice_Z": n1nz,
            "db1_n_bob_far_given_alice_Z": n1fz,
            "db1_n_bob_near_given_alice_X": n1nx,
            "db1_n_bob_far_given_alice_X": n1fx,
            "db1_p_bob_near_given_alice_Z": float(n1nz / float(n_shots)),
            "db1_unequal_eff_eta95": db1_uneq_eff_eta95,
            "db1_unequal_near_over_far_eta95": db1_uneq_ratio_eta95,
            "db1_far_contrast_X_minus_Z_sim": ftl_contrast_db1_far_X_minus_Z_sim,
            "db1_far_contrast_X_minus_Z_exact": ftl_contrast_db1_far_X_minus_Z_exact,
            "db2_n_bob_near_given_alice_Z": n2nz,
            "db2_n_bob_far_given_alice_Z": n2fz,
            "db2_n_bob_near_given_alice_X": n2nx,
            "db2_n_bob_far_given_alice_X": n2fx,
            "db2_p_bob_near_given_alice_Z": p2nz,
            "db2_p_bob_far_given_alice_Z": p2fz,
            "db2_p_bob_near_given_alice_X": p2nx,
            "db2_p_bob_far_given_alice_X": p2fx,
            "db2_near_contrast_X_minus_Z_sim": ftl_contrast_db2_near_X_minus_Z_sim,
            "db2_near_contrast_X_minus_Z_exact": ftl_contrast_db2_near_X_minus_Z_exact,
            "db2_near_contrast_abs_err": float(abs(ftl_contrast_db2_near_X_minus_Z_sim - ftl_contrast_db2_near_X_minus_Z_exact)),
            "db3_n_bob_near_given_alice_Z": n3nz,
            "db3_n_bob_far_given_alice_Z": n3fz,
            "db3_n_bob_near_given_alice_X": n3nx,
            "db3_n_bob_far_given_alice_X": n3fx,
            "db3_p_bob_near_given_alice_Z": p3nz,
            "db3_p_bob_far_given_alice_Z": p3fz,
            "db3_p_bob_near_given_alice_X": p3nx,
            "db3_p_bob_far_given_alice_X": p3fx,
            "db3_near_contrast_X_minus_Z": db3_near_X_minus_Z,
            "db3_far_contrast_X_minus_Z": db3_far_X_minus_Z,
            "db3_max_abs_contrast": db3_max_abs_contrast,
        },
    }


def run_p34a() -> Dict[str, Any]:
    sym = _sympy_p34a_proofs()
    sim = _run_live_db1_db2_db3_single_photon()
    eq = sim["equal_arm_bs1_malus_comparison"]
    ac = sim["db2_race_assumption_controls"]
    mzi = sim["closed_bs1_bs2_mzi_controls"]
    un = sim["unequal_arm_10m_48m_db2_kill_scan"]
    ln = sim["unequal_arm_linear_without_null_renorm_50_50"]
    ftl = sim["bell_steering_contrast_eta95"]

    passed = bool(
        all(sym.values())
        and abs(eq[1]["db1_p_a"] - 1.0 / 6.0) < 0.01
        and eq[1]["db1_abs_err_vs_born"] > 0.07
        and all(row["db2_abs_err_vs_born"] < 0.005 and row["db2_n_coinc_instant_global_winner"] == 0 for row in eq)
        and all(row["db3_abs_err_vs_born"] < 0.005 for row in eq)
        and abs(ac["propagated_veto_p_coinc_sim"] - ac["propagated_veto_p_coinc_exact"]) < 0.008
        and ac["correlated_hum_r25_n_a"] == 0
        and mzi["db2_n_a_dark_port"] == 0 and mzi["db2_n_b_bright_port"] == sim["n_shots"]
        and abs(mzi["db2_mzi_phi_pi_over_2_p_a"] - 0.5) < 0.005
        and mzi["db3_n_a_dark_port"] == 0 and mzi["db3_n_b_bright_port"] == sim["n_shots"]
        and abs(mzi["db3_mzi_phi_pi_over_2_p_a"] - 0.5) < 0.005
        and all(row["ratio_rel_err"] < 0.02 for row in un)
        and un[2]["near_over_far_ratio_sim"] > 4.2
        and un[3]["near_over_far_ratio_sim"] > 9.5
        and abs(ln["total_efficiency"] - 0.75) < 0.01
        and ftl["db1_unequal_near_over_far_eta95"] > 1.85
        and abs(ftl["db1_far_contrast_X_minus_Z_sim"] - ftl["db1_far_contrast_X_minus_Z_exact"]) < 0.008
        and ftl["db2_near_contrast_X_minus_Z_sim"] > 0.29
        and ftl["db2_near_contrast_abs_err"] < 0.005
        and ftl["db3_max_abs_contrast"] < 0.005
    )
    return {
        "passed": passed,
        "sympy_p34a": sym,
        "coupled_db_single_photon_tests": sim,
    }


# =============================================================================
# MODULE P34B: TWO-PHOTON HOM KILL-WALL ON 3D FIELD MODELS VS BOSONIC BENCHMARK
# =============================================================================

def _sympy_p34b_proofs() -> Dict[str, bool]:
    A, B = sp.symbols("A B", positive=True)
    phi = sp.Symbol("phi", real=True)

    # 1) Exact quarter-bound for uniform random relative phase + two conditionally independent
    #    Born-proportional clicks on a balanced lossless splitter (covers DB-3a and renewed-race DB-2)
    I1 = sp.Rational(1, 2) * (A**2 + B**2 + 2 * A * B * sp.sin(phi))
    I2 = sp.Rational(1, 2) * (A**2 + B**2 - 2 * A * B * sp.sin(phi))
    p1 = I1 / (A**2 + B**2)
    p2 = I2 / (A**2 + B**2)
    p11_avg = sp.simplify(sp.integrate(2 * p1 * p2, (phi, 0, 2 * sp.pi)) / (2 * sp.pi))
    excess_over_quarter = sp.factor(p11_avg - sp.Rational(1, 4))
    p11_eq = sp.simplify(p11_avg.subs(B, A))
    v_hom_eq = sp.simplify((sp.Rational(1, 2) - p11_eq) / sp.Rational(1, 2))
    proof_general_lb = bool(
        p11_eq == sp.Rational(1, 4)
        and v_hom_eq == sp.Rational(1, 2)
        and sp.simplify(excess_over_quarter - (A**2 - B**2) ** 2 / (4 * (A**2 + B**2) ** 2)) == 0
    )

    # 2) Exact closed-form DB-3b (clipped local 1-unit port drain on equal-amplitude A=B=1):
    #    P(1,1) = 3/4 - 1/pi; own-model distinguishable baseline P(1,1)_dist = 1 => own visibility = 1/4 + 1/pi;
    #    external QM-baseline visibility = 2/pi - 1/2; mean weak-port energy shortfall = (4 - pi)/(4*pi)!
    s = sp.sin(phi)
    p11_loc_integrand = sp.expand(((1 + s) / 2) * (1 - s) + ((1 - s) / 2) * 1)
    p11_loc_avg = sp.simplify(sp.integrate(p11_loc_integrand, (phi, 0, sp.pi)) / sp.pi)
    v_hom_own = sp.simplify((1 - p11_loc_avg) / 1)
    v_hom_ext = sp.simplify((sp.Rational(1, 2) - p11_loc_avg) / sp.Rational(1, 2))
    shortfall_avg = sp.simplify(sp.integrate(((1 - s) / 2) * s, (phi, 0, sp.pi)) / sp.pi)
    proof_local_drain = bool(
        sp.simplify(p11_loc_avg - (sp.Rational(3, 4) - 1 / sp.pi)) == 0
        and sp.simplify(v_hom_own - (sp.Rational(1, 4) + 1 / sp.pi)) == 0
        and sp.simplify(v_hom_ext - (2 / sp.pi - sp.Rational(1, 2))) == 0
        and sp.simplify(shortfall_avg - (4 - sp.pi) / (4 * sp.pi)) == 0
    )

    # 3) Symmetric moments (3/8, 1/4, 3/8) & conspiratorial phase-locked control (phi == pi/2)
    p20_avg = sp.simplify(sp.integrate(p1.subs(B, A) ** 2, (phi, 0, 2 * sp.pi)) / (2 * sp.pi))
    p02_avg = sp.simplify(sp.integrate(p2.subs(B, A) ** 2, (phi, 0, 2 * sp.pi)) / (2 * sp.pi))
    p11_locked = sp.simplify((2 * p1 * p2).subs({B: A, phi: sp.pi / 2}))
    proof_moments = bool(
        p20_avg == sp.Rational(3, 8)
        and p02_avg == sp.Rational(3, 8)
        and sp.simplify(p20_avg + p02_avg + p11_eq - 1) == 0
        and p11_locked == 0
    )

    # 4) Exact bosonic two-photon benchmark (coherent exchange r^2 + t^2 == 0 and Bose factor sqrt(2) as inputs)
    r_c = sp.I / sp.sqrt(2)
    t_c = 1 / sp.sqrt(2)
    amp_11_6d = sp.simplify(r_c * r_c + t_c * t_c)
    amp_20_6d = sp.simplify(sp.sqrt(2) * r_c * t_c)
    amp_02_6d = sp.simplify(sp.sqrt(2) * t_c * r_c)
    p20_6d = sp.simplify(amp_20_6d * sp.conjugate(amp_20_6d))
    p02_6d = sp.simplify(amp_02_6d * sp.conjugate(amp_02_6d))
    p11_6d = sp.simplify(amp_11_6d * sp.conjugate(amp_11_6d))
    proof_boson_bench = bool(p11_6d == 0 and p20_6d == sp.Rational(1, 2) and p02_6d == sp.Rational(1, 2))

    return {
        "uniform_phase_cond_indep_3d_hom_quarter_bound": proof_general_lb,
        "db3b_local_1unit_port_drain_own_vis_and_shortfall": proof_local_drain,
        "db3_equal_amp_moments_and_phase_locked_control": proof_moments,
        "bosonic_two_photon_hom_benchmark": proof_boson_bench,
    }


def _run_live_db3_hom_kill_tests() -> Dict[str, Any]:
    n_shots = N_SHOTS
    phi_rel = 2.0 * np.pi * _halton_seq(n_shots, 2)
    u_c1 = _halton_seq(n_shots, 3)
    u_c2 = _halton_seq(n_shots, 5)

    def sim_3d_field_n2(amp_a: float, amp_b: float, ph_arr: np.ndarray, local_drain: bool) -> Dict[str, Any]:
        tot_I = amp_a**2 + amp_b**2
        I1 = 0.5 * (tot_I + 2.0 * amp_a * amp_b * np.sin(ph_arr))
        I2 = 0.5 * (tot_I - 2.0 * amp_a * amp_b * np.sin(ph_arr))
        p1_1 = I1 / (I1 + I2)
        c1_is_port1 = u_c1 < p1_1
        if not local_drain:
            p1_2 = p1_1
            shortfall = 0.0
        else:
            I1_after1 = np.maximum(0.0, I1 - 1.0)
            I2_after2 = np.maximum(0.0, I2 - 1.0)
            p1_after1 = I1_after1 / np.maximum(1e-30, I1_after1 + I2)
            p1_after2 = I1 / np.maximum(1e-30, I1 + I2_after2)
            p1_2 = np.where(c1_is_port1, p1_after1, p1_after2)
            i_clicked = np.where(c1_is_port1, I1, I2)
            shortfall = float(np.mean(1.0 - np.minimum(1.0, i_clicked)))
        c2_is_port1 = u_c2 < p1_2
        n20 = int(np.sum(c1_is_port1 & c2_is_port1))
        n02 = int(np.sum((~c1_is_port1) & (~c2_is_port1)))
        n11 = int(n_shots - n20 - n02)
        p11 = n11 / float(n_shots)
        p20 = n20 / float(n_shots)
        p02 = n02 / float(n_shots)
        out: Dict[str, Any] = {
            "n_20": n20,
            "n_11": n11,
            "n_02": n02,
            "p_20": float(p20),
            "p_11": float(p11),
            "p_02": float(p02),
            "hom_visibility_vs_qm_dist_0p5": float((0.5 - p11) / 0.5),
        }
        if local_drain:
            out["mean_weak_port_energy_shortfall"] = shortfall
        return out

    # 1) DB-3a (global 1/2 drain, A=B=1 -> P11 = 0.25, P20 = P02 = 0.375)
    db3a_eq = sim_3d_field_n2(1.0, 1.0, phi_rel, local_drain=False)

    # 2) Live DB-2 memoryless Exp(1) renewed-race HOM simulation (dedicated live measurement for DB-2!)
    e1_a, e1_b = _det_exp_unit(n_shots, 7), _det_exp_unit(n_shots, 11)
    e2_a, e2_b = _det_exp_unit(n_shots, 13), _det_exp_unit(n_shots, 17)
    I1_eq = 1.0 + np.sin(phi_rel)
    I2_eq = 1.0 - np.sin(phi_rel)
    c1_db2 = (e1_a / np.maximum(1e-15, I1_eq)) < (e1_b / np.maximum(1e-15, I2_eq))
    c2_db2 = (e2_a / np.maximum(1e-15, I1_eq)) < (e2_b / np.maximum(1e-15, I2_eq))
    n20_2 = int(np.sum(c1_db2 & c2_db2))
    n02_2 = int(np.sum((~c1_db2) & (~c2_db2)))
    n11_2 = int(n_shots - n20_2 - n02_2)
    p11_2 = n11_2 / float(n_shots)
    db2_hom = {
        "n_20": n20_2,
        "n_11": n11_2,
        "n_02": n02_2,
        "p_20": float(n20_2 / float(n_shots)),
        "p_11": float(p11_2),
        "p_02": float(n02_2 / float(n_shots)),
        "hom_visibility_vs_qm_dist_0p5": float((0.5 - p11_2) / 0.5),
    }

    # 3) DB-3a unequal amplitude check (A=2, B=1 -> exact 0.34 > 0.25)
    db3a_uneq = sim_3d_field_n2(2.0, 1.0, phi_rel, local_drain=False)
    db3a_uneq["exact_p_11"] = 0.5 - (4.0 / 25.0)

    # 4) DB-3b local 1-unit port drain + its OWN distinguishable control (I1 = I2 = 1 -> P11_dist = 1.000!)
    db3b_loc = sim_3d_field_n2(1.0, 1.0, phi_rel, local_drain=True)
    db3b_dist_ctrl = sim_3d_field_n2(1.0, 1.0, np.zeros(n_shots, dtype=np.float64), local_drain=True)
    db3b_loc["exact_p_11"] = 0.75 - 1.0 / math.pi
    db3b_loc["own_dist_p_11"] = db3b_dist_ctrl["p_11"]
    db3b_loc["hom_visibility_vs_own_dist"] = float((db3b_dist_ctrl["p_11"] - db3b_loc["p_11"]) / db3b_dist_ctrl["p_11"])
    db3b_loc["exact_hom_visibility_vs_own_dist"] = 0.25 + 1.0 / math.pi
    db3b_loc["exact_mean_weak_port_energy_shortfall"] = (4.0 - math.pi) / (4.0 * math.pi)

    # 5) Nonlinear DB-1 uniform-phase renewed race (outside quarter-bound class; still P11 ~ 19.8%!)
    u1_a, u1_b = _halton_seq(n_shots, 7), _halton_seq(n_shots, 11)
    u2_a, u2_b = _halton_seq(n_shots, 13), _halton_seq(n_shots, 17)
    c1_db1 = (u1_a / np.maximum(1e-15, I1_eq)) < (u1_b / np.maximum(1e-15, I2_eq))
    c2_db1 = (u2_a / np.maximum(1e-15, I1_eq)) < (u2_b / np.maximum(1e-15, I2_eq))
    n20_1 = int(np.sum(c1_db1 & c2_db1))
    n02_1 = int(np.sum((~c1_db1) & (~c2_db1)))
    n11_1 = int(n_shots - n20_1 - n02_1)
    p11_1 = n11_1 / float(n_shots)
    db1_hom = {
        "n_20": n20_1,
        "n_11": n11_1,
        "n_02": n02_1,
        "p_20": float(n20_1 / float(n_shots)),
        "p_11": float(p11_1),
        "p_02": float(n02_1 / float(n_shots)),
        "hom_visibility_vs_qm_dist_0p5": float((0.5 - p11_1) / 0.5),
    }

    # 6) Global-drain distinguishable control (P11 = 0.50) & phase-locked conspiracy control (P11 = 0.0)
    dist_ctrl = sim_3d_field_n2(1.0, 1.0, np.zeros(n_shots, dtype=np.float64), local_drain=False)
    locked_ctrl = sim_3d_field_n2(1.0, 1.0, np.full(n_shots, 0.5 * math.pi, dtype=np.float64), local_drain=False)

    scope_note = _canonical_p34b_scope_note(
        db3a_eq["p_11"], db2_hom["p_11"], db3b_loc["p_11"], db3b_loc["hom_visibility_vs_own_dist"], db1_hom["p_11"]
    )
    return {
        "n_shots": n_shots,
        "db3a_global_drain_equal_amp_kill": db3a_eq,
        "db2_exp_race_equal_amp_hom_kill": db2_hom,
        "db3a_unequal_amp_2_vs_1_bound_check": db3a_uneq,
        "db3b_local_1unit_port_drain_kill": db3b_loc,
        "db3b_local_distinguishable_control": db3b_dist_ctrl,
        "db1_nonlinear_uniform_hom_check": db1_hom,
        "global_distinguishable_orthogonal_control": dist_ctrl,
        "phase_locked_conspiracy_control": locked_ctrl,
        "uniform_phase_cond_indep_3d_models_killed_on_hom": bool(
            db3a_eq["p_11"] > 0.24 and db2_hom["p_11"] > 0.24 and db3b_loc["p_11"] > 0.42
        ),
        "scope_note": scope_note,
    }


def run_p34b() -> Dict[str, Any]:
    sym = _sympy_p34b_proofs()
    sim = _run_live_db3_hom_kill_tests()
    a_eq = sim["db3a_global_drain_equal_amp_kill"]
    d2_h = sim["db2_exp_race_equal_amp_hom_kill"]
    a_un = sim["db3a_unequal_amp_2_vs_1_bound_check"]
    b_lo = sim["db3b_local_1unit_port_drain_kill"]
    b_dc = sim["db3b_local_distinguishable_control"]
    d1_h = sim["db1_nonlinear_uniform_hom_check"]
    dc = sim["global_distinguishable_orthogonal_control"]
    lc = sim["phase_locked_conspiracy_control"]

    passed = bool(
        all(sym.values())
        and abs(a_eq["p_11"] - 0.25) < 0.008 and abs(a_eq["p_20"] - 0.375) < 0.008 and abs(a_eq["p_02"] - 0.375) < 0.008
        and abs(d2_h["p_11"] - 0.25) < 0.008 and abs(d2_h["p_20"] - 0.375) < 0.008 and abs(d2_h["p_02"] - 0.375) < 0.008
        and abs(a_un["p_11"] - a_un["exact_p_11"]) < 0.008
        and a_un["p_11"] > a_eq["p_11"] + 0.07
        and abs(b_lo["p_11"] - b_lo["exact_p_11"]) < 0.008
        and abs(b_lo["hom_visibility_vs_own_dist"] - b_lo["exact_hom_visibility_vs_own_dist"]) < 0.008
        and abs(b_lo["mean_weak_port_energy_shortfall"] - b_lo["exact_mean_weak_port_energy_shortfall"]) < 0.005
        and b_dc["n_11"] == sim["n_shots"] and b_dc["n_20"] == 0 and b_dc["n_02"] == 0
        and 0.18 < d1_h["p_11"] < 0.22
        and abs(dc["p_11"] - 0.50) < 0.008 and abs(dc["p_20"] - 0.25) < 0.008 and abs(dc["p_02"] - 0.25) < 0.008
        and lc["n_11"] == 0 and lc["n_20"] == sim["n_shots"] and lc["n_02"] == 0
        and sim["uniform_phase_cond_indep_3d_models_killed_on_hom"] is True
    )
    return {
        "passed": passed,
        "sympy_p34b": sym,
        "coupled_db_hom_kill_tests": sim,
    }


# =============================================================================
# MODULE P34C: SEPARATE FORK & 3-CUT SVETLICHNY LPs WITH EXACT DUALS & MATRIX
# =============================================================================

def _sympy_p34c_proofs() -> Dict[str, bool]:
    I2 = sp.eye(2)
    sx = sp.Matrix([[0, 1], [1, 0]])
    sy = sp.Matrix([[0, -sp.I], [sp.I, 0]])
    sz = sp.Matrix([[1, 0], [0, -1]])

    def kron3(A: sp.Matrix, B: sp.Matrix, C: sp.Matrix) -> sp.Matrix:
        return sp.kronecker_product(sp.kronecker_product(A, B), C)

    ghz = sp.zeros(8, 1)
    ghz[0, 0] = 1 / sp.sqrt(2)
    ghz[7, 0] = 1 / sp.sqrt(2)

    # 1) Raw 8x8 Pauli 3-qubit GHZ conditional CHSH on (A, C) given B measures X_B = +-1
    P_Bp = kron3(I2, sp.Rational(1, 2) * (I2 + sx), I2)
    P_Bm = kron3(I2, sp.Rational(1, 2) * (I2 - sx), I2)
    A0, A1 = sz, sx
    C0, C1 = (sz + sx) / sp.sqrt(2), (sz - sx) / sp.sqrt(2)
    CHSH_p = kron3(A0, I2, C0) + kron3(A0, I2, C1) + kron3(A1, I2, C0) - kron3(A1, I2, C1)
    CHSH_m = kron3(A0, I2, C0) + kron3(A0, I2, C1) - kron3(A1, I2, C0) + kron3(A1, I2, C1)
    prob_p = sp.simplify((ghz.H * P_Bp * ghz)[0])
    prob_m = sp.simplify((ghz.H * P_Bm * ghz)[0])
    chsh_given_p = sp.simplify((ghz.H * P_Bp * CHSH_p * P_Bp * ghz)[0] / prob_p)
    chsh_given_m = sp.simplify((ghz.H * P_Bm * CHSH_m * P_Bm * ghz)[0] / prob_m)
    proof_ghz_fork = bool(
        prob_p == sp.Rational(1, 2)
        and prob_m == sp.Rational(1, 2)
        and sp.simplify(chsh_given_p - 2 * sp.sqrt(2)) == 0
        and sp.simplify(chsh_given_m - 2 * sp.sqrt(2)) == 0
    )

    # 2) Exhaustive local bound on (A, C) -> |CHSH| <= 2 & exact analytic Fork attainability at v = 1/sqrt(2)
    max_local_chsh = max(
        abs(a0 * c0 + a0 * c1 + a1 * c0 - a1 * c1)
        for a0, a1, c0, c1 in itertools.product((-1, 1), repeat=4)
    )
    # Analytic attainability at v = 1/sqrt(2) on BOTH y=0 (X_B) and y=1 (Y_B):
    # For y=0, given b in {0,1}: H_xz = [[1, 1], [(-1)^b, -(-1)^b]]; pick fair k in {0,1}, fair r,s in {-1,1}:
    # A_k = r, A_{1-k} = s, C_z = r * H_{k,z} => E[A_x C_z | b] = (1/2) * H_{x,z} == (1/sqrt(2)) * (H_{x,z}/sqrt(2))!
    # For y=1 (Y_B): A_1 randomized independently => E[A_1 C_z | b] = 0 and E[A_0 C_z | b] = (1/2)*H_{0,z} == (1/sqrt(2))*(1/sqrt(2))!
    fork_witness_ok = True
    for b_val in (0, 1):
        H_mat = [[1, 1], [1 if b_val == 0 else -1, -1 if b_val == 0 else 1]]
        for x in (0, 1):
            for z in (0, 1):
                # y = 0 witness average over (k, r, s) in {0,1} x {-1,1}^2 (8 uniform outcomes)
                e_y0 = sum(
                    (r if x == k else s) * (r * H_mat[k][z])
                    for k in (0, 1) for r in (-1, 1) for s in (-1, 1)
                ) * sp.Rational(1, 8)
                target_y0 = sp.Rational(1, 2) * H_mat[x][z]
                # y = 1 witness (randomize A_1 -> 0 for x=1, unchanged for x=0)
                e_y1 = sum(
                    (r if (x == 0 and k == 0) else (s if x == 0 else u_r)) * (r * H_mat[k][z])
                    for k in (0, 1) for r in (-1, 1) for s in (-1, 1) for u_r in (-1, 1)
                ) * sp.Rational(1, 16)
                target_y1 = sp.Rational(1, 2) * H_mat[0][z] if x == 0 else sp.Integer(0)
                if e_y0 != target_y0 or e_y1 != target_y1:
                    fork_witness_ok = False
    proof_fork_bound = bool(
        max_local_chsh == 2
        and sp.simplify(2 / (2 * sp.sqrt(2)) - 1 / sp.sqrt(2)) == 0
        and fork_witness_ok
    )

    # 3) Raw 8x8 Pauli 3-qubit GHZ Svetlichny S_3 = 4*sqrt(2) vs exhaustive 3-cut bipartite bound 4
    #    PLUS exact analytic primal attainability on cut {AB|C} at v = 1/sqrt(2)!
    B0_s = (sx - sy) / sp.sqrt(2)
    B1_s = (sx + sy) / sp.sqrt(2)
    S3_op = (
        kron3(sx, B0_s, sx) + kron3(sx, B0_s, sy) + kron3(sx, B1_s, sx) - kron3(sx, B1_s, sy)
        + kron3(sy, B0_s, sx) - kron3(sy, B0_s, sy) - kron3(sy, B1_s, sx) - kron3(sy, B1_s, sy)
    )
    s3_ghz = sp.simplify((ghz.H * S3_op * ghz)[0])
    C_sv = [[[1, 1], [1, -1]], [[1, -1], [-1, -1]]]
    max_AB_C = max(sum(abs(C_sv[x][y][0] * c0 + C_sv[x][y][1] * c1) for x in (0, 1) for y in (0, 1)) for c0, c1 in itertools.product((-1, 1), repeat=2))
    max_AC_B = max(sum(abs(C_sv[x][0][z] * b0 + C_sv[x][1][z] * b1) for x in (0, 1) for z in (0, 1)) for b0, b1 in itertools.product((-1, 1), repeat=2))
    max_BC_A = max(sum(abs(C_sv[0][y][z] * a0 + C_sv[1][y][z] * a1) for y in (0, 1) for z in (0, 1)) for a0, a1 in itertools.product((-1, 1), repeat=2))
    svet_witness_ok = True
    for x, y, z in itertools.product((0, 1), repeat=3):
        # Single-cut {AB|C}: fair k in {0,1}, r, s in {-1,1}: C_k = r, C_{1-k} = s, AB(x,y) = r * C_sv[x][y][k]
        e_xyz = sum(
            (r * C_sv[x][y][k]) * (r if z == k else s)
            for k in (0, 1) for r in (-1, 1) for s in (-1, 1)
        ) * sp.Rational(1, 8)
        if e_xyz != sp.Rational(1, 2) * C_sv[x][y][z]:
            svet_witness_ok = False
    proof_svet = bool(
        sp.simplify(s3_ghz - 4 * sp.sqrt(2)) == 0
        and max_AB_C == 4 and max_AC_B == 4 and max_BC_A == 4
        and svet_witness_ok
    )

    # 4) Exact proof that Causal Fork is NOT a subset of the 3-cut Svetlichny class (Codex R1 counterexample):
    #    Pre-shared fair bits r, s; B broadcasts y and outputs b = r^s; A outputs a = r^(x*y); C outputs c = s^(y*z).
    #    Every 1- and 2-party marginal is uniform, and parity a^b^c == (x*y)^(y*z) == y*(x^z) deterministically.
    #    Exhaustively check ALL deterministic pair+singleton functions on ALL 3 cuts: NONE can match y*(x^z)!
    fork_parity = {(x, y, z): (y & (x ^ z)) for x, y, z in itertools.product((0, 1), repeat=3)}
    # Verify uniform 2-party marginals over (r, s) in {0, 1}^2 for every (x, y, z)
    marginals_uniform = True
    for x, y, z in itertools.product((0, 1), repeat=3):
        ab_set = {((r ^ (x & y)), (r ^ s)) for r in (0, 1) for s in (0, 1)}
        ac_set = {((r ^ (x & y)), (s ^ (y & z))) for r in (0, 1) for s in (0, 1)}
        bc_set = {((r ^ s), (s ^ (y & z))) for r in (0, 1) for s in (0, 1)}
        if len(ab_set) != 4 or len(ac_set) != 4 or len(bc_set) != 4:
            marginals_uniform = False
    # Check if ANY pair function f(u, v) XOR singleton function g(w) equals fork_parity on any cut:
    any_cut_splits = False
    for f_bits in itertools.product((0, 1), repeat=4):
        for g_bits in itertools.product((0, 1), repeat=2):
            if all((f_bits[x * 2 + y] ^ g_bits[z]) == fork_parity[(x, y, z)] for x, y, z in itertools.product((0, 1), repeat=3)):
                any_cut_splits = True
            if all((f_bits[x * 2 + z] ^ g_bits[y]) == fork_parity[(x, y, z)] for x, y, z in itertools.product((0, 1), repeat=3)):
                any_cut_splits = True
            if all((f_bits[y * 2 + z] ^ g_bits[x]) == fork_parity[(x, y, z)] for x, y, z in itertools.product((0, 1), repeat=3)):
                any_cut_splits = True
    proof_fork_outside_s2 = bool(marginals_uniform and not any_cut_splits)

    # 5) Speed-indexed Fork spacetime geometry with finite measurement window d = dt_meas > 0 and speed u = c_bulk > 0:
    #    B executes on [0, d] at x=0; choose L = u*d (> strict min u*d/2).
    #    Bulk transit B -> A,C takes L/u = d, arriving by 2*d < 2.1*d = t_AC_start.
    #    A and C execute on [2.1*d, 3.1*d] at x = +-L (distance 2*L, transit 2*d > d -> strictly u-spacelike!).
    u_s, d_s = sp.symbols("u_s d_s", positive=True)
    L_chosen = u_s * d_s
    t_transit = sp.simplify(L_chosen / u_s)
    t_ac_start = sp.Rational(21, 10) * d_s
    margin_BA = sp.simplify(t_ac_start - (d_s + t_transit))
    gap_AC_time = sp.simplify((2 * L_chosen / u_s) - d_s)
    proof_geom = bool(
        t_transit == d_s
        and sp.simplify(margin_BA - sp.Rational(1, 10) * d_s) == 0
        and sp.simplify(gap_AC_time - d_s) == 0
    )

    return {
        "ghz3_conditional_chsh_2sqrt2_exact": proof_ghz_fork,
        "fork_bound_2_and_analytic_primal_witness_exact": proof_fork_bound,
        "svetlichny_ghz_4sqrt2_3cut_4_and_witness_exact": proof_svet,
        "fork_not_subset_of_3cut_svetlichny_counterexample": proof_fork_outside_s2,
        "speed_indexed_fork_spacetime_geometry_exact": proof_geom,
    }


def _build_4variant_verdict_matrix(
    p34a: Dict[str, Any],
    p34b: Dict[str, Any],
    fork_v_max: float,
    fork_sympy_ok: bool,
    svet_v_max: float,
    tb_chsh: float,
    tb_sig_err: float,
) -> Dict[str, Dict[str, Dict[str, str]]]:
    """Build honest 4-variant x 5-test matrix: EVERY cell has evidence_kind, independent predicate, & live basis."""
    sa = p34a["coupled_db_single_photon_tests"]
    sb = p34b["coupled_db_hom_kill_tests"]
    sym_b = p34b["sympy_p34b"]
    eq = sa["equal_arm_bs1_malus_comparison"]
    ac = sa["db2_race_assumption_controls"]
    mzi = sa["closed_bs1_bs2_mzi_controls"]
    un = sa["unequal_arm_10m_48m_db2_kill_scan"]
    ln = sa["unequal_arm_linear_without_null_renorm_50_50"]
    ftl = sa["bell_steering_contrast_eta95"]

    # Independent per-cell predicates (zero cross-wiring with unrelated experiments!)
    db1_malus_kill = bool(eq[1]["db1_abs_err_vs_born"] > 0.07 and eq[2]["db1_abs_err_vs_born"] > 0.004)
    db1_uneq_kill = bool(ftl["db1_unequal_near_over_far_eta95"] > 1.85 and ftl["db1_unequal_eff_eta95"] < 0.75)
    db1_ftl_kill = bool(ftl["db1_far_contrast_X_minus_Z_sim"] < -0.20)
    db1_hom_kill = bool(sb["db1_nonlinear_uniform_hom_check"]["p_11"] > 0.18)

    db2_malus_pass = bool(
        all(r["db2_abs_err_vs_born"] < 0.005 and r["db2_n_coinc_instant_global_winner"] == 0 for r in eq)
        and mzi["db2_n_a_dark_port"] == 0
        and mzi["db2_n_b_bright_port"] == sa["n_shots"]
        and abs(mzi["db2_mzi_phi_pi_over_2_p_a"] - 0.5) < 0.005
    )
    db2_uneq_kill = bool(un[2]["near_over_far_ratio_sim"] > 4.2 and un[3]["near_over_far_ratio_sim"] > 9.5)
    db2_ftl_kill = bool(ftl["db2_near_contrast_X_minus_Z_sim"] > 0.29)
    db2_hom_kill = bool(sb["db2_exp_race_equal_amp_hom_kill"]["p_11"] > 0.24)

    db3_eq_stip = bool(
        all(r["db3_abs_err_vs_born"] < 0.005 for r in eq)
        and mzi["db3_n_a_dark_port"] == 0
        and mzi["db3_n_b_bright_port"] == sa["n_shots"]
        and abs(mzi["db3_mzi_phi_pi_over_2_p_a"] - 0.5) < 0.005
    )
    # Depends SOLELY on DB-3's own unequal-arm balanced counts (zero leakage from no-update linear control!)
    db3_uneq_stip = bool(
        abs((ftl["db3_p_bob_near_given_alice_X"] + ftl["db3_p_bob_far_given_alice_X"]) - 0.95) < 0.01
        and abs(ftl["db3_p_bob_near_given_alice_X"] - ftl["db3_p_bob_far_given_alice_X"]) < 0.008
    )
    db3_no_ftl_pass = bool(ftl["db3_max_abs_contrast"] < 0.005)
    db3_hom_kill = bool(
        sb["db3a_global_drain_equal_amp_kill"]["p_11"] > 0.24
        and sb["db3b_local_1unit_port_drain_kill"]["p_11"] > 0.42
        and sb["db3b_local_distinguishable_control"]["p_11"] > 0.99
    )
    # Depends SOLELY on the 6D bosonic benchmark proof (zero leakage from DB-3b distinguishable control!)
    boson_6d_bench = bool(sym_b["bosonic_two_photon_hom_benchmark"] is True)
    tb_2party_cond = bool(abs(tb_chsh - CHSH_TSIRELSON) < 1e-12 and tb_sig_err < 1e-14)
    # Fork theorem kill depends ONLY on Fork LP + Fork SymPy proof (NEVER on 2-party sampler!)
    fork_theorem_kill = bool(abs(fork_v_max - 1.0 / math.sqrt(2.0)) < 1e-9 and fork_sympy_ok)

    r25_factor = 0.25 / max(1e-12, eq[1]["db1_p_a"])
    r01_factor = 0.01 / max(1e-12, eq[2]["db1_p_a"])
    db3_mzi_pa = 100.0 * mzi["db3_n_a_dark_port"] / float(max(1, sa["n_shots"]))
    db3_mzi_pb = 100.0 * mzi["db3_n_b_bright_port"] / float(max(1, sa["n_shots"]))
    svet_str = f"3-cut Svetlichny LP={svet_v_max:.6f}"
    fork_basis = (
        f"Theorem C1 (Fork LP, exact rational primal+dual) excludes classical-common-cause finite-c_bulk "
        f"models across speed-indexed Fork arrangements (v_max={fork_v_max:.6f} vs GHZ 1.0; separate {svet_str} bounds bipartite cuts)."
    )

    return {
        "db1_uniform_phase_bulk_drain": {
            "equal_arm_bs1_malus_and_bs2": {
                "status": "FAIL_KILLED" if db1_malus_kill else "OPEN_CONDITIONAL",
                "evidence_kind": "LIVE_MEASUREMENT",
                "basis": f"Uniform grain-phase race fails asymmetric Born/Malus: R=0.25 gives {100*eq[1]['db1_p_a']:.2f}% ({r25_factor:.2f}x low vs 25%), R=0.01 gives {100*eq[2]['db1_p_a']:.2f}% ({r01_factor:.2f}x low vs 1%).",
            },
            "unequal_arm_10m_48m_high_eff": {
                "status": "FAIL_KILLED" if db1_uneq_kill else "OPEN_CONDITIONAL",
                "evidence_kind": "LIVE_MEASUREMENT",
                "basis": f"Disjoint-gate linear uniform threshold u<eta*I gives {ftl['db1_unequal_near_over_far_eta95']:.2f}x near/far bias and {100*ftl['db1_unequal_eff_eta95']:.2f}% efficiency at eta=95% (vs ideal 1.00x, 95%).",
            },
            "bell_no_ftl_telegraph": {
                "status": "FAIL_KILLED" if db1_ftl_kill else "OPEN_CONDITIONAL",
                "evidence_kind": "LIVE_MEASUREMENT",
                "basis": f"Given supplied Bell steering at eta=95%, far-arm signed X-Z contrast is {100*ftl['db1_far_contrast_X_minus_Z_sim']:+.2f}% (exact {100*ftl['db1_far_contrast_X_minus_Z_exact']:+.2f}%).",
            },
            "two_photon_hom_0pct_coinc": {
                "status": "FAIL_KILLED" if db1_hom_kill else "OPEN_CONDITIONAL",
                "evidence_kind": "LIVE_MEASUREMENT",
                "basis": f"Live renewed uniform-phase 3D field + N=2 counter gives P(1,1)={100*sb['db1_nonlinear_uniform_hom_check']['p_11']:.2f}% vs 0% ideal.",
            },
            "multipartite_finite_cbulk_fork_svet": {
                "status": "FAIL_KILLED" if fork_theorem_kill else "OPEN_CONDITIONAL",
                "evidence_kind": "THEOREM_INFERENCE",
                "basis": fork_basis,
            },
        },
        "db2_gaussian_hum_exp_bulk_drain": {
            "equal_arm_bs1_malus_and_bs2": {
                "status": "PASS_LIVE" if db2_malus_pass else "OPEN_CONDITIONAL",
                "evidence_kind": "LIVE_MEASUREMENT",
                "basis": f"Conditional live pass (supplied U_BS, T_i=E_i/I_i, iid Exp(1), sync arrival, imposed tau_drain=0): R=0.25->{100*eq[1]['db2_p_a']:.2f}%, R=0.01->{100*eq[2]['db2_p_a']:.2f}%, MZI {100*mzi['db2_p_a']:.1f}%/{100*mzi['db2_p_b']:.1f}% & {100*mzi['db2_mzi_phi_pi_over_2_p_a']:.2f}%; propagated tau=0.2 veto gives {100*ac['propagated_veto_p_coinc_sim']:.2f}% coincidences.",
            },
            "unequal_arm_10m_48m_high_eff": {
                "status": "FAIL_KILLED" if db2_uneq_kill else "OPEN_CONDITIONAL",
                "evidence_kind": "LIVE_MEASUREMENT",
                "basis": f"Disjoint-gate causal Exp(1) rate creates {un[2]['near_over_far_ratio_sim']:.2f}x near/far bias at eta=95% and {un[3]['near_over_far_ratio_sim']:.2f}x at eta=99% (vs ideal QM target 1.00x).",
            },
            "bell_no_ftl_telegraph": {
                "status": "FAIL_KILLED" if db2_ftl_kill else "OPEN_CONDITIONAL",
                "evidence_kind": "LIVE_MEASUREMENT",
                "basis": f"Given supplied Bell steering at eta=95%, near-arm signed X-Z contrast is {100*ftl['db2_near_contrast_X_minus_Z_sim']:+.2f}% (exact {100*ftl['db2_near_contrast_X_minus_Z_exact']:+.2f}%).",
            },
            "two_photon_hom_0pct_coinc": {
                "status": "FAIL_KILLED" if db2_hom_kill else "OPEN_CONDITIONAL",
                "evidence_kind": "LIVE_MEASUREMENT",
                "basis": f"Dedicated live renewed-race DB-2 HOM gives P(1,1)={100*sb['db2_exp_race_equal_amp_hom_kill']['p_11']:.2f}% (exact 25.00%, V={100*sb['db2_exp_race_equal_amp_hom_kill']['hom_visibility_vs_qm_dist_0p5']:.1f}% vs 100% ideal).",
            },
            "multipartite_finite_cbulk_fork_svet": {
                "status": "FAIL_KILLED" if fork_theorem_kill else "OPEN_CONDITIONAL",
                "evidence_kind": "THEOREM_INFERENCE",
                "basis": fork_basis,
            },
        },
        "db3_3d_field_born_null_renorm": {
            "equal_arm_bs1_malus_and_bs2": {
                "status": "FORCED_UPGRADE" if db3_eq_stip else "OPEN_CONDITIONAL",
                "evidence_kind": "STIPULATED_CONTROL",
                "basis": f"Stipulated linear Born probability control reproduces R=0.25->{100*eq[1]['db3_p_a']:.2f}%, R=0.01->{100*eq[2]['db3_p_a']:.2f}%, and MZI {db3_mzi_pa:.1f}%/{db3_mzi_pb:.1f}% & {100*mzi['db3_mzi_phi_pi_over_2_p_a']:.2f}%.",
            },
            "unequal_arm_10m_48m_high_eff": {
                "status": "FORCED_UPGRADE" if db3_uneq_stip else "OPEN_CONDITIONAL",
                "evidence_kind": "STIPULATED_CONTROL",
                "basis": f"Stipulated inefficient linear Born instrument gives balanced {100*ftl['db3_p_bob_near_given_alice_X']:.2f}%/{100*ftl['db3_p_bob_far_given_alice_X']:.2f}% at eta=95% (total {100*(ftl['db3_p_bob_near_given_alice_X']+ftl['db3_p_bob_far_given_alice_X']):.2f}%).",
            },
            "bell_no_ftl_telegraph": {
                "status": "PASS_LIVE" if db3_no_ftl_pass else "OPEN_CONDITIONAL",
                "evidence_kind": "STIPULATED_CONTROL",
                "basis": f"Matched-efficiency (eta=95%) linear Born probability control yields live max |X-Z|={100*ftl['db3_max_abs_contrast']:.2f}% (exact 0.00%, near={100*ftl['db3_near_contrast_X_minus_Z']:+.2f}%, far={100*ftl['db3_far_contrast_X_minus_Z']:+.2f}%).",
            },
            "two_photon_hom_0pct_coinc": {
                "status": "FAIL_KILLED" if db3_hom_kill else "OPEN_CONDITIONAL",
                "evidence_kind": "LIVE_MEASUREMENT",
                "basis": f"Uniform-phase cond-indep 3D field DB-3a gives P(1,1)={100*sb['db3a_global_drain_equal_amp_kill']['p_11']:.2f}% (exact 25%); local DB-3b gives {100*sb['db3b_local_1unit_port_drain_kill']['p_11']:.2f}% (own-dist P11={100*sb['db3b_local_distinguishable_control']['p_11']:.1f}%, own V={100*sb['db3b_local_1unit_port_drain_kill']['hom_visibility_vs_own_dist']:.2f}%).",
            },
            "multipartite_finite_cbulk_fork_svet": {
                "status": "FAIL_KILLED" if fork_theorem_kill else "OPEN_CONDITIONAL",
                "evidence_kind": "THEOREM_INFERENCE",
                "basis": fork_basis,
            },
        },
        "db3_6d_config_finite_cbulk": {
            "equal_arm_bs1_malus_and_bs2": {
                "status": "FORCED_UPGRADE" if db3_eq_stip else "OPEN_CONDITIONAL",
                "evidence_kind": "STIPULATED_CONTROL",
                "basis": f"Stipulated linear Born single-photon marginal control (R=0.25->{100*eq[1]['db3_p_a']:.2f}%, MZI {db3_mzi_pa:.1f}%/{db3_mzi_pb:.1f}%) paired with multi-particle bosonic amplitude.",
            },
            "unequal_arm_10m_48m_high_eff": {
                "status": "FORCED_UPGRADE" if db3_uneq_stip else "OPEN_CONDITIONAL",
                "evidence_kind": "STIPULATED_CONTROL",
                "basis": f"Stipulated inefficient linear Born instrument maintains balanced {100*ftl['db3_p_bob_near_given_alice_X']:.2f}%/{100*ftl['db3_p_bob_far_given_alice_X']:.2f}% at eta=95% (total {100*(ftl['db3_p_bob_near_given_alice_X']+ftl['db3_p_bob_far_given_alice_X']):.2f}%).",
            },
            "bell_no_ftl_telegraph": {
                "status": "OPEN_CONDITIONAL" if tb_2party_cond else "FAIL_KILLED",
                "evidence_kind": "STIPULATED_CONTROL",
                "basis": f"Generic 2-party 1-way (x,a)-message sampler reaches CHSH={tb_chsh:.4f} (sig err={tb_sig_err:.1e}) when message arrives before 2nd site fires (speed-indexed 2-party separation blocks arrival; literature: Bancal 2012/Barnea 2013).",
            },
            "two_photon_hom_0pct_coinc": {
                "status": "FORCED_UPGRADE" if boson_6d_bench else "OPEN_CONDITIONAL",
                "evidence_kind": "THEOREM_INFERENCE",
                "basis": f"Bosonic 6D two-photon benchmark (r^2+t^2=0, |sqrt(2)*r*t|^2=1/2 verified={sym_b['bosonic_two_photon_hom_benchmark']}) achieves P(1,1)=0% as an explicit quantum benchmark (not a uniqueness proof for 6D).",
            },
            "multipartite_finite_cbulk_fork_svet": {
                "status": "FAIL_KILLED" if fork_theorem_kill else "OPEN_CONDITIONAL",
                "evidence_kind": "THEOREM_INFERENCE",
                "basis": f"Theorem C1 (Fork LP, exact rational primal+dual v_max={fork_v_max:.6f}) excludes classical-common-cause finite-c_bulk models (conditional A/C factorization; a quantum common cause needs no A-C message); c_bulk=oo conflicts with Probe 27 acoustic channel if acoustic carrier is used.",
            },
        },
    }


def _run_live_finite_cbulk_lps_and_matrix(
    p34a: Dict[str, Any],
    p34b: Dict[str, Any],
    fork_sympy_ok: bool,
) -> Dict[str, Any]:
    P_fork, P_svet = _build_ghz_target_tables()

    def max_ns_err(P: np.ndarray) -> float:
        err = 0.0
        for x, y, z in itertools.product((0, 1), repeat=3):
            err = max(err, abs(float(np.sum(P[:, :, :, x, y, z])) - 1.0))
        m_bc = np.sum(P, axis=0)
        m_ac = np.sum(P, axis=1)
        m_ab = np.sum(P, axis=2)
        err = max(err, float(np.max(np.abs(m_bc[:, :, 0, :, :] - m_bc[:, :, 1, :, :]))))
        err = max(err, float(np.max(np.abs(m_ac[:, :, :, 0, :] - m_ac[:, :, :, 1, :]))))
        err = max(err, float(np.max(np.abs(m_ab[:, :, :, :, 0] - m_ab[:, :, :, :, 1]))))
        return err

    q_fork_ns_err = max_ns_err(P_fork)
    q_svet_ns_err = max_ns_err(P_svet)

    def corr_ac_given_b(P: np.ndarray, b_val: int, x: int, y: int, z: int) -> float:
        pb = float(np.sum(P[:, b_val, :, x, y, z]))
        num = sum((1.0 if a == c else -1.0) * P[a, b_val, c, x, y, z] for a in (0, 1) for c in (0, 1))
        return float(num / pb)

    ghz_chsh_b0 = (
        corr_ac_given_b(P_fork, 0, 0, 0, 0)
        + corr_ac_given_b(P_fork, 0, 0, 0, 1)
        + corr_ac_given_b(P_fork, 0, 1, 0, 0)
        - corr_ac_given_b(P_fork, 0, 1, 0, 1)
    )
    ghz_chsh_b1 = (
        corr_ac_given_b(P_fork, 1, 0, 0, 0)
        + corr_ac_given_b(P_fork, 1, 0, 0, 1)
        - corr_ac_given_b(P_fork, 1, 1, 0, 0)
        + corr_ac_given_b(P_fork, 1, 1, 0, 1)
    )

    C_sv = np.array([[[1.0, 1.0], [1.0, -1.0]], [[1.0, -1.0], [-1.0, -1.0]]], dtype=np.float64)
    ghz_s3 = 0.0
    for x, y, z in itertools.product((0, 1), repeat=3):
        e_xyz = sum(((-1.0) ** (a + b + c)) * P_svet[a, b, c, x, y, z] for a, b, c in itertools.product((0, 1), repeat=3))
        ghz_s3 += C_sv[x, y, z] * e_xyz

    # 1) Theorem C1: Exact 65-variable Fork LP with bounds=(0, None) + SAFE FAILURE HANDLING + EXACT RATIONAL CERTIFICATES!
    A_eq1, b_eq1, c1 = _build_fork_lp_matrices(P_fork)
    res_fork = spo.linprog(c1, A_eq=A_eq1, b_eq=b_eq1, bounds=(0.0, None), method="highs")
    fork_ok = bool(
        res_fork.success
        and res_fork.x is not None
        and res_fork.fun is not None
        and getattr(res_fork, "eqlin", None) is not None
        and getattr(res_fork.eqlin, "marginals", None) is not None
    )
    if fork_ok:
        fork_x = [float(v) for v in np.asarray(res_fork.x, dtype=np.float64)]
        fork_y = [float(v) for v in np.asarray(res_fork.eqlin.marginals, dtype=np.float64)]
        fork_v_max, fork_primal_res, fork_primal_min, fork_dual_min_rc, fork_duality_gap = _exact_lp_cert_metrics(
            A_eq1, b_eq1, c1, fork_x, fork_y
        )
    else:
        fork_x = [0.0] * A_eq1.shape[1]
        fork_y = [0.0] * A_eq1.shape[0]
        fork_v_max, fork_primal_res, fork_primal_min, fork_dual_min_rc, fork_duality_gap = 0.0, 1.0, -1.0, -1.0, 1.0

    # 2) Theorem C2: Exact 205-variable 3-Cut Svetlichny LP with bounds=(0, None) + SAFE FAILURE HANDLING + EXACT RATIONAL CERTIFICATES!
    A_eq2, b_eq2, c2 = _build_svetlichny_lp_matrices(P_svet)
    res_svet = spo.linprog(c2, A_eq=A_eq2, b_eq=b_eq2, bounds=(0.0, None), method="highs")
    svet_ok = bool(
        res_svet.success
        and res_svet.x is not None
        and res_svet.fun is not None
        and getattr(res_svet, "eqlin", None) is not None
        and getattr(res_svet.eqlin, "marginals", None) is not None
    )
    if svet_ok:
        svet_x = [float(v) for v in np.asarray(res_svet.x, dtype=np.float64)]
        svet_y = [float(v) for v in np.asarray(res_svet.eqlin.marginals, dtype=np.float64)]
        svet_v_max, svet_primal_res, svet_primal_min, svet_dual_min_rc, svet_duality_gap = _exact_lp_cert_metrics(
            A_eq2, b_eq2, c2, svet_x, svet_y
        )
    else:
        svet_x = [0.0] * A_eq2.shape[1]
        svet_y = [0.0] * A_eq2.shape[0]
        svet_v_max, svet_primal_res, svet_primal_min, svet_dual_min_rc, svet_duality_gap = 0.0, 1.0, -1.0, -1.0, 1.0

    # 3) Generic 2-Party 1-Way (x, a)-Message Control (NOT Toner-Bacon 1-bit!)
    P_msg = np.zeros((2, 2, 2, 2), dtype=np.float64)
    for x, z in itertools.product((0, 1), repeat=2):
        eq_xz = (-1.0 if (x == 1 and z == 1) else 1.0) / math.sqrt(2.0)
        for a, c in itertools.product((0, 1), repeat=2):
            P_msg[a, c, x, z] = 0.5 * (0.5 * (1.0 + (1.0 if a == c else -1.0) * eq_xz))
    tb_chsh = sum(
        (-1.0 if (x == 1 and z == 1) else 1.0)
        * sum((1.0 if a == c else -1.0) * P_msg[a, c, x, z] for a, c in itertools.product((0, 1), repeat=2))
        for x, z in itertools.product((0, 1), repeat=2)
    )
    tb_marg_a = np.sum(P_msg, axis=1)
    tb_marg_c = np.sum(P_msg, axis=0)
    tb_sig_err = float(
        max(
            np.max(np.abs(tb_marg_a[:, :, 0] - tb_marg_a[:, :, 1])),
            np.max(np.abs(tb_marg_c[:, 0, :] - tb_marg_c[:, 1, :])),
        )
    )

    # 4) Speed-Indexed Fork Separation Table (explicitly separating strict minimum L > u*d/2, chosen L = u*d,
    #    propagation transit time d = 10 ps, and A/C start time 2.1*d = 21 ps!)
    dt_meas_s = 10.0e-12
    fork_scale_rows: List[Dict[str, float]] = []
    for cb_c in (10.0, 1.0e4, 1.0e10, 1.0e20):
        u_mps = cb_c * C_LIGHT
        strict_min_L = 0.5 * u_mps * dt_meas_s
        chosen_L = u_mps * dt_meas_s
        transit_ns = (chosen_L / u_mps) * 1.0e9
        ac_start_ns = 2.1 * dt_meas_s * 1.0e9
        fork_scale_rows.append({
            "c_bulk_over_c": float(cb_c),
            "strict_min_half_separation_L_m": float(strict_min_L),
            "chosen_half_separation_L_m": float(chosen_L),
            "b_to_ac_bulk_transit_ns": float(transit_ns),
            "ac_measurement_start_ns": float(ac_start_ns),
        })

    # 5) Honest 4-Variant x 5-Test Matrix + Canonical Notes
    matrix = _build_4variant_verdict_matrix(
        p34a, p34b, fork_v_max, fork_sympy_ok, svet_v_max, tb_chsh, tb_sig_err
    )
    tallies = {
        v: {st: int(sum(1 for cell in matrix[v].values() if cell["status"] == st)) for st in sorted(ALLOWED_STATUSES)}
        for v in VARIANT_KEYS
    }
    sa = p34a["coupled_db_single_photon_tests"]
    sb = p34b["coupled_db_hom_kill_tests"]
    final_diag = _canonical_final_diagnosis(
        sa["unequal_arm_10m_48m_db2_kill_scan"][2]["near_over_far_ratio_sim"],
        sa["bell_steering_contrast_eta95"]["db2_near_contrast_X_minus_Z_sim"],
        sb["db3a_global_drain_equal_amp_kill"]["p_11"],
        sb["db3b_local_1unit_port_drain_kill"]["p_11"],
        fork_v_max,
        svet_v_max,
    )

    return {
        "ghz3_fork_finite_cbulk_lp": {
            "lp_success": fork_ok,
            "quantum_ns_max_err": q_fork_ns_err,
            "ghz_chsh_given_b0": float(ghz_chsh_b0),
            "ghz_chsh_flip_given_b1": float(ghz_chsh_b1),
            "fork_polytope_chsh_max": 2.0,
            "fork_white_noise_v_max": fork_v_max,
            "exact_v_crit_1_over_sqrt2": float(1.0 / math.sqrt(2.0)),
            "v_max_abs_err": float(abs(fork_v_max - 1.0 / math.sqrt(2.0))),
            "lp_primal_residual": fork_primal_res,
            "lp_primal_min_x": fork_primal_min,
            "lp_dual_min_reduced_cost": fork_dual_min_rc,
            "lp_duality_gap": fork_duality_gap,
            "primal_witness_x": [float(v) for v in fork_x],
            "dual_certificate_y": [float(v) for v in fork_y],
        },
        "svetlichny_3cut_bipartite_signalling_lp": {
            "lp_success": svet_ok,
            "quantum_ns_max_err": q_svet_ns_err,
            "ghz_s3_value": float(ghz_s3),
            "bipartite_3cut_s3_max": 4.0,
            "svet_white_noise_v_max": svet_v_max,
            "exact_v_crit_1_over_sqrt2": float(1.0 / math.sqrt(2.0)),
            "v_max_abs_err": float(abs(svet_v_max - 1.0 / math.sqrt(2.0))),
            "lp_primal_residual": svet_primal_res,
            "lp_primal_min_x": svet_primal_min,
            "lp_dual_min_reduced_cost": svet_dual_min_rc,
            "lp_duality_gap": svet_duality_gap,
            "primal_witness_x": [float(v) for v in svet_x],
            "dual_certificate_y": [float(v) for v in svet_y],
        },
        "two_party_1way_message_control": {
            "chsh_value": float(tb_chsh),
            "operational_signalling_err": tb_sig_err,
            "note": _canonical_2party_note(float(tb_chsh), tb_sig_err),
        },
        "finite_cbulk_fork_separation_scale_10ps": fork_scale_rows,
        "coupled_db_4variant_5test_matrix": matrix,
        "matrix_status_tallies": tallies,
        "final_diagnosis_scope_note": final_diag,
    }


def run_p34c(p34a: Dict[str, Any], p34b: Dict[str, Any]) -> Dict[str, Any]:
    sym = _sympy_p34c_proofs()
    fork_sym_ok = bool(sym["ghz3_conditional_chsh_2sqrt2_exact"] and sym["fork_bound_2_and_analytic_primal_witness_exact"])
    sim = _run_live_finite_cbulk_lps_and_matrix(p34a, p34b, fork_sym_ok)
    fk = sim["ghz3_fork_finite_cbulk_lp"]
    sv = sim["svetlichny_3cut_bipartite_signalling_lp"]
    tb = sim["two_party_1way_message_control"]
    mat = sim["coupled_db_4variant_5test_matrix"]

    passed = bool(
        all(sym.values())
        and fk["lp_success"] is True
        and fk["quantum_ns_max_err"] < 1e-14
        and abs(fk["ghz_chsh_given_b0"] - CHSH_TSIRELSON) < 1e-12
        and abs(fk["ghz_chsh_flip_given_b1"] - CHSH_TSIRELSON) < 1e-12
        and fk["v_max_abs_err"] < 1e-12
        and fk["lp_primal_residual"] < 1e-12
        and fk["lp_primal_min_x"] >= -1e-12
        and fk["lp_dual_min_reduced_cost"] >= -1e-12
        and fk["lp_duality_gap"] < 1e-12
        and sv["lp_success"] is True
        and sv["quantum_ns_max_err"] < 1e-14
        and abs(sv["ghz_s3_value"] - SVETLICHNY_GHZ) < 1e-12
        and sv["v_max_abs_err"] < 1e-12
        and sv["lp_primal_residual"] < 1e-12
        and sv["lp_primal_min_x"] >= -1e-12
        and sv["lp_dual_min_reduced_cost"] >= -1e-12
        and sv["lp_duality_gap"] < 1e-12
        and abs(tb["chsh_value"] - CHSH_TSIRELSON) < 1e-12
        and tb["operational_signalling_err"] < 1e-14
        and mat["db2_gaussian_hum_exp_bulk_drain"]["equal_arm_bs1_malus_and_bs2"]["status"] == "PASS_LIVE"
        and mat["db2_gaussian_hum_exp_bulk_drain"]["bell_no_ftl_telegraph"]["status"] == "FAIL_KILLED"
        and mat["db3_3d_field_born_null_renorm"]["two_photon_hom_0pct_coinc"]["status"] == "FAIL_KILLED"
        and mat["db3_6d_config_finite_cbulk"]["multipartite_finite_cbulk_fork_svet"]["status"] == "FAIL_KILLED"
    )
    return {
        "passed": passed,
        "sympy_p34c": sym,
        "finite_cbulk_and_matrix_tests": sim,
    }


# =============================================================================
# HARDENED OFFLINE VALIDATORS (SEPARATE EXEC-INTEGRITY VS SCIENTIFIC CHECKS)
# =============================================================================

def _check_exec_integrity(res: Any) -> bool:
    """Full structural & execution completeness check (schema, list lengths, finite types, solver success),
    strictly separate from scientific pass thresholds."""
    if not _exact_keys(res, {"p34a", "p34b", "p34c"}):
        return False
    p34a, p34b, p34c = res["p34a"], res["p34b"], res["p34c"]
    if not (
        _exact_keys(p34a, {"passed", "sympy_p34a", "coupled_db_single_photon_tests"})
        and _exact_keys(p34b, {"passed", "sympy_p34b", "coupled_db_hom_kill_tests"})
        and _exact_keys(p34c, {"passed", "sympy_p34c", "finite_cbulk_and_matrix_tests"})
    ):
        return False
    if not (_is_bool(p34a["passed"]) and _is_bool(p34b["passed"]) and _is_bool(p34c["passed"])):
        return False
    if not (
        isinstance(p34a["sympy_p34a"], dict) and len(p34a["sympy_p34a"]) == 5 and all(_is_bool(v) for v in p34a["sympy_p34a"].values())
        and isinstance(p34b["sympy_p34b"], dict) and len(p34b["sympy_p34b"]) == 4 and all(_is_bool(v) for v in p34b["sympy_p34b"].values())
        and isinstance(p34c["sympy_p34c"], dict) and len(p34c["sympy_p34c"]) == 5 and all(_is_bool(v) for v in p34c["sympy_p34c"].values())
    ):
        return False

    sa, sb, sc = p34a["coupled_db_single_photon_tests"], p34b["coupled_db_hom_kill_tests"], p34c["finite_cbulk_and_matrix_tests"]
    if not _exact_keys(
        sa,
        {
            "n_shots", "equal_arm_bs1_malus_comparison", "db2_race_assumption_controls",
            "closed_bs1_bs2_mzi_controls", "unequal_arm_10m_48m_db2_kill_scan",
            "unequal_arm_linear_without_null_renorm_50_50", "bell_steering_contrast_eta95",
        },
    ):
        return False
    if not (
        _is_int(sa["n_shots"]) and sa["n_shots"] == N_SHOTS
        and isinstance(sa["equal_arm_bs1_malus_comparison"], list) and len(sa["equal_arm_bs1_malus_comparison"]) == 3
        and isinstance(sa["db2_race_assumption_controls"], dict) and len(sa["db2_race_assumption_controls"]) == 6
        and isinstance(sa["closed_bs1_bs2_mzi_controls"], dict) and len(sa["closed_bs1_bs2_mzi_controls"]) == 13
        and isinstance(sa["unequal_arm_10m_48m_db2_kill_scan"], list) and len(sa["unequal_arm_10m_48m_db2_kill_scan"]) == 4
        and isinstance(sa["unequal_arm_linear_without_null_renorm_50_50"], dict) and len(sa["unequal_arm_linear_without_null_renorm_50_50"]) == 8
        and isinstance(sa["bell_steering_contrast_eta95"], dict) and len(sa["bell_steering_contrast_eta95"]) == 32
    ):
        return False

    if not _exact_keys(
        sb,
        {
            "n_shots", "db3a_global_drain_equal_amp_kill", "db2_exp_race_equal_amp_hom_kill",
            "db3a_unequal_amp_2_vs_1_bound_check", "db3b_local_1unit_port_drain_kill",
            "db3b_local_distinguishable_control", "db1_nonlinear_uniform_hom_check",
            "global_distinguishable_orthogonal_control", "phase_locked_conspiracy_control",
            "uniform_phase_cond_indep_3d_models_killed_on_hom", "scope_note",
        },
    ):
        return False
    if not (
        _is_int(sb["n_shots"]) and sb["n_shots"] == N_SHOTS
        and _is_bool(sb["uniform_phase_cond_indep_3d_models_killed_on_hom"])
        and isinstance(sb["scope_note"], str)
        and all(
            isinstance(sb[k], dict)
            for k in (
                "db3a_global_drain_equal_amp_kill", "db2_exp_race_equal_amp_hom_kill",
                "db3a_unequal_amp_2_vs_1_bound_check", "db3b_local_1unit_port_drain_kill",
                "db3b_local_distinguishable_control", "db1_nonlinear_uniform_hom_check",
                "global_distinguishable_orthogonal_control", "phase_locked_conspiracy_control",
            )
        )
    ):
        return False

    if not _exact_keys(
        sc,
        {
            "ghz3_fork_finite_cbulk_lp", "svetlichny_3cut_bipartite_signalling_lp",
            "two_party_1way_message_control", "finite_cbulk_fork_separation_scale_10ps",
            "coupled_db_4variant_5test_matrix", "matrix_status_tallies", "final_diagnosis_scope_note",
        },
    ):
        return False
    fk, sv = sc["ghz3_fork_finite_cbulk_lp"], sc["svetlichny_3cut_bipartite_signalling_lp"]
    if not (
        isinstance(fk, dict) and _is_bool(fk.get("lp_success"), True)
        and isinstance(fk.get("primal_witness_x"), list) and len(fk["primal_witness_x"]) == 65
        and isinstance(fk.get("dual_certificate_y"), list) and len(fk["dual_certificate_y"]) == 66
        and isinstance(sv, dict) and _is_bool(sv.get("lp_success"), True)
        and isinstance(sv.get("primal_witness_x"), list) and len(sv["primal_witness_x"]) == 205
        and isinstance(sv.get("dual_certificate_y"), list) and len(sv["dual_certificate_y"]) == 113
        and isinstance(sc["two_party_1way_message_control"], dict)
        and isinstance(sc["finite_cbulk_fork_separation_scale_10ps"], list) and len(sc["finite_cbulk_fork_separation_scale_10ps"]) == 4
        and _exact_keys(sc["coupled_db_4variant_5test_matrix"], set(VARIANT_KEYS))
        and _exact_keys(sc["matrix_status_tallies"], set(VARIANT_KEYS))
        and isinstance(sc["final_diagnosis_scope_note"], str)
    ):
        return False
    return True


def _check_p34a(p34a: Any) -> bool:
    if not _exact_keys(p34a, {"passed", "sympy_p34a", "coupled_db_single_photon_tests"}):
        return False
    if not _is_bool(p34a["passed"], True):
        return False
    sym = p34a["sympy_p34a"]
    if not _exact_keys(
        sym,
        {
            "db1_uniform_fails_malus_vs_db2_exp_exact_born",
            "db2_propagated_veto_coincidence_1_minus_exp_half_tau",
            "db2_unequal_arm_causal_near_far_bias_exact",
            "linear_click_requires_conditional_renorm_for_unit_eff",
            "bell_steering_signed_X_minus_Z_contrasts_db1_db2_db3",
        },
    ):
        return False
    if not all(_is_bool(v, True) for v in sym.values()):
        return False

    sim = p34a["coupled_db_single_photon_tests"]
    if not _exact_keys(
        sim,
        {
            "n_shots", "equal_arm_bs1_malus_comparison", "db2_race_assumption_controls",
            "closed_bs1_bs2_mzi_controls", "unequal_arm_10m_48m_db2_kill_scan",
            "unequal_arm_linear_without_null_renorm_50_50", "bell_steering_contrast_eta95",
        },
    ):
        return False
    if not (_is_int(sim["n_shots"]) and sim["n_shots"] == N_SHOTS):
        return False
    n_s = N_SHOTS

    # 1) Equal-arm Malus comparison (DB-1, DB-2, DB-3)
    eq = sim["equal_arm_bs1_malus_comparison"]
    if not isinstance(eq, list) or len(eq) != 3:
        return False
    eq_keys = {
        "reflectance_R", "db1_n_a", "db1_n_b", "db1_p_a", "db1_exact_p_a", "db1_abs_err_vs_born",
        "db2_n_a", "db2_n_b", "db2_n_coinc_instant_global_winner", "db2_p_a", "db2_abs_err_vs_born",
        "db3_n_a", "db3_n_b", "db3_p_a", "db3_abs_err_vs_born",
    }
    for row, eR in zip(eq, (0.50, 0.25, 0.01)):
        if not _exact_keys(row, eq_keys):
            return False
        int_ks = ("db1_n_a", "db1_n_b", "db2_n_a", "db2_n_b", "db2_n_coinc_instant_global_winner", "db3_n_a", "db3_n_b")
        if not all(_is_int(row[k]) for k in int_ks):
            return False
        if not all(_is_finite_real(row[k]) for k in eq_keys - set(int_ks)):
            return False
        if abs(float(row["reflectance_R"]) - eR) > 1e-12:
            return False
        n1a, n1b = row["db1_n_a"], row["db1_n_b"]
        n2a, n2b, n2c = row["db2_n_a"], row["db2_n_b"], row["db2_n_coinc_instant_global_winner"]
        n3a, n3b = row["db3_n_a"], row["db3_n_b"]
        if not (0 <= n1a <= n_s and 0 <= n1b <= n_s and n1a + n1b == n_s):
            return False
        if not (n2c == 0 and 0 <= n2a <= n_s and 0 <= n2b <= n_s and n2a + n2b == n_s):
            return False
        if not (0 <= n3a <= n_s and 0 <= n3b <= n_s and n3a + n3b == n_s):
            return False
        p1a, p2a, p3a = n1a / float(n_s), n2a / float(n_s), n3a / float(n_s)
        ex1 = eR / (2.0 * (1.0 - eR))
        if (
            abs(float(row["db1_p_a"]) - p1a) > 1e-12
            or abs(float(row["db1_exact_p_a"]) - ex1) > 1e-12
            or abs(p1a - ex1) > 0.01
            or abs(float(row["db1_abs_err_vs_born"]) - abs(p1a - eR)) > 1e-12
            or abs(float(row["db2_p_a"]) - p2a) > 1e-12
            or abs(float(row["db2_abs_err_vs_born"]) - abs(p2a - eR)) > 1e-12
            or float(row["db2_abs_err_vs_born"]) >= 0.005
            or abs(float(row["db3_p_a"]) - p3a) > 1e-12
            or abs(float(row["db3_abs_err_vs_born"]) - abs(p3a - eR)) > 1e-12
            or float(row["db3_abs_err_vs_born"]) >= 0.005
        ):
            return False

    # 2) DB-2 assumption controls (propagated veto + correlated hum)
    ac = sim["db2_race_assumption_controls"]
    if not _exact_keys(
        ac,
        {
            "propagated_veto_tau_drain", "propagated_veto_n_coinc", "propagated_veto_p_coinc_sim",
            "propagated_veto_p_coinc_exact", "correlated_hum_r25_n_a", "correlated_hum_r25_p_a",
        },
    ):
        return False
    if not (_is_int(ac["propagated_veto_n_coinc"]) and _is_int(ac["correlated_hum_r25_n_a"])):
        return False
    if not all(_is_finite_real(ac[k]) for k in ("propagated_veto_tau_drain", "propagated_veto_p_coinc_sim", "propagated_veto_p_coinc_exact", "correlated_hum_r25_p_a")):
        return False
    if abs(float(ac["propagated_veto_tau_drain"]) - 0.20) > 1e-12:
        return False
    ex_pv = 1.0 - math.exp(-0.10)
    nc_pv = ac["propagated_veto_n_coinc"]
    if not (
        0 < nc_pv < n_s
        and abs(float(ac["propagated_veto_p_coinc_sim"]) - nc_pv / float(n_s)) <= 1e-12
        and abs(float(ac["propagated_veto_p_coinc_exact"]) - ex_pv) <= 1e-12
        and abs(float(ac["propagated_veto_p_coinc_sim"]) - ex_pv) < 0.008
        and ac["correlated_hum_r25_n_a"] == 0
        and float(ac["correlated_hum_r25_p_a"]) == 0.0
    ):
        return False

    # 3) Closed BS1+BS2 MZI controls (with exact integer count granularity!)
    mzi = sim["closed_bs1_bs2_mzi_controls"]
    if not _exact_keys(
        mzi,
        {
            "mzi_phi0_i_a", "mzi_phi0_i_b", "db2_n_a_dark_port", "db2_n_b_bright_port",
            "db2_p_a", "db2_p_b", "db2_mzi_phi_pi_over_2_n_a", "db2_mzi_phi_pi_over_2_n_b",
            "db2_mzi_phi_pi_over_2_p_a", "db3_n_a_dark_port", "db3_n_b_bright_port",
            "db3_mzi_phi_pi_over_2_n_a", "db3_mzi_phi_pi_over_2_p_a",
        },
    ):
        return False
    mzi_ints = (
        "db2_n_a_dark_port", "db2_n_b_bright_port", "db2_mzi_phi_pi_over_2_n_a",
        "db2_mzi_phi_pi_over_2_n_b", "db3_n_a_dark_port", "db3_n_b_bright_port", "db3_mzi_phi_pi_over_2_n_a",
    )
    if not all(_is_int(mzi[k]) for k in mzi_ints):
        return False
    if not all(_is_finite_real(mzi[k]) for k in set(mzi.keys()) - set(mzi_ints)):
        return False
    if not (
        0.0 <= float(mzi["mzi_phi0_i_a"]) < 1e-24
        and abs(float(mzi["mzi_phi0_i_b"]) - 1.0) < 1e-12
        and mzi["db2_n_a_dark_port"] == 0 and mzi["db2_n_b_bright_port"] == n_s
        and float(mzi["db2_p_a"]) == 0.0 and float(mzi["db2_p_b"]) == 1.0
        and 0 < mzi["db2_mzi_phi_pi_over_2_n_a"] < n_s
        and mzi["db2_mzi_phi_pi_over_2_n_a"] == eq[0]["db2_n_a"]
        and mzi["db2_mzi_phi_pi_over_2_n_a"] + mzi["db2_mzi_phi_pi_over_2_n_b"] == n_s
        and abs(float(mzi["db2_mzi_phi_pi_over_2_p_a"]) - mzi["db2_mzi_phi_pi_over_2_n_a"] / float(n_s)) <= 1e-12
        and abs(float(mzi["db2_mzi_phi_pi_over_2_p_a"]) - 0.5) < 0.005
        and mzi["db3_n_a_dark_port"] == 0 and mzi["db3_n_b_bright_port"] == n_s
        and 0 < mzi["db3_mzi_phi_pi_over_2_n_a"] < n_s
        and mzi["db3_mzi_phi_pi_over_2_n_a"] == eq[0]["db3_n_a"]
        and abs(float(mzi["db3_mzi_phi_pi_over_2_p_a"]) - mzi["db3_mzi_phi_pi_over_2_n_a"] / float(n_s)) <= 1e-12
        and abs(float(mzi["db3_mzi_phi_pi_over_2_p_a"]) - 0.5) < 0.005
    ):
        return False

    # 4) Disjoint-gate unequal-arm scan (STRICT ABSOLUTE PROBABILITIES + RATIO CHECK!)
    un = sim["unequal_arm_10m_48m_db2_kill_scan"]
    if not isinstance(un, list) or len(un) != 4:
        return False
    u_keys = {
        "detector_efficiency_eta", "kappa", "n_near_10m", "n_far_48m", "n_missed",
        "p_near_10m", "p_far_48m", "near_over_far_ratio_sim", "near_over_far_ratio_exact", "ratio_rel_err",
    }
    for row, e_eta in zip(un, (0.50, 0.90, 0.95, 0.99)):
        if not _exact_keys(row, u_keys):
            return False
        if not all(_is_int(row[k]) for k in ("n_near_10m", "n_far_48m", "n_missed")):
            return False
        if not all(_is_finite_real(row[k]) for k in u_keys - {"n_near_10m", "n_far_48m", "n_missed"}):
            return False
        if abs(float(row["detector_efficiency_eta"]) - e_eta) > 1e-12:
            return False
        exp_k = -math.log(1.0 - e_eta)
        if abs(float(row["kappa"]) - exp_k) > 1e-12:
            return False
        nn, nf, nm = row["n_near_10m"], row["n_far_48m"], row["n_missed"]
        if not (nn > 0 and nf > 0 and nm >= 0 and nn + nf + nm == n_s):
            return False
        pn, pf = nn / float(n_s), nf / float(n_s)
        q_s = math.sqrt(1.0 - e_eta)
        ex_pn = 1.0 - q_s
        ex_pf = q_s * (1.0 - q_s)
        rs = pn / pf
        re_ex = 1.0 / q_s
        if (
            abs(float(row["p_near_10m"]) - pn) > 1e-12
            or abs(float(row["p_far_48m"]) - pf) > 1e-12
            or abs(pn - ex_pn) > 0.008
            or abs(pf - ex_pf) > 0.008
            or abs((pn + pf) - e_eta) > 0.008
            or abs(float(row["near_over_far_ratio_sim"]) - rs) > 1e-12
            or abs(float(row["near_over_far_ratio_exact"]) - re_ex) > 1e-12
            or abs(float(row["ratio_rel_err"]) - abs(rs - re_ex) / re_ex) > 1e-12
            or float(row["ratio_rel_err"]) >= 0.02
        ):
            return False

    # 5) Linear without conditional renorm (STRICT ABSOLUTE NEAR=0.50, FAR=0.25, RATIO=2.0!)
    ln = sim["unequal_arm_linear_without_null_renorm_50_50"]
    if not _exact_keys(
        ln,
        {"n_near_10m", "n_far_48m", "n_missed", "p_near_10m", "p_far_48m", "total_efficiency", "exact_efficiency", "near_over_far_ratio"},
    ):
        return False
    if not all(_is_int(ln[k]) for k in ("n_near_10m", "n_far_48m", "n_missed")):
        return False
    if not all(_is_finite_real(ln[k]) for k in ("p_near_10m", "p_far_48m", "total_efficiency", "exact_efficiency", "near_over_far_ratio")):
        return False
    nn, nf, nm = ln["n_near_10m"], ln["n_far_48m"], ln["n_missed"]
    if not (nn == n_s // 2 and nf > 0 and nm > 0 and nn + nf + nm == n_s):
        return False
    if not (float(un[2]["near_over_far_ratio_sim"]) > 4.2 and float(un[3]["near_over_far_ratio_sim"]) > 9.5 and float(eq[1]["db1_abs_err_vs_born"]) > 0.07):
        return False
    pn_ln, pf_ln = nn / float(n_s), nf / float(n_s)
    if (
        abs(float(ln["p_near_10m"]) - pn_ln) > 1e-12
        or abs(float(ln["p_far_48m"]) - pf_ln) > 1e-12
        or abs(pn_ln - 0.50) > 0.008
        or abs(pf_ln - 0.25) > 0.008
        or abs(float(ln["total_efficiency"]) - (pn_ln + pf_ln)) > 1e-12
        or abs(float(ln["exact_efficiency"]) - 0.75) > 1e-12
        or abs(float(ln["total_efficiency"]) - 0.75) >= 0.01
        or abs(float(ln["near_over_far_ratio"]) - nn / float(nf)) > 1e-12
        or abs(float(ln["near_over_far_ratio"]) - 2.0) > 0.06
    ):
        return False

    # 6) Bell steering contrasts at matched eta = 0.95 (ALL ABSOLUTE RATES + REPEATED-TRIAL IDENTITY!)
    ftl = sim["bell_steering_contrast_eta95"]
    ftl_ints = (
        "db1_n_bob_near_given_alice_Z", "db1_n_bob_far_given_alice_Z",
        "db1_n_bob_near_given_alice_X", "db1_n_bob_far_given_alice_X",
        "db2_n_bob_near_given_alice_Z", "db2_n_bob_far_given_alice_Z",
        "db2_n_bob_near_given_alice_X", "db2_n_bob_far_given_alice_X",
        "db3_n_bob_near_given_alice_Z", "db3_n_bob_far_given_alice_Z",
        "db3_n_bob_near_given_alice_X", "db3_n_bob_far_given_alice_X",
    )
    ftl_keys = set(ftl_ints) | {
        "eta",
        "db1_p_bob_near_given_alice_Z",
        "db1_unequal_eff_eta95", "db1_unequal_near_over_far_eta95",
        "db1_far_contrast_X_minus_Z_sim", "db1_far_contrast_X_minus_Z_exact",
        "db2_p_bob_near_given_alice_Z", "db2_p_bob_far_given_alice_Z",
        "db2_p_bob_near_given_alice_X", "db2_p_bob_far_given_alice_X",
        "db2_near_contrast_X_minus_Z_sim", "db2_near_contrast_X_minus_Z_exact", "db2_near_contrast_abs_err",
        "db3_p_bob_near_given_alice_Z", "db3_p_bob_far_given_alice_Z",
        "db3_p_bob_near_given_alice_X", "db3_p_bob_far_given_alice_X",
        "db3_near_contrast_X_minus_Z", "db3_far_contrast_X_minus_Z", "db3_max_abs_contrast",
    }
    if not _exact_keys(ftl, ftl_keys):
        return False
    if not all(_is_int(ftl[k]) for k in ftl_ints):
        return False
    if not all(_is_finite_real(ftl[k]) for k in ftl_keys - set(ftl_ints)):
        return False
    if abs(float(ftl["eta"]) - 0.95) > 1e-12:
        return False

    n1nz, n1fz = ftl["db1_n_bob_near_given_alice_Z"], ftl["db1_n_bob_far_given_alice_Z"]
    n1nx, n1fx = ftl["db1_n_bob_near_given_alice_X"], ftl["db1_n_bob_far_given_alice_X"]
    n2nz, n2fz = ftl["db2_n_bob_near_given_alice_Z"], ftl["db2_n_bob_far_given_alice_Z"]
    n2nx, n2fx = ftl["db2_n_bob_near_given_alice_X"], ftl["db2_n_bob_far_given_alice_X"]
    n3nz, n3fz = ftl["db3_n_bob_near_given_alice_Z"], ftl["db3_n_bob_far_given_alice_Z"]
    n3nx, n3fx = ftl["db3_n_bob_near_given_alice_X"], ftl["db3_n_bob_far_given_alice_X"]
    if not (
        0 < n1nz and 0 < n1fz and n1nz + n1fz <= n_s
        and 0 < n1nx and 0 < n1fx and n1nx + n1fx <= n_s
        and 0 < n2nz and 0 < n2fz and n2nz + n2fz <= n_s
        and 0 < n2nx and 0 < n2fx and n2nx + n2fx <= n_s
        and 0 < n3nz and 0 < n3fz and n3nz + n3fz <= n_s
        and 0 < n3nx and 0 < n3fx and n3nx + n3fx <= n_s
    ):
        return False
    # Exact repeated-trial identity with the 95% unequal-arm DB-2 scan row!
    if n2nx != un[2]["n_near_10m"] or n2fx != un[2]["n_far_48m"]:
        return False

    p1nz, p1fz, p1nx, p1fx = n1nz / float(n_s), n1fz / float(n_s), n1nx / float(n_s), n1fx / float(n_s)
    p2nz, p2fz, p2nx, p2fx = n2nz / float(n_s), n2fz / float(n_s), n2nx / float(n_s), n2fx / float(n_s)
    p3nz, p3fz, p3nx, p3fx = n3nz / float(n_s), n3fz / float(n_s), n3nx / float(n_s), n3fx / float(n_s)
    ex_half_eta = 0.5 * 0.95
    ex_db1_fx = (1.0 - ex_half_eta) * ex_half_eta
    ex_db1_ftl = -0.25 * (0.95 ** 2)
    ex_db2_nx = 1.0 - math.sqrt(0.05)
    ex_db2_fx = math.sqrt(0.05) * (1.0 - math.sqrt(0.05))
    ex_db2_ftl = 0.5 * (1.0 - math.sqrt(0.05)) ** 2
    if (
        abs(float(ftl["db1_p_bob_near_given_alice_Z"]) - p1nz) > 1e-12
        or abs(p1nz - ex_half_eta) > 0.008 or abs(p1fz - ex_half_eta) > 0.008
        or abs(p1nx - ex_half_eta) > 0.008 or abs(p1fx - ex_db1_fx) > 0.008
        or abs(float(ftl["db1_unequal_eff_eta95"]) - (p1nx + p1fx)) > 1e-12
        or abs(float(ftl["db1_unequal_near_over_far_eta95"]) - n1nx / float(n1fx)) > 1e-12
        or float(ftl["db1_unequal_near_over_far_eta95"]) <= 1.85
        or float(ftl["db1_unequal_eff_eta95"]) >= 0.75
        or abs(float(ftl["db1_far_contrast_X_minus_Z_sim"]) - (p1fx - p1fz)) > 1e-12
        or abs(float(ftl["db1_far_contrast_X_minus_Z_exact"]) - ex_db1_ftl) > 1e-12
        or abs(float(ftl["db1_far_contrast_X_minus_Z_sim"]) - ex_db1_ftl) > 0.008
        or abs(float(ftl["db2_p_bob_near_given_alice_Z"]) - p2nz) > 1e-12
        or abs(float(ftl["db2_p_bob_far_given_alice_Z"]) - p2fz) > 1e-12
        or abs(float(ftl["db2_p_bob_near_given_alice_X"]) - p2nx) > 1e-12
        or abs(float(ftl["db2_p_bob_far_given_alice_X"]) - p2fx) > 1e-12
        or abs(p2nz - ex_half_eta) > 0.008 or abs(p2fz - ex_half_eta) > 0.008
        or abs(p2nx - ex_db2_nx) > 0.008 or abs(p2fx - ex_db2_fx) > 0.008
        or abs(float(ftl["db2_near_contrast_X_minus_Z_sim"]) - (p2nx - p2nz)) > 1e-12
        or abs(float(ftl["db2_near_contrast_X_minus_Z_exact"]) - ex_db2_ftl) > 1e-12
        or abs(float(ftl["db2_near_contrast_abs_err"]) - abs((p2nx - p2nz) - ex_db2_ftl)) > 1e-12
        or float(ftl["db2_near_contrast_abs_err"]) >= 0.005
        or float(ftl["db2_near_contrast_X_minus_Z_sim"]) <= 0.29
        or abs(float(ftl["db3_p_bob_near_given_alice_Z"]) - p3nz) > 1e-12
        or abs(float(ftl["db3_p_bob_far_given_alice_Z"]) - p3fz) > 1e-12
        or abs(float(ftl["db3_p_bob_near_given_alice_X"]) - p3nx) > 1e-12
        or abs(float(ftl["db3_p_bob_far_given_alice_X"]) - p3fx) > 1e-12
        or abs(p3nz - ex_half_eta) > 0.008 or abs(p3fz - ex_half_eta) > 0.008
        or abs(p3nx - ex_half_eta) > 0.008 or abs(p3fx - ex_half_eta) > 0.008
        or abs(float(ftl["db3_near_contrast_X_minus_Z"]) - (p3nx - p3nz)) > 1e-12
        or abs(float(ftl["db3_far_contrast_X_minus_Z"]) - (p3fx - p3fz)) > 1e-12
        or abs(float(ftl["db3_max_abs_contrast"]) - max(abs(p3nx - p3nz), abs(p3fx - p3fz))) > 1e-12
        or float(ftl["db3_max_abs_contrast"]) >= 0.005
    ):
        return False
    return True


def _check_p34b(p34b: Any) -> bool:
    if not _exact_keys(p34b, {"passed", "sympy_p34b", "coupled_db_hom_kill_tests"}):
        return False
    if not _is_bool(p34b["passed"], True):
        return False
    sym = p34b["sympy_p34b"]
    if not _exact_keys(
        sym,
        {
            "uniform_phase_cond_indep_3d_hom_quarter_bound",
            "db3b_local_1unit_port_drain_own_vis_and_shortfall",
            "db3_equal_amp_moments_and_phase_locked_control",
            "bosonic_two_photon_hom_benchmark",
        },
    ):
        return False
    if not all(_is_bool(v, True) for v in sym.values()):
        return False

    sim = p34b["coupled_db_hom_kill_tests"]
    if not _exact_keys(
        sim,
        {
            "n_shots", "db3a_global_drain_equal_amp_kill", "db2_exp_race_equal_amp_hom_kill",
            "db3a_unequal_amp_2_vs_1_bound_check", "db3b_local_1unit_port_drain_kill",
            "db3b_local_distinguishable_control", "db1_nonlinear_uniform_hom_check",
            "global_distinguishable_orthogonal_control", "phase_locked_conspiracy_control",
            "uniform_phase_cond_indep_3d_models_killed_on_hom", "scope_note",
        },
    ):
        return False
    if not (
        _is_int(sim["n_shots"]) and sim["n_shots"] == N_SHOTS
        and _is_bool(sim["uniform_phase_cond_indep_3d_models_killed_on_hom"], True)
        and isinstance(sim["scope_note"], str)
    ):
        return False
    n_s = N_SHOTS

    base_keys = {"n_20", "n_11", "n_02", "p_20", "p_11", "p_02", "hom_visibility_vs_qm_dist_0p5"}
    db3b_extra = {
        "exact_p_11", "own_dist_p_11", "hom_visibility_vs_own_dist",
        "exact_hom_visibility_vs_own_dist", "mean_weak_port_energy_shortfall",
        "exact_mean_weak_port_energy_shortfall",
    }
    # Check EVERY row on BOTH p_11 AND BOTH side ports (p_20, p_02)!
    checks = [
        ("db3a_global_drain_equal_amp_kill", base_keys, 0.25, 0.375, 0.375, 0.008),
        ("db2_exp_race_equal_amp_hom_kill", base_keys, 0.25, 0.375, 0.375, 0.008),
        ("db3a_unequal_amp_2_vs_1_bound_check", base_keys | {"exact_p_11"}, 0.34, 0.33, 0.33, 0.008),
        ("db3b_local_1unit_port_drain_kill", base_keys | db3b_extra, 0.75 - 1.0 / math.pi, 0.125 + 0.5 / math.pi, 0.125 + 0.5 / math.pi, 0.008),
        ("db3b_local_distinguishable_control", base_keys | {"mean_weak_port_energy_shortfall"}, 1.0, 0.0, 0.0, 1e-12),
        ("db1_nonlinear_uniform_hom_check", base_keys, 0.19765272631355024, 0.4011736368432249, 0.4011736368432249, 0.015),
        ("global_distinguishable_orthogonal_control", base_keys, 0.50, 0.25, 0.25, 0.008),
        ("phase_locked_conspiracy_control", base_keys, 0.0, 1.0, 0.0, 1e-12),
    ]
    for name, keys, exp_p11, exp_p20, exp_p02, tol in checks:
        row = sim[name]
        if not _exact_keys(row, keys):
            return False
        if not all(_is_int(row[k]) for k in ("n_20", "n_11", "n_02")):
            return False
        if not all(_is_finite_real(row[k]) for k in keys - {"n_20", "n_11", "n_02"}):
            return False
        n20, n11, n02 = row["n_20"], row["n_11"], row["n_02"]
        if not (n20 >= 0 and n11 >= 0 and n02 >= 0 and n20 + n11 + n02 == n_s):
            return False
        p20, p11, p02 = n20 / float(n_s), n11 / float(n_s), n02 / float(n_s)
        vis = (0.5 - p11) / 0.5
        if (
            abs(float(row["p_20"]) - p20) > 1e-12
            or abs(float(row["p_11"]) - p11) > 1e-12
            or abs(float(row["p_02"]) - p02) > 1e-12
            or abs(float(row["hom_visibility_vs_qm_dist_0p5"]) - vis) > 1e-12
            or abs(p11 - exp_p11) > tol
            or abs(p20 - exp_p20) > tol
            or abs(p02 - exp_p02) > tol
        ):
            return False
        if "exact_p_11" in keys and abs(float(row["exact_p_11"]) - exp_p11) > 1e-12:
            return False

    b_lo = sim["db3b_local_1unit_port_drain_kill"]
    b_dc = sim["db3b_local_distinguishable_control"]
    ex_own_vis = 0.25 + 1.0 / math.pi
    ex_sf = (4.0 - math.pi) / (4.0 * math.pi)
    if (
        b_dc["n_11"] != n_s or float(b_dc["mean_weak_port_energy_shortfall"]) != 0.0
        or abs(float(b_lo["own_dist_p_11"]) - float(b_dc["p_11"])) > 1e-12
        or abs(float(b_lo["hom_visibility_vs_own_dist"]) - (float(b_dc["p_11"]) - float(b_lo["p_11"])) / float(b_dc["p_11"])) > 1e-12
        or abs(float(b_lo["exact_hom_visibility_vs_own_dist"]) - ex_own_vis) > 1e-12
        or abs(float(b_lo["hom_visibility_vs_own_dist"]) - ex_own_vis) > 0.008
        or abs(float(b_lo["exact_mean_weak_port_energy_shortfall"]) - ex_sf) > 1e-12
        or abs(float(b_lo["mean_weak_port_energy_shortfall"]) - ex_sf) > 0.005
    ):
        return False

    exp_scope = _canonical_p34b_scope_note(
        float(sim["db3a_global_drain_equal_amp_kill"]["p_11"]),
        float(sim["db2_exp_race_equal_amp_hom_kill"]["p_11"]),
        float(b_lo["p_11"]),
        float(b_lo["hom_visibility_vs_own_dist"]),
        float(sim["db1_nonlinear_uniform_hom_check"]["p_11"]),
    )
    if sim["scope_note"] != exp_scope:
        return False
    return True


def _verify_lp_certificate(
    A_eq: np.ndarray,
    b_eq: np.ndarray,
    c_vec: np.ndarray,
    primal_list: Any,
    dual_list: Any,
    reported_v_max: float,
    reported_primal_res: float,
    reported_primal_min: float,
    reported_dual_min_rc: float,
    reported_duality_gap: float,
) -> bool:
    """Exact rational Fraction verification of stored primal x & dual y certificates (immune to float cancellation!)."""
    n_eq, n_var = A_eq.shape
    if not (isinstance(primal_list, list) and len(primal_list) == n_var and isinstance(dual_list, list) and len(dual_list) == n_eq):
        return False
    if not (all(_is_finite_real(v) for v in primal_list) and all(_is_finite_real(v) for v in dual_list)):
        return False
    x_floats = [float(v) for v in primal_list]
    y_floats = [float(v) for v in dual_list]
    v_x, p_res, p_min, d_min, gap = _exact_lp_cert_metrics(A_eq, b_eq, c_vec, x_floats, y_floats)
    return bool(
        p_res < 1e-12
        and p_min >= -1e-12
        and d_min >= -1e-12
        and gap < 1e-12
        and abs(v_x - reported_v_max) <= 1e-17
        and abs(p_res - reported_primal_res) <= 1e-17
        and abs(p_min - reported_primal_min) <= 1e-17
        and abs(d_min - reported_dual_min_rc) <= 1e-17
        and abs(gap - reported_duality_gap) <= 1e-17
    )


def _check_p34c(p34c: Any, p34a: Any, p34b: Any) -> bool:
    if not (_check_p34a(p34a) and _check_p34b(p34b)):
        return False
    if not _exact_keys(p34c, {"passed", "sympy_p34c", "finite_cbulk_and_matrix_tests"}):
        return False
    if not _is_bool(p34c["passed"], True):
        return False
    sym = p34c["sympy_p34c"]
    if not _exact_keys(
        sym,
        {
            "ghz3_conditional_chsh_2sqrt2_exact",
            "fork_bound_2_and_analytic_primal_witness_exact",
            "svetlichny_ghz_4sqrt2_3cut_4_and_witness_exact",
            "fork_not_subset_of_3cut_svetlichny_counterexample",
            "speed_indexed_fork_spacetime_geometry_exact",
        },
    ):
        return False
    if not all(_is_bool(v, True) for v in sym.values()):
        return False

    sim = p34c["finite_cbulk_and_matrix_tests"]
    if not _exact_keys(
        sim,
        {
            "ghz3_fork_finite_cbulk_lp",
            "svetlichny_3cut_bipartite_signalling_lp",
            "two_party_1way_message_control",
            "finite_cbulk_fork_separation_scale_10ps",
            "coupled_db_4variant_5test_matrix",
            "matrix_status_tallies",
            "final_diagnosis_scope_note",
        },
    ):
        return False

    P_fork, P_svet = _build_ghz_target_tables()
    A_eq1, b_eq1, c1 = _build_fork_lp_matrices(P_fork)
    A_eq2, b_eq2, c2 = _build_svetlichny_lp_matrices(P_svet)
    vc_ex = 1.0 / math.sqrt(2.0)

    def _ns_err_check(P: np.ndarray) -> float:
        err = 0.0
        for x, y, z in itertools.product((0, 1), repeat=3):
            err = max(err, abs(float(np.sum(P[:, :, :, x, y, z])) - 1.0))
        m_bc, m_ac, m_ab = np.sum(P, axis=0), np.sum(P, axis=1), np.sum(P, axis=2)
        err = max(err, float(np.max(np.abs(m_bc[:, :, 0, :, :] - m_bc[:, :, 1, :, :]))))
        err = max(err, float(np.max(np.abs(m_ac[:, :, :, 0, :] - m_ac[:, :, :, 1, :]))))
        err = max(err, float(np.max(np.abs(m_ab[:, :, :, :, 0] - m_ab[:, :, :, :, 1]))))
        return err

    exp_q_fork_ns = _ns_err_check(P_fork)
    exp_q_svet_ns = _ns_err_check(P_svet)

    # 1) Fork LP + exact primal & dual certificate check!
    fk = sim["ghz3_fork_finite_cbulk_lp"]
    fk_keys = {
        "lp_success", "quantum_ns_max_err", "ghz_chsh_given_b0", "ghz_chsh_flip_given_b1",
        "fork_polytope_chsh_max", "fork_white_noise_v_max", "exact_v_crit_1_over_sqrt2",
        "v_max_abs_err", "lp_primal_residual", "lp_primal_min_x", "lp_dual_min_reduced_cost",
        "lp_duality_gap", "primal_witness_x", "dual_certificate_y",
    }
    if not _exact_keys(fk, fk_keys):
        return False
    if not _is_bool(fk["lp_success"], True):
        return False
    if not all(_is_finite_real(fk[k]) for k in fk_keys - {"lp_success", "primal_witness_x", "dual_certificate_y"}):
        return False
    if not (
        abs(float(fk["quantum_ns_max_err"]) - exp_q_fork_ns) <= 1e-17
        and abs(float(fk["ghz_chsh_given_b0"]) - CHSH_TSIRELSON) < 1e-12
        and abs(float(fk["ghz_chsh_flip_given_b1"]) - CHSH_TSIRELSON) < 1e-12
        and abs(float(fk["fork_polytope_chsh_max"]) - 2.0) < 1e-12
        and abs(float(fk["exact_v_crit_1_over_sqrt2"]) - vc_ex) < 1e-12
        and abs(float(fk["v_max_abs_err"]) - abs(float(fk["fork_white_noise_v_max"]) - vc_ex)) <= 1e-17
        and 0.0 <= float(fk["v_max_abs_err"]) < 1e-12
        and _verify_lp_certificate(
            A_eq1, b_eq1, c1,
            fk["primal_witness_x"], fk["dual_certificate_y"],
            float(fk["fork_white_noise_v_max"]),
            float(fk["lp_primal_residual"]),
            float(fk["lp_primal_min_x"]),
            float(fk["lp_dual_min_reduced_cost"]),
            float(fk["lp_duality_gap"]),
        )
    ):
        return False

    # 2) Svetlichny 3-cut LP + exact primal & dual certificate check!
    sv = sim["svetlichny_3cut_bipartite_signalling_lp"]
    sv_keys = {
        "lp_success", "quantum_ns_max_err", "ghz_s3_value", "bipartite_3cut_s3_max",
        "svet_white_noise_v_max", "exact_v_crit_1_over_sqrt2", "v_max_abs_err",
        "lp_primal_residual", "lp_primal_min_x", "lp_dual_min_reduced_cost",
        "lp_duality_gap", "primal_witness_x", "dual_certificate_y",
    }
    if not _exact_keys(sv, sv_keys):
        return False
    if not _is_bool(sv["lp_success"], True):
        return False
    if not all(_is_finite_real(sv[k]) for k in sv_keys - {"lp_success", "primal_witness_x", "dual_certificate_y"}):
        return False
    if not (
        abs(float(sv["quantum_ns_max_err"]) - exp_q_svet_ns) <= 1e-17
        and abs(float(sv["ghz_s3_value"]) - SVETLICHNY_GHZ) < 1e-12
        and abs(float(sv["bipartite_3cut_s3_max"]) - 4.0) < 1e-12
        and abs(float(sv["exact_v_crit_1_over_sqrt2"]) - vc_ex) < 1e-12
        and abs(float(sv["v_max_abs_err"]) - abs(float(sv["svet_white_noise_v_max"]) - vc_ex)) <= 1e-17
        and 0.0 <= float(sv["v_max_abs_err"]) < 1e-12
        and _verify_lp_certificate(
            A_eq2, b_eq2, c2,
            sv["primal_witness_x"], sv["dual_certificate_y"],
            float(sv["svet_white_noise_v_max"]),
            float(sv["lp_primal_residual"]),
            float(sv["lp_primal_min_x"]),
            float(sv["lp_dual_min_reduced_cost"]),
            float(sv["lp_duality_gap"]),
        )
    ):
        return False

    # 3) Generic 2-party 1-way (x, a)-message control + canonical note match!
    tb = sim["two_party_1way_message_control"]
    if not _exact_keys(tb, {"chsh_value", "operational_signalling_err", "note"}):
        return False
    if not (
        _is_finite_real(tb["chsh_value"]) and abs(float(tb["chsh_value"]) - CHSH_TSIRELSON) < 1e-12
        and _is_finite_real(tb["operational_signalling_err"]) and 0.0 <= float(tb["operational_signalling_err"]) < 1e-14
        and isinstance(tb["note"], str)
        and tb["note"] == _canonical_2party_note(float(tb["chsh_value"]), float(tb["operational_signalling_err"]))
    ):
        return False

    # 4) Speed-indexed Fork separation scale table
    sc_rows = sim["finite_cbulk_fork_separation_scale_10ps"]
    if not isinstance(sc_rows, list) or len(sc_rows) != 4:
        return False
    for row, exp_cb in zip(sc_rows, (10.0, 1.0e4, 1.0e10, 1.0e20)):
        if not _exact_keys(
            row,
            {
                "c_bulk_over_c", "strict_min_half_separation_L_m",
                "chosen_half_separation_L_m", "b_to_ac_bulk_transit_ns", "ac_measurement_start_ns",
            },
        ):
            return False
        if not all(_is_finite_real(v) for v in row.values()):
            return False
        if abs(float(row["c_bulk_over_c"]) - exp_cb) / exp_cb > 1e-12:
            return False
        exp_min_L = 0.5 * (exp_cb * C_LIGHT) * 10.0e-12
        exp_ch_L = (exp_cb * C_LIGHT) * 10.0e-12
        if (
            abs(float(row["strict_min_half_separation_L_m"]) - exp_min_L) / exp_min_L > 1e-12
            or abs(float(row["chosen_half_separation_L_m"]) - exp_ch_L) / exp_ch_L > 1e-12
            or abs(float(row["b_to_ac_bulk_transit_ns"]) - 0.010) / 0.010 > 1e-12
            or abs(float(row["ac_measurement_start_ns"]) - 0.021) / 0.021 > 1e-12
        ):
            return False

    # 5) Exact cell-by-cell reconstruction of status, evidence_kind, AND dynamic basis across ALL 20 cells!
    fork_sym_ok = bool(sym["ghz3_conditional_chsh_2sqrt2_exact"] and sym["fork_bound_2_and_analytic_primal_witness_exact"])
    exp_mat = _build_4variant_verdict_matrix(
        p34a, p34b,
        float(fk["fork_white_noise_v_max"]),
        fork_sym_ok,
        float(sv["svet_white_noise_v_max"]),
        float(tb["chsh_value"]),
        float(tb["operational_signalling_err"]),
    )
    mat = sim["coupled_db_4variant_5test_matrix"]
    if not _exact_keys(mat, set(VARIANT_KEYS)):
        return False
    for var in VARIANT_KEYS:
        row = mat[var]
        if not _exact_keys(row, set(TEST_KEYS)):
            return False
        for tk in TEST_KEYS:
            cell = row[tk]
            if not _exact_keys(cell, {"status", "evidence_kind", "basis"}):
                return False
            if not isinstance(cell["evidence_kind"], str) or cell["evidence_kind"] not in ALLOWED_EVIDENCE_KINDS:
                return False
            if (
                cell["status"] != exp_mat[var][tk]["status"]
                or cell["evidence_kind"] != exp_mat[var][tk]["evidence_kind"]
                or cell["basis"] != exp_mat[var][tk]["basis"]
            ):
                return False

    tallies = sim["matrix_status_tallies"]
    if not _exact_keys(tallies, set(VARIANT_KEYS)):
        return False
    for var in VARIANT_KEYS:
        tr = tallies[var]
        if not _exact_keys(tr, ALLOWED_STATUSES):
            return False
        for st in ALLOWED_STATUSES:
            exp_c = sum(1 for tk in TEST_KEYS if mat[var][tk]["status"] == st)
            if not (_is_int(tr[st]) and tr[st] == exp_c):
                return False

    sa = p34a["coupled_db_single_photon_tests"]
    sb = p34b["coupled_db_hom_kill_tests"]
    exp_diag = _canonical_final_diagnosis(
        float(sa["unequal_arm_10m_48m_db2_kill_scan"][2]["near_over_far_ratio_sim"]),
        float(sa["bell_steering_contrast_eta95"]["db2_near_contrast_X_minus_Z_sim"]),
        float(sb["db3a_global_drain_equal_amp_kill"]["p_11"]),
        float(sb["db3b_local_1unit_port_drain_kill"]["p_11"]),
        float(fk["fork_white_noise_v_max"]),
        float(sv["svet_white_noise_v_max"]),
    )
    if sim["final_diagnosis_scope_note"] != exp_diag:
        return False
    return True


def validate_results(res: Any) -> Tuple[bool, bool]:
    """Return (scientific_valid, exec_integrity_ok) — strictly distinct checks!"""
    ok_exec = _check_exec_integrity(res)
    if not ok_exec:
        return False, False
    ok_a = _check_p34a(res["p34a"])
    ok_b = _check_p34b(res["p34b"])
    ok_c = _check_p34c(res["p34c"], res["p34a"], res["p34b"]) if (ok_a and ok_b) else False
    return bool(ok_a and ok_b and ok_c), True


def evaluate_record_valid(record: Any) -> bool:
    if not _exact_keys(
        record,
        {
            "probe", "version", "script_sha256", "wall_time_s", "warnings_count",
            "all_exec_ok", "passed_count", "total_modules", "run_valid", "results",
        },
    ):
        return False
    if record["probe"] != "probe34_3d_stage3_hybrid_db_build_and_kill":
        return False
    if record["version"] != PROBE_VERSION:
        return False
    sha = record["script_sha256"]
    if not (isinstance(sha, str) and bool(re.fullmatch(r"[0-9a-f]{64}", sha)) and sha == compute_script_sha256()):
        return False
    if not (_is_finite_real(record["wall_time_s"]) and float(record["wall_time_s"]) >= 0.0):
        return False
    if not (_is_int(record["warnings_count"]) and record["warnings_count"] == 0):
        return False
    if not (_is_int(record["passed_count"]) and record["passed_count"] == 3):
        return False
    if not (_is_int(record["total_modules"]) and record["total_modules"] == 3):
        return False
    if not (_is_bool(record["all_exec_ok"], True) and _is_bool(record["run_valid"], True)):
        return False
    ok_all, ok_exec = validate_results(record["results"])
    return bool(ok_all and ok_exec)


def format_summary_lines(record: Dict[str, Any]) -> List[str]:
    r = record["results"]
    a, b, c = r["p34a"], r["p34b"], r["p34c"]
    sa = a["coupled_db_single_photon_tests"]
    eq = sa["equal_arm_bs1_malus_comparison"]
    ac = sa["db2_race_assumption_controls"]
    mzi = sa["closed_bs1_bs2_mzi_controls"]
    un = sa["unequal_arm_10m_48m_db2_kill_scan"]
    ln = sa["unequal_arm_linear_without_null_renorm_50_50"]
    ftl = sa["bell_steering_contrast_eta95"]

    sb = b["coupled_db_hom_kill_tests"]
    a_eq = sb["db3a_global_drain_equal_amp_kill"]
    d2_h = sb["db2_exp_race_equal_amp_hom_kill"]
    a_un = sb["db3a_unequal_amp_2_vs_1_bound_check"]
    b_lo = sb["db3b_local_1unit_port_drain_kill"]
    b_dc = sb["db3b_local_distinguishable_control"]
    d1_h = sb["db1_nonlinear_uniform_hom_check"]
    dc = sb["global_distinguishable_orthogonal_control"]

    sc = c["finite_cbulk_and_matrix_tests"]
    fk = sc["ghz3_fork_finite_cbulk_lp"]
    sv = sc["svetlichny_3cut_bipartite_signalling_lp"]
    tb = sc["two_party_1way_message_control"]
    mat = sc["coupled_db_4variant_5test_matrix"]

    def row_code(var: str) -> str:
        return "/".join(STATUS_SHORT[mat[var][tk]["status"]] for tk in TEST_KEYS)

    return [
        "=== PROBE 34 (STAGE 3 — OPEN PILLAR Q: BUILD & KILL COUPLED HYBRID D + B, v3) ===",
        f"version={record['version']} | sha256={record['script_sha256'][:16]} | warnings={record['warnings_count']} | passed={record['passed_count']}/{record['total_modules']} | all_exec_ok={record['all_exec_ok']} | run_valid={record['run_valid']}",
        "Scope: builds mechanical coupled D+B models DB-1 & DB-2 (ZERO imported Fock space or Born rule) plus stipulated linear Born control DB-3, then tests assumption controls, disjoint-gate unequal arms, signed X-Z Bell steering contrasts, 3D HOM bounds, and two separate exact-rational primal+dual certified multipartite HiGHS LPs.",
        "",
        (
            f"[P34A] PASS={a['passed']} | DB-1 & DB-2 Build + Assumption/Unequal-Arm/Bell Steering Kills (SymPy 5/5={all(a['sympy_p34a'].values())}, N={sa['n_shots']}): "
            f"Equal-arm Malus DB-1 FAILS (R=0.25->{100*eq[1]['db1_p_a']:.2f}%, R=0.01->{100*eq[2]['db1_p_a']:.2f}%) | "
            f"DB-2 CONDITIONAL PASS (supplied U_BS, T_i=E_i/I_i, iid Exp(1), tau_drain=0): R=0.50->{100*eq[0]['db2_p_a']:.2f}%, 0.25->{100*eq[1]['db2_p_a']:.2f}%, 0.01->{100*eq[2]['db2_p_a']:.2f}%, MZI {100*mzi['db2_p_a']:.1f}%/{100*mzi['db2_p_b']:.1f}% & {100*mzi['db2_mzi_phi_pi_over_2_p_a']:.2f}% | "
            f"Assump ctrls: propagated tau=0.2 veto coinc={100*ac['propagated_veto_p_coinc_sim']:.2f}% (exact {100*ac['propagated_veto_p_coinc_exact']:.2f}%), identical-clock R=0.25->{100*ac['correlated_hum_r25_p_a']:.1f}%"
        ),
        (
            f"  DB-1/DB-2 KILL-WALLS: DB-2 disjoint-gate unequal arms near/far={un[2]['near_over_far_ratio_sim']:.2f}x @eta=95% (exact {un[2]['near_over_far_ratio_exact']:.2f}x), {un[3]['near_over_far_ratio_sim']:.2f}x @eta=99% (ideal QM target=1.00x); seq linear w/o update eff={100*ln['total_efficiency']:.1f}% | "
            f"SIGNED (X-Z) BELL STEERING @eta=95%: DB-2 near={100*ftl['db2_near_contrast_X_minus_Z_sim']:+.2f}% (exact {100*ftl['db2_near_contrast_X_minus_Z_exact']:+.2f}%); DB-1 far={100*ftl['db1_far_contrast_X_minus_Z_sim']:+.2f}% (exact {100*ftl['db1_far_contrast_X_minus_Z_exact']:+.2f}%) | DB-3 matched ctrl max|X-Z|={100*ftl['db3_max_abs_contrast']:.2f}%"
        ),
        "",
        (
            f"[P34B] PASS={b['passed']} | 3D-Field HOM Kill-Wall vs Bosonic Benchmark (SymPy 4/4={all(b['sympy_p34b'].values())}, N={sb['n_shots']}): "
            f"Uniform-phase cond-indep DB-3a P11={100*a_eq['p_11']:.2f}% & live DB-2 P11={100*d2_h['p_11']:.2f}% (exact 25.00%, V={100*a_eq['hom_visibility_vs_qm_dist_0p5']:.1f}% vs 100% ideal) | "
            f"Unequal A=2,B=1 P11={100*a_un['p_11']:.2f}% (exact 34.00%) | Local DB-3b P11={100*b_lo['p_11']:.2f}% (exact 3/4-1/pi={100*b_lo['exact_p_11']:.2f}%, own-dist P11={100*b_dc['p_11']:.1f}%, own V={100*b_lo['hom_visibility_vs_own_dist']:.2f}%, shortfall={b_lo['mean_weak_port_energy_shortfall']:.4f}) | DB-1 P11={100*d1_h['p_11']:.2f}% | Global dist P11={100*dc['p_11']:.2f}%"
        ),
        "",
        (
            f"[P34C] PASS={c['passed']} | Separate Primal+Dual Certified Multipartite HiGHS LPs (SymPy 5/5={all(c['sympy_p34c'].values())}): "
            f"Thm C1 Fork LP (finite c_bulk, B->A,C arbitrary, A perp_u C): GHZ CHSH={fk['ghz_chsh_given_b0']:.4f}/{fk['ghz_chsh_flip_given_b1']:.4f} vs <=2.0, v_max={fk['fork_white_noise_v_max']:.6f} (err={fk['v_max_abs_err']:.1e}, res={fk['lp_primal_residual']:.1e}, gap={fk['lp_duality_gap']:.1e}) | "
            f"Thm C2 Svetlichny 3-Cut LP (separate; Fork !<= S_2): GHZ S3={sv['ghz_s3_value']:.4f} vs <=4.0, v_max={sv['svet_white_noise_v_max']:.6f} (gap={sv['lp_duality_gap']:.1e}) | 2-Party (x,a)-msg ctrl: CHSH={tb['chsh_value']:.4f}, sig={tb['operational_signalling_err']:.1e}"
        ),
        (
            f"  4x5 MATRIX [EqMalus/Uneq10m48m/NoFTL/HOM/FiniteBulkLP]: "
            f"DB-1=[{row_code('db1_uniform_phase_bulk_drain')}] | "
            f"DB-2=[{row_code('db2_gaussian_hum_exp_bulk_drain')}] | "
            f"DB-3(3D)=[{row_code('db3_3d_field_born_null_renorm')}] | "
            f"DB-3(6D+fin_c_b)=[{row_code('db3_6d_config_finite_cbulk')}]"
        ),
    ]


def main() -> int:
    t0 = time.perf_counter()
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        res_a = run_p34a()
        res_b = run_p34b()
        res_c = run_p34c(res_a, res_b)
        results = {"p34a": res_a, "p34b": res_b, "p34c": res_c}
        ok_all, ok_exec = validate_results(results)

    wall_s = float(time.perf_counter() - t0)
    passed_count = int(sum(1 for m in (res_a, res_b, res_c) if bool(m["passed"])))
    record: Dict[str, Any] = {
        "probe": "probe34_3d_stage3_hybrid_db_build_and_kill",
        "version": PROBE_VERSION,
        "script_sha256": compute_script_sha256(),
        "wall_time_s": wall_s,
        "warnings_count": int(len(caught)),
        "all_exec_ok": bool(ok_exec),
        "passed_count": passed_count,
        "total_modules": 3,
        "run_valid": False,
        "results": results,
    }
    record["run_valid"] = bool(
        ok_all
        and ok_exec
        and passed_count == 3
        and len(caught) == 0
        and evaluate_record_valid({**record, "run_valid": True})
    )

    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    RESULTS_JSON.write_text(json.dumps(record, indent=2, sort_keys=False) + "\n", encoding="utf-8")
    summary_text = "\n".join(format_summary_lines(record)) + "\n"
    STDOUT_TXT.write_text(summary_text, encoding="utf-8")
    print(summary_text, end="")
    return 0 if record["run_valid"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
