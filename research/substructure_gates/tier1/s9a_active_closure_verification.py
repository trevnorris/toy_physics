"""
Sprint 9 — Track S9A-verify: Fast First-Principles Verification of Active-Sector
Closure Theorems (Tier 1, Local Guarded, Zero Monte Carlo)

Independently derives and verifies all four analytic/algebraic active-sector
closure theorems from GPT Pro's Sprint 9 review (Sections 1-4, Appendices A-B),
loading Sprint 8 benchmark parameters directly from the archived S8A JSON:

  Theorem 1 (TI-Independent Gravity-Budget Exclusion — Unrestricted Product Haar):
    - Exact reference supply M_{31,20} = 31 * 20^3 / (64 pi^2) = 392.61959
      (recording exact ratio to S8A conditional flagship M / M_ref = 64.41x).
    - Exact Hadamard + temporal-twist Laurent + positive-real-part + rank-4(n-1)
      plaquette Hölder exterior-tension lower bounds across all 10 cubic rows
      (bin refinement 4096 -> 65536). Scope: the temporal-twist Laurent upper
      bound (`I_hi`, `M_any_const_K`) applies strictly to the unrestricted
      normalized product Haar ensemble (it does not automatically transfer to
      holonomy-projected AP5 ensembles). Also reports the holonomy-independent
      monotone-arc lower bound M >= J (R D)^2 / 24 independently of Laurent/TI.
    - Graph-independent Voronoi exterior pressure shoulder (FULL, z=14, z=10)
      and field-dependent K(theta) minimum peak-slope bound s_min.

  Theorem 2 (Normalized Classical Rotor — Positive Absolute Vacuum f > 0):
    - Spanning-tree leaf integration + Hadamard + rank-4(n-1) Hölder lower bound
      across all 10 cubic rows (proving f >= +0.677..+1.339 > 0, with flagship
      +1.063, even at M = inf), paired with (i) an exact 2-site 1-bond tree
      equality check and (ii) a 3-site triangle (cycle) quadrature check verifying
      strict inequality when dropping one nonnegative bond to form a spanning tree.

  Theorem 3 (Full On-Site Normalization Removal — False-Vacuum Obstruction):
    - Exact L >= 6 even-cube Jensen + character-expansion upper bound when the
      ENTIRE fermionic on-site factor a(z)^4 (a(z) = 1 - z + 4.15 z / c_0) is
      compensated by 4 nondispersive Gaussian site bosons contributing a(z)^{-4}.
      Evaluated at four discrete trial points z in {0.70, 0.74, 0.78, 0.80}:
      certifies overshoot U(z)+J < 0 at z = 0.70 above beta_min = 0.5179 / 0.4821,
      and simultaneously at all four trial points above beta_all4 = 0.6031 / 0.5913
      (including the archived flagship beta = 0.7750).
    - Paired contrast control: evaluates the COMPLETE lower bound
      U_lin + J >= Delta(z) + 2 J z - 10 h^4 - tail(z) - r log I_0(10 beta z^4 / r)
      when subtracting ONLY the linear slope -4(1 - 4.15/c_0) z, certifying
      U_lin + J > 0 at (z=0.70, beta=0.52, J=0.0046).

  Theorem 4 (Sparse Basis-Only Voronoi Triangles — Identically Zero Pure-Ring
             Global Helicity + Projected Full-Triangle Path-Area Rank Restoration):
    - Independent integer unimodular minor elimination & GF(2) flux-rank certificate
      on the actual 144-site relaxed Voronoi mesh (z=10 and z=14): verifies
      Rank(C) == Rank([C, N]) (147 vs 572 at z=10; 504 vs 860 at z=14), constructs
      the exact shift X solving A = C X, and checks exact pure-ring Boltzmann
      shift invariance at arbitrary nonuniform couplings & flux sources to < 1e-13.
    - Independently reconstructs transported polygon areas A_path = A_full + C_full v
      for C_full P (dropping empty projected rows) and verifies full flux-rank
      restoration (572 -> 582 at z=10, 860 -> 870 at z=14; rank restoration alone
      does not establish dynamical photon stiffness).

  Diagnostic 5 (Nonminimal Neutral Polarizability xi R |b|^2 — Calibration Only):
    - Calibrates xi to S8A's conditional flagship M (not an independent prediction),
      verifies the smooth-wall sufficient stability condition m^2 > (64 xi^2 - 12 xi) k^2
      (for |A'| <= k and vanishing boundary terms; not a necessary instability
      threshold), and evaluates the finite-q continuum ratio C_xi / T_xi.

Scope boundary: Analytic & exact linear-algebra closure verification only.
Zero Monte Carlo; supplies no independent dynamical input for 0PN free fall.
"""
from __future__ import annotations

import os
for _env in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_env] = "1"

import itertools
import json
import math
import sys
import time
from pathlib import Path
from typing import Any

import numpy as np
import scipy.integrate as integrate
import scipy.linalg as la
import scipy.optimize as opt
import scipy.sparse as sp
from scipy.special import i0e

ROOT = Path(__file__).resolve().parents[3]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from research.substructure_gates.tier1.s7a_reduced_link_disordered_core import build_reduced_gauge_transport_map
from research.substructure_gates.utils import probe58_optics_engine as eng

RESULT_PATH = ROOT / "research" / "substructure_gates" / "results" / "s9a_active_closure_verification.json"
S8A_JSON_PATH = ROOT / "research" / "substructure_gates" / "results" / "s8a_orbital_binding_gravity_budget.json"


def _log_i0(x: np.ndarray | float) -> np.ndarray | float:
    return np.asarray(x) + np.log(i0e(x))


def _gf2_rank(mat: np.ndarray) -> int:
    """Exact rank over GF(2) via bit-packed Gaussian elimination."""
    piv: dict[int, int] = {}
    packed = np.packbits(np.asarray(mat, dtype=np.int64) & 1, axis=1)
    for row in packed:
        val = int.from_bytes(row.tobytes(), byteorder="little")
        while val and val.bit_length() in piv:
            val ^= piv[val.bit_length()]
        if val:
            piv[val.bit_length()] = val
    return len(piv)


def _unimodular_minor_cert(C: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Exact integer elimination finding unimodular minor C[tri][:, piv] with exact T @ C[tri] == C."""
    A = C.astype(np.int64).copy()
    row_idx = np.arange(len(C), dtype=np.int64)
    piv: list[int] = []
    for k in range(len(C)):
        deg = np.sum(A[k:] != 0, axis=0)
        if int(np.max(deg)) == 0:
            break
        col = int(np.argmin(np.where(deg > 0, deg, len(C) + 10)))
        rel = int(np.flatnonzero(A[k:, col])[0]) + k
        if abs(int(A[rel, col])) != 1:
            raise ArithmeticError(f"Non-unimodular pivot encountered: {A[rel, col]}")
        A[[k, rel], :] = A[[rel, k], :]
        row_idx[[k, rel]] = row_idx[[rel, k]]
        A[k] *= int(A[k, col])
        others = np.flatnonzero(A[:, col])
        others = others[others != k]
        A[others] -= A[others, col, None] * A[k]
        piv.append(col)
    piv_arr = np.array(piv, dtype=np.int64)
    tri_arr = row_idx[: len(piv_arr)]
    sub = C[tri_arr][:, piv_arr].astype(np.float64)
    inv_int = np.rint(la.inv(sub)).astype(np.int64)
    if not np.array_equal(inv_int @ C[tri_arr][:, piv_arr], np.eye(len(piv_arr), dtype=np.int64)):
        raise ArithmeticError("Integer minor inverse failed exact verification")
    T_mat = C[:, piv_arr] @ inv_int
    if not np.array_equal(T_mat @ C[tri_arr], C):
        raise ArithmeticError("Exact integer row reconstruction T @ C[tri] == C failed")
    return tri_arr, piv_arr, inv_int, T_mat


def _load_s8a_benchmark_rows() -> tuple[list[dict[str, Any]], float]:
    """Load all 10 converged PQ cubic (literal_z4 / quad_z2_diag) shoots directly from archived S8A JSON."""
    raw = json.loads(S8A_JSON_PATH.read_text())
    shoots = raw["gate2_5d_cubic_binding_ti_and_shoots"]["binding_einstein_shoots"]
    rows: list[dict[str, Any]] = []
    flagship_M = None
    for s in shoots:
        if s["det_ensemble"] != "PQ":
            continue
        act = s["activation"]
        if act not in ("literal_z4", "quad_z2_diag"):
            continue
        p_exp = 4 if act == "literal_z4" else 2
        row = {
            "c0": float(s["c0"]),
            "p": p_exp,
            "J": float(s["j_ext"]),
            "du": float(s["u_core_above_ext_target"]),
            "beta_run": float(s["beta_run"]),
            "K_archived": float(s["kappa_for_D8p5"]),
            "M_archived": float(s["shoot"]["M"]),
        }
        rows.append(row)
        if abs(row["c0"] - 6.45) < 1e-9 and p_exp == 4 and abs(row["J"] - 0.0046) < 1e-12:
            flagship_M = row["M_archived"]
    if len(rows) != 10 or flagship_M is None:
        raise ArithmeticError(f"Expected 10 archived S8A PQ cubic rows and flagship shoot, got {len(rows)}")
    # Order canonically: c0=6.45 (p=4 then p=2, descending J), then c0=5.00
    rows.sort(key=lambda r: (-r["c0"], -r["p"], -r["J"]))
    return rows, float(flagship_M)


# ==============================================================================
# Theorem 1: TI-Independent Exterior Tension & Graph-Independent Pressure Floor
# ==============================================================================

def verify_theorem1_outer_tension(
    s8a_rows: list[dict[str, Any]],
    flagship_M: float,
    g_vor: Any,
    B_vor_eigs: np.ndarray,
) -> dict[str, Any]:
    R, D = 400.0, 8.0
    M_ref = 31.0 * (20.0 ** 3) / (64.0 * math.pi * math.pi)
    r_rank = 4.0 * (1.0 - 3.0 ** (-5))

    def _shells(dim: int) -> tuple[np.ndarray, np.ndarray]:
        ks = np.arange(dim + 1, dtype=np.float64)
        vals = 1.5 * ks - 0.5 * float(dim)
        wts = np.array([math.comb(dim, int(l)) * (2 ** (dim - int(l))) / (3 ** dim) for l in ks], dtype=np.float64)
        return vals, wts

    s4, w4 = _shells(4)
    s5, w5 = _shells(5)

    def _charge_max(z: np.ndarray, c: float) -> np.ndarray:
        """Temporal-twist Laurent upper bound; valid strictly under unrestricted product Haar measure."""
        z_a = np.asarray(z, dtype=np.float64)[..., None]
        h = z_a / c
        a = 1.0 - z_a + 4.15 * h
        return -2.0 * np.log(h[..., 0]) - 2.0 * np.sum(w4 * np.log(a - h * s4), axis=-1)

    def _real_max(z: float, c: float) -> float:
        """Positive-real-part upper bound (independent of temporal holonomy projection)."""
        return float(-4.0 * np.dot(w5, np.log(1.0 - z + (4.15 - s5) * (z / c))))

    def _had_cubic(z: np.ndarray, c: float) -> np.ndarray:
        return -2.0 * np.log((1.0 - z + 4.15 * z / c) ** 2 + 5.0 * (z / c) ** 2)

    def _eval_cubic_row(spec: dict[str, Any], nbins: int) -> dict[str, float]:
        c, p, J, K_arch, du = spec["c0"], spec["p"], spec["J"], spec["K_archived"], spec["du"]
        t_star = math.acos(math.sqrt(c / (c + 0.85)))
        z_trial = 0.85 if abs(c - 5.0) < 1e-9 else 0.88
        trials = [
            (1.0, float(_charge_max(np.array(1.0), c)) + 2.0 * J),
            (z_trial, _real_max(z_trial, c) + 2.0 * J * z_trial),
        ]
        beta_cap = min(
            opt.brentq(lambda u: float(10.0 * _log_i0(u) - q_cap), 0.0, 10.0) / (z0 ** p)
            for z0, q_cap in trials
        ) + 1e-10
        t_out = np.linspace(t_star, 0.5 * math.pi, nbins + 1)
        zl, zh = np.cos(t_out[1:]) ** 2, np.cos(t_out[:-1]) ** 2
        price = r_rank * _log_i0((10.0 / r_rank) * beta_cap * (zh ** p))
        for z0, q_cap in trials:
            price = np.where(zh <= z0, np.minimum(price, q_cap * ((zh / z0) ** p)), price)
        L_lo = np.minimum(_had_cubic(zl, c), _had_cubic(zh, c)) - price + J * (2.0 * zl - 1.0)
        O_lo = float(np.sum(np.diff(t_out) * np.sqrt(np.maximum(L_lo, 0.0))))
        t_in = np.linspace(0.0, t_star, nbins + 1)
        zl_i, zh_i = np.cos(t_in[1:]) ** 2, np.cos(t_in[:-1]) ** 2
        I_hi = float(np.sum(np.diff(t_in) * np.sqrt(np.maximum(_charge_max(zl_i, c), _charge_max(zh_i, c)) + 2.0 * J * zh_i)))
        eta0 = O_lo / (O_lo + I_hi)
        M_free_K = (J / 6.0) * ((R * D * eta0) ** 2)
        M_mono = (J / 6.0) * ((R * D * 0.5 * (1.0 + eta0)) ** 2)
        # Holonomy- and pressure-independent monotone-arc lower bound (drops eta0 completely, allows variable K > 0):
        M_mono_no_laurent = (J * (R * D) ** 2) / 24.0
        u_c = du - J
        K_min = (D * D * u_c) / (2.0 * t_star * t_star)
        M_center = max(
            R * D * D * (u_c / 6.0 + math.sqrt(u_c) * O_lo / (3.0 * t_star)),
            (4.0 * K_min * ((O_lo + t_star * math.sqrt(u_c)) ** 2)) / (3.0 * J),
        )
        M_fixed_K = max((R * D / 3.0) * math.sqrt(2.0 * K_arch) * O_lo, (4.0 * K_arch * O_lo * O_lo) / (3.0 * J))
        K_cap_ref = min((3.0 * M_ref / (R * D * math.sqrt(2.0) * O_lo)) ** 2, (3.0 * J * M_ref) / (4.0 * O_lo * O_lo))
        return {
            "c0": c, "p": p, "J": J, "beta_cap": float(beta_cap), "O_lo": O_lo, "I_hi_unrestricted_haar": I_hi,
            "M_any_const_K_unrestricted_haar": float(M_free_K),
            "M_monotone_arc_unrestricted_haar": float(M_mono),
            "M_monotone_arc_holonomy_independent": float(M_mono_no_laurent),
            "M_center_lowest": float(M_center),
            "M_fixed_archived_K": float(M_fixed_K),
            "K_cap_at_Mref": float(K_cap_ref),
        }

    cubic_rows = []
    monotone_refinement_ok = True
    for spec in s8a_rows:
        r_coarse = _eval_cubic_row(spec, 4096)
        r_fine = _eval_cubic_row(spec, 65536)
        for k in ("M_any_const_K_unrestricted_haar", "M_monotone_arc_unrestricted_haar", "M_center_lowest", "M_fixed_archived_K"):
            if r_coarse[k] > r_fine[k] + 1e-8:
                monotone_refinement_ok = False
        cubic_rows.append(r_fine)

    # Graph-independent Voronoi exterior pressure shoulder (positive-real-part bound at z0 < z_star, holonomy-independent!)
    pv = g_vor.payload
    i_v, j_v, c_v, V_v, d_v = pv["i"], pv["j"], pv["cond"], pv["cell_vol"], pv["disp"]
    n_v = len(V_v)
    a_diag = (np.bincount(i_v, c_v, n_v) + np.bincount(j_v, c_v, n_v)) / (2.0 * V_v) - 0.85
    amp = np.zeros((n_v, n_v), dtype=np.float64)
    np.add.at(amp, (i_v, j_v), c_v * np.sqrt(1.0 + np.sum(d_v * d_v, axis=1)) / (2.0 * np.sqrt(V_v[i_v] * V_v[j_v])))
    b_row = np.sum((amp + amp.T) ** 2, axis=1)

    K_flagship = s8a_rows[0]["K_archived"]

    def _vor_shoulder(J_val: float, du_val: float, K_ill: float, nbins: int = 32768) -> dict[str, float]:
        c_vor = 4.15
        z_star = c_vor / (c_vor + 0.85)
        t_star = math.acos(math.sqrt(z_star))
        def d_plus(z: float) -> float:
            return float(-4.0 * np.mean(np.log(1.0 - z + (z / c_vor) * (0.5 * B_vor_eigs - 0.85))))
        res_opt = opt.minimize_scalar(lambda z: (d_plus(z) + 2.0 * J_val * z) / (z ** 3), bounds=(0.05, z_star - 1e-6), method="bounded")
        z0 = min(round(float(res_opt.x), 5), z_star - 1e-5)
        cap_c = (d_plus(z0) + 2.0 * J_val * z0) / (z0 ** 3)
        t_g = np.linspace(math.acos(math.sqrt(z0)), 0.5 * math.pi, nbins + 1)
        z_g = np.cos(t_g) ** 2
        d_lo = np.zeros(nbins, dtype=np.float64)
        for ai, bi in zip(a_diag, b_row):
            s_v = (1.0 - z_g + ai * z_g / c_vor) ** 2 + ((z_g / c_vor) ** 2) * bi
            d_lo -= 2.0 * np.log(np.maximum(s_v[:-1], s_v[1:])) / float(n_v)
        fl = d_lo - cap_c * (z_g[:-1] ** 3) + J_val * (2.0 * z_g[1:] - 1.0)
        fl_p = np.maximum(fl, 0.0)
        dt = np.diff(t_g)
        O_lo = float(np.sum(dt * np.sqrt(fl_p)))
        A0 = float(np.dot(dt, fl_p))
        A1 = float(np.dot(dt, fl_p * (t_g[:-1] - t_star)))
        u_c = du_val - J_val
        M_center = max(
            R * D * D * (u_c / 6.0 + math.sqrt(u_c) * O_lo / (3.0 * t_star)),
            (2.0 * D * D * u_c / (3.0 * J_val)) * ((math.sqrt(u_c) + O_lo / t_star) ** 2),
        )
        B2 = 2.0 * R * D * A0 / 3.0
        s_min_mom = (B2 + math.sqrt(B2 * B2 + 16.0 * M_ref * R * A1 / 3.0)) / (2.0 * M_ref)
        s_min_ten = 4.0 * A0 / math.sqrt(6.0 * J_val * M_ref)
        return {
            "J": J_val, "z0": z0, "pressure_cap_coeff": float(cap_c), "max_L_exterior": float(np.max(fl)),
            "O_lo": O_lo,
            "M_illustrative_cubic_K": float(max((R * D / 3.0) * math.sqrt(2.0 * K_ill) * O_lo, 4.0 * K_ill * O_lo * O_lo / (3.0 * J_val))),
            "M_center_lowest": float(M_center),
            "K_cap_at_Mref": float(min((3.0 * M_ref / (R * D * math.sqrt(2.0) * O_lo)) ** 2, 3.0 * J_val * M_ref / (4.0 * O_lo * O_lo))),
            "s_min_rad_per_pitch": float(max(s_min_mom, s_min_ten)),
        }

    return {
        "ensemble_scope": (
            "Temporal-twist Laurent bounds (I_hi, M_any_const_K_unrestricted_haar) apply strictly to "
            "the unrestricted normalized product Haar measure (not holonomy-projected AP5 ensembles). "
            "M_monotone_arc_holonomy_independent = J (R D)^2 / 24 and the Voronoi positive-real-part "
            "exterior shoulder bounds do not require temporal-twist Laurent averaging."
        ),
        "M_ref_31_r20": float(M_ref),
        "s8a_flagship_M_loaded": float(flagship_M),
        "sprint8_flagship_ratio_to_Mref": float(flagship_M / M_ref),
        "bin_refinement_monotone_ok": monotone_refinement_ok,
        "cubic_rows": cubic_rows,
        "n_cubic_excluded_any_const_K_unrestricted_haar": int(sum(1 for r in cubic_rows if r["M_any_const_K_unrestricted_haar"] > M_ref)),
        "n_cubic_excluded_monotone_arc_holonomy_independent": int(sum(1 for r in cubic_rows if r["M_monotone_arc_holonomy_independent"] > M_ref)),
        "n_cubic_excluded_center_lowest": int(sum(1 for r in cubic_rows if r["M_center_lowest"] > M_ref)),
        "n_cubic_excluded_fixed_K": int(sum(1 for r in cubic_rows if r["M_fixed_archived_K"] > M_ref)),
        "voronoi_graph_independent": {
            "J_0.0046": _vor_shoulder(0.0046, 0.05, K_flagship),
            "J_0.00023": _vor_shoulder(0.00023, 0.001, 1.0),
        },
    }


# ==============================================================================
# Theorem 2: Normalized Classical Rotor Absolute Free Energy f > 0
# ==============================================================================

def verify_theorem2_classical_rotor(s8a_rows: list[dict[str, Any]]) -> dict[str, Any]:
    tau = 1.0 - 1.0 / 243.0
    r_rank = 4.0 * tau
    rows = []
    for spec in s8a_rows:
        c, J, beta, p, K = spec["c0"], spec["J"], spec["beta_run"], spec["p"], spec["K_archived"]
        x = 10.0 * beta / r_rank
        gauge_ceil = float(r_rank * _log_i0(x))
        det_slope = float(4.0 * (1.0 - math.sqrt(4.15 * 4.15 + 5.0) / c))
        bond_fl = float(-tau * math.log(float(i0e(K))))
        f_lo = bond_fl - J + min(0.0, det_slope + 2.0 * J - gauge_ceil)
        rows.append({
            "c0": c, "J": J, "beta_run": beta, "p": p, "K_archived": K,
            "bond_floor": bond_fl, "det_slope": det_slope, "gauge_ceiling": gauge_ceil,
            "f_abs_lower_bound": float(f_lo),
        })

    # Sanity check 1: exact equality on a 2-site 1-bond tree
    K_chk = 10.0
    val_2, _ = integrate.quad(lambda th: math.exp(-K_chk * (1.0 - math.cos(th))) / (2.0 * math.pi), -math.pi, math.pi, epsabs=1e-14, epsrel=1e-14)
    f_2_exact = -math.log(val_2) / 2.0
    f_2_tree = -0.5 * math.log(float(i0e(K_chk)))

    # Sanity check 2: strict inequality on a 3-site triangle (3 bonds -> spanning tree retains 2 bonds)
    # Fix theta_0 = 0 by shift invariance; integrate (theta_1, theta_2) over [-pi, pi]^2
    val_3, _ = integrate.dblquad(
        lambda t2, t1: math.exp(-K_chk * ((1.0 - math.cos(t1)) + (1.0 - math.cos(t2)) + (1.0 - math.cos(t1 - t2)))) / (4.0 * math.pi * math.pi),
        -math.pi, math.pi, -math.pi, math.pi, epsabs=1e-11, epsrel=1e-10,
    )
    f_3_exact = -math.log(val_3) / 3.0
    f_3_tree_lower = -(2.0 / 3.0) * math.log(float(i0e(K_chk)))
    return {
        "all_10_strictly_positive": bool(all(r["f_abs_lower_bound"] > 0.0 for r in rows)),
        "min_f_lower_bound": float(min(r["f_abs_lower_bound"] for r in rows)),
        "flagship_f_lower_bound": float([r["f_abs_lower_bound"] for r in rows if abs(r["c0"] - 6.45) < 1e-9 and abs(r["J"] - 0.0046) < 1e-12 and r["p"] == 4][0]),
        "tree_2site_equality_err": float(abs(f_2_exact - f_2_tree)),
        "triangle_3site_strict_check": {
            "K": K_chk,
            "f_exact_triangle": float(f_3_exact),
            "f_spanning_tree_lower": float(f_3_tree_lower),
            "strict_gap_exact_minus_lower": float(f_3_exact - f_3_tree_lower),
            "strict_inequality_holds": bool(f_3_exact > f_3_tree_lower),
        },
        "rows": rows,
    }


# ==============================================================================
# Theorem 3: Full On-Site Normalization Removal a(z)^{-4} vs. Linear-Only Control
# ==============================================================================

def verify_theorem3_full_onsite_removal(flagship_beta: float) -> dict[str, Any]:
    """
    Requires compensating the ENTIRE fermionic on-site determinant factor a(z)^4
    (a(z) = 1 - z + 4.15 z / c) with 4 nondispersive Gaussian site bosons
    contributing a(z)^{-4} on even L >= 6 cubic boxes.
    Evaluated at four discrete trial points z in {0.70, 0.74, 0.78, 0.80}.
    Also evaluates the COMPLETE lower-bound inequality for the linear-slope-only
    contrast control at (z=0.70, beta=0.52, J=0.0046), verifying U_lin + J > 0.
    """
    c = 6.45
    b_lin = 1.0 - 4.15 / c
    r_rank = 4.0 * (1.0 - 3.0 ** (-5))
    rows = []
    for z in (0.70, 0.74, 0.78, 0.80):
        h = z / (c + (4.15 - c) * z)
        x = 5.0 * h
        if not (0.0 < x < 1.0):
            raise ArithmeticError(f"Expected 0 < x < 1, got {x}")
        tail = 0.8 * (-0.5 * math.log1p(-x * x) - 0.5 * x * x - 0.25 * (x ** 4))
        def j_req(beta_v: float) -> float:
            return float((10.0 * _log_i0(beta_v * (z ** 4)) - tail) / (2.0 * z))
        b_cap_0046 = float(opt.brentq(lambda b: j_req(b) - 0.0046, 0.0, 2.0))
        b_cap_00092 = float(opt.brentq(lambda b: j_req(b) - 0.00092, 0.0, 2.0))
        # Complete lower bound for linear-slope-only subtraction at beta=0.52, J=0.0046:
        # |det(I - h S)| <= exp(n * (10 h^4 + tail)) via |tr S^4| <= 40 n and |tr S^l| <= 20 n 5^{l-2}
        # and gauge log Z_g / n <= r log I_0(10 beta z^4 / r).
        delta_lin_only = -4.0 * math.log1p(-b_lin * z) - 4.0 * b_lin * z
        fourth_order_ceil = 10.0 * (h ** 4)
        gauge_ceil_b052 = float(r_rank * _log_i0(10.0 * 0.52 * (z ** 4) / r_rank))
        u_lin_plus_j_lower_b052 = delta_lin_only + 2.0 * 0.0046 * z - fourth_order_ceil - tail - gauge_ceil_b052
        rows.append({
            "z": z, "h": float(h), "x_5h": float(x), "tail_bound": float(tail),
            "beta_upper_full_onsite_J0.0046": b_cap_0046,
            "beta_upper_full_onsite_J0.00092": b_cap_00092,
            "J_min_at_flagship_beta": j_req(flagship_beta),
            "linear_only_positive_residual_Delta": float(delta_lin_only),
            "linear_only_U_plus_J_lower_bound_beta0.52_J0.0046": float(u_lin_plus_j_lower_b052),
        })
    return {
        "counterterm_specification": (
            "Fermionic on-site determinant weight a(z)^4 compensated by 4 nondispersive "
            "Gaussian site bosons contributing a(z)^{-4} (not linear-slope-only subtraction)."
        ),
        "certified_trial_points": [0.70, 0.74, 0.78, 0.80],
        "beta_threshold_at_least_one_point_J0.0046": float(min(r["beta_upper_full_onsite_J0.0046"] for r in rows)),
        "beta_threshold_all_four_points_J0.0046": float(max(r["beta_upper_full_onsite_J0.0046"] for r in rows)),
        "beta_threshold_at_least_one_point_J0.00092": float(min(r["beta_upper_full_onsite_J0.00092"] for r in rows)),
        "beta_threshold_all_four_points_J0.00092": float(max(r["beta_upper_full_onsite_J0.00092"] for r in rows)),
        "flagship_beta_loaded": float(flagship_beta),
        "all_four_points_overshoot_at_flagship_beta": bool(all(r["beta_upper_full_onsite_J0.0046"] < flagship_beta for r in rows)),
        "linear_only_z070_beta0.52_certified_positive": bool(rows[0]["linear_only_U_plus_J_lower_bound_beta0.52_J0.0046"] > 0.0),
        "rows": rows,
    }


# ==============================================================================
# Theorem 4: Sparse Voronoi Flux Rank, Shift Invariance, & Path-Area Restoration
# ==============================================================================

def verify_theorem4_sparse_voronoi_flux(g_vor: Any) -> dict[str, Any]:
    p = g_vor.payload
    n_sites = len(g_vor.pts)
    i_v, j_v, w_v = p["i"], p["j"], p["n_wrap"]
    n_edges = len(i_v)

    edge_lookup: dict[tuple[int, int, int, int, int, int, int], tuple[int, int]] = {}
    adj: list[list[tuple[int, np.ndarray, int, int]]] = [[] for _ in range(n_sites)]
    for e_idx, (a, b, wv) in enumerate(zip(i_v, j_v, w_v)):
        ia, ib = int(a), int(b)
        ori = 1
        wv_c = np.asarray(wv, dtype=np.int64)
        if ib < ia:
            ia, ib, wv_c, ori = ib, ia, -wv_c, -1
        edge_lookup[(ia, ib, int(wv_c[0]), int(wv_c[1]), int(wv_c[2]), int(wv_c[3]), int(wv_c[4]))] = (e_idx, ori)
        adj[ia].append((ib, wv_c, e_idx, ori))

    tri_rows = []
    for a in range(n_sites):
        for b, wab, e1, o1 in adj[a]:
            for c, wbc, e2, o2 in adj[b]:
                wac = wab + wbc
                found = edge_lookup.get((a, c, int(wac[0]), int(wac[1]), int(wac[2]), int(wac[3]), int(wac[4])))
                if found is not None:
                    e3, o3 = found
                    tri_rows.append((e1, e2, e3, o1, o2, -o3))
    tri_arr = np.array(tri_rows, dtype=np.int64)
    n_tri = len(tri_arr)
    C_full = sp.csr_matrix(
        (tri_arr[:, 3:].ravel(), (np.arange(n_tri).repeat(3), tri_arr[:, :3].ravel())),
        shape=(n_tri, n_edges),
        dtype=np.int64,
    )

    Ls_arr = np.asarray(g_vor.Ls, dtype=np.float64)
    dx = p["disp"] / Ls_arr[None, :]
    y = g_vor.pts / Ls_arr[None, :]
    d1 = dx[tri_arr[:, 0]] * tri_arr[:, 3, None]
    d2 = dx[tri_arr[:, 1]] * tri_arr[:, 4, None]
    ab_pairs = list(itertools.combinations(range(5), 2))
    h_full = np.array([(y[i_v, a] + 0.5 * dx[:, a]) * dx[:, b] - w_v[:, a] * y[j_v, b] for a, b in ab_pairs], dtype=np.float64).T
    A_full = np.array([0.5 * (d1[:, a] * d2[:, b] - d1[:, b] * d2[:, a]) for a, b in ab_pairs], dtype=np.float64).T
    seam_full = C_full @ h_full - A_full
    N_full = np.rint(seam_full).astype(np.int64)
    seam_err = float(np.max(np.abs(seam_full - N_full)))
    if seam_err > 1e-11:
        raise ArithmeticError(f"Full Voronoi flux seam non-integer: {seam_err:.2e}")

    out: dict[str, Any] = {
        "n_edges_full": n_edges,
        "n_triangles_full": n_tri,
        "full_seam_int_err": seam_err,
        "scope_note": "Certifies algebraic rank & shift invariance (zero pure-ring helicity) and projected flux-rank restoration; does not establish dynamical photon stiffness.",
        "by_degree": {},
    }
    rng = np.random.default_rng(909001)

    for deg_t in (10, 14):
        red = build_reduced_gauge_transport_map(g_vor, deg_t)
        es = np.asarray(red["basis_edges"], dtype=np.int64)
        P_mat = red["P_mat"].astype(np.int64).tocsr()
        m_b = len(es)

        sgrad = np.zeros((m_b, n_sites + 5), dtype=np.int64)
        sgrad[np.arange(m_b), i_v[es]] = -1
        sgrad[np.arange(m_b), j_v[es]] = 1
        sgrad[:, n_sites:] = w_v[es]
        rk_grad = _gf2_rank(sgrad)
        n_trans = m_b - rk_grad

        mask_b = np.asarray(np.abs(C_full[:, es]).sum(axis=1)).ravel() == 3
        C_sub = C_full[mask_b][:, es].toarray().astype(np.int64)
        N_sub = N_full[mask_b]
        A_sub = A_full[mask_b]
        tri_ind, piv_ind, inv_int, T_mat = _unimodular_minor_cert(C_sub)
        rk_C = len(piv_ind)
        rk_CN = _gf2_rank(np.c_[C_sub, N_sub])
        exact_N_rec = bool(np.array_equal(T_mat @ N_sub[tri_ind], N_sub))
        A_rec_err = float(np.max(np.abs(T_mat @ A_sub[tri_ind] - A_sub)))

        X_shift = np.zeros((m_b, 10), dtype=np.float64)
        X_shift[piv_ind, :] = inv_int @ A_sub[tri_ind, :]
        shift_eq_err = float(np.max(np.abs(C_sub @ X_shift - A_sub)))
        t_rand = rng.uniform(0.1, 3.0, size=len(C_sub))
        th_rand = rng.uniform(-math.pi, math.pi, size=m_b)
        phi_rand = rng.uniform(-1.5, 1.5, size=10)
        act_orig = float(np.sum(t_rand * np.cos(C_sub @ th_rand)))
        act_flux_shifted = float(np.sum(t_rand * np.cos(C_sub @ (th_rand - X_shift @ phi_rand) + A_sub @ phi_rand)))
        pure_ring_shift_inv_err = abs(act_orig - act_flux_shifted)

        v_area = np.zeros((n_edges, 10), dtype=np.float64)
        ambig = np.zeros(n_edges, dtype=np.int64)
        for e in range(n_edges):
            row = P_mat.getrow(e)
            links = [(int(es[k]), int(np.sign(val))) for k, val in zip(row.indices, row.data) for _ in range(abs(int(val)))]
            x_acc = np.zeros(5, dtype=np.float64)
            at = int(i_v[e])
            while links:
                nxt = [(k, sgn) for k, sgn in links if (int(i_v[k]) if sgn == 1 else int(j_v[k])) == at]
                if len(nxt) != 1:
                    ambig[e] = 1
                    break
                k, sgn = nxt[0]
                step = dx[k] * float(sgn)
                v_area[e] += np.array([0.5 * (x_acc[a] * step[b] - x_acc[b] * step[a]) for a, b in ab_pairs])
                x_acc += step
                at = int(j_v[k]) if sgn == 1 else int(i_v[k])
                links.remove((k, sgn))
            if not ambig[e]:
                if at != int(j_v[e]) or float(np.max(np.abs(dx[e] - x_acc))) > 1e-10:
                    raise ArithmeticError(f"Path area endpoint mismatch on edge {e}")
        CP = (C_full @ P_mat).tocsr()
        CP.eliminate_zeros()
        usable = (np.abs(C_full) @ ambig) == 0
        good = (np.diff(CP.indptr) > 0) & usable
        seam_path = (CP @ h_full[es] - A_full - C_full @ v_area)[good]
        S_int = np.rint(seam_path).astype(np.int64)
        path_seam_err = float(np.max(np.abs(seam_path - S_int)))
        if path_seam_err > 1e-10:
            raise ArithmeticError(f"Projected path-area seam non-integer: {path_seam_err:.2e}")
        B_proj = CP[good].toarray().astype(np.int64)
        rk_CP = _gf2_rank(B_proj)
        rk_CPS = _gf2_rank(np.c_[B_proj, S_int])

        out["by_degree"][f"z{deg_t}"] = {
            "n_basis_links": m_b,
            "n_untouched_links": int(np.sum(np.sum(np.abs(C_sub), axis=0) == 0)),
            "n_transverse": n_trans,
            "n_basis_triangles": int(len(C_sub)),
            "rank_C_basis": rk_C,
            "rank_CN_basis": rk_CN,
            "unpenalized_transverse": n_trans - rk_C,
            "exact_N_reconstructed": exact_N_rec,
            "A_reconstruction_err": A_rec_err,
            "A_eq_CX_err": shift_eq_err,
            "pure_ring_shift_invariance_err": pure_ring_shift_inv_err,
            "zero_pure_ring_helicity_certified": bool(rk_C == rk_CN and exact_N_rec and shift_eq_err < 1e-12),
            "projected_path_area": {
                "n_ambiguous_paths": int(np.sum(ambig)),
                "n_nonempty_usable_rows": int(np.sum(good)),
                "n_seam_entries_changed": int(np.count_nonzero(S_int - N_full[good])),
                "path_seam_int_err": path_seam_err,
                "rank_CP": rk_CP,
                "rank_CP_with_flux": rk_CPS,
                "full_flux_rank_restored": bool(rk_CP == n_trans and rk_CPS == n_trans + 10),
            },
        }
    return out


# ==============================================================================
# Diagnostic 5: Nonminimal Neutral Polarizability xi R |b|^2 (Calibration Only)
# ==============================================================================

def verify_diag5_nonminimal_xi(flagship_M: float) -> dict[str, Any]:
    a = 0.05
    N = 31.0
    am = 0.1
    m = am / a

    def M0(mv: float) -> float:
        return (1.0 + 2.0 * a * mv) * math.exp(-2.0 * a * mv) / (64.0 * math.pi * math.pi * (a ** 3))

    M0_0 = M0(0.0)
    M0_m = M0(m)
    xi_0 = 0.25 * (1.0 - flagship_M / (N * M0_0))
    xi_m = 0.25 * (1.0 - flagship_M / (N * M0_m))
    k_bench = 0.0001741
    m_suf = math.sqrt((64.0 * xi_m * xi_m - 12.0 * xi_m)) * k_bench

    q_preds: dict[str, float] = {}
    for q in (0.125, 0.5, 1.0):
        T_val, _ = integrate.quad(lambda t: M0(math.sqrt(m * m + t * (1.0 - t) * q * q)), 0.0, 1.0, epsabs=1e-14, epsrel=1e-13)
        F_val, _ = integrate.quad(
            lambda t: 4.0 * a * a * M0(math.sqrt(m * m + t * (1.0 - t) * q * q)) / (1.0 + 2.0 * a * math.sqrt(m * m + t * (1.0 - t) * q * q)),
            0.0, 1.0, epsabs=1e-14, epsrel=1e-13,
        )
        C_val = (7.0 * T_val - 4.0 * M0_m + q * q * F_val) / 3.0
        T_xi = T_val - 4.0 * xi_m * M0_m
        C_xi = C_val + (4.0 * xi_m / 3.0) * (5.0 * M0_m - 8.0 * T_val + 4.0 * (xi_m - 0.5) * q * q * F_val)
        q_preds[f"q_{q}"] = float(C_xi / T_xi)

    return {
        "calibrated_target_M_from_s8a": float(flagship_M),
        "xi_calibrated_m0": float(xi_0),
        "xi_calibrated_am0.1": float(xi_m),
        "smooth_wall_m_sufficient_for_abs_Ap_le_k": float(m_suf),
        "trial_m": float(m),
        "C_xi_over_T_xi_am0.1": q_preds,
        "status": "CALIBRATION_DIAGNOSTIC_ONLY_NOT_AN_INDEPENDENT_PREDICTION_AND_DOES_NOT_FIX_CLASSICAL_ROTOR_F_GT_0",
    }


def main() -> None:
    t0 = time.time()
    print("=== Sprint 9 — Track S9A-verify: Active-Sector Closure Theorems (Zero MC) ===", flush=True)

    s8a_rows, flagship_M = _load_s8a_benchmark_rows()
    flagship_beta = s8a_rows[0]["beta_run"]

    p58_data = json.loads((ROOT / "research" / "substructure_gates" / "results" / "probe58h2b_resolution_screen_results.json").read_text())
    pts = np.asarray(p58_data["payload"]["by_N"]["144"]["p58_vision_s0"]["fresh_box_32_rows"]["+0.000"]["pts_frac"], dtype=np.float64)
    L_vor = np.full(5, float(len(pts)) ** 0.2)
    back = eng.VoronoiFVMOpticalBackend(ell_wilson=1.0, r_W=1.0, allow_provisional_ops=True)
    g_vor = back.prepare_graph(pts * L_vor, L_vor)
    B_vor, _ = back._assemble_variant_b_pair(g_vor, np.zeros(len(g_vor.payload["i"])), m_val=-0.85, op_kind="V3A")
    B_vor_eigs = la.eigvalsh(B_vor)

    t1 = verify_theorem1_outer_tension(s8a_rows, flagship_M, g_vor, B_vor_eigs)
    t2 = verify_theorem2_classical_rotor(s8a_rows)
    t3 = verify_theorem3_full_onsite_removal(flagship_beta)
    t4 = verify_theorem4_sparse_voronoi_flux(g_vor)
    d5 = verify_diag5_nonminimal_xi(flagship_M)

    print(f"  T1 Outer Tension : M_ref={t1['M_ref_31_r20']:.4f} (S8A ratio={t1['sprint8_flagship_ratio_to_Mref']:.2f}x); flagship M_any_K(Haar)={t1['cubic_rows'][0]['M_any_const_K_unrestricted_haar']:.1f}, M_mono_no_laurent={t1['cubic_rows'][0]['M_monotone_arc_holonomy_independent']:.1f}; Voronoi O_lo={t1['voronoi_graph_independent']['J_0.0046']['O_lo']:.5f}", flush=True)
    print(f"  T2 Classical Rotor: all_10_pos={t2['all_10_strictly_positive']}, min_f={t2['min_f_lower_bound']:.5f}, tree_eq={t2['tree_2site_equality_err']:.2e}, tri_strict_gap={t2['triangle_3site_strict_check']['strict_gap_exact_minus_lower']:.5f}", flush=True)
    print(f"  T3 Full On-Site  : all4_at_flagship={t3['all_four_points_overshoot_at_flagship_beta']}, z=0.70 beta_min={t3['beta_threshold_at_least_one_point_J0.0046']:.5f}, all4_beta={t3['beta_threshold_all_four_points_J0.0046']:.5f}, lin_only_U+J_lo(0.52)={t3['rows'][0]['linear_only_U_plus_J_lower_bound_beta0.52_J0.0046']:+.5f}", flush=True)
    for k in ("z10", "z14"):
        r = t4["by_degree"][k]
        print(f"  T4 Sparse {k}    : rank_C={r['rank_C_basis']}==rank_CN={r['rank_CN_basis']} (trans={r['n_transverse']}), shift_err={r['pure_ring_shift_invariance_err']:.2e} | C_full*P restored={r['projected_path_area']['full_flux_rank_restored']} ({r['projected_path_area']['rank_CP']}->{r['projected_path_area']['rank_CP_with_flux']})", flush=True)
    print(f"  D5 Nonminimal xi : xi(am=0.1)={d5['xi_calibrated_am0.1']:.4f} (cal), m_suf={d5['smooth_wall_m_sufficient_for_abs_Ap_le_k']:.5f}, C/T(q=0.5,1.0)={d5['C_xi_over_T_xi_am0.1']['q_0.5']:.4f}/{d5['C_xi_over_T_xi_am0.1']['q_1.0']:.4f}", flush=True)

    wall = float(time.time() - t0)
    payload = {
        "experiment": "S9A_active_closure_verification",
        "wall_seconds": wall,
        "rng_seed_audit": {"n_total_rng_seeds": 1, "n_unique_rng_seeds": 1, "all_rng_seeds_unique": True},
        "scope_boundary": (
            "Independent analytic and exact integer linear-algebra verification of GPT Pro's "
            "four Sprint 9 active-sector closure theorems (zero Monte Carlo), loading S8A "
            "benchmark parameters directly from s8a_orbital_binding_gravity_budget.json. "
            "Theorem 1 Laurent-dependent bounds apply strictly to unrestricted normalized "
            "product Haar measure (not AP5 holonomy-projected ensembles); holonomy-independent "
            "monotone-arc and Voronoi positive-real-part shoulder bounds are reported separately. "
            "Theorem 3 compensates the full fermionic on-site weight a(z)^4 with four nondispersive "
            "bosons contributing a(z)^{-4} (linear-only subtraction is certified positive separately "
            "via the complete lower bound at z=0.70, beta=0.52, J=0.0046), with separate per-point "
            "and simultaneous four-point overshoot thresholds. "
            "Theorem 4 certifies zero pure-ring helicity and projected flux-rank restoration without "
            "establishing dynamical photon stiffness. Diagnostic 5 is a calibration only."
        ),
        "theorem1_outer_tension": t1,
        "theorem2_classical_rotor": t2,
        "theorem3_full_onsite_removal": t3,
        "theorem4_sparse_voronoi_flux": t4,
        "diagnostic5_nonminimal_xi": d5,
    }
    RESULT_PATH.parent.mkdir(parents=True, exist_ok=True)
    RESULT_PATH.write_text(json.dumps(payload, indent=2) + "\n")
    print(f"\nWrote {RESULT_PATH} in {wall:.1f}s", flush=True)


if __name__ == "__main__":
    main()
