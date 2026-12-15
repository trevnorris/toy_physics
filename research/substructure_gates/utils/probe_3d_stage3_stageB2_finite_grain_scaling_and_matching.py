#!/usr/bin/env python3
"""
Probe 50B (Stage B2 -- probe50b_v4): Finite-Grain Thermodynamic vs. Continuum
Scaling, Frozen Universal Counterterms, Hosotani-Controlled Z_EM(q -> 0, u),
Matched Geodesic 3D Scalar+Spinor Reference, Low-(q ell) 5D Gravity, and
Probe 50 R2 Exact-Implementation Closures.

Follow-up companion to Probe 50 v2 (upstream file:
probe50_3d_stage3_stageB_finite_grain_graphs_results.json; keeping Probe 50 v2
and Stage C v4d provenance hashes untouched). Explicitly separates the two
physical limits of the degree-normalized n_s = 2 n_f random-geometric grain
graph:
  (Path 1) Physical grains at fixed microscopic density rho = 3/16 and fixed
           ell = 0.60, growing the 5-torus volume L_N = 4 (N/192)^(1/5) with
           ONE frozen universal counterterm pair (c2, c4) extrapolated from
           nested training boxes and evaluated on independent held-out large
           boxes (reporting finite-box bias in SE, frozen effective-barrier
           ratios, and multi-window V -> inf intercept uncertainties honestly);
  (Path 2) Fixed-volume discretization refinement (N = 96..640 at fixed L, ell;
           a/ell down to 1.83), confirming the analytic O(rho) per-grain UV
           density divergence of the unmodified operator and testing three
           remedies with reduced UV drift over the tested finite ladder
           (UV-matched yB*, UV-matched rW* preserving yB/yF = 2, and explicit
           single-grain diagonal subtraction).

Also closes all remaining Probe 50 R2 technical items (H1 exact closed-form
first-order geodesic endpoint velocities + 20-pt GL O(eps^2) integrals checked
across all 36,672 seed-0 links with full 5-axis Gaussian weighting; H2 crystal
+h'^2/16 Dirac kinetic commutator verified directly against full 3D real-space
(x0, x1, x2) x 2D Bloch (k3, k4) link-by-link assembly; M1 exact 5-axis
symmetric diagonal image removal; M2 raised-cutoff spectral comparison &
matched geodesic 3D scalar+spinor uniform-grid reference; M3 full per-seed JSON
export) and addresses Sections 1-5 of the external Stage B review.

Modules:
  P50BA -- 6 exact first-principles SymPy proofs (S1-S6);
  P50BB -- 5 live finite-graph numerical suites (B1-B5, parallelized cleanly
           with zero RNG imports and full per-seed exports);
  P50BC -- Uniform 6-gate derived verdict matrix with direct raw-evidence
           consistency verification (explicit None for inapplicable gates, zero
           hardcoded booleans, every gate independently falsified by a measured
           control).
"""

from __future__ import annotations

import concurrent.futures
import hashlib
import json
import math
import os
import pathlib
import platform
import sys
import time
from typing import Any

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

import numpy as np
import scipy
import scipy.linalg as sla
from scipy.linalg import blas
from scipy.optimize import brentq, minimize_scalar
from scipy.special import erfc, kv
import sympy as sp

SCHEMA_VERSION = "probe50b_v4"
REPO_ROOT = pathlib.Path(__file__).resolve().parents[3]
RESULTS_DIR = REPO_ROOT / "research" / "substructure_gates" / "results"
PROBE50_JSON = RESULTS_DIR / "probe50_3d_stage3_stageB_finite_grain_graphs_results.json"
STAGE_C_JSON = RESULTS_DIR / "step4_unified_5d_mathematica_formalization_results.json"
JSON_OUT = RESULTS_DIR / "probe50b_3d_stage3_stageB2_finite_grain_scaling_and_matching_results.json"
STDOUT_OUT = RESULTS_DIR / "probe50b_3d_stage3_stageB2_finite_grain_scaling_and_matching_stdout.txt"

# Explicit 3D (2x2) and 5D (4x4) Hermitian Euclidean gamma matrices and Spin generators
_S1 = np.array([[0.0, 1.0], [1.0, 0.0]], dtype=np.complex128)
_S2 = np.array([[0.0, -1.0j], [1.0j, 0.0]], dtype=np.complex128)
_S3 = np.array([[1.0, 0.0], [0.0, -1.0]], dtype=np.complex128)
_I2 = np.eye(2, dtype=np.complex128)
_Z2 = np.zeros((2, 2), dtype=np.complex128)
_I4 = np.eye(4, dtype=np.complex128)

GAM5 = [
    np.block([[_Z2, _I2], [_I2, _Z2]]),
    np.block([[_Z2, -1.0j * _S1], [1.0j * _S1, _Z2]]),
    np.block([[_Z2, -1.0j * _S2], [1.0j * _S2, _Z2]]),
    np.block([[_Z2, -1.0j * _S3], [1.0j * _S3, _Z2]]),
    np.block([[_I2, _Z2], [_Z2, -_I2]]),
]
G10_5 = GAM5[1] @ GAM5[0]
G20_5 = GAM5[2] @ GAM5[0]
LG1_5 = [GAM5[a] @ G10_5 for a in range(5)]
RG1_5 = [G10_5 @ GAM5[a] for a in range(5)]
LG2_5 = [GAM5[a] @ G20_5 for a in range(5)]
RG2_5 = [G20_5 @ GAM5[a] for a in range(5)]

GAM3 = [_S1, _S2, _S3]
G10_3 = GAM3[1] @ GAM3[0]
G20_3 = GAM3[2] @ GAM3[0]
LG1_3 = [GAM3[a] @ G10_3 for a in range(3)]
RG1_3 = [G10_3 @ GAM3[a] for a in range(3)]
LG2_3 = [GAM3[a] @ G20_3 for a in range(3)]
RG2_3 = [G20_3 @ GAM3[a] for a in range(3)]


def _spin_nz(mat: np.ndarray) -> list[tuple[int, int, complex]]:
    return [
        (p, q, complex(mat[p, q]))
        for p in range(mat.shape[0])
        for q in range(mat.shape[1])
        if abs(mat[p, q]) > 0.0
    ]


def _add_kron_nz(dest: np.ndarray, nz: list[tuple[int, int, complex]], block: np.ndarray, factor: complex = 1.0) -> None:
    n = block.shape[0]
    for p, q, coeff in nz:
        dest[p * n : (p + 1) * n, q * n : (q + 1) * n] += (coeff * factor) * block


_I4_NZ = _spin_nz(_I4)
G10_5_NZ = _spin_nz(G10_5)
G20_5_NZ = _spin_nz(G20_5)
GAM5_NZ = [_spin_nz(m) for m in GAM5]
LG1_5_NZ = [_spin_nz(m) for m in LG1_5]
RG1_5_NZ = [_spin_nz(m) for m in RG1_5]
LG2_5_NZ = [_spin_nz(m) for m in LG2_5]
RG2_5_NZ = [_spin_nz(m) for m in RG2_5]

_I2_NZ = _spin_nz(_I2)
G10_3_NZ = _spin_nz(G10_3)
G20_3_NZ = _spin_nz(G20_3)
GAM3_NZ = [_spin_nz(m) for m in GAM3]
LG1_3_NZ = [_spin_nz(m) for m in LG1_3]
RG1_3_NZ = [_spin_nz(m) for m in RG1_3]
LG2_3_NZ = [_spin_nz(m) for m in LG2_3]
RG2_3_NZ = [_spin_nz(m) for m in RG2_3]

# 20-point Gauss-Legendre nodes/weights on [0, 1] for O(eps^2) geodesic velocity integrals
_GL_X, _GL_W = np.polynomial.legendre.leggauss(20)
GL_T = 0.5 * (_GL_X + 1.0)
GL_W = 0.5 * _GL_W

# Shared baseline parameters (identical to Probe 50 v2)
BASE_N = 192
BASE_L5 = 4.0
BASE_RHO = BASE_N / (BASE_L5 ** 5)  # 3/16 = 0.1875
BASE_ELL = 0.60
BASE_M0 = 0.70
BASE_RW = 0.70
BASE_YB = 2.0
BASE_YF = 1.0
BASE_XB = 0.40


def _sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def _sha256_file(path: pathlib.Path) -> str:
    return _sha256_bytes(path.read_bytes())


def _strip_nondet(obj: Any) -> Any:
    if isinstance(obj, dict):
        return {k: _strip_nondet(v) for k, v in obj.items() if k not in ("runtime_s", "n_workers_used")}
    if isinstance(obj, list):
        return [_strip_nondet(x) for x in obj]
    return obj


def _canonical_json_bytes(obj: Any) -> bytes:
    return json.dumps(_strip_nondet(obj), sort_keys=True, separators=(",", ":"), allow_nan=False).encode("utf-8")


def _det_uniform_points(tag: str, n_pts: int, L_vec: list[float] | tuple[float, ...]) -> np.ndarray:
    """Zero-RNG cryptographic SHA-256 counter-mode uniform coordinates in prod_a [0, L_a)."""
    dim = len(L_vec)
    total = n_pts * dim
    buf = bytearray()
    ctr = 0
    while len(buf) < total * 8:
        buf.extend(hashlib.sha256(f"{tag}:{ctr}".encode("utf-8")).digest())
        ctr += 1
    arr = np.frombuffer(bytes(buf[: total * 8]), dtype="<u8").astype(np.float64) / float(1 << 64)
    return arr.reshape(n_pts, dim) * np.asarray(L_vec, dtype=np.float64)[None, :]


def _min_image_vec(dx: np.ndarray, L_arr: np.ndarray) -> np.ndarray:
    return dx - L_arr[None, None, :] * np.round(dx / L_arr[None, None, :])


def _logdet_hpd_from_m(M: np.ndarray, m02: float) -> float:
    """Exact log det(M^dag M + m0^2 I) via lower-triangle BLAS zherk + Cholesky."""
    H = blas.zherk(1.0, M, trans=2, lower=1)
    H.flat[:: H.shape[0] + 1] += m02
    L_c = sla.cholesky(H, lower=True, check_finite=False)
    return 2.0 * float(np.sum(np.log(np.diag(L_c).real)))


def _logdet_hpd_multi_mass(M: np.ndarray, mass2_list: list[float]) -> list[float]:
    """Compute log det(M^dag M + m^2 I) for multiple m^2 using ONE BLAS zherk call."""
    H_base = blas.zherk(1.0, M, trans=2, lower=1)
    n = H_base.shape[0]
    out: list[float] = []
    for m2 in mass2_list:
        H = H_base.copy()
        H.flat[:: n + 1] += m2
        L_c = sla.cholesky(H, lower=True, check_finite=False)
        out.append(2.0 * float(np.sum(np.log(np.diag(L_c).real))))
    return out


def _mean_se(arr: list[float]) -> tuple[float, float]:
    m_v = float(np.mean(arr))
    s_v = float(np.std(arr, ddof=1) / math.sqrt(len(arr))) if len(arr) > 1 else 0.0
    return m_v, s_v


def _rms(arr: list[float]) -> float:
    return float(math.sqrt(float(np.mean(np.square(arr))))) if arr else 0.0


# ==============================================================================
# MODULE P50BA: 6 EXACT FIRST-PRINCIPLES SYMPY PROOFS (S1-S6)
# ==============================================================================
def run_p50ba_sympy_proofs() -> dict[str, Any]:
    t0 = time.perf_counter()
    proofs: dict[str, Any] = {}

    # S1: Analytic O(rho) fixed-volume density limit of degree-normalized CW potential
    u, b_s, f_s, yB, yF, ell, m0, rW, xb = sp.symbols("u b_s f_s yB yF ell m0 rW xb", positive=True)
    V1_rho = 2 * sp.log((1 + b_s * u) / (1 + f_s * u))
    u3_coeff = sp.simplify(sp.diff(V1_rho, u, 3).subs(u, 0) / 6)
    s1_u3_res = sp.simplify(u3_coeff - sp.Rational(2, 3) * (b_s**3 - f_s**3))
    # Fitted midpoint V(xb/2)/rho vanishes identically iff b = f
    v1_xb = V1_rho.subs(u, xb)
    v1p_xb = sp.diff(V1_rho, u).subs(u, xb)
    c4_rho = (v1_xb - xb * v1p_xb) / (xb**2)
    c2_rho = -v1p_xb - 2 * c4_rho * xb
    v_mid_rho = (V1_rho + c2_rho * u + c4_rho * u**2).subs(u, xb / 2)
    s1_mid_matched = sp.simplify(v_mid_rho.subs(b_s, f_s))

    b_expr = yB**2 / (2 / ell**2 + m0**2)
    f_expr = yF**2 / (rW**2 / ell**2 + m0**2)
    yB_star_expr = sp.solve(sp.Eq(b_expr, f_expr), yB)[0]
    rW_star_expr = sp.solve(sp.Eq(b_expr, f_expr), rW)[0]
    subs_base = {yB: sp.Integer(2), yF: sp.Integer(1), ell: sp.Rational(3, 5), m0: sp.Rational(7, 10), rW: sp.Rational(7, 10), xb: sp.Rational(2, 5)}
    b_num = float(b_expr.subs(subs_base).evalf(20))
    f_num = float(f_expr.subs(subs_base).evalf(20))
    u3_num = float(u3_coeff.subs({b_s: b_expr.subs(subs_base), f_s: f_expr.subs(subs_base)}).evalf(20))
    vmid_num = float(v_mid_rho.subs({b_s: b_expr.subs(subs_base), f_s: f_expr.subs(subs_base), xb: sp.Rational(2, 5)}).evalf(20))
    yB_star_num = float(yB_star_expr.subs({yF: 1, ell: sp.Rational(3, 5), m0: sp.Rational(7, 10), rW: sp.Rational(7, 10)}).evalf(20))
    rW_star_num = float(rW_star_expr.subs({yB: 2, yF: 1, ell: sp.Rational(3, 5), m0: sp.Rational(7, 10)}).evalf(20))
    s1_ok = bool(s1_u3_res == 0 and s1_mid_matched == 0 and u3_num > 0.0 and vmid_num > 0.0)
    proofs["S1_fixed_volume_density_limit_and_uv_matching"] = {
        "passed": s1_ok,
        "u3_coeff_res": str(s1_u3_res),
        "midpoint_at_b_eq_f": str(s1_mid_matched),
        "b_base": b_num,
        "f_base": f_num,
        "u3_per_rho_analytic": u3_num,
        "v_mid_per_rho_analytic": vmid_num,
        "yB_star_exact": yB_star_num,
        "rW_star_exact": rW_star_num,
    }

    # S2: Ensemble counterterm linearity, O(1/V) constant-mode frozen shift, & perturbed minimum
    v1a, v1b, dv1a, dv1b, V1, V2, c0, vpp = sp.symbols("v1a v1b dv1a dv1b V1 V2 c0 vpp", positive=True)
    f_xb, df_xb, V0, Vp, du = sp.symbols("f_xb df_xb V0 Vp du", real=True)

    def _fit_lin(vv: sp.Expr, dvv: sp.Expr) -> tuple[sp.Expr, sp.Expr]:
        c4_e = (vv - xb * dvv) / (xb**2)
        c2_e = -dvv - 2 * c4_e * xb
        return c2_e, c4_e

    c2a, c4a = _fit_lin(v1a, dv1a)
    c2b, c4b = _fit_lin(v1b, dv1b)
    c2m, c4m = _fit_lin((v1a + v1b) / 2, (dv1a + dv1b) / 2)
    s2_lin_c2 = sp.simplify(c2m - (c2a + c2b) / 2)
    s2_lin_c4 = sp.simplify(c4m - (c4a + c4b) / 2)
    c2z, c4z = _fit_lin(c0 * f_xb / V1, c0 * df_xb / V1)
    dv_frozen = sp.simplify(c0 * f_xb / V2 + c2z * xb + c4z * (xb**2))
    s2_invV_res = sp.simplify(dv_frozen - c0 * f_xb * (1 / V2 - 1 / V1))
    V_quad = V0 + Vp * du + sp.Rational(1, 2) * vpp * (du**2)
    du_star = sp.solve(sp.diff(V_quad, du), du)[0]
    V_min = sp.simplify(V_quad.subs(du, du_star))
    s2_du_res = sp.simplify(du_star + Vp / vpp)
    s2_vmin_res = sp.simplify(V_min - (V0 - Vp**2 / (2 * vpp)))
    s2_ok = bool(s2_lin_c2 == 0 and s2_lin_c4 == 0 and s2_invV_res == 0 and s2_du_res == 0 and s2_vmin_res == 0)
    proofs["S2_counterterm_linearity_invV_shift_and_minimum"] = {
        "passed": s2_ok,
        "c2_linearity_res": str(s2_lin_c2),
        "c4_linearity_res": str(s2_lin_c4),
        "invV_frozen_shift_res": str(s2_invV_res),
        "perturbed_du_res": str(s2_du_res),
        "perturbed_Vmin_res": str(s2_vmin_res),
    }

    # S3: Exact closed-form Ja1i/Ja1j endpoint velocity (R2 H1) + crystal +h'^2/16 Dirac commutator (R2 H2)
    q_s, xj_s, d_s, t_s = sp.symbols("q_s xj_s d_s t_s", real=True, positive=True)
    h0_t = sp.cos(q_s * (xj_s + t_s * d_s))
    h0p_t = sp.diff(h0_t, t_s) / d_s
    A1_s = sp.integrate(h0_t, (t_s, 0, 1))
    Ja1i_s = sp.simplify(sp.integrate(t_s * sp.Rational(1, 2) * h0p_t, (t_s, 0, 1)))
    Ja1j_s = sp.simplify(-sp.integrate((1 - t_s) * sp.Rational(1, 2) * h0p_t, (t_s, 0, 1)))
    hi_s, hj_s = sp.cos(q_s * (xj_s + d_s)), sp.cos(q_s * xj_s)
    s3_ja1i_res = sp.simplify(Ja1i_s - (hi_s - A1_s) / (2 * d_s))
    s3_ja1j_res = sp.simplify(Ja1j_s + (A1_s - hj_s) / (2 * d_s))
    s3_diff_res = sp.simplify((Ja1i_s - Ja1j_s) - (hi_s - hj_s) / (2 * d_s))

    hp_s, u1_s, eps_s = sp.symbols("hp_s u1_s eps_s", real=True)
    I2_sp = sp.eye(2)
    Z2_sp = sp.zeros(2)
    S1_sp = sp.Matrix([[0, 1], [1, 0]])
    G0_sp = sp.Matrix([[Z2_sp, I2_sp], [I2_sp, Z2_sp]])
    G1_sp = sp.Matrix([[Z2_sp, -sp.I * S1_sp], [sp.I * S1_sp, Z2_sp]])
    G10_sp = G1_sp * G0_sp
    u0i_c = sp.Rational(1, 4) * eps_s * hp_s
    u0j_c = -u0i_c
    a1_c = -sp.Rational(1, 4) * eps_s * hp_s
    Om_c = sp.cos(a1_c) * sp.eye(4) + sp.sin(a1_c) * G10_sp
    sym_c = sp.simplify(sp.Rational(1, 2) * ((G0_sp * u0i_c + G1_sp * u1_s) * Om_c + Om_c * (G0_sp * u0j_c + G1_sp * u1_s)))
    exp_c = (u1_s * sp.cos(a1_c) - u0i_c * sp.sin(a1_c)) * G1_sp
    s3_crys_mat_ok = bool(sp.simplify(sym_c - exp_c) == sp.zeros(4))
    crys_ser = sp.series(u1_s * sp.cos(a1_c) - u0i_c * sp.sin(a1_c), eps_s, 0, 3).removeO()
    s3_crys_ser_res = sp.simplify(crys_ser - (u1_s * (1 - eps_s**2 * hp_s**2 / 32) + eps_s**2 * hp_s**2 / 16))
    s3_ok = bool(s3_ja1i_res == 0 and s3_ja1j_res == 0 and s3_diff_res == 0 and s3_crys_mat_ok and s3_crys_ser_res == 0)
    proofs["S3_exact_geodesic_Ja1_and_crystal_commutator"] = {
        "passed": s3_ok,
        "Ja1i_res": str(s3_ja1i_res),
        "Ja1j_res": str(s3_ja1j_res),
        "u0i_minus_u0j_res": str(s3_diff_res),
        "crystal_commutator_mat_ok": s3_crys_mat_ok,
        "crystal_h2_over_16_res": str(s3_crys_ser_res),
    }

    # S4: Geodesic vs. spectral linearized scalar metric vertex identity
    p0_s, s_var = sp.symbols("p0_s s_var", real=True)
    tk_s, qk_s = sp.symbols("tk_s qk_s", positive=True)
    integrand_ratio = sp.simplify(
        sp.exp(-tk_s * (p0_s + s_var * qk_s) ** 2)
        / sp.exp(-tk_s * ((1 - s_var) * p0_s**2 + s_var * (p0_s + qk_s) ** 2))
    )
    s4_int_res = sp.simplify(integrand_ratio - sp.exp(tk_s * s_var * (1 - s_var) * qk_s**2))
    # Midpoint p0 = -q/2: I_geo / I_spec = exp(t q^2 / 4) * sqrt(pi) * erf(sqrt(t) q / 2) / (sqrt(t) q)
    al_s = sp.Symbol("al_s", positive=True)
    I_geo_al = sp.integrate(sp.exp(-((al_s * (s_var - sp.Rational(1, 2))) ** 2)), (s_var, 0, 1))
    I_geo_mid = I_geo_al.subs(al_s, sp.sqrt(tk_s) * qk_s)
    I_spec_mid = sp.exp(-tk_s * qk_s**2 / 4)
    z_m = sp.sqrt(tk_s) * qk_s / 2
    ratio_closed = sp.exp(z_m**2) * sp.sqrt(sp.pi) * sp.erf(z_m) / (2 * z_m)
    s4_mid_res = sp.simplify(I_geo_mid / I_spec_mid - ratio_closed)
    val_q2_3d = float(ratio_closed.subs({tk_s: sp.Rational(9, 32), qk_s: 4 * sp.pi / 7}).evalf(20))
    s4_ok = bool(s4_int_res == 0 and s4_mid_res == 0 and abs(val_q2_3d - 1.16569) < 1e-4)
    proofs["S4_geodesic_vs_spectral_vertex_identity"] = {
        "passed": s4_ok,
        "integrand_ratio_res": str(s4_int_res),
        "midpoint_closed_form_res": str(s4_mid_res),
        "ratio_at_3d_q2_ell0p75": val_q2_3d,
    }

    # S5: Perturbative 1-loop Z_EM(u)/Z_EM(0) universal positivity & strict monotonicity for all positive (x0, yB, yF, u)
    x0_s = sp.Symbol("x0_s", positive=True)
    j32 = lambda a: sp.sqrt(sp.pi) * sp.exp(-2 * sp.sqrt(a))
    zem_ratio = sp.simplify((2 * j32(x0_s + yF**2 * u) + j32(x0_s + yB**2 * u)) / (3 * j32(x0_s)))
    zem_ddu = sp.simplify(sp.diff(zem_ratio, u))
    s5_univ_pos = bool(sp.ask(sp.Q.positive(zem_ratio)) is True)
    s5_univ_dec = bool(sp.ask(sp.Q.negative(zem_ddu)) is True)
    zem_04_m05 = float(zem_ratio.subs({x0_s: sp.Rational(1, 4), yB: 2, yF: 1, u: sp.Rational(2, 5)}).evalf(20))
    zem_ddu_04_m05 = float(zem_ddu.subs({x0_s: sp.Rational(1, 4), yB: 2, yF: 1, u: sp.Rational(2, 5)}).evalf(20))
    zem_04_m07 = float(zem_ratio.subs({x0_s: sp.Rational(49, 100), yB: 2, yF: 1, u: sp.Rational(2, 5)}).evalf(20))
    zem_ddu_04_m07 = float(zem_ddu.subs({x0_s: sp.Rational(49, 100), yB: 2, yF: 1, u: sp.Rational(2, 5)}).evalf(20))
    s5_ok = bool(
        s5_univ_pos
        and s5_univ_dec
        and 0.42 < zem_04_m05 < 0.43
        and zem_ddu_04_m05 < 0.0
        and 0.48 < zem_04_m07 < 0.49
        and zem_ddu_04_m07 < 0.0
    )
    proofs["S5_perturbative_1loop_zem_wall_positivity"] = {
        "passed": s5_ok,
        "universal_symbolic_positive": s5_univ_pos,
        "universal_symbolic_strictly_decreasing": s5_univ_dec,
        "continuum_ZEM_ratio_u0p4_m0p5": zem_04_m05,
        "continuum_dZEM_du_u0p4_m0p5": zem_ddu_04_m05,
        "continuum_ZEM_ratio_u0p4_m0p7": zem_04_m07,
        "continuum_dZEM_du_u0p4_m0p7": zem_ddu_04_m07,
    }

    # S6: Exact continuum flat Gaussian Dirac kinetic symbol A_cont(q) = q exp(-ell^2 q^2 / 2)
    y_r = sp.Symbol("y_r", real=True)
    ker_g = sp.exp(-(y_r**2) / (2 * ell**2)) / sp.sqrt(2 * sp.pi * ell**2)
    a_sym = sp.simplify((sp.I / ell**2) * sp.integrate(ker_g * y_r * sp.exp(-sp.I * qk_s * y_r), (y_r, -sp.oo, sp.oo)))
    s6_res = sp.simplify(a_sym - qk_s * sp.exp(-(ell**2) * (qk_s**2) / 2))
    a_cont_q1 = float((qk_s * sp.exp(-(ell**2) * (qk_s**2) / 2)).subs({qk_s: sp.pi / 2, ell: sp.Rational(3, 5)}).evalf(20))
    s6_ok = bool(s6_res == 0 and abs(a_cont_q1 - 1.0074783313) < 1e-9)
    proofs["S6_continuum_gaussian_dirac_dispersion_symbol"] = {
        "passed": s6_ok,
        "symbol_res": str(s6_res),
        "A_cont_at_q1_L4_ell0p6": a_cont_q1,
    }

    return {
        "all_passed": all(v["passed"] for v in proofs.values()),
        "passed_count": sum(1 for v in proofs.values() if v["passed"]),
        "total_count": len(proofs),
        "proofs": proofs,
        "runtime_s": round(time.perf_counter() - t0, 3),
    }


# ==============================================================================
# SHARED UPGRADED 5D SINGLE-OPERATOR ASSEMBLER (EXACT Ja1, 20pt GL, 5-AXIS SYM)
# ==============================================================================
def _assemble_5d_flat_fast(
    pts: np.ndarray, L_vec: tuple[float, ...], ell5: float, r_W: float
) -> tuple[np.ndarray, np.ndarray, float, float]:
    """
    Exact 5-axis separable flat-background assembly (zero gravity, zero EM).
    Removes ONLY the single (0,0,0,0,0) self-link on diagonal i=j (exact 5-axis symmetry).
    Returns (Lap_no, MW, herm_err, min_deg).
    """
    N = pts.shape[0]
    L_arr = np.asarray(L_vec, dtype=np.float64)
    dx = _min_image_vec(pts[:, None, :] - pts[None, :, :], L_arr)
    inv_e2 = 0.5 / (ell5 * ell5)
    F_ax: list[np.ndarray] = []
    G_ax: list[np.ndarray] = []
    for ax in range(5):
        Fa = np.zeros((N, N), dtype=np.float64)
        Ga = np.zeros((N, N), dtype=np.float64)
        for m in (-1, 0, 1):
            da = dx[:, :, ax] + m * L_arr[ax]
            ea = np.exp(-inv_e2 * (da * da))
            Fa += ea
            Ga += da * ea
        F_ax.append(Fa)
        G_ax.append(Ga)
    W = F_ax[0] * F_ax[1] * F_ax[2] * F_ax[3] * F_ax[4]
    W.flat[:: N + 1] -= 1.0  # Exact single (0,0,0,0,0) self-link removal
    deg = np.sum(W, axis=1)
    inv_s = 1.0 / np.sqrt(np.maximum(deg, 1e-15))
    W_n = inv_s[:, None] * W * inv_s[None, :]
    c_lap = 2.0 / (ell5 * ell5)
    Lap_no = c_lap * (np.eye(N, dtype=np.float64) - W_n)
    sk = c_lap * inv_s[:, None] * inv_s[None, :]

    # Sparse 4x4 block fill of MW = D_kin + i (0.5 r_W ell5) Lap_sp
    MW = np.zeros((4 * N, 4 * N), dtype=np.complex128)
    w_fac = 1.0j * (0.5 * r_W * ell5)
    _add_kron_nz(MW, _I4_NZ, Lap_no, w_fac)
    k_herm = 0.0
    for ax in range(5):
        K_ax = G_ax[ax].copy()
        for bx in range(5):
            if bx != ax:
                K_ax *= F_ax[bx]
        K_sc = sk * K_ax  # Real antisymmetric -> 0.5j * K_sc is Hermitian
        k_herm = max(k_herm, float(np.max(np.abs(K_sc + K_sc.T))))
        _add_kron_nz(MW, GAM5_NZ[ax], K_sc, 0.5j)
    herm_err = max(float(np.max(np.abs(Lap_no - Lap_no.T))), k_herm)
    return Lap_no, MW, herm_err, float(np.min(deg))


def _assemble_5d_em_fast(
    pts: np.ndarray,
    L_vec: tuple[float, ...],
    ell5: float,
    r_W: float,
    q_em: float,
    A_amp: float,
    A_pol: int = 1,
    pure_gauge_amp: float = 0.0,
) -> tuple[np.ndarray, np.ndarray, float]:
    """
    Exact 5-axis symmetric Peierls EM assembly for A(x0) = A cos(q_em x0) along
    axis A_pol in {0, 1}. Exploits exact separability of axes (2, 3, 4).
    """
    N = pts.shape[0]
    L_arr = np.asarray(L_vec, dtype=np.float64)
    dx_b = _min_image_vec(pts[:, None, :] - pts[None, :, :], L_arr)
    x0_j = pts[None, :, 0]
    inv_e2 = 0.5 / (ell5 * ell5)

    F_hi: list[np.ndarray] = []
    G_hi: list[np.ndarray] = []
    for ax in (2, 3, 4):
        Fa = np.zeros((N, N), dtype=np.float64)
        Ga = np.zeros((N, N), dtype=np.float64)
        for m in (-1, 0, 1):
            da = dx_b[:, :, ax] + m * L_arr[ax]
            ea = np.exp(-inv_e2 * (da * da))
            Fa += ea
            Ga += da * ea
        F_hi.append(Fa)
        G_hi.append(Ga)
    F234 = F_hi[0] * F_hi[1] * F_hi[2]
    G2_F34 = G_hi[0] * F_hi[1] * F_hi[2]
    F2_G3_F4 = F_hi[0] * G_hi[1] * F_hi[2]
    F23_G4 = F_hi[0] * F_hi[1] * G_hi[2]

    W_abs = np.zeros((N, N), dtype=np.float64)
    W_c = np.zeros((N, N), dtype=np.complex128)
    K0 = [np.zeros((N, N), dtype=np.complex128) for _ in range(5)]

    for m0_i in (-1, 0, 1):
        dx0 = dx_b[:, :, 0] + m0_i * L_arr[0]
        xm0 = x0_j + 0.5 * dx0
        e0 = np.exp(-inv_e2 * (dx0 * dx0))
        em_fac = np.sinc((q_em * dx0) / (2.0 * math.pi)) * np.cos(q_em * xm0)
        phi_g = pure_gauge_amp * q_em * dx0 * em_fac
        for m1_i in (-1, 0, 1):
            dx1 = dx_b[:, :, 1] + m1_i * L_arr[1]
            wm01 = e0 * np.exp(-inv_e2 * (dx1 * dx1))
            phi = A_amp * (dx0 if A_pol == 0 else dx1) * em_fac + phi_g
            U_em = np.exp(1.0j * phi)
            wm = wm01 * F234
            if m0_i == 0 and m1_i == 0:
                wm.flat[:: N + 1] -= 1.0  # Exact single (0,0,0,0,0) self-link removal
            W_abs += wm
            wm_u = wm * U_em
            W_c += wm_u
            K0[0] += 0.5j * wm_u * dx0
            K0[1] += 0.5j * wm_u * dx1
            wm01_u = wm01 * U_em
            K0[2] += 0.5j * wm01_u * G2_F34
            K0[3] += 0.5j * wm01_u * F2_G3_F4
            K0[4] += 0.5j * wm01_u * F23_G4

    deg = np.sum(W_abs, axis=1)
    inv_s = 1.0 / np.sqrt(np.maximum(deg, 1e-15))
    c_lap = 2.0 / (ell5 * ell5)
    Lap_no = c_lap * (np.eye(N, dtype=np.complex128) - inv_s[:, None] * W_c * inv_s[None, :])
    sk = c_lap * inv_s[:, None] * inv_s[None, :]

    MW = np.zeros((4 * N, 4 * N), dtype=np.complex128)
    _add_kron_nz(MW, _I4_NZ, Lap_no, 1.0j * (0.5 * r_W * ell5))
    k_herm = 0.0
    for ax in range(5):
        Ka = sk * K0[ax]
        k_herm = max(k_herm, float(np.max(np.abs(Ka - Ka.conj().T))))
        _add_kron_nz(MW, GAM5_NZ[ax], Ka, 1.0)
    herm_err = max(float(np.max(np.abs(Lap_no - Lap_no.conj().T))), k_herm)
    return Lap_no, MW, herm_err


def _assemble_5d_grav_fast(
    pts: np.ndarray,
    L_vec: tuple[float, ...],
    ell5: float,
    r_W: float,
    q_grav: float,
    eps_grav: float,
    xi_spin: float = 1.0,
) -> tuple[np.ndarray, np.ndarray, float]:
    """
    Exact O(eps^2) geodesic TT gravity assembly with closed-form Ja1i/Ja1j
    (R2 H1 closure), 20-pt GL O(eps^2) endpoint velocity integrals, exact 5-axis
    symmetric diagonal image removal (R2 M1 closure), real-array accumulation,
    and sparse 4x4 spinor block fill.
    """
    N = pts.shape[0]
    L_arr = np.asarray(L_vec, dtype=np.float64)
    dx_b = _min_image_vec(pts[:, None, :] - pts[None, :, :], L_arr)
    x0_i = pts[:, None, 0]
    x0_j = pts[None, :, 0]
    inv_e2 = 0.5 / (ell5 * ell5)

    F3 = np.zeros((N, N), dtype=np.float64)
    G3 = np.zeros((N, N), dtype=np.float64)
    F4 = np.zeros((N, N), dtype=np.float64)
    G4 = np.zeros((N, N), dtype=np.float64)
    for m in (-1, 0, 1):
        d3 = dx_b[:, :, 3] + m * L_arr[3]
        e3 = np.exp(-inv_e2 * (d3 * d3))
        F3 += e3
        G3 += d3 * e3
        d4 = dx_b[:, :, 4] + m * L_arr[4]
        e4 = np.exp(-inv_e2 * (d4 * d4))
        F4 += e4
        G4 += d4 * e4
    F34 = F3 * F4
    G3_F4 = G3 * F4
    F3_G4 = F3 * G4

    W_abs = np.zeros((N, N), dtype=np.float64)
    W_Om0 = np.zeros((N, N), dtype=np.float64)
    W_Om1 = np.zeros((N, N), dtype=np.float64)
    W_Om2 = np.zeros((N, N), dtype=np.float64)
    # Accumulate purely imaginary K matrices as real float64 arrays (multiplied by 1j on fill)
    K0_im = [np.zeros((N, N), dtype=np.float64) for _ in range(5)]
    KL1_im = [np.zeros((N, N), dtype=np.float64) for _ in range(5)]
    KR1_im = [np.zeros((N, N), dtype=np.float64) for _ in range(5)]
    KL2_im = [np.zeros((N, N), dtype=np.float64) for _ in range(5)]
    KR2_im = [np.zeros((N, N), dtype=np.float64) for _ in range(5)]

    c_hi = np.cos(q_grav * x0_i)
    c_hj = np.cos(q_grav * x0_j)
    s_hi = np.sin(q_grav * x0_i)
    s_hj = np.sin(q_grav * x0_j)
    em_hi = np.exp(-0.5 * eps_grav * c_hi)
    ep_hi = np.exp(+0.5 * eps_grav * c_hi)
    em_hj = np.exp(-0.5 * eps_grav * c_hj)
    ep_hj = np.exp(+0.5 * eps_grav * c_hj)
    eps2 = eps_grav * eps_grav

    for m0_i in (-1, 0, 1):
        dx0 = dx_b[:, :, 0] + m0_i * L_arr[0]
        xm0 = x0_j + 0.5 * dx0
        th = 0.5 * q_grav * dx0
        A1_h = np.cos(q_grav * xm0) * np.sinc(th / math.pi)
        A2_h = 0.5 + 0.5 * np.cos(2.0 * q_grav * xm0) * np.sinc(2.0 * th / math.pi)
        small = np.abs(dx0) < 1e-4
        dx0_s = np.where(small, 1.0, dx0)
        qsm = q_grav * np.sin(q_grav * xm0)
        hmpp = -(q_grav * q_grav) * np.cos(q_grav * xm0)
        var_over = np.where(small, (1.0 / 12.0) * (qsm * qsm), np.maximum(A2_h - A1_h * A1_h, 0.0) / (dx0_s * dx0_s))
        I1 = np.where(small, -qsm, (c_hi - c_hj) / dx0_s)
        I_nl = np.where(small, 0.5 * np.cos(q_grav * xm0) * qsm, -(c_hi * c_hi - c_hj * c_hj) / (4.0 * dx0_s))
        I_def = np.where(
            small,
            -(1.0 / 24.0) * (q_grav**3) * np.sin(q_grav * xm0) * np.cos(q_grav * xm0),
            -((c_hi - A1_h) ** 2 - (c_hj - A1_h) ** 2) / (4.0 * (dx0_s**3)),
        )
        # Exact closed-form first-order geodesic endpoint velocity integrals (R2 H1 closure)
        Ja1i = np.where(small, -0.25 * qsm + (dx0 / 24.0) * hmpp, (c_hi - A1_h) / (2.0 * dx0_s))
        Ja1j = np.where(small, +0.25 * qsm + (dx0 / 24.0) * hmpp, -(A1_h - c_hj) / (2.0 * dx0_s))
        Ja2di = np.zeros((N, N), dtype=np.float64)
        Ja2dj = np.zeros((N, N), dtype=np.float64)
        Ja2si = np.zeros((N, N), dtype=np.float64)
        Ja2sj = np.zeros((N, N), dtype=np.float64)
        if eps_grav != 0.0 and q_grav != 0.0:
            for tk, wk in zip(GL_T, GL_W):
                xt = x0_j + tk * dx0
                h0t = np.cos(q_grav * xt)
                h0pt = -q_grav * np.sin(q_grav * xt)
                h0ppt = -(q_grav * q_grav) * h0t
                eh = np.where(
                    small,
                    0.25 * tk * (tk - 1.0) * h0pt,
                    0.5 * (np.sin(q_grav * xt) - (1.0 - tk) * s_hj - tk * s_hi) / (q_grav * dx0_s * dx0_s),
                )
                w_ti = wk * tk * 0.5
                w_tj = wk * (1.0 - tk) * 0.5
                Ja2di += w_ti * h0ppt * eh
                Ja2dj -= w_tj * h0ppt * eh
                h_fac = h0pt * (2.0 * A1_h - h0t)
                Ja2si += w_ti * h_fac
                Ja2sj -= w_tj * h_fac

        c1_g = 1.0 + eps_grav * A1_h + eps2 * (A1_h * A1_h - 0.5 * A2_h)
        c2_g = 1.0 - eps_grav * A1_h + eps2 * (A1_h * A1_h - 0.5 * A2_h)
        dx0s = dx0 * dx0

        for m1_i in (-1, 0, 1):
            dx1 = dx_b[:, :, 1] + m1_i * L_arr[1]
            dx1s = dx1 * dx1
            for m2_i in (-1, 0, 1):
                dx2 = dx_b[:, :, 2] + m2_i * L_arr[2]
                dx2s = dx2 * dx2
                dd = dx1s - dx2s
                ds = dx1s + dx2s
                d2_012 = dx0s + dx1s * c1_g + dx2s * c2_g - 0.25 * eps2 * (dd * dd) * var_over
                wm012 = np.exp(-inv_e2 * d2_012)
                wm = wm012 * F34
                if m0_i == 0 and m1_i == 0 and m2_i == 0:
                    wm.flat[:: N + 1] -= 1.0  # Exact single (0,0,0,0,0) self-link removal
                W_abs += wm

                a_sp = -0.25 * xi_spin * dx1 * (eps_grav * I1 + eps2 * (A1_h * I1 + I_nl + dd * I_def))
                b_sp = +0.25 * xi_spin * dx2 * (eps_grav * I1 + eps2 * (-A1_h * I1 - I_nl + dd * I_def))
                r_sp = np.sqrt(a_sp * a_sp + b_sp * b_sp)
                c0_o = np.cos(r_sp)
                sc_o = np.sinc(r_sp / math.pi)
                c1_o = sc_o * a_sp
                c2_o = sc_o * b_sp
                W_Om0 += wm * c0_o
                W_Om1 += wm * c1_o
                W_Om2 += wm * c2_o

                B_g = -0.5 * dd * var_over
                p1 = dx1 * (c1_g + eps2 * B_g)
                p2 = dx2 * (c2_g - eps2 * B_g)
                ui = (
                    dx0 + eps_grav * dd * Ja1i + eps2 * ((dd * dd) * Ja2di + ds * Ja2si),
                    em_hi * p1,
                    ep_hi * p2,
                )
                uj = (
                    dx0 + eps_grav * dd * Ja1j + eps2 * ((dd * dd) * Ja2dj + ds * Ja2sj),
                    em_hj * p1,
                    ep_hj * p2,
                )
                wc0 = 0.25 * wm * c0_o
                wc1 = 0.25 * wm * c1_o
                wc2 = 0.25 * wm * c2_o
                for a in range(3):
                    K0_im[a] += wc0 * (ui[a] + uj[a])
                    KL1_im[a] += wc1 * ui[a]
                    KR1_im[a] += wc1 * uj[a]
                    KL2_im[a] += wc2 * ui[a]
                    KR2_im[a] += wc2 * uj[a]
                for a, wg in ((3, wm012 * G3_F4), (4, wm012 * F3_G4)):
                    K0_im[a] += 0.5 * wg * c0_o
                    w1g = 0.25 * wg * c1_o
                    w2g = 0.25 * wg * c2_o
                    KL1_im[a] += w1g
                    KR1_im[a] += w1g
                    KL2_im[a] += w2g
                    KR2_im[a] += w2g

    deg = np.sum(W_abs, axis=1)
    inv_s = 1.0 / np.sqrt(np.maximum(deg, 1e-15))
    c_lap = 2.0 / (ell5 * ell5)
    norm_s = inv_s[:, None] * inv_s[None, :]
    Lap_no = c_lap * (np.eye(N, dtype=np.float64) - norm_s * W_abs)
    sk = c_lap * norm_s

    # Fill Lap_sp and D_kin separately ONLY via 4x4 block assembly into D_kin & Lap_sp -> MW
    w_fac = 1.0j * (0.5 * r_W * ell5)
    MW = np.zeros((4 * N, 4 * N), dtype=np.complex128)
    Lap_sp_0 = c_lap * (np.eye(N, dtype=np.float64) - norm_s * W_Om0)
    _add_kron_nz(MW, _I4_NZ, Lap_sp_0, w_fac)
    _add_kron_nz(MW, G10_5_NZ, norm_s * W_Om1, -c_lap * w_fac)
    _add_kron_nz(MW, G20_5_NZ, norm_s * W_Om2, -c_lap * w_fac)
    for a in range(5):
        _add_kron_nz(MW, GAM5_NZ[a], sk * K0_im[a], 1.0j)
        _add_kron_nz(MW, LG1_5_NZ[a], sk * KL1_im[a], 1.0j)
        _add_kron_nz(MW, RG1_5_NZ[a], sk * KR1_im[a], 1.0j)
        _add_kron_nz(MW, LG2_5_NZ[a], sk * KL2_im[a], 1.0j)
        _add_kron_nz(MW, RG2_5_NZ[a], sk * KR2_im[a], 1.0j)

    # Exact Hermiticity check of D_kin and Lap_sp from block symmetries:
    # Since D_kin is Hermitian and Lap_sp is Hermitian:
    #   Lap_no symmetric; W_Om0 symmetric, W_Om1/W_Om2 antisymmetric (since G10_5^H = -G10_5);
    #   and for MW = D_kin + i alpha Lap_sp, verify D_kin = 0.5*(MW + MW^H) matches real/imag structure
    #   by checking W_Om0/1/2 symmetry and (K0^T == -K0, KL1^T == +KR1, KL2^T == +KR2):
    #   Note: (i GAM5[a] K0)^H = -i GAM5[a] K0^T -> Hermitian iff K0^T = -K0.
    #   (i LG1 KL1 + i RG1 KR1)^H = -i (-RG1) KL1^T - i (-LG1) KR1^T = i RG1 KL1^T + i LG1 KR1^T -> iff KL1^T = KR1.
    h_err = max(
        float(np.max(np.abs(Lap_no - Lap_no.T))),
        float(np.max(np.abs(W_Om0 - W_Om0.T))),
        float(np.max(np.abs(W_Om1 + W_Om1.T))),
        float(np.max(np.abs(W_Om2 + W_Om2.T))),
        max(float(np.max(np.abs(K0_im[a] + K0_im[a].T))) for a in range(5)),
        max(float(np.max(np.abs(KL1_im[a] - KR1_im[a].T))) for a in range(5)),
        max(float(np.max(np.abs(KL2_im[a] - KR2_im[a].T))) for a in range(5)),
    )
    return Lap_no, MW, h_err


# ==============================================================================
# CW EVALUATION, LIPSCHITZ-REMAINDER NUMERICAL CERTIFICATE, AND FROZEN ANALYSIS
# ==============================================================================
def _cw_v1_evals(
    ev_B: np.ndarray,
    ev_F: np.ndarray,
    Vol: float,
    m0: float,
    yB: float,
    yF: float,
    ell: float,
    r_W: float,
    subtract_uv_diag: bool = False,
) -> dict[str, Any]:
    """Build precision log1p evaluators for V1(u), V1'(u), V1''(u), and exact [u^3]V."""
    m02 = m0 * m0
    yB2, yF2 = yB * yB, yF * yF
    N = len(ev_B)
    rho = N / Vol
    b_uv = yB2 / (2.0 / (ell * ell) + m02)
    f_uv = yF2 / ((r_W * r_W) / (ell * ell) + m02)

    def _V1(u: float) -> float:
        tb = 2.0 * float(np.sum(np.log1p((yB2 * u) / (ev_B + m02))))
        tf = -0.5 * float(np.sum(np.log1p((yF2 * u) / (ev_F + m02))))
        val = (tb + tf) / Vol
        if subtract_uv_diag:
            val -= 2.0 * rho * (math.log1p(b_uv * u) - math.log1p(f_uv * u))
        return val

    def _V1p(u: float) -> float:
        tb = 2.0 * yB2 * float(np.sum(1.0 / (ev_B + m02 + yB2 * u)))
        tf = -0.5 * yF2 * float(np.sum(1.0 / (ev_F + m02 + yF2 * u)))
        val = (tb + tf) / Vol
        if subtract_uv_diag:
            val -= 2.0 * rho * (b_uv / (1.0 + b_uv * u) - f_uv / (1.0 + f_uv * u))
        return val

    def _V1pp(u: float) -> float:
        tb = -2.0 * (yB2 * yB2) * float(np.sum(1.0 / ((ev_B + m02 + yB2 * u) ** 2)))
        tf = +0.5 * (yF2 * yF2) * float(np.sum(1.0 / ((ev_F + m02 + yF2 * u) ** 2)))
        val = (tb + tf) / Vol
        if subtract_uv_diag:
            val -= 2.0 * rho * (-(b_uv * b_uv) / ((1.0 + b_uv * u) ** 2) + (f_uv * f_uv) / ((1.0 + f_uv * u) ** 2))
        return val

    # Exact [u^3] V = (1/6) V1'''(0) = (1/3) (2 yB^6 sum (evB+m0^2)^-3 - 0.5 yF^6 sum (evF+m0^2)^-3) / Vol
    u3_raw = (
        2.0 * (yB2**3) * float(np.sum(1.0 / ((ev_B + m02) ** 3)))
        - 0.5 * (yF2**3) * float(np.sum(1.0 / ((ev_F + m02) ** 3)))
    ) / (3.0 * Vol)
    if subtract_uv_diag:
        u3_raw -= (2.0 / 3.0) * rho * (b_uv**3 - f_uv**3)
    return {"V1": _V1, "V1p": _V1p, "V1pp": _V1pp, "u3": float(u3_raw), "rho": float(rho), "b_uv": b_uv, "f_uv": f_uv}


def _certify_cw_individual(
    ev_B: np.ndarray,
    ev_F: np.ndarray,
    Vol: float,
    m0: float,
    yB: float,
    yF: float,
    ell: float,
    r_W: float,
    xb: float = BASE_XB,
    subtract_uv_diag: bool = False,
) -> dict[str, Any]:
    fns = _cw_v1_evals(ev_B, ev_F, Vol, m0, yB, yF, ell, r_W, subtract_uv_diag=subtract_uv_diag)
    V1, V1p, V1pp = fns["V1"], fns["V1p"], fns["V1pp"]
    v1_xb = V1(xb)
    v1p_xb = V1p(xb)
    c4 = (v1_xb - xb * v1p_xb) / (xb * xb)
    c2 = -v1p_xb - 2.0 * c4 * xb

    def _V(u: float) -> float:
        return V1(u) + c2 * u + c4 * u * u

    vp0 = V1p(0.0) + c2
    vpp_u_xb = V1pp(xb) + 2.0 * c4
    m02 = m0 * m0
    yB2, yF2 = yB * yB, yF * yF
    N_b, N_f = len(ev_B), len(ev_F)
    rho = N_b / Vol
    b_uv, f_uv = fns["b_uv"], fns["f_uv"]
    L2_extra = (2.0 * rho * (b_uv**2 + f_uv**2)) if subtract_uv_diag else 0.0
    L3_extra = (4.0 * rho * (b_uv**3 + f_uv**3)) if subtract_uv_diag else 0.0
    L2_bound = (
        2.0 * (yB2**2) * float(np.sum(1.0 / ((ev_B + m02) ** 2)))
        + 0.5 * (yF2**2) * float(np.sum(1.0 / ((ev_F + m02) ** 2)))
    ) / Vol + 2.0 * abs(c4) + L2_extra
    L3_bound = (
        4.0 * (yB2**3) * float(np.sum(1.0 / ((ev_B + m02) ** 3)))
        + 1.0 * (yF2**3) * float(np.sum(1.0 / ((ev_F + m02) ** 3)))
    ) / Vol + L3_extra

    lam_max = float(np.max(ev_B))
    mu_min = float(np.min(ev_F))
    v1_low_inf = (2.0 * rho) * math.log((yB2 / yF2) * ((mu_min + m02) / (lam_max + m02)))
    if subtract_uv_diag:
        v1_low_inf -= 2.0 * rho * max(0.0, math.log(b_uv / f_uv))
    B_low = min(0.0, v1_low_inf)
    if c4 > 0.0:
        disc = c2 * c2 + 4.0 * c4 * max(-B_low, 0.0)
        u_tail = max(xb + 0.25, (-c2 + math.sqrt(disc)) / (2.0 * c4) + 0.25)
    else:
        u_tail = xb + 2.0

    cert_ok = False
    cert_margin = -1.0
    if N_f == 4 * N_b and c4 > 0.0 and vp0 > 0.0 and vpp_u_xb > 0.0:
        delta_0 = 0.5 * min(vp0 / L2_bound, 0.25 * xb)
        delta_b = 0.5 * min(3.0 * vpp_u_xb / L3_bound, 0.25 * xb)
        if 0.0 < delta_0 < (xb - delta_b) and delta_b > 0.0:
            def _seg(lo: float, hi: float, max_d: int = 18) -> tuple[bool, float]:
                stack = [(lo, hi, _V(lo), _V(hi), 0)]
                min_m = float("inf")
                while stack:
                    a_s, b_s, va, vb, dp = stack.pop()
                    h_s = b_s - a_s
                    lb = min(va, vb) - 0.125 * L2_bound * (h_s * h_s)
                    if lb > 0.0:
                        min_m = min(min_m, lb)
                    elif dp < max_d:
                        mid = 0.5 * (a_s + b_s)
                        vm = _V(mid)
                        stack.append((a_s, mid, va, vm, dp + 1))
                        stack.append((mid, b_s, vm, vb, dp + 1))
                    else:
                        return False, float(lb)
                return True, float(min_m)

            ok1, m1 = _seg(delta_0, xb - delta_b)
            ok2, m2 = _seg(xb + delta_b, u_tail)
            cert_margin = float(min(m1, m2))
            cert_ok = bool(ok1 and ok2 and cert_margin > 0.0)

    # Refined floating-point barrier peak on (0, xb) (Lipschitz-remainder numerical certificate, not interval arithmetic)
    opt_pk = minimize_scalar(lambda uv: -_V(float(uv)), bounds=(0.0, xb), method="bounded", options={"xatol": 1e-13})
    v_barrier = float(-opt_pk.fun)
    u_barrier = float(opt_pk.x)
    return {
        "c2": float(c2),
        "c4": float(c4),
        "V_0p2": float(_V(0.2)),
        "V_barrier": v_barrier,
        "u_barrier": u_barrier,
        "u3_coeff": fns["u3"],
        "Vpp_sigma_0": float(2.0 * vp0),
        "Vpp_sigma_xb": float(4.0 * xb * vpp_u_xb),
        "cert_margin": float(cert_margin),
        "cert_kind": "floating_point_lipschitz_remainder",
        "cw_certified": bool(cert_ok and c4 > 0.0 and vp0 > 0.0 and vpp_u_xb > 0.0),
    }


def _eval_cw_frozen_pair(
    ev_B: np.ndarray,
    ev_F: np.ndarray,
    Vol: float,
    c2_frz: float,
    c4_frz: float,
    m0: float = BASE_M0,
    yB: float = BASE_YB,
    yF: float = BASE_YF,
    ell: float = BASE_ELL,
    r_W: float = BASE_RW,
    xb: float = BASE_XB,
) -> dict[str, Any]:
    """Evaluate a graph under ONE frozen universal counterterm pair (c2_frz, c4_frz)."""
    fns = _cw_v1_evals(ev_B, ev_F, Vol, m0, yB, yF, ell, r_W, subtract_uv_diag=False)
    V1, V1p, V1pp = fns["V1"], fns["V1p"], fns["V1pp"]

    def _V(u: float) -> float:
        return V1(u) + c2_frz * u + c4_frz * u * u

    def _Vp(u: float) -> float:
        return V1p(u) + c2_frz + 2.0 * c4_frz * u

    def _Vpp(u: float) -> float:
        return V1pp(u) + 2.0 * c4_frz

    dV_xb = float(_V(xb))
    Vp_xb = float(_Vp(xb))
    vp0 = float(_Vp(0.0))

    # Locate displaced local minimum u_star > 0 and local maximum u_peak in (0, u_star)
    u_scan = np.linspace(0.0, 1.2, 241)
    vp_scan = [_Vp(float(uv)) for uv in u_scan]
    roots_max: list[float] = []
    roots_min: list[float] = []
    for k in range(len(u_scan) - 1):
        v_a, v_b = vp_scan[k], vp_scan[k + 1]
        if v_a > 0.0 and v_b <= 0.0:
            roots_max.append(float(brentq(_Vp, float(u_scan[k]), float(u_scan[k + 1]), xtol=1e-13)))
        elif v_a < 0.0 and v_b >= 0.0:
            roots_min.append(float(brentq(_Vp, float(u_scan[k]), float(u_scan[k + 1]), xtol=1e-13)))

    has_two_wells = False
    u_star = float("nan")
    V_ustar = float("nan")
    Vpp_ustar = float("nan")
    u_peak = float("nan")
    V_peak = float("nan")
    eff_barrier = 0.0
    if vp0 > 0.0 and roots_max and roots_min:
        # Take first maximum and subsequent minimum
        umx = roots_max[0]
        cands_min = [um for um in roots_min if um > umx]
        if cands_min:
            umn = cands_min[0]
            vpp_mn = float(_Vpp(umn))
            v_mx = float(_V(umx))
            v_mn = float(_V(umn))
            eff_b = v_mx - max(0.0, v_mn)
            if vpp_mn > 0.0 and eff_b > 0.0:
                has_two_wells = True
                u_star = umn
                V_ustar = v_mn
                Vpp_ustar = vpp_mn
                u_peak = umx
                V_peak = v_mx
                eff_barrier = float(eff_b)

    return {
        "dV_at_xb": dV_xb,
        "Vp_at_xb": Vp_xb,
        "Vp_at_0": vp0,
        "has_two_wells": has_two_wells,
        "u_star": u_star if has_two_wells else None,
        "V_at_ustar": V_ustar if has_two_wells else None,
        "Vpp_u_at_ustar": Vpp_ustar if has_two_wells else None,
        "u_peak": u_peak if has_two_wells else None,
        "V_at_peak": V_peak if has_two_wells else None,
        "eff_barrier": float(eff_barrier),
    }


# ==============================================================================
# WORKER FUNCTIONS (TOP-LEVEL PICKLABLE FOR ProcessPoolExecutor)
# ==============================================================================
def _worker_flat_eigs(args: tuple[str, int, tuple[float, ...], float, float]) -> dict[str, Any]:
    tag, N, L_vec, ell5, r_W = args
    pts = _det_uniform_points(tag, N, L_vec)
    Vol = float(np.prod(L_vec))
    Lap_no, MW, herm_err, min_deg = _assemble_5d_flat_fast(pts, L_vec, ell5, r_W)
    ev_B = np.maximum(sla.eigvalsh(Lap_no), 0.0)
    H_f = blas.zherk(1.0, MW, trans=2, lower=1)
    ev_F = np.maximum(sla.eigvalsh(H_f, lower=True), 0.0)
    return {
        "tag": tag,
        "N": N,
        "L_vec": list(L_vec),
        "Vol": Vol,
        "r_W": r_W,
        "ev_B": ev_B,
        "ev_F": ev_F,
        "herm_err": herm_err,
        "min_deg": min_deg,
    }


def _worker_zem_wall(
    args: tuple[str, int, tuple[float, ...], float, float, float, float, list[int], list[float], float, int]
) -> dict[str, Any]:
    tag, N, L_vec, ell5, m0, r_W, yB, q_modes, u_list, hA, A_pol = args
    pts = _det_uniform_points(tag, N, L_vec)
    Vol = float(np.prod(L_vec))
    m02 = m0 * m0
    yB2 = yB * yB
    yF2 = BASE_YF * BASE_YF
    mB2_list = [m02 + yB2 * u for u in u_list]
    mF2_list = [m02 + yF2 * u for u in u_list]

    Lap0, MW0, h0 = _assemble_5d_flat_fast(pts, L_vec, ell5, r_W)[:3]
    evB0 = np.maximum(sla.eigvalsh(Lap0), 0.0)
    gB0 = [2.0 * float(np.sum(np.log(evB0 + m2))) / Vol for m2 in mB2_list]
    ldF0 = _logdet_hpd_multi_mass(MW0, mF2_list)
    gF0 = [-0.5 * v / Vol for v in ldF0]

    q1 = 2.0 * math.pi / L_vec[0]
    h_max = h0
    by_q: dict[int, dict[str, Any]] = {}
    for qm in q_modes:
        q_em = qm * q1
        Lp, MWp, hp = _assemble_5d_em_fast(pts, L_vec, ell5, r_W, q_em, +hA, A_pol=A_pol)
        Lm, MWm, hm = _assemble_5d_em_fast(pts, L_vec, ell5, r_W, q_em, -hA, A_pol=A_pol)
        h_max = max(h_max, hp, hm)
        evBp = np.maximum(sla.eigvalsh(Lp), 0.0)
        evBm = np.maximum(sla.eigvalsh(Lm), 0.0)
        ldFp = _logdet_hpd_multi_mass(MWp, mF2_list)
        ldFm = _logdet_hpd_multi_mass(MWm, mF2_list)
        pi_B, pi_F, pi_T = [], [], []
        z_B, z_F, z_T = [], [], []
        for idx_u, m2B in enumerate(mB2_list):
            gbp = 2.0 * float(np.sum(np.log(evBp + m2B))) / Vol
            gbm = 2.0 * float(np.sum(np.log(evBm + m2B))) / Vol
            gfp = -0.5 * ldFp[idx_u] / Vol
            gfm = -0.5 * ldFm[idx_u] / Vol
            pib = (gbp - 2.0 * gB0[idx_u] + gbm) / (hA * hA)
            pif = (gfp - 2.0 * gF0[idx_u] + gfm) / (hA * hA)
            pi_B.append(float(pib))
            pi_F.append(float(pif))
            pi_T.append(float(pib + pif))
            if qm > 0:
                zb = 2.0 * pib / (q_em * q_em)
                zf = 2.0 * pif / (q_em * q_em)
                z_B.append(float(zb))
                z_F.append(float(zf))
                z_T.append(float(zb + zf))
        rec: dict[str, Any] = {
            "q_em": float(q_em),
            "q_ell": float(q_em * ell5),
            "pi_2CSc": pi_B,
            "pi_1Di": pi_F,
            "pi_tot": pi_T,
        }
        if qm > 0:
            rec["Z_2CSc"] = z_B
            rec["Z_1Di"] = z_F
            rec["Z_tot"] = z_T
        by_q[qm] = rec
    if 0 in by_q:
        pi0_B = by_q[0]["pi_2CSc"]
        pi0_F = by_q[0]["pi_1Di"]
        pi0_T = by_q[0]["pi_tot"]
        for qm in q_modes:
            if qm > 0:
                q_em = by_q[qm]["q_em"]
                q2 = q_em * q_em
                by_q[qm]["Z_sub_2CSc"] = [float(2.0 * (by_q[qm]["pi_2CSc"][i] - 0.5 * pi0_B[i]) / q2) for i in range(len(u_list))]
                by_q[qm]["Z_sub_1Di"] = [float(2.0 * (by_q[qm]["pi_1Di"][i] - 0.5 * pi0_F[i]) / q2) for i in range(len(u_list))]
                by_q[qm]["Z_sub_tot"] = [float(2.0 * (by_q[qm]["pi_tot"][i] - 0.5 * pi0_T[i]) / q2) for i in range(len(u_list))]
    return {"tag": tag, "N": N, "L_vec": list(L_vec), "r_W": r_W, "hA": hA, "A_pol": A_pol, "herm_err": h_max, "by_q": by_q}


def _worker_5d_grav_point(args: tuple[str, int, tuple[float, ...], float, float, float, int, float]) -> dict[str, Any]:
    """Compute one (seed, q_mode) 5D TT gravity Hessian (pi_2CSc, pi_1Di, pi_tot)."""
    tag, N, L_vec, ell5, m0, r_W, qm, h5 = args
    pts = _det_uniform_points(tag, N, L_vec)
    Vol = float(np.prod(L_vec))
    m02 = m0 * m0
    q0 = (2.0 * math.pi * qm / L_vec[0]) if qm > 0 else 0.0

    Lap0, MW0, h0 = _assemble_5d_flat_fast(pts, L_vec, ell5, r_W)[:3]
    b0 = 2.0 * float(np.sum(np.log(np.maximum(sla.eigvalsh(Lap0), 0.0) + m02))) / Vol
    f0 = -0.5 * _logdet_hpd_from_m(MW0, m02) / Vol

    Lp, MWp, hp = _assemble_5d_grav_fast(pts, L_vec, ell5, r_W, q0, +h5, xi_spin=1.0)
    Lm, MWm, hm = _assemble_5d_grav_fast(pts, L_vec, ell5, r_W, q0, -h5, xi_spin=1.0)
    bp = 2.0 * float(np.sum(np.log(np.maximum(sla.eigvalsh(Lp), 0.0) + m02))) / Vol
    bm = 2.0 * float(np.sum(np.log(np.maximum(sla.eigvalsh(Lm), 0.0) + m02))) / Vol
    fp = -0.5 * _logdet_hpd_from_m(MWp, m02) / Vol
    fm = -0.5 * _logdet_hpd_from_m(MWm, m02) / Vol
    pb = (bp - 2.0 * b0 + bm) / (h5 * h5)
    pf = (fp - 2.0 * f0 + fm) / (h5 * h5)
    return {
        "tag": tag,
        "N": N,
        "L0": L_vec[0],
        "qm": qm,
        "q0": float(q0),
        "pi_2CSc": float(pb),
        "pi_1Di": float(pf),
        "pi_tot": float(pb + pf),
        "herm_err": float(max(h0, hp, hm)),
    }


def _assemble_3d_rgg_grav(
    pts: np.ndarray, L3: float, ell3: float, r_W: float, q0: float, eps: float
) -> tuple[np.ndarray, np.ndarray, float]:
    """Exact 3D Spin(3) geodesic RGG assembler (exact Ja1 + 20pt GL + sparse 2x2 fill)."""
    N = pts.shape[0]
    L_arr = np.array([L3, L3, L3], dtype=np.float64)
    dx_b = _min_image_vec(pts[:, None, :] - pts[None, :, :], L_arr)
    x0_i, x0_j = pts[:, None, 0], pts[None, :, 0]
    inv_e2 = 0.5 / (ell3 * ell3)
    eps2 = eps * eps

    W = np.zeros((N, N), dtype=np.float64)
    W0 = np.zeros((N, N), dtype=np.float64)
    W1 = np.zeros((N, N), dtype=np.float64)
    W2 = np.zeros((N, N), dtype=np.float64)
    K0_im = [np.zeros((N, N), dtype=np.float64) for _ in range(3)]
    KL1_im = [np.zeros((N, N), dtype=np.float64) for _ in range(3)]
    KR1_im = [np.zeros((N, N), dtype=np.float64) for _ in range(3)]
    KL2_im = [np.zeros((N, N), dtype=np.float64) for _ in range(3)]
    KR2_im = [np.zeros((N, N), dtype=np.float64) for _ in range(3)]

    c_hi, c_hj = np.cos(q0 * x0_i), np.cos(q0 * x0_j)
    s_hi, s_hj = np.sin(q0 * x0_i), np.sin(q0 * x0_j)
    em_hi, ep_hi = np.exp(-0.5 * eps * c_hi), np.exp(+0.5 * eps * c_hi)
    em_hj, ep_hj = np.exp(-0.5 * eps * c_hj), np.exp(+0.5 * eps * c_hj)

    for m0_i in (-1, 0, 1):
        dx0 = dx_b[:, :, 0] + m0_i * L3
        xm = x0_j + 0.5 * dx0
        th = 0.5 * q0 * dx0
        A1_h = np.cos(q0 * xm) * np.sinc(th / math.pi)
        A2_h = 0.5 + 0.5 * np.cos(2.0 * q0 * xm) * np.sinc(2.0 * th / math.pi)
        small = np.abs(dx0) < 1e-4
        dx0_s = np.where(small, 1.0, dx0)
        qsm = q0 * np.sin(q0 * xm)
        hmpp = -(q0 * q0) * np.cos(q0 * xm)
        var_over = np.where(small, (1.0 / 12.0) * (qsm * qsm), np.maximum(A2_h - A1_h * A1_h, 0.0) / (dx0_s * dx0_s))
        I1 = np.where(small, -qsm, (c_hi - c_hj) / dx0_s)
        I_nl = np.where(small, 0.5 * np.cos(q0 * xm) * qsm, -(c_hi * c_hi - c_hj * c_hj) / (4.0 * dx0_s))
        I_def = np.where(
            small,
            -(1.0 / 24.0) * (q0**3) * np.sin(q0 * xm) * np.cos(q0 * xm),
            -((c_hi - A1_h) ** 2 - (c_hj - A1_h) ** 2) / (4.0 * (dx0_s**3)),
        )
        Ja1i = np.where(small, -0.25 * qsm + (dx0 / 24.0) * hmpp, (c_hi - A1_h) / (2.0 * dx0_s))
        Ja1j = np.where(small, +0.25 * qsm + (dx0 / 24.0) * hmpp, -(A1_h - c_hj) / (2.0 * dx0_s))
        Ja2di = np.zeros((N, N), dtype=np.float64)
        Ja2dj = np.zeros((N, N), dtype=np.float64)
        Ja2si = np.zeros((N, N), dtype=np.float64)
        Ja2sj = np.zeros((N, N), dtype=np.float64)
        if eps != 0.0 and q0 != 0.0:
            for tk, wk in zip(GL_T, GL_W):
                xt = x0_j + tk * dx0
                h0t = np.cos(q0 * xt)
                h0pt = -q0 * np.sin(q0 * xt)
                h0ppt = -(q0 * q0) * h0t
                eh = np.where(
                    small,
                    0.25 * tk * (tk - 1.0) * h0pt,
                    0.5 * (np.sin(q0 * xt) - (1.0 - tk) * s_hj - tk * s_hi) / (q0 * dx0_s * dx0_s),
                )
                w_ti = wk * tk * 0.5
                w_tj = wk * (1.0 - tk) * 0.5
                Ja2di += w_ti * h0ppt * eh
                Ja2dj -= w_tj * h0ppt * eh
                h_fac = h0pt * (2.0 * A1_h - h0t)
                Ja2si += w_ti * h_fac
                Ja2sj -= w_tj * h_fac

        c1_g = 1.0 + eps * A1_h + eps2 * (A1_h * A1_h - 0.5 * A2_h)
        c2_g = 1.0 - eps * A1_h + eps2 * (A1_h * A1_h - 0.5 * A2_h)
        dx0s = dx0 * dx0
        for m1_i in (-1, 0, 1):
            dx1 = dx_b[:, :, 1] + m1_i * L3
            dx1s = dx1 * dx1
            for m2_i in (-1, 0, 1):
                dx2 = dx_b[:, :, 2] + m2_i * L3
                dx2s = dx2 * dx2
                dd, ds = dx1s - dx2s, dx1s + dx2s
                d2 = dx0s + dx1s * c1_g + dx2s * c2_g - 0.25 * eps2 * (dd * dd) * var_over
                wm = np.exp(-inv_e2 * d2)
                if m0_i == 0 and m1_i == 0 and m2_i == 0:
                    wm.flat[:: N + 1] = 0.0
                a_sp = -0.25 * dx1 * (eps * I1 + eps2 * (A1_h * I1 + I_nl + dd * I_def))
                b_sp = +0.25 * dx2 * (eps * I1 + eps2 * (-A1_h * I1 - I_nl + dd * I_def))
                r_sp = np.sqrt(a_sp * a_sp + b_sp * b_sp)
                c0_o = np.cos(r_sp)
                sc_o = np.sinc(r_sp / math.pi)
                c1_o, c2_o = sc_o * a_sp, sc_o * b_sp
                W += wm
                W0 += wm * c0_o
                W1 += wm * c1_o
                W2 += wm * c2_o
                B_g = -0.5 * dd * var_over
                p1 = dx1 * (c1_g + eps2 * B_g)
                p2 = dx2 * (c2_g - eps2 * B_g)
                ui = (dx0 + eps * dd * Ja1i + eps2 * ((dd * dd) * Ja2di + ds * Ja2si), em_hi * p1, ep_hi * p2)
                uj = (dx0 + eps * dd * Ja1j + eps2 * ((dd * dd) * Ja2dj + ds * Ja2sj), em_hj * p1, ep_hj * p2)
                wc0, wc1, wc2 = 0.25 * wm * c0_o, 0.25 * wm * c1_o, 0.25 * wm * c2_o
                for a in range(3):
                    K0_im[a] += wc0 * (ui[a] + uj[a])
                    KL1_im[a] += wc1 * ui[a]
                    KR1_im[a] += wc1 * uj[a]
                    KL2_im[a] += wc2 * ui[a]
                    KR2_im[a] += wc2 * uj[a]

    deg = np.sum(W, axis=1)
    inv_s = 1.0 / np.sqrt(np.maximum(deg, 1e-15))
    c_lap = 2.0 / (ell3 * ell3)
    norm_s = inv_s[:, None] * inv_s[None, :]
    Lap_no = c_lap * (np.eye(N, dtype=np.float64) - norm_s * W)
    sk = c_lap * norm_s
    w_fac = 1.0j * (0.5 * r_W * ell3)
    MW = np.zeros((2 * N, 2 * N), dtype=np.complex128)
    _add_kron_nz(MW, _I2_NZ, c_lap * (np.eye(N, dtype=np.float64) - norm_s * W0), w_fac)
    _add_kron_nz(MW, G10_3_NZ, norm_s * W1, -c_lap * w_fac)
    _add_kron_nz(MW, G20_3_NZ, norm_s * W2, -c_lap * w_fac)
    for a in range(3):
        _add_kron_nz(MW, GAM3_NZ[a], sk * K0_im[a], 1.0j)
        _add_kron_nz(MW, LG1_3_NZ[a], sk * KL1_im[a], 1.0j)
        _add_kron_nz(MW, RG1_3_NZ[a], sk * KR1_im[a], 1.0j)
        _add_kron_nz(MW, LG2_3_NZ[a], sk * KL2_im[a], 1.0j)
        _add_kron_nz(MW, RG2_3_NZ[a], sk * KR2_im[a], 1.0j)
    h_err = max(
        float(np.max(np.abs(Lap_no - Lap_no.T))),
        float(np.max(np.abs(W0 - W0.T))),
        float(np.max(np.abs(W1 + W1.T))),
        float(np.max(np.abs(W2 + W2.T))),
        max(float(np.max(np.abs(K0_im[a] + K0_im[a].T))) for a in range(3)),
    )
    return Lap_no, MW, h_err


def _worker_3d_rgg(args: tuple[int, int, float, float, float, float]) -> dict[str, Any]:
    N, seed, L3, ell3, m0, r_W = args
    h3 = 4e-3
    Vol3 = L3**3
    m02 = m0 * m0
    pts = _det_uniform_points(f"p50_3d_sp_s{seed}", N, [L3, L3, L3])
    L0, MW0, h0 = _assemble_3d_rgg_grav(pts, L3, ell3, r_W, 0.0, 0.0)
    b0 = float(np.sum(np.log(np.maximum(sla.eigvalsh(L0), 0.0) + m02))) / Vol3
    f0 = -0.5 * _logdet_hpd_from_m(MW0, m02) / Vol3
    h_max = h0
    res: dict[str, Any] = {}
    for qm in (1, 2):
        q0 = 2.0 * math.pi * qm / L3
        Lp, MWp, hp = _assemble_3d_rgg_grav(pts, L3, ell3, r_W, q0, +h3)
        Lm, MWm, hm = _assemble_3d_rgg_grav(pts, L3, ell3, r_W, q0, -h3)
        h_max = max(h_max, hp, hm)
        bp = float(np.sum(np.log(np.maximum(sla.eigvalsh(Lp), 0.0) + m02))) / Vol3
        bm = float(np.sum(np.log(np.maximum(sla.eigvalsh(Lm), 0.0) + m02))) / Vol3
        fp = -0.5 * _logdet_hpd_from_m(MWp, m02) / Vol3
        fm = -0.5 * _logdet_hpd_from_m(MWm, m02) / Vol3
        pb = (bp - 2.0 * b0 + bm) / (h3 * h3)
        pf = (fp - 2.0 * f0 + fm) / (h3 * h3)
        res[f"q{qm}"] = {
            "pi_1CSc": float(pb),
            "pi_1Di": float(pf),
            "pi_tot": float(pb + pf),
            "M3_tot": float(4.0 * (pb + pf) / (q0 * q0)),
        }
    return {"N": N, "seed": seed, "herm_err": float(h_max), "modes": res}


def _eval_3d_geodesic_fourier(M0: int, M1: int, L3: float, ell3: float, m0: float, r_W: float, q0: float, eps: float) -> tuple[float, float]:
    """Exact (k1, k2)-block-diagonalized matched geodesic uniform-grid reference (scalar + Spin(3) Dirac)."""
    x0 = np.linspace(0.0, L3, M0, endpoint=False)
    dx0_b = x0[:, None] - x0[None, :]
    dx0_b -= L3 * np.round(dx0_b / L3)
    x0_i, x0_j = x0[:, None], x0[None, :]
    c_hi, c_hj = np.cos(q0 * x0_i), np.cos(q0 * x0_j)
    s_hi, s_hj = np.sin(q0 * x0_i), np.sin(q0 * x0_j)
    inv_e2 = 0.5 / (ell3 * ell3)
    eps2 = eps * eps

    g_tr = np.linspace(0.0, L3, M1, endpoint=False)
    d_tr_b = g_tr - L3 * np.round(g_tr / L3)
    dx1_all = d_tr_b[None, :] + np.array([-L3, 0.0, L3])[:, None]

    W_r = np.zeros((M0, M0, M1, M1), dtype=np.float64)
    W0_r = np.zeros((M0, M0, M1, M1), dtype=np.float64)
    W1_r = np.zeros((M0, M0, M1, M1), dtype=np.float64)
    W2_r = np.zeros((M0, M0, M1, M1), dtype=np.float64)
    K0_r = [np.zeros((M0, M0, M1, M1), dtype=np.float64) for _ in range(3)]
    KL1_r = [np.zeros((M0, M0, M1, M1), dtype=np.float64) for _ in range(3)]
    KR1_r = [np.zeros((M0, M0, M1, M1), dtype=np.float64) for _ in range(3)]
    KL2_r = [np.zeros((M0, M0, M1, M1), dtype=np.float64) for _ in range(3)]
    KR2_r = [np.zeros((M0, M0, M1, M1), dtype=np.float64) for _ in range(3)]

    idx_m0 = np.arange(M0)
    em_hi = np.exp(-0.5 * eps * c_hi)[:, :, None, None]
    ep_hi = np.exp(+0.5 * eps * c_hi)[:, :, None, None]
    em_hj = np.exp(-0.5 * eps * c_hj)[:, :, None, None]
    ep_hj = np.exp(+0.5 * eps * c_hj)[:, :, None, None]

    for m0_i in (-1, 0, 1):
        dx0 = dx0_b + m0_i * L3
        xm = x0_j + 0.5 * dx0
        th = 0.5 * q0 * dx0
        A1_h = np.cos(q0 * xm) * np.sinc(th / math.pi)
        A2_h = 0.5 + 0.5 * np.cos(2.0 * q0 * xm) * np.sinc(2.0 * th / math.pi)
        small = np.abs(dx0) < 1e-4
        dx0_s = np.where(small, 1.0, dx0)
        qsm = q0 * np.sin(q0 * xm)
        hmpp = -(q0 * q0) * np.cos(q0 * xm)
        var_over = np.where(small, (1.0 / 12.0) * (qsm * qsm), np.maximum(A2_h - A1_h * A1_h, 0.0) / (dx0_s * dx0_s))
        I1 = np.where(small, -qsm, (c_hi - c_hj) / dx0_s)
        I_nl = np.where(small, 0.5 * np.cos(q0 * xm) * qsm, -(c_hi * c_hi - c_hj * c_hj) / (4.0 * dx0_s))
        I_def = np.where(
            small,
            -(1.0 / 24.0) * (q0**3) * np.sin(q0 * xm) * np.cos(q0 * xm),
            -((c_hi - A1_h) ** 2 - (c_hj - A1_h) ** 2) / (4.0 * (dx0_s**3)),
        )
        Ja1i = np.where(small, -0.25 * qsm + (dx0 / 24.0) * hmpp, (c_hi - A1_h) / (2.0 * dx0_s))
        Ja1j = np.where(small, +0.25 * qsm + (dx0 / 24.0) * hmpp, -(A1_h - c_hj) / (2.0 * dx0_s))
        Ja2di = np.zeros((M0, M0), dtype=np.float64)
        Ja2dj = np.zeros((M0, M0), dtype=np.float64)
        Ja2si = np.zeros((M0, M0), dtype=np.float64)
        Ja2sj = np.zeros((M0, M0), dtype=np.float64)
        if eps != 0.0 and q0 != 0.0:
            for tk, wk in zip(GL_T, GL_W):
                xt = x0_j + tk * dx0
                h0t = np.cos(q0 * xt)
                h0pt = -q0 * np.sin(q0 * xt)
                h0ppt = -(q0 * q0) * h0t
                eh = np.where(
                    small,
                    0.25 * tk * (tk - 1.0) * h0pt,
                    0.5 * (np.sin(q0 * xt) - (1.0 - tk) * s_hj - tk * s_hi) / (q0 * dx0_s * dx0_s),
                )
                w_ti, w_tj = wk * tk * 0.5, wk * (1.0 - tk) * 0.5
                Ja2di += w_ti * h0ppt * eh
                Ja2dj -= w_tj * h0ppt * eh
                h_fac = h0pt * (2.0 * A1_h - h0t)
                Ja2si += w_ti * h_fac
                Ja2sj -= w_tj * h_fac

        c1_g = (1.0 + eps * A1_h + eps2 * (A1_h * A1_h - 0.5 * A2_h))[:, :, None, None]
        c2_g = (1.0 - eps * A1_h + eps2 * (A1_h * A1_h - 0.5 * A2_h))[:, :, None, None]
        dx0_4 = dx0[:, :, None, None]
        var_4 = var_over[:, :, None, None]
        I1_4, A1_4 = I1[:, :, None, None], A1_h[:, :, None, None]
        Inl_4, Idef_4 = I_nl[:, :, None, None], I_def[:, :, None, None]
        Ja1i_4, Ja1j_4 = Ja1i[:, :, None, None], Ja1j[:, :, None, None]
        Ja2di_4, Ja2dj_4 = Ja2di[:, :, None, None], Ja2dj[:, :, None, None]
        Ja2si_4, Ja2sj_4 = Ja2si[:, :, None, None], Ja2sj[:, :, None, None]
        for im1, m1_i in enumerate((-1, 0, 1)):
            dx1 = dx1_all[im1][None, None, :, None]
            dx1s = dx1 * dx1
            for im2, m2_i in enumerate((-1, 0, 1)):
                dx2 = dx1_all[im2][None, None, None, :]
                dx2s = dx2 * dx2
                dd, ds = dx1s - dx2s, dx1s + dx2s
                d2 = dx0_4 * dx0_4 + dx1s * c1_g + dx2s * c2_g - 0.25 * eps2 * (dd * dd) * var_4
                wm = np.exp(-inv_e2 * d2)
                if m0_i == 0 and m1_i == 0 and m2_i == 0:
                    wm[idx_m0, idx_m0, 0, 0] = 0.0
                a_sp = -0.25 * dx1 * (eps * I1_4 + eps2 * (A1_4 * I1_4 + Inl_4 + dd * Idef_4))
                b_sp = +0.25 * dx2 * (eps * I1_4 + eps2 * (-A1_4 * I1_4 - Inl_4 + dd * Idef_4))
                r_sp = np.sqrt(a_sp * a_sp + b_sp * b_sp)
                c0_o = np.cos(r_sp)
                sc_o = np.sinc(r_sp / math.pi)
                c1_o, c2_o = sc_o * a_sp, sc_o * b_sp
                W_r += wm
                W0_r += wm * c0_o
                W1_r += wm * c1_o
                W2_r += wm * c2_o
                B_g = -0.5 * dd * var_4
                p1, p2 = dx1 * (c1_g + eps2 * B_g), dx2 * (c2_g - eps2 * B_g)
                ui = (dx0_4 + eps * dd * Ja1i_4 + eps2 * ((dd * dd) * Ja2di_4 + ds * Ja2si_4), em_hi * p1, ep_hi * p2)
                uj = (dx0_4 + eps * dd * Ja1j_4 + eps2 * ((dd * dd) * Ja2dj_4 + ds * Ja2sj_4), em_hj * p1, ep_hj * p2)
                wc0, wc1, wc2 = 0.25 * wm * c0_o, 0.25 * wm * c1_o, 0.25 * wm * c2_o
                for a in range(3):
                    K0_r[a] += wc0 * (ui[a] + uj[a])
                    KL1_r[a] += wc1 * ui[a]
                    KR1_r[a] += wc1 * uj[a]
                    KL2_r[a] += wc2 * ui[a]
                    KR2_r[a] += wc2 * uj[a]

    deg0 = np.sum(W_r, axis=(1, 2, 3))
    inv_s = 1.0 / np.sqrt(deg0)
    scale = inv_s[:, None, None, None] * inv_s[None, :, None, None]
    c_lap = 2.0 / (ell3 * ell3)
    sk = c_lap * scale
    W_k = np.fft.fft2(W_r * scale, axes=(2, 3))
    W0_k = np.fft.fft2(W0_r * scale, axes=(2, 3))
    W1_k = np.fft.fft2(W1_r * scale, axes=(2, 3))
    W2_k = np.fft.fft2(W2_r * scale, axes=(2, 3))
    K0_k = [np.fft.fft2(K0_r[a] * sk, axes=(2, 3)) for a in range(3)]
    KL1_k = [np.fft.fft2(KL1_r[a] * sk, axes=(2, 3)) for a in range(3)]
    KR1_k = [np.fft.fft2(KR1_r[a] * sk, axes=(2, 3)) for a in range(3)]
    KL2_k = [np.fft.fft2(KL2_r[a] * sk, axes=(2, 3)) for a in range(3)]
    KR2_k = [np.fft.fft2(KR2_r[a] * sk, axes=(2, 3)) for a in range(3)]

    Vol3 = L3**3
    m02 = m0 * m0
    c_uv_b = c_lap + m02
    c_uv_f = (r_W / ell3) ** 2 + m02
    w_fac = 1.0j * (0.5 * r_W * ell3)
    I_m0 = np.eye(M0, dtype=np.complex128)
    fb, ff = 0.0, 0.0
    for k1 in range(M1):
        for k2 in range(M1):
            Lap_b = c_lap * (I_m0 - W_k[:, :, k1, k2])
            evB = np.maximum(sla.eigvalsh(Lap_b), 0.0)
            fb += float(np.sum(np.log((evB + m02) / c_uv_b))) / Vol3
            MW = np.zeros((2 * M0, 2 * M0), dtype=np.complex128)
            _add_kron_nz(MW, _I2_NZ, c_lap * (I_m0 - W0_k[:, :, k1, k2]), w_fac)
            _add_kron_nz(MW, G10_3_NZ, W1_k[:, :, k1, k2], -c_lap * w_fac)
            _add_kron_nz(MW, G20_3_NZ, W2_k[:, :, k1, k2], -c_lap * w_fac)
            for a in range(3):
                _add_kron_nz(MW, GAM3_NZ[a], K0_k[a][:, :, k1, k2], 1.0j)
                _add_kron_nz(MW, LG1_3_NZ[a], KL1_k[a][:, :, k1, k2], 1.0j)
                _add_kron_nz(MW, RG1_3_NZ[a], KR1_k[a][:, :, k1, k2], 1.0j)
                _add_kron_nz(MW, LG2_3_NZ[a], KL2_k[a][:, :, k1, k2], 1.0j)
                _add_kron_nz(MW, RG2_3_NZ[a], KR2_k[a][:, :, k1, k2], 1.0j)
            ff += -0.5 * (_logdet_hpd_from_m(MW, m02) - 2 * M0 * math.log(c_uv_f)) / Vol3
    return fb, ff


def _worker_3d_geodesic_ref(args: tuple[int, float, float, float, float]) -> dict[str, Any]:
    M, L3, ell3, m0, r_W = args
    h3 = 4e-3
    b0, f0 = _eval_3d_geodesic_fourier(M, M, L3, ell3, m0, r_W, 0.0, 0.0)
    out: dict[str, Any] = {"M": M}
    for qm in (1, 2):
        q0 = 2.0 * math.pi * qm / L3
        bp, fp = _eval_3d_geodesic_fourier(M, M, L3, ell3, m0, r_W, q0, +h3)
        bm, fm = _eval_3d_geodesic_fourier(M, M, L3, ell3, m0, r_W, q0, -h3)
        pb = (bp - 2.0 * b0 + bm) / (h3 * h3)
        pf = (fp - 2.0 * f0 + fm) / (h3 * h3)
        out[f"q{qm}"] = {
            "pi_1CSc": float(pb),
            "pi_1Di": float(pf),
            "pi_tot": float(pb + pf),
            "M3_tot": float(4.0 * (pb + pf) / (q0 * q0)),
        }
    return out


def _eval_3d_spectral_ref(L3: float, ell3: float, m0: float, r_W: float, M0: int = 20, Mp: int = 18) -> dict[str, Any]:
    """Raised-cutoff spectral differential-operator reference (closing Probe 50 R2 M2 & demonstrating model gap)."""
    h3 = 4e-3
    Vol3 = L3**3
    n0 = np.arange(-M0, M0 + 1)
    k0_g = 2.0 * math.pi * n0 / L3
    nm = len(n0)
    k_perp = 2.0 * math.pi * np.arange(-Mp, Mp + 1) / L3
    c_uv_b = 2.0 / (ell3 * ell3) + m0 * m0
    c_uv_f = (r_W / ell3) ** 2 + m0 * m0

    def _cos_mat(qm: int, a_c: float, eps: float) -> np.ndarray:
        nfft = 128
        xg = np.linspace(0.0, L3, nfft, endpoint=False)
        fk = np.fft.fft(np.exp(a_c * eps * np.cos(2.0 * math.pi * qm * xg / L3))) / nfft
        idx = (n0[:, None] - n0[None, :]) % nfft
        return fk[idx]

    def _eval_eps(qm: int, eps: float) -> tuple[float, float]:
        Em1, Ep1 = _cos_mat(qm, -1.0, eps), _cos_mat(qm, +1.0, eps)
        Emh, Eph = _cos_mat(qm, -0.5, eps), _cos_mat(qm, +0.5, eps)
        K0_d = np.diag(k0_g)
        fb, ff = 0.0, 0.0
        for k1 in k_perp:
            for k2 in k_perp:
                HB = np.diag(k0_g**2) + (k1 * k1) * Em1 + (k2 * k2) * Ep1
                evB = np.maximum(sla.eigvalsh(HB), 0.0)
                lamB = (2.0 / (ell3 * ell3)) * (1.0 - np.exp(-0.5 * ell3 * ell3 * evB))
                fb += float(np.sum(np.log((lamB + m0 * m0) / c_uv_b))) / Vol3
                D = np.kron(_S1, K0_d) + np.kron(_S2, k1 * Emh) + np.kron(_S3, k2 * Eph)
                evD = sla.eigvalsh(D)
                evD2 = evD * evD
                lamF = (evD * np.exp(-0.5 * ell3 * ell3 * evD2)) ** 2 + (
                    (r_W / ell3) * (1.0 - np.exp(-0.5 * ell3 * ell3 * evD2))
                ) ** 2
                ff += -0.5 * float(np.sum(np.log((lamF + m0 * m0) / c_uv_f))) / Vol3
        return fb, ff

    out: dict[str, Any] = {"M0": M0, "Mp": Mp}
    b0, f0 = _eval_eps(1, 0.0)
    for qm in (1, 2):
        q0 = 2.0 * math.pi * qm / L3
        bp, fp = _eval_eps(qm, +h3)
        bm, fm = _eval_eps(qm, -h3)
        pb = (bp - 2.0 * b0 + bm) / (h3 * h3)
        pf = (fp - 2.0 * f0 + fm) / (h3 * h3)
        out[f"q{qm}"] = {
            "pi_1CSc": float(pb),
            "pi_1Di": float(pf),
            "pi_tot": float(pb + pf),
            "M3_tot": float(4.0 * (pb + pf) / (q0 * q0)),
        }
    return out


# ==============================================================================
# R2 H1, H2, M1 EXACT CLOSURE CHECKS + CORRECTED 4^5 CRYSTAL CONTROL
# ==============================================================================
def _check_r2_h1_m1_exactness() -> dict[str, Any]:
    """
    (1) Test closed-form Ja1 + 20-pt GL intertwining on R2 H1's literal seed-0
        counterexample link (i=3, j=7, q=q2=pi) AND across all 192*191 links
        of p50_5d_ens_s0 at q2 = pi, checking cubic scaling ratio ~ 8.0.
    (2) Test exact 5-axis permutation symmetry on diagonal i = j (R2 M1 closure).
    """
    pts = _det_uniform_points("p50_5d_ens_s0", BASE_N, [BASE_L5] * 5)
    L5 = BASE_L5
    q2 = 4.0 * math.pi / L5  # pi
    dx_b = _min_image_vec(pts[:, None, :] - pts[None, :, :], np.array([L5] * 5))
    x0_i, x0_j = pts[:, None, 0], pts[None, :, 0]

    def _max_and_pair_intertwine(eps: float) -> tuple[float, float, float, float]:
        d0 = dx_b[:, :, 0]
        d1 = dx_b[:, :, 1]
        d2 = dx_b[:, :, 2]
        xm = x0_j + 0.5 * d0
        th = 0.5 * q2 * d0
        c_hi, c_hj = np.cos(q2 * x0_i), np.cos(q2 * x0_j)
        s_hi, s_hj = np.sin(q2 * x0_i), np.sin(q2 * x0_j)
        A1 = np.cos(q2 * xm) * np.sinc(th / math.pi)
        A2 = 0.5 + 0.5 * np.cos(2.0 * q2 * xm) * np.sinc(2.0 * th / math.pi)
        small = np.abs(d0) < 1e-4
        d0_s = np.where(small, 1.0, d0)
        qsm = q2 * np.sin(q2 * xm)
        hmpp = -(q2 * q2) * np.cos(q2 * xm)
        var_over = np.where(small, (1.0 / 12.0) * (qsm * qsm), np.maximum(A2 - A1 * A1, 0.0) / (d0_s * d0_s))
        I1 = np.where(small, -qsm, (c_hi - c_hj) / d0_s)
        I_nl = np.where(small, 0.5 * np.cos(q2 * xm) * qsm, -(c_hi * c_hi - c_hj * c_hj) / (4.0 * d0_s))
        I_def = np.where(
            small,
            -(1.0 / 24.0) * (q2**3) * np.sin(q2 * xm) * np.cos(q2 * xm),
            -((c_hi - A1) ** 2 - (c_hj - A1) ** 2) / (4.0 * (d0_s**3)),
        )
        Ja1i = np.where(small, -0.25 * qsm + (d0 / 24.0) * hmpp, (c_hi - A1) / (2.0 * d0_s))
        Ja1j = np.where(small, +0.25 * qsm + (d0 / 24.0) * hmpp, -(A1 - c_hj) / (2.0 * d0_s))
        Ja2di = np.zeros_like(d0)
        Ja2dj = np.zeros_like(d0)
        Ja2si = np.zeros_like(d0)
        Ja2sj = np.zeros_like(d0)
        for tk, wk in zip(GL_T, GL_W):
            xt = x0_j + tk * d0
            h0t = np.cos(q2 * xt)
            h0pt = -q2 * np.sin(q2 * xt)
            h0ppt = -(q2 * q2) * h0t
            eh = np.where(
                small,
                0.25 * tk * (tk - 1.0) * h0pt,
                0.5 * (np.sin(q2 * xt) - (1.0 - tk) * s_hj - tk * s_hi) / (q2 * d0_s * d0_s),
            )
            Ja2di += wk * tk * 0.5 * h0ppt * eh
            Ja2dj -= wk * (1.0 - tk) * 0.5 * h0ppt * eh
            h_fac = h0pt * (2.0 * A1 - h0t)
            Ja2si += wk * tk * 0.5 * h_fac
            Ja2sj -= wk * (1.0 - tk) * 0.5 * h_fac

        eps2 = eps * eps
        c1_g = 1.0 + eps * A1 + eps2 * (A1 * A1 - 0.5 * A2)
        c2_g = 1.0 - eps * A1 + eps2 * (A1 * A1 - 0.5 * A2)
        dd, ds = d1 * d1 - d2 * d2, d1 * d1 + d2 * d2
        B_g = -0.5 * dd * var_over
        p1, p2 = d1 * (c1_g + eps2 * B_g), d2 * (c2_g - eps2 * B_g)
        u0i = d0 + eps * dd * Ja1i + eps2 * ((dd * dd) * Ja2di + ds * Ja2si)
        u0j = d0 + eps * dd * Ja1j + eps2 * ((dd * dd) * Ja2dj + ds * Ja2sj)
        u1i, u1j = np.exp(-0.5 * eps * c_hi) * p1, np.exp(-0.5 * eps * c_hj) * p1
        u2i, u2j = np.exp(+0.5 * eps * c_hi) * p2, np.exp(+0.5 * eps * c_hj) * p2

        a_sp = -0.25 * d1 * (eps * I1 + eps2 * (A1 * I1 + I_nl + dd * I_def))
        b_sp = +0.25 * d2 * (eps * I1 + eps2 * (-A1 * I1 - I_nl + dd * I_def))
        r_sp = np.sqrt(a_sp * a_sp + b_sp * b_sp)
        c0_o, sc_o = np.cos(r_sp), np.sinc(r_sp / math.pi)
        c1_o, c2_o = sc_o * a_sp, sc_o * b_sp

        # Exact closed-form Frobenius norm of (gam.u_i) Om - Om (gam.u_j) for all N^2 pairs.
        # Since Om = c0 I + c1 G10 + c2 G20,
        #   (gam.u_i) Om - Om (gam.u_j) = R0 G0 + R1 G1 + R2 G2 + R3 G012  (4 orthogonal 4x4 matrices of norm 2.)
        # Wait: verify algebraically:
        #   G0 G10 = -G1, G10 G0 = +G1; G0 G20 = -G2, G20 G0 = +G2
        #   G1 G10 = +G0, G10 G1 = -G0; G1 G20 = +G1 G2 G0, G20 G1 = +G1 G2 G0 (commute.)
        #   G2 G20 = +G0, G20 G2 = -G0; G2 G10 = +G2 G1 G0 = -G1 G2 G0, G10 G2 = -G1 G2 G0 (commute.)
        R0 = c0_o * (u0i - u0j) + c1_o * (u1i + u1j) + c2_o * (u2i + u2j)
        R1 = c0_o * (u1i - u1j) - c1_o * (u0i + u0j)
        R2 = c0_o * (u2i - u2j) - c2_o * (u0i + u0j)
        R012 = c2_o * (u1i - u1j) - c1_o * (u2i - u2j)
        frob = 2.0 * np.sqrt(R0 * R0 + R1 * R1 + R2 * R2 + R012 * R012)
        np.fill_diagonal(frob, 0.0)
        # Weight by full 5-axis link Gaussian factor (closing R1 Low 1)
        d3 = dx_b[:, :, 3]
        d4 = dx_b[:, :, 4]
        w_lnk = np.exp(-0.5 * (d0 * d0 + d1 * d1 + d2 * d2 + d3 * d3 + d4 * d4) / (BASE_ELL * BASE_ELL))
        return float(frob[3, 7]), float(np.max(frob)), float(np.max(frob * w_lnk)), float(d0[3, 7])

    pair_1e2, max_1e2, wmax_1e2, d0_37 = _max_and_pair_intertwine(1e-2)
    pair_5e3, max_5e3, wmax_5e3, _ = _max_and_pair_intertwine(5e-3)

    # Also compute actual legacy 4-pt GL error on R2 H1 link (i=3, j=7, q=pi) from raw nodes (stored for G1 control)
    gl4_x, gl4_w = np.polynomial.legendre.leggauss(4)
    gl4_t, gl4_wt = 0.5 * (gl4_x + 1.0), 0.5 * gl4_w
    x0i_37, x0j_37 = float(pts[3, 0]), float(pts[7, 0])
    d1_37 = float(dx_b[3, 7, 1])
    d2_37 = float(dx_b[3, 7, 2])
    D_37 = d1_37 * d1_37 - d2_37 * d2_37
    ja1_diff_gl4 = float(sum(gl4_wt * (-0.5 * q2 * np.sin(q2 * (x0j_37 + gl4_t * d0_37)))))
    ja1_diff_exact = 0.5 * (math.cos(q2 * x0i_37) - math.cos(q2 * x0j_37)) / d0_37
    legacy_gl4_lin_err_eps1e2 = float(2.0 * abs(0.01 * D_37 * (ja1_diff_gl4 - ja1_diff_exact)))

    # Exact 5-axis permutation symmetry check on diagonal i = j (R2 M1 closure)
    L_vec = (BASE_L5,) * 5
    Lap_a, MW_a, _, _ = _assemble_5d_flat_fast(pts, L_vec, BASE_ELL, BASE_RW)
    pts_perm = pts[:, [3, 4, 0, 1, 2]]  # Cyclic permutation moving axes (3,4) into (0,1)
    Lap_b, MW_b, _, _ = _assemble_5d_flat_fast(pts_perm, L_vec, BASE_ELL, BASE_RW)
    diag_5axis_err = float(np.max(np.abs(np.diag(Lap_a) - np.diag(Lap_b))))
    eig_5axis_err = float(np.max(np.abs(sla.eigvalsh(Lap_a) - sla.eigvalsh(Lap_b))))
    # Also verify exact flat-operator equality across flat, EM(A=0), and grav(eps=0) assemblers
    Lap_em0, MW_em0, _ = _assemble_5d_em_fast(pts, L_vec, BASE_ELL, BASE_RW, 2.0 * math.pi / BASE_L5, 0.0)
    Lap_gr0, MW_gr0, _ = _assemble_5d_grav_fast(pts, L_vec, BASE_ELL, BASE_RW, 2.0 * math.pi / BASE_L5, 0.0)
    flat_eq_err = max(
        float(np.max(np.abs(Lap_a - Lap_em0))),
        float(np.max(np.abs(MW_a - MW_em0))),
        float(np.max(np.abs(Lap_a - Lap_gr0))),
        float(np.max(np.abs(MW_a - MW_gr0))),
    )
    return {
        "r2_h1_link_3_7_d0": d0_37,
        "r2_h1_link_3_7_err_eps1e2": pair_1e2,
        "r2_h1_link_3_7_err_eps5e3": pair_5e3,
        "r2_h1_link_3_7_cubic_ratio": float(pair_1e2 / max(pair_5e3, 1e-30)),
        "legacy_gl4_r2_h1_err_eps1e2": legacy_gl4_lin_err_eps1e2,
        "all_36672_links_max_err_eps1e2": max_1e2,
        "all_36672_links_max_err_eps5e3": max_5e3,
        "all_36672_links_cubic_ratio": float(max_1e2 / max(max_5e3, 1e-30)),
        "all_36672_links_weighted_max_eps1e2": wmax_1e2,
        "r2_m1_5axis_diag_perm_err": diag_5axis_err,
        "r2_m1_5axis_eig_perm_err": eig_5axis_err,
        "shared_flat_operator_max_diff": flat_eq_err,
    }


def _evaluate_5d_crystal_corrected_h2() -> dict[str, Any]:
    """
    Re-evaluate the 4^5 = 1024 5D hypercubic NN crystal WITH the exact R2 H2
    Dirac kinetic commutator term (-u0i sin(a1) = +h'^2/16 + O(eps^3)) restored,
    comparing directly against legacy (omitted commutator) and real-space matrix check.
    """
    L5, ell5, m0, r_W = BASE_L5, BASE_ELL, BASE_M0, BASE_RW
    Vol5 = L5**5
    q1 = 2.0 * math.pi / L5
    q2 = 2.0 * q1
    w_nn = math.exp(-0.5 / (ell5 * ell5))
    ks = 2.0 * math.pi * np.arange(4) / 4.0
    k_perp = np.stack([g.ravel() for g in np.meshgrid(ks, ks, ks, ks, indexing="ij")], axis=-1)
    x0_sites = np.arange(4, dtype=np.float64)

    def _gam_cub(q0: float, eps: float, include_h2_comm: bool) -> tuple[float, float, float]:
        h_x0 = eps * np.cos(q0 * x0_sites)
        hp_x0 = -eps * q0 * np.sin(q0 * x0_sites)
        c0_cos = np.cos(q0 * x0_sites)
        var_over = (1.0 / 12.0) * ((q0 * np.sin(q0 * x0_sites)) ** 2)
        c1_g = 1.0 + eps * c0_cos + (eps * eps) * (0.5 * c0_cos * c0_cos)
        c2_g = 1.0 - eps * c0_cos + (eps * eps) * (0.5 * c0_cos * c0_cos)
        w1 = math.exp(-0.5 * 0.0) * np.exp(-0.5 * (c1_g - 0.25 * (eps * eps) * var_over) / (ell5 * ell5))
        w2 = np.exp(-0.5 * (c2_g - 0.25 * (eps * eps) * var_over) / (ell5 * ell5))
        deg = 6.0 * w_nn + 2.0 * w1 + 2.0 * w2
        inv_s = 1.0 / np.sqrt(deg)
        c_lap = 2.0 / (ell5 * ell5)
        sk0 = c_lap * inv_s[:, None] * inv_s[None, :]
        s_diag = c_lap / deg
        a1 = -0.25 * hp_x0 * np.exp(+0.5 * h_x0)
        b2 = +0.25 * hp_x0 * np.exp(-0.5 * h_x0)
        u1 = np.exp(-0.5 * h_x0) * (c1_g - 0.5 * (eps * eps) * var_over)
        u2 = np.exp(+0.5 * h_x0) * (c2_g - 0.5 * (eps * eps) * var_over)
        # Exact O(eps) transverse-link endpoint velocities u0i along axis 1 (+h'/4) and axis 2 (-h'/4)
        u0i_ax1 = +0.25 * hp_x0
        u0i_ax2 = -0.25 * hp_x0
        eff1 = u1 * np.cos(a1) - (u0i_ax1 * np.sin(a1) if include_h2_comm else 0.0)
        eff2 = u2 * np.cos(b2) - (u0i_ax2 * np.sin(b2) if include_h2_comm else 0.0)

        W0_m = np.zeros((4, 4), dtype=np.float64)
        K0_m = np.zeros((4, 4), dtype=np.complex128)
        for j in range(4):
            for sgn in (-1, 1):
                i = (j + sgn) % 4
                W0_m[i, j] += w_nn
                K0_m[i, j] += 0.5j * w_nn * float(sgn)
        W0_n = inv_s[:, None] * W0_m * inv_s[None, :]
        K0_n = sk0 * K0_m
        fb_tot, ff_tot, hg_max = 0.0, 0.0, 0.0
        for kp in k_perp:
            w_diag = 2.0 * (w1 * math.cos(kp[0]) + w2 * math.cos(kp[1]) + w_nn * math.cos(kp[2]) + w_nn * math.cos(kp[3]))
            Lap_b = c_lap * (np.eye(4) - (W0_n + np.diag(w_diag / deg)))
            om0_diag = 2.0 * (w1 * np.cos(a1) * math.cos(kp[0]) + w2 * np.cos(b2) * math.cos(kp[1]) + w_nn * math.cos(kp[2]) + w_nn * math.cos(kp[3]))
            om1_diag = -2.0j * w1 * np.sin(a1) * math.sin(kp[0])
            om2_diag = -2.0j * w2 * np.sin(b2) * math.sin(kp[1])
            W_Om_n = (
                np.kron(_I4, W0_n + np.diag(om0_diag / deg))
                + np.kron(G10_5, np.diag(om1_diag / deg))
                + np.kron(G20_5, np.diag(om2_diag / deg))
            )
            Lap_sp = c_lap * (np.eye(16, dtype=np.complex128) - W_Om_n)
            D_k = (
                np.kron(GAM5[0], K0_n)
                + np.kron(GAM5[1], np.diag(s_diag * w1 * eff1 * math.sin(kp[0])))
                + np.kron(GAM5[2], np.diag(s_diag * w2 * eff2 * math.sin(kp[1])))
                + np.kron(GAM5[3], np.diag(np.full(4, s_diag * w_nn * math.sin(kp[2]))))
                + np.kron(GAM5[4], np.diag(np.full(4, s_diag * w_nn * math.sin(kp[3]))))
            )
            MW_b = D_k + 1.0j * (0.5 * r_W * ell5) * Lap_sp
            hg_max = max(hg_max, float(np.max(np.abs(Lap_sp - Lap_sp.conj().T))), float(np.max(np.abs(D_k - D_k.conj().T))))
            fb_tot += 2.0 * float(np.sum(np.log(np.maximum(sla.eigvalsh(Lap_b), 0.0) + m0 * m0))) / Vol5
            ff_tot += -0.5 * _logdet_hpd_from_m(MW_b, m0 * m0) / Vol5
        return fb_tot, ff_tot, hg_max

    h5 = 5e-3
    b0, f0, h0 = _gam_cub(0.0, 0.0, True)
    bp0, fp0, _ = _gam_cub(0.0, +h5, True)
    bm0, fm0, _ = _gam_cub(0.0, -h5, True)
    bp1, fp1_c, h1 = _gam_cub(q1, +h5, True)
    bm1, fm1_c, _ = _gam_cub(q1, -h5, True)
    _, fp1_old, _ = _gam_cub(q1, +h5, False)
    _, fm1_old, _ = _gam_cub(q1, -h5, False)
    bp2, fp2, h2 = _gam_cub(q2, +h5, True)
    bm2, fm2, _ = _gam_cub(q2, -h5, True)

    sh_sc = (bp0 - 2.0 * b0 + bm0) / (h5 * h5)
    sh_di = (fp0 - 2.0 * f0 + fm0) / (h5 * h5)
    t1_sc = (bp1 - 2.0 * b0 + bm1) / (h5 * h5)
    t1_di_corr = (fp1_c - 2.0 * f0 + fm1_c) / (h5 * h5)
    t1_di_old = (fp1_old - 2.0 * f0 + fm1_old) / (h5 * h5)
    t2_sc = (bp2 - 2.0 * b0 + bm2) / (h5 * h5)
    t2_di = (fp2 - 2.0 * f0 + fm2) / (h5 * h5)

    # Independent direct real-space check of unit-link Dirac commutator at x0 = 1, dx1 = +1, eps = h5
    hp_1 = -h5 * q1 * math.sin(q1 * 1.0)
    a1_1 = -0.25 * hp_1
    u0i_1 = +0.25 * hp_1
    u1_1 = 1.0 - (0.5 * (h5**2) * (1.0 / 12.0) * (q1**2))  # cos(q1*1)=0 so h(1)=0
    Om_1 = math.cos(a1_1) * _I4 + math.sin(a1_1) * G10_5
    K_real_link = 0.5 * ((GAM5[0] * u0i_1 + GAM5[1] * u1_1) @ Om_1 + Om_1 @ (GAM5[0] * (-u0i_1) + GAM5[1] * u1_1))
    K_bloch_link = (u1_1 * math.cos(a1_1) - u0i_1 * math.sin(a1_1)) * GAM5[1]
    real_vs_bloch_comm_err = float(np.max(np.abs(K_real_link - K_bloch_link)))

    # Genuine full 3D real-space (x0, x1, x2) x 2D Bloch (k3, k4) assembly of the 4^5 crystal (closing R1 High 2):
    # Builds 256x256 real-space (64 sites x 4 spinors) matrices directly from raw link-by-link (gam.u_i Om + Om gam.u_j)
    # without using the closed-form Bloch eff1/eff2 formula, and independently computes pi_tt_q1_1Di.
    k34 = [(k3, k4) for k3 in ks for k4 in ks]
    n3 = 64

    def _sid(i0: int, i1: int, i2: int) -> int:
        return (i0 % 4) * 16 + (i1 % 4) * 4 + (i2 % 4)

    def _gam_cub_real3d(q0: float, eps: float) -> float:
        h_x0 = eps * np.cos(q0 * x0_sites)
        hp_x0 = -eps * q0 * np.sin(q0 * x0_sites)
        c0_cos = np.cos(q0 * x0_sites)
        var_over = (1.0 / 12.0) * ((q0 * np.sin(q0 * x0_sites)) ** 2)
        c1_g = 1.0 + eps * c0_cos + (eps * eps) * (0.5 * c0_cos * c0_cos)
        c2_g = 1.0 - eps * c0_cos + (eps * eps) * (0.5 * c0_cos * c0_cos)
        w1 = np.exp(-0.5 * (c1_g - 0.25 * (eps * eps) * var_over) / (ell5 * ell5))
        w2 = np.exp(-0.5 * (c2_g - 0.25 * (eps * eps) * var_over) / (ell5 * ell5))
        deg_x0 = 6.0 * w_nn + 2.0 * w1 + 2.0 * w2
        inv_s_x0 = 1.0 / np.sqrt(deg_x0)
        c_lap = 2.0 / (ell5 * ell5)
        a1_x0 = -0.25 * hp_x0 * np.exp(+0.5 * h_x0)
        b2_x0 = +0.25 * hp_x0 * np.exp(-0.5 * h_x0)
        u1_x0 = np.exp(-0.5 * h_x0) * (c1_g - 0.5 * (eps * eps) * var_over)
        u2_x0 = np.exp(+0.5 * h_x0) * (c2_g - 0.5 * (eps * eps) * var_over)
        u0_1 = +0.25 * hp_x0
        u0_2 = -0.25 * hp_x0

        W_om_3d = np.zeros((4 * n3, 4 * n3), dtype=np.complex128)
        D_3d = np.zeros((4 * n3, 4 * n3), dtype=np.complex128)

        def _add_blk(mat: np.ndarray, si: int, sj: int, blk4: np.ndarray) -> None:
            for r in range(4):
                for c in range(4):
                    v = blk4[r, c]
                    if v != 0.0:
                        mat[r * n3 + si, c * n3 + sj] += v

        for i0 in range(4):
            is_i = inv_s_x0[i0]
            for i1 in range(4):
                for i2 in range(4):
                    si = _sid(i0, i1, i2)
                    for sgn in (-1, 1):
                        j0 = (i0 + sgn) % 4
                        sj = _sid(j0, i1, i2)
                        sc = is_i * inv_s_x0[j0] * w_nn
                        _add_blk(W_om_3d, si, sj, sc * _I4)
                        _add_blk(D_3d, si, sj, c_lap * sc * 0.5j * float(-sgn) * GAM5[0])
                    for sgn in (-1, 1):
                        dx1 = float(-sgn)
                        sj = _sid(i0, i1 + sgn, i2)
                        sc = is_i * is_i * w1[i0]
                        th1 = dx1 * a1_x0[i0]
                        Om = math.cos(th1) * _I4 + math.sin(th1) * G10_5
                        gi = u0_1[i0] * GAM5[0] + dx1 * u1_x0[i0] * GAM5[1]
                        gj = -u0_1[i0] * GAM5[0] + dx1 * u1_x0[i0] * GAM5[1]
                        _add_blk(W_om_3d, si, sj, sc * Om)
                        _add_blk(D_3d, si, sj, c_lap * sc * 0.25j * (gi @ Om + Om @ gj))
                    for sgn in (-1, 1):
                        dx2 = float(-sgn)
                        sj = _sid(i0, i1, i2 + sgn)
                        sc = is_i * is_i * w2[i0]
                        th2 = dx2 * b2_x0[i0]
                        Om = math.cos(th2) * _I4 + math.sin(th2) * G20_5
                        gi = u0_2[i0] * GAM5[0] + dx2 * u2_x0[i0] * GAM5[2]
                        gj = -u0_2[i0] * GAM5[0] + dx2 * u2_x0[i0] * GAM5[2]
                        _add_blk(W_om_3d, si, sj, sc * Om)
                        _add_blk(D_3d, si, sj, c_lap * sc * 0.25j * (gi @ Om + Om @ gj))

        deg_vec = np.repeat(deg_x0, 16)
        s_diag_vec = c_lap / deg_vec
        w_fac = 1.0j * (0.5 * r_W * ell5)
        I_4n3 = np.eye(4 * n3, dtype=np.complex128)
        ff_r = 0.0
        for k3, k4 in k34:
            w34_d = (2.0 * w_nn * (math.cos(k3) + math.cos(k4))) / deg_vec
            Lap_sp = c_lap * (I_4n3 - W_om_3d - np.kron(_I4, np.diag(w34_d)))
            D_k = (
                D_3d
                + np.kron(GAM5[3], np.diag(s_diag_vec * w_nn * math.sin(k3)))
                + np.kron(GAM5[4], np.diag(s_diag_vec * w_nn * math.sin(k4)))
            )
            ff_r += -0.5 * _logdet_hpd_from_m(D_k + w_fac * Lap_sp, m0 * m0) / Vol5
        return ff_r

    f0_r3 = _gam_cub_real3d(0.0, 0.0)
    fp1_r3 = _gam_cub_real3d(q1, +h5)
    fm1_r3 = _gam_cub_real3d(q1, -h5)
    t1_di_real3d = float((fp1_r3 - 2.0 * f0_r3 + fm1_r3) / (h5 * h5))
    real3d_vs_bloch_err = float(abs(t1_di_real3d - t1_di_corr))

    return {
        "herm_max_err": float(max(h0, h1, h2)),
        "real_vs_bloch_commutator_err": real_vs_bloch_comm_err,
        "pi_tt_q1_1Di_real3d_x_bloch2d": t1_di_real3d,
        "real3d_vs_bloch_hessian_err": real3d_vs_bloch_err,
        "pi_shear_q0_tot": float(sh_sc + sh_di),
        "pi_tt_q1_2CSc": float(t1_sc),
        "pi_tt_q1_1Di_corrected": float(t1_di_corr),
        "pi_tt_q1_1Di_legacy_omitted": float(t1_di_old),
        "pi_tt_q1_1Di_shift": float(t1_di_corr - t1_di_old),
        "pi_tt_q2_2CSc": float(t2_sc),
        "pi_tt_q2_1Di": float(t2_di),
        "still_killed_by_shear_and_neg_scalar": bool(abs(sh_sc + sh_di) > 5e-3 and t1_sc < 0.0 and t2_sc < 0.0),
    }


# ==============================================================================
# EXPERIMENT B5: LOW-MODE DIRAC KINETIC REFINEMENT (N = 192 -> 3072)
# ==============================================================================
def _worker_dirac_lowmode(args: tuple[int, int, float, float]) -> dict[str, Any]:
    """
    Separable flat-image low-mode Dirac kinetic action on S_0 = I_4 x v_0 and
    S_1 = I_4 x (exp(i q1 x0) v_0), cross-checked against full dense D_kin at N=192.
    """
    N, seed, L5, ell5 = args
    pts = _det_uniform_points(f"p50_5d_ens_s{seed}", N, [L5] * 5)
    L_arr = np.array([L5] * 5, dtype=np.float64)
    dx = _min_image_vec(pts[:, None, :] - pts[None, :, :], L_arr)
    inv_e2 = 0.5 / (ell5 * ell5)
    F_ax: list[np.ndarray] = []
    G_ax: list[np.ndarray] = []
    for ax in range(5):
        Fa = np.zeros((N, N), dtype=np.float64)
        Ga = np.zeros((N, N), dtype=np.float64)
        for m in (-1, 0, 1):
            da = dx[:, :, ax] + m * L5
            ea = np.exp(-inv_e2 * (da * da))
            Fa += ea
            Ga += da * ea
        F_ax.append(Fa)
        G_ax.append(Ga)
    W = F_ax[0] * F_ax[1] * F_ax[2] * F_ax[3] * F_ax[4]
    W.flat[:: N + 1] -= 1.0
    deg = np.sum(W, axis=1)
    inv_s = 1.0 / np.sqrt(deg)
    c_lap = 2.0 / (ell5 * ell5)
    v0 = np.sqrt(deg)
    v0 /= np.linalg.norm(v0)
    q1 = 2.0 * math.pi / L5
    v1 = np.exp(1.0j * q1 * pts[:, 0]) * v0

    # D_kin = sum_a GAM5[a] x (0.5j * sk * K_ax) -> applying to I_4 x v gives sum_a GAM5[a] x u_a
    # Since Tr(GAM5[a] GAM5[b]) = 4 delta_ab, ||D_kin (I_4 x v)||_F^2 = 4 sum_a ||u_a||_2^2.
    # For S_1 = I_4 x v1 and target A S_1 GAM5[0] = GAM5[0] x (A v1):
    #   A = Re(<v1, u_0>) / ||v1||^2, residual^2 / 4 = ||u_0 - A v1||^2 + sum_{a=1}^4 ||u_a||^2.
    u0_s0 = []
    u_s1 = []
    for ax in range(5):
        K_ax = G_ax[ax].copy()
        for bx in range(5):
            if bx != ax:
                K_ax *= F_ax[bx]
        # (0.5j * c_lap * inv_s[:, None] * K_ax * inv_s[None, :]) @ v
        u0_a = 0.5j * c_lap * inv_s * (K_ax @ (inv_s * v0))
        u1_a = 0.5j * c_lap * inv_s * (K_ax @ (inv_s * v1))
        u0_s0.append(u0_a)
        u_s1.append(u1_a)

    norm_s0_half = float(math.sqrt(sum(float(np.vdot(ua, ua).real) for ua in u0_s0)))
    A_fit = float(np.vdot(v1, u_s1[0]).real / np.vdot(v1, v1).real)
    diff0 = u_s1[0] - A_fit * v1
    resid_s1_half = float(
        math.sqrt(float(np.vdot(diff0, diff0).real) + sum(float(np.vdot(u_s1[a], u_s1[a]).real) for a in range(1, 5)))
    )

    dense_check_err = None
    if N == BASE_N:
        _, MW_d, _, _ = _assemble_5d_flat_fast(pts, (L5,) * 5, ell5, BASE_RW)
        D_kin_d = 0.5 * (MW_d + MW_d.conj().T)
        S0_m = np.kron(_I4, v0[:, None])
        S1_m = np.kron(_I4, v1[:, None])
        ds0 = float(np.linalg.norm(D_kin_d @ S0_m, "fro") / 2.0)
        ds1 = float(np.linalg.norm(D_kin_d @ S1_m - A_fit * (S1_m @ GAM5[0]), "fro") / 2.0)
        dense_check_err = float(max(abs(ds0 - norm_s0_half), abs(ds1 - resid_s1_half)))

    return {
        "N": N,
        "seed": seed,
        "norm_D_S0_over_2": norm_s0_half,
        "A_fit": A_fit,
        "resid_D_S1_over_2": resid_s1_half,
        "dense_check_err": dense_check_err,
    }


# ==============================================================================
# MODULE P50BB: ORCHESTRATE ALL 5 LIVE FINITE-GRAPH SCALING & MATCHING SUITES
# ==============================================================================
def run_p50bb_numerics(stage_c_data: dict[str, Any], probe50_data: dict[str, Any], n_workers: int) -> dict[str, Any]:
    t0 = time.perf_counter()

    # Exact Stage-A & Arch2 physical slab dimensionless tilt-to-barrier budgets from Stage C v4d
    def _j_funcs_s(a: float) -> tuple[float, float, float]:
        sa = math.sqrt(a)
        ex = math.exp(-2.0 * sa)
        sp_pi = math.sqrt(math.pi)
        return sp_pi * ex, sp_pi * ex * (0.5 + sa), sp_pi * ex * (0.75 + 1.5 * sa + a)

    _, _, j70 = _j_funcs_s(0.25)
    _, j5b_sa, j7b_sa = _j_funcs_s(0.25 + 4.0 * 0.4)
    _, j5f_sa, j7f_sa = _j_funcs_s(0.25 + 1.0 * 0.4)
    v1_sa_xb = -2.0 * (j7b_sa - j70) + 2.0 * (j7f_sa - j70)
    dv1_sa_xb = 8.0 * j5b_sa - 2.0 * j5f_sa
    c4_sa = (v1_sa_xb - 0.4 * dv1_sa_xb) / 0.16
    c2_sa = -dv1_sa_xb - 0.8 * c4_sa
    def _v_sa(uv: float) -> float:
        _, _, j7b = _j_funcs_s(0.25 + 4.0 * uv)
        _, _, j7f = _j_funcs_s(0.25 + uv)
        return (-2.0 * (j7b - j70) + 2.0 * (j7f - j70)) + c2_sa * uv + c4_sa * uv * uv

    v02_sa = _v_sa(0.2)
    vpk_sa = float(-minimize_scalar(lambda uv: -_v_sa(float(uv)), bounds=(0.0, 0.4), method="bounded", options={"xatol": 1e-13}).fun)
    eps_stage_a = float(stage_c_data["suite_b_metrics"]["stageASlab"]["epsLiftRed"])
    stage_a_tilt_ratio_mid = float(eps_stage_a / v02_sa)
    stage_a_tilt_ratio_peak = float(eps_stage_a / vpk_sa)

    eps_arch2 = float(stage_c_data["suite_b_metrics"]["slab"]["eps"])

    def _ih_s(x: float) -> tuple[float, float, float]:
        sx = math.sqrt(x)
        ex = math.exp(-x)
        i3 = 2.0 * (ex - math.sqrt(math.pi) * sx * float(erfc(sx)))
        i5 = (2.0 / 3.0) * (ex - x * i3)
        i7 = (2.0 / 5.0) * (ex - x * i5)
        return i3, i5, i7

    _, f5b, f7b = _ih_s(0.4)
    _, b5b, b7b = _ih_s(3.6)
    r1_a = -(1.0 * (f7b - 0.4) - 0.2 * (b7b - 0.4))
    r2_a = 1.0 * f5b - 0.2 * 9.0 * b5b
    a4_a = (r2_a * 0.4 - r1_a) / 0.16
    a2_a = r2_a - 0.8 * a4_a

    def _v_a2(uv: float) -> float:
        _, _, f7 = _ih_s(uv)
        _, _, b7 = _ih_s(9.0 * uv)
        return a2_a * uv + a4_a * uv * uv + (f7 - 0.4) - 0.2 * (b7 - 0.4)

    v02_arch2 = _v_a2(0.2)
    vpk_arch2 = float(-minimize_scalar(lambda uv: -_v_a2(float(uv)), bounds=(0.0, 0.4), method="bounded", options={"xatol": 1e-13}).fun)
    arch2_tilt_ratio_mid = float(eps_arch2 / v02_arch2)
    arch2_tilt_ratio_peak = float(eps_arch2 / vpk_arch2)

    yB_star = math.sqrt((2.0 / (BASE_ELL**2) + BASE_M0**2) / ((BASE_RW**2) / (BASE_ELL**2) + BASE_M0**2))
    rW_star = BASE_ELL * math.sqrt(0.25 * (2.0 / (BASE_ELL**2) + BASE_M0**2) - BASE_M0**2)

    # Exact R2 H1/M1 and H2 crystal checks
    r2_h1_m1 = _check_r2_h1_m1_exactness()
    r2_h2_crystal = _evaluate_5d_crystal_corrected_h2()

    # Build all parallel job specs across Experiments B1-B5
    # B1 (Physical fixed-density):
    #   Training: seeds 0..5 at N in (96, 192, 384, 512) using p50_5d_ens_s{s}
    #   Held-out: independent per-size seeds p50b_fd_held_N{N}_s{s} (s=0..5) at N in (96, 192, 384, 512, 640)
    #             PLUS direct held-out seeds p50_5d_ens_s{6..11} at N = 192 (exact Review Sec. 1 reproduction.)
    fd_train_N = [96, 192, 384, 512]
    fd_held_N = [96, 192, 384, 512, 640]
    n_fd_seeds = 6

    flat_jobs: dict[str, tuple[str, int, tuple[float, ...], float, float]] = {}
    for N in fd_train_N:
        L_N = BASE_L5 * ((N / BASE_N) ** 0.2)
        for s in range(n_fd_seeds):
            k = f"fd_tr_N{N}_s{s}"
            flat_jobs[k] = (f"p50_5d_ens_s{s}", N, (L_N,) * 5, BASE_ELL, BASE_RW)
    for N in fd_held_N:
        L_N = BASE_L5 * ((N / BASE_N) ** 0.2)
        for s in range(n_fd_seeds):
            k = f"fd_ho_N{N}_s{s}"
            flat_jobs[k] = (f"p50b_fd_held_N{N}_s{s}", N, (L_N,) * 5, BASE_ELL, BASE_RW)
    for s in range(6, 12):
        k = f"fd_ho_rev192_s{s}"
        flat_jobs[k] = (f"p50_5d_ens_s{s}", BASE_N, (BASE_L5,) * 5, BASE_ELL, BASE_RW)

    # B2 (Fixed-volume a/ell -> 0): L = 4.0 fixed, N in (96, 192, 288, 384, 512, 640), 4 seeds for rW=0.70 AND rW=rW*
    # Plus original 6 seeds at N=192 with rW=rW* for exact 6/6 CW certification
    fv_N_list = [96, 192, 288, 384, 512, 640]
    n_fv_seeds = 4
    for N in fv_N_list:
        for s in range(n_fv_seeds):
            flat_jobs[f"fv_base_N{N}_s{s}"] = (f"p50b_fv_N{N}_s{s}", N, (BASE_L5,) * 5, BASE_ELL, BASE_RW)
            flat_jobs[f"fv_rWs_N{N}_s{s}"] = (f"p50b_fv_N{N}_s{s}", N, (BASE_L5,) * 5, BASE_ELL, rW_star)
    for s in range(6):
        flat_jobs[f"ens192_rWs_s{s}"] = (f"p50_5d_ens_s{s}", BASE_N, (BASE_L5,) * 5, BASE_ELL, rW_star)

    # B3 (Z_EM(q, u) wall profile + exact U(1) gauge invariance + finite-torus Hosotani control):
    #   (a) Exact Probe 50 6 seeds (L=4, N=192, qm=0,1) + step-halving check + longitudinal pure gauge A_pol=0
    #   (b) Elongated L0=8, L1=4 (N=384, rho=3/16, 6 seeds, qm=0,1,2,3): diagnoses L1=4 Hosotani holonomy
    #   (c) Wide-L1 low-q L66=(6,6,4,4,4) (N=432, rho=3/16, 6 seeds, qm=0,1,2) + pure gauge A_pol=0
    #   (d) Wide-L1 L48=(4,8,4,4,4) (N=384, rho=3/16, 6 seeds, qm=0,1,2): 17x Hosotani suppression
    #   (e) rW* 6-seed positive Z_EM check at N=192, L=4
    u_wall_grid = [0.0, 0.1, 0.2, 0.3, 0.4]
    L_elong = (8.0, 4.0, 4.0, 4.0, 4.0)
    N_elong = 384  # Exact rho = 384 / (8 * 256) = 3/16.
    L_66 = (6.0, 6.0, 4.0, 4.0, 4.0)
    N_66 = 432  # Exact rho = 432 / (36 * 64) = 3/16.
    L_48 = (4.0, 8.0, 4.0, 4.0, 4.0)
    N_48 = 384  # Exact rho = 384 / (8 * 256) = 3/16.
    zem_jobs: dict[str, tuple[str, int, tuple[float, ...], float, float, float, float, list[int], list[float], float, int]] = {}
    for s in range(6):
        zem_jobs[f"zem_L4_s{s}"] = (f"p50_5d_ens_s{s}", BASE_N, (BASE_L5,) * 5, BASE_ELL, BASE_M0, BASE_RW, BASE_YB, [0, 1], u_wall_grid, 5e-3, 1)
        zem_jobs[f"zem_L8_s{s}"] = (f"p50b_elong8_s{s}", N_elong, L_elong, BASE_ELL, BASE_M0, BASE_RW, BASE_YB, [0, 1, 2, 3], u_wall_grid, 5e-3, 1)
        zem_jobs[f"zem_L66_s{s}"] = (f"p50b_L66_s{s}", N_66, L_66, BASE_ELL, BASE_M0, BASE_RW, BASE_YB, [0, 1, 2], u_wall_grid, 5e-3, 1)
        zem_jobs[f"zem_L48_s{s}"] = (f"p50b_L48_s{s}", N_48, L_48, BASE_ELL, BASE_M0, BASE_RW, BASE_YB, [0, 1, 2], u_wall_grid, 5e-3, 1)
        zem_jobs[f"zem_rWs_s{s}"] = (f"p50_5d_ens_s{s}", BASE_N, (BASE_L5,) * 5, BASE_ELL, BASE_M0, rW_star, BASE_YB, [0, 1], [0.0], 5e-3, 1)
    zem_jobs["zem_L4_s0_halfstep"] = ("p50_5d_ens_s0", BASE_N, (BASE_L5,) * 5, BASE_ELL, BASE_M0, BASE_RW, BASE_YB, [0, 1], u_wall_grid, 2.5e-3, 1)
    zem_jobs["zem_L4_s0_puregauge"] = ("p50_5d_ens_s0", BASE_N, (BASE_L5,) * 5, BASE_ELL, BASE_M0, BASE_RW, BASE_YB, [1], u_wall_grid, 5e-3, 0)
    zem_jobs["zem_L66_s0_puregauge"] = ("p50b_L66_s0", N_66, L_66, BASE_ELL, BASE_M0, BASE_RW, BASE_YB, [1], u_wall_grid, 5e-3, 0)

    # B4 (Gravity):
    #   (a) 12-seed L=4, N=192 (s=0..11) at qm in (0, 1, 2)
    #   (b) 6-seed elongated low-(q ell) L0=8.0, L1..4=4.0, N=384 at qm in (0, 1, 2, 3) (q_ell = 0, 0.471, 0.942, 1.414)
    #   (c) 3D Spin(3) RGG ladder N in (256, 512) (6 seeds each) + matched geodesic uniform-grid ref M in (16, 24)
    grav_jobs: dict[str, tuple[str, int, tuple[float, ...], float, float, float, int, float]] = {}
    for s in range(12):
        for qm in (0, 1, 2):
            grav_jobs[f"g5_L4_s{s}_q{qm}"] = (f"p50_5d_ens_s{s}", BASE_N, (BASE_L5,) * 5, BASE_ELL, BASE_M0, BASE_RW, qm, 5e-3)
    for s in range(6):
        for qm in (0, 1, 2, 3):
            grav_jobs[f"g5_L8_s{s}_q{qm}"] = (f"p50b_elong8_s{s}", N_elong, L_elong, BASE_ELL, BASE_M0, BASE_RW, qm, 5e-3)

    L3, ell3, m0_3, rW_3 = 7.0, 0.75, 0.4, 0.8
    rgg3_jobs = [(N3, s, L3, ell3, m0_3, rW_3) for N3 in (256, 512) for s in range(6)]
    geo3_ref_jobs = [(M, L3, ell3, m0_3, rW_3) for M in (16, 24)]

    # B5 (Low-mode Dirac kinetic refinement N = 192..3072, 6 seeds)
    dirac_N_list = [192, 384, 768, 1536, 3072]
    dirac_jobs = [(Nd, s, BASE_L5, BASE_ELL) for Nd in dirac_N_list for s in range(6)]

    # Execute all jobs deterministically across available CPUs
    flat_res: dict[str, Any] = {}
    zem_res: dict[str, Any] = {}
    grav_res: dict[str, Any] = {}
    rgg3_res: list[dict[str, Any]] = []
    geo3_res: dict[int, dict[str, Any]] = {}
    dirac_res: list[dict[str, Any]] = []

    if n_workers > 1:
        with concurrent.futures.ProcessPoolExecutor(max_workers=n_workers) as ex:
            f_flat = {ex.submit(_worker_flat_eigs, v): k for k, v in flat_jobs.items()}
            f_zem = {ex.submit(_worker_zem_wall, v): k for k, v in zem_jobs.items()}
            f_grav = {ex.submit(_worker_5d_grav_point, v): k for k, v in grav_jobs.items()}
            f_rgg3 = [ex.submit(_worker_3d_rgg, a) for a in rgg3_jobs]
            f_geo3 = [ex.submit(_worker_3d_geodesic_ref, a) for a in geo3_ref_jobs]
            f_dir = [ex.submit(_worker_dirac_lowmode, a) for a in dirac_jobs]

            for fut, k in f_flat.items():
                flat_res[k] = fut.result()
            for fut, k in f_zem.items():
                zem_res[k] = fut.result()
            for fut, k in f_grav.items():
                grav_res[k] = fut.result()
            for fut in f_rgg3:
                rgg3_res.append(fut.result())
            for fut in f_geo3:
                r_g = fut.result()
                geo3_res[r_g["M"]] = r_g
            for fut in f_dir:
                dirac_res.append(fut.result())
    else:
        for k, v in flat_jobs.items():
            flat_res[k] = _worker_flat_eigs(v)
        for k, v in zem_jobs.items():
            zem_res[k] = _worker_zem_wall(v)
        for k, v in grav_jobs.items():
            grav_res[k] = _worker_5d_grav_point(v)
        for a in rgg3_jobs:
            rgg3_res.append(_worker_3d_rgg(a))
        for a in geo3_ref_jobs:
            r_g = _worker_3d_geodesic_ref(a)
            geo3_res[r_g["M"]] = r_g
        for a in dirac_jobs:
            dirac_res.append(_worker_dirac_lowmode(a))

    # ------------------------------------------------------------------
    # ANALYZE B1: Physical Fixed-Density Thermodynamic Limit & Frozen CW
    # ------------------------------------------------------------------
    train_by_N: dict[str, Any] = {}
    inv_V_tr, c2_means_tr, c4_means_tr = [], [], []
    for N in fd_train_N:
        c2_l, c4_l, bar_l = [], [], []
        per_s = []
        Vol_N = flat_res[f"fd_tr_N{N}_s0"]["Vol"]
        for s in range(n_fd_seeds):
            fr = flat_res[f"fd_tr_N{N}_s{s}"]
            cw = _certify_cw_individual(fr["ev_B"], fr["ev_F"], fr["Vol"], BASE_M0, BASE_YB, BASE_YF, BASE_ELL, BASE_RW)
            c2_l.append(cw["c2"])
            c4_l.append(cw["c4"])
            bar_l.append(cw["V_barrier"])
            per_s.append({
                "seed": s,
                "c2": cw["c2"],
                "c4": cw["c4"],
                "V_barrier": cw["V_barrier"],
                "cert_margin": cw["cert_margin"],
                "cert_kind": cw["cert_kind"],
                "cw_certified": cw["cw_certified"],
            })
        c2_m, c2_se = _mean_se(c2_l)
        c4_m, c4_se = _mean_se(c4_l)
        bar_m, bar_se = _mean_se(bar_l)
        inv_V_tr.append(1.0 / Vol_N)
        c2_means_tr.append(c2_m)
        c4_means_tr.append(c4_m)
        train_by_N[f"N_{N}"] = {
            "N": N,
            "L_N": float(flat_res[f"fd_tr_N{N}_s0"]["L_vec"][0]),
            "Vol": float(Vol_N),
            "c2_mean": c2_m,
            "c2_se": c2_se,
            "c4_mean": c4_m,
            "c4_se": c4_se,
            "indiv_barrier_mean": bar_m,
            "indiv_barrier_se": bar_se,
            "per_seed": per_s,
        }

    c2_192 = train_by_N["N_192"]["c2_mean"]
    c4_192 = train_by_N["N_192"]["c4_mean"]
    # Linear 1/V extrapolation on training N in (96, 192, 384, 512) (motivated by S2 exact 1/V constant-mode theorem)
    inv_V_arr = np.array(inv_V_tr, dtype=np.float64)
    slope_c2, c2_inf = [float(x) for x in np.polyfit(inv_V_arr, np.array(c2_means_tr), 1)]
    slope_c4, c4_inf = [float(x) for x in np.polyfit(inv_V_arr, np.array(c4_means_tr), 1)]
    p50_c4_ref = float(probe50_data["modules"]["P50B"]["models_5d"]["Viable_5D_ProperDist_Spin5_RGG"]["cw"]["c4_mean"])
    c4_vs_p50_diff = abs(c4_192 - p50_c4_ref)

    # Evaluate held-out independent boxes under BOTH frozen (c2_192, c4_192) and volume-extrapolated (c2_inf, c4_inf)
    heldout_by_N: dict[str, Any] = {}
    for N in fd_held_N:
        dv_192_l, dv_inf_l, vp_inf_l, bar_ind_l, eff_bar_inf_l = [], [], [], [], []
        n_twowell_192 = 0
        n_twowell_inf = 0
        per_s_ho = []
        for s in range(n_fd_seeds):
            fr = flat_res[f"fd_ho_N{N}_s{s}"]
            cw_ind = _certify_cw_individual(fr["ev_B"], fr["ev_F"], fr["Vol"], BASE_M0, BASE_YB, BASE_YF, BASE_ELL, BASE_RW)
            ev_192 = _eval_cw_frozen_pair(fr["ev_B"], fr["ev_F"], fr["Vol"], c2_192, c4_192)
            ev_inf = _eval_cw_frozen_pair(fr["ev_B"], fr["ev_F"], fr["Vol"], c2_inf, c4_inf)
            dv_192_l.append(ev_192["dV_at_xb"])
            dv_inf_l.append(ev_inf["dV_at_xb"])
            vp_inf_l.append(ev_inf["Vp_at_xb"])
            bar_ind_l.append(cw_ind["V_barrier"])
            eff_bar_inf_l.append(ev_inf["eff_barrier"])
            if ev_192["has_two_wells"]:
                n_twowell_192 += 1
            if ev_inf["has_two_wells"]:
                n_twowell_inf += 1
            per_s_ho.append({
                "seed": s,
                "indiv_barrier": cw_ind["V_barrier"],
                "indiv_cert_margin": cw_ind["cert_margin"],
                "indiv_cert_kind": cw_ind["cert_kind"],
                "indiv_certified": cw_ind["cw_certified"],
                "frozen_N192_dV_xb": ev_192["dV_at_xb"],
                "frozen_N192_has_two_wells": ev_192["has_two_wells"],
                "frozen_N192_eff_barrier": ev_192["eff_barrier"],
                "frozen_inf_dV_xb": ev_inf["dV_at_xb"],
                "frozen_inf_Vp_xb": ev_inf["Vp_at_xb"],
                "frozen_inf_has_two_wells": ev_inf["has_two_wells"],
                "frozen_inf_u_star": ev_inf["u_star"],
                "frozen_inf_V_ustar": ev_inf["V_at_ustar"],
                "frozen_inf_eff_barrier": ev_inf["eff_barrier"],
            })
        m192, se192 = _mean_se(dv_192_l)
        minf, seinf = _mean_se(dv_inf_l)
        vpinf_m, vpinf_se = _mean_se(vp_inf_l)
        bar_m, _ = _mean_se(bar_ind_l)
        std_inf = float(np.std(dv_inf_l, ddof=1))
        heldout_by_N[f"N_{N}"] = {
            "N": N,
            "L_N": float(flat_res[f"fd_ho_N{N}_s0"]["L_vec"][0]),
            "Vol": float(flat_res[f"fd_ho_N{N}_s0"]["Vol"]),
            "indiv_barrier_mean": bar_m,
            "frozen_N192": {
                "mean_dV_xb": m192,
                "se_dV_xb": se192,
                "mean_over_se": float(m192 / max(se192, 1e-30)),
                "rms_dV_xb": _rms(dv_192_l),
                "two_well_count": int(n_twowell_192),
                "abs_mean_over_barrier": abs(m192) / max(bar_m, 1e-30),
            },
            "frozen_vol_extrap": {
                "mean_dV_xb": minf,
                "se_dV_xb": seinf,
                "mean_over_se": float(minf / max(seinf, 1e-30)),
                "std_dV_xb": std_inf,
                "rms_dV_xb": _rms(dv_inf_l),
                "mean_Vp_xb": vpinf_m,
                "se_Vp_xb": vpinf_se,
                "two_well_count": int(n_twowell_inf),
                "n_seeds": n_fd_seeds,
                "mean_eff_barrier": float(np.mean(eff_bar_inf_l)),
                "abs_mean_over_indiv_barrier": abs(minf) / max(bar_m, 1e-30),
                "rms_over_indiv_barrier": _rms(dv_inf_l) / max(bar_m, 1e-30),
                "rms_over_frozen_eff_barrier": _rms(dv_inf_l) / max(float(np.mean(eff_bar_inf_l)), 1e-30),
            },
            "per_seed": per_s_ho,
        }

    # Exact reproduction of Review Section 1 held-out seeds 6..11 at N=192
    rev192_dvs = [
        _eval_cw_frozen_pair(flat_res[f"fd_ho_rev192_s{s}"]["ev_B"], flat_res[f"fd_ho_rev192_s{s}"]["ev_F"], flat_res[f"fd_ho_rev192_s{s}"]["Vol"], c2_192, c4_192)["dV_at_xb"]
        for s in range(6, 12)
    ]
    rev192_max_over_bar = max(abs(x) for x in rev192_dvs) / train_by_N["N_192"]["indiv_barrier_mean"]
    # Fit scatter scaling std(dV) ~ N^-alpha across held-out sizes + multi-window V->inf extrapolations with OLS SE
    ns_ho = np.array(fd_held_N, dtype=np.float64)
    stds_ho = np.array([heldout_by_N[f"N_{N}"]["frozen_vol_extrap"]["std_dV_xb"] for N in fd_held_N], dtype=np.float64)
    scatter_decay_exp = float(-np.polyfit(np.log(ns_ho), np.log(np.maximum(stds_ho, 1e-30)), 1)[0])

    def _fit_vinf_window(min_N: int, mode_key: str) -> dict[str, float]:
        # OLS on individual held-out seed points (independent boxes) to compute exact held-out SE of intercept
        xs, ys = [], []
        for N in fd_held_N:
            if N < min_N:
                continue
            inv_v = 1.0 / heldout_by_N[f"N_{N}"]["Vol"]
            for srec in heldout_by_N[f"N_{N}"]["per_seed"]:
                xs.append(inv_v)
                ys.append(srec[mode_key])
        x_a = np.asarray(xs, dtype=np.float64)
        y_a = np.asarray(ys, dtype=np.float64)
        n_obs = len(x_a)
        xm = float(np.mean(x_a))
        ym = float(np.mean(y_a))
        sxx = float(np.sum((x_a - xm) ** 2))
        slope = float(np.sum((x_a - xm) * (y_a - ym)) / sxx)
        intercept = ym - slope * xm
        resid = y_a - (intercept + slope * x_a)
        s2 = float(np.sum(resid * resid) / max(n_obs - 2, 1))
        se_int = float(math.sqrt(s2 * (1.0 / n_obs + (xm * xm) / sxx)))
        return {"min_N": int(min_N), "n_obs": int(n_obs), "Vinf_dV": float(intercept), "Vinf_se_heldout_only": se_int, "invV_slope": slope}

    vinf_windows = {
        f"Nge{mN}": {
            "vol_extrap": _fit_vinf_window(mN, "frozen_inf_dV_xb"),
            "frozen192": _fit_vinf_window(mN, "frozen_N192_dV_xb"),
        }
        for mN in (96, 192, 384)
    }
    std_640 = heldout_by_N["N_640"]["frozen_vol_extrap"]["std_dV_xb"]
    eff_bar_640 = heldout_by_N["N_640"]["frozen_vol_extrap"]["mean_eff_barrier"]
    n_self_avg_stage_a = float(640.0 * ((std_640 / (stage_a_tilt_ratio_peak * eff_bar_640)) ** 2))
    n_self_avg_arch2 = float(640.0 * ((std_640 / (arch2_tilt_ratio_peak * eff_bar_640)) ** 2))

    exp_b1 = {
        "fixed_density_rho": BASE_RHO,
        "training_seed_structure": "nested_prefixes_p50_5d_ens_s0_5",
        "heldout_seed_structure": "independent_per_size_p50b_fd_held_N_s0_5",
        "slab_tilt_budgets": {
            "stage_a_eps_over_peak_barrier": stage_a_tilt_ratio_peak,
            "stage_a_eps_over_midpoint": stage_a_tilt_ratio_mid,
            "arch2_h8_eps_over_peak_barrier": arch2_tilt_ratio_peak,
            "arch2_h8_eps_over_midpoint": arch2_tilt_ratio_mid,
        },
        "training_N192_pair": {"c2": c2_192, "c4": c4_192, "c4_diff_vs_probe50_v2": c4_vs_p50_diff},
        "training_vol_extrap_pair": {"c2_inf": c2_inf, "c4_inf": c4_inf, "invV_slope_c2": slope_c2, "invV_slope_c4": slope_c4},
        "review_sec1_heldout_N192_seeds6_11": {
            "per_seed_dV_xb": rev192_dvs,
            "min_dV_xb": float(min(rev192_dvs)),
            "max_dV_xb": float(max(rev192_dvs)),
            "max_abs_over_train_barrier": float(rev192_max_over_bar),
        },
        "training_by_N": train_by_N,
        "heldout_by_N": heldout_by_N,
        "heldout_scatter_N_decay_exponent": scatter_decay_exp,
        "heldout_Vinf_multi_window": vinf_windows,
        "est_N_self_avg_for_stage_a_peak_tilt": n_self_avg_stage_a,
        "est_N_self_avg_for_arch2_peak_tilt": n_self_avg_arch2,
        "bias_reduction_N640_factor": float(
            abs(heldout_by_N["N_640"]["frozen_N192"]["mean_dV_xb"])
            / max(abs(heldout_by_N["N_640"]["frozen_vol_extrap"]["mean_dV_xb"]), 1e-12)
        ),
    }

    # ------------------------------------------------------------------
    # ANALYZE B2: Fixed-Volume a/ell -> 0 Ladder & 4 Preparations
    # ------------------------------------------------------------------
    b_uv_base = (BASE_YB**2) / (2.0 / (BASE_ELL**2) + BASE_M0**2)
    f_uv_base = (BASE_YF**2) / ((BASE_RW**2) / (BASE_ELL**2) + BASE_M0**2)
    analytic_u3_slope = (2.0 / 3.0) * (b_uv_base**3 - f_uv_base**3)
    Vol_fv = BASE_L5**5

    prep_specs = [
        ("Control_Unmatched_Original", "base", BASE_YB, BASE_RW, False),
        ("Cand_UVMatched_yB", "base", yB_star, BASE_RW, False),
        ("Cand_UVMatched_rW", "rWs", BASE_YB, rW_star, False),
        ("Cand_DiagSubtracted", "base", BASE_YB, BASE_RW, True),
    ]
    exp_b2_preps: dict[str, Any] = {}
    for pname, key_pref, yB_p, rW_p, sub_uv in prep_specs:
        ladder = []
        rhos, u3_means, v02_means = [], [], []
        for N in fv_N_list:
            u3_l, v02_l = [], []
            per_s = []
            for s in range(n_fv_seeds):
                fr = flat_res[f"fv_{key_pref}_N{N}_s{s}"]
                cw = _certify_cw_individual(fr["ev_B"], fr["ev_F"], fr["Vol"], BASE_M0, yB_p, BASE_YF, BASE_ELL, rW_p, subtract_uv_diag=sub_uv)
                u3_l.append(cw["u3_coeff"])
                v02_l.append(cw["V_0p2"])
                per_s.append({
                    "seed": s,
                    "u3": cw["u3_coeff"],
                    "V_0p2": cw["V_0p2"],
                    "c4": cw["c4"],
                    "cert_margin": cw["cert_margin"],
                    "cert_kind": cw["cert_kind"],
                    "cw_certified": cw["cw_certified"],
                })
            u3_m, u3_se = _mean_se(u3_l)
            v02_m, v02_se = _mean_se(v02_l)
            rho_N = N / Vol_fv
            rhos.append(rho_N)
            u3_means.append(u3_m)
            v02_means.append(v02_m)
            ladder.append({
                "N": N,
                "rho": float(rho_N),
                "a_over_ell": float((BASE_L5 / (N**0.2)) / BASE_ELL),
                "u3_mean": u3_m,
                "u3_se": u3_se,
                "V_0p2_mean": v02_m,
                "V_0p2_se": v02_se,
                "per_seed": per_s,
            })
        # Linear slopes of [u^3]V and V(0.2) vs rho across N in (192..640) and upper half (288..640)
        u3_slope_rho = float(np.polyfit(np.array(rhos[1:]), np.array(u3_means[1:]), 1)[0])
        u3_slope_rho_upper = float(np.polyfit(np.array(rhos[2:]), np.array(u3_means[2:]), 1)[0])
        v02_slope_rho = float(np.polyfit(np.array(rhos[1:]), np.array(v02_means[1:]), 1)[0])
        u3_rel_drift = float(abs(u3_means[-1] - u3_means[1]) / max(abs(u3_means[1]), 1e-30))
        v02_rel_drift = float(abs(v02_means[-1] - v02_means[1]) / max(abs(v02_means[1]), 1e-30))
        ladder_all_cert = bool(all(srec["cw_certified"] for row in ladder for srec in row["per_seed"]))
        # Also certify all 6 original p50_5d_ens_s0..5 graphs at N=192
        orig_certs = []
        for s in range(6):
            fr = flat_res[f"fd_tr_N192_s{s}"] if key_pref == "base" else flat_res[f"ens192_rWs_s{s}"]
            cw = _certify_cw_individual(fr["ev_B"], fr["ev_F"], fr["Vol"], BASE_M0, yB_p, BASE_YF, BASE_ELL, rW_p, subtract_uv_diag=sub_uv)
            orig_certs.append({
                "seed": s,
                "cw_certified": cw["cw_certified"],
                "cert_kind": cw["cert_kind"],
                "cert_margin": cw["cert_margin"],
                "c4": cw["c4"],
            })
        exp_b2_preps[pname] = {
            "yB": float(yB_p),
            "r_W": float(rW_p),
            "subtract_uv_diag": sub_uv,
            "cert_kind": "floating_point_lipschitz_remainder",
            "a_over_ell_min": float(ladder[-1]["a_over_ell"]),
            "u3_slope_vs_rho_N192_640": u3_slope_rho,
            "u3_slope_vs_rho_N288_640": u3_slope_rho_upper,
            "v02_slope_vs_rho_N192_640": v02_slope_rho,
            "u3_rel_change_N192_to_640": u3_rel_drift,
            "v02_rel_change_N192_to_640": v02_rel_drift,
            "ladder_all_certified": ladder_all_cert,
            "orig6_certified_count": sum(1 for x in orig_certs if x["cw_certified"]),
            "orig6_min_margin": float(min(x["cert_margin"] for x in orig_certs)),
            "orig6_per_seed": orig_certs,
            "ladder": ladder,
        }

    # Check held-out fixed-density common-fit behavior of Cand_UVMatched_yB at N=512 (transparent review cross-check)
    yb_tr_c2, yb_tr_c4 = [], []
    for s in range(n_fd_seeds):
        fr = flat_res[f"fd_tr_N192_s{s}"]
        cw = _certify_cw_individual(fr["ev_B"], fr["ev_F"], fr["Vol"], BASE_M0, yB_star, BASE_YF, BASE_ELL, BASE_RW)
        yb_tr_c2.append(cw["c2"])
        yb_tr_c4.append(cw["c4"])
    yb_c2_192, yb_c4_192 = float(np.mean(yb_tr_c2)), float(np.mean(yb_tr_c4))
    yb_ho512_dvs = [
        _eval_cw_frozen_pair(flat_res[f"fd_ho_N512_s{s}"]["ev_B"], flat_res[f"fd_ho_N512_s{s}"]["ev_F"], flat_res[f"fd_ho_N512_s{s}"]["Vol"], yb_c2_192, yb_c4_192, yB=yB_star)["dV_at_xb"]
        for s in range(n_fd_seeds)
    ]
    # Also check rW* 6-seed positive Z_EM at N=192
    rw_zem_tot = [zem_res[f"zem_rWs_s{s}"]["by_q"][1]["Z_tot"][0] for s in range(6)]
    rw_zem_di = [zem_res[f"zem_rWs_s{s}"]["by_q"][1]["Z_1Di"][0] for s in range(6)]
    exp_b2 = {
        "analytic_unmatched_u3_slope_per_rho": float(analytic_u3_slope),
        "yB_star": float(yB_star),
        "rW_star": float(rW_star),
        "preparations": exp_b2_preps,
        "cand_yB_star_heldout_N512_frozen192_mean_dV": float(np.mean(yb_ho512_dvs)),
        "cand_rW_star_6seed_Z_EM_u0": {
            "Z_tot_mean": float(np.mean(rw_zem_tot)),
            "Z_1Di_mean": float(np.mean(rw_zem_di)),
            "all_6_seeds_positive": bool(all(z > 0.0 for z in rw_zem_tot) and all(z > 0.0 for z in rw_zem_di)),
            "per_seed_Z_tot": rw_zem_tot,
            "per_seed_Z_1Di": rw_zem_di,
        },
    }

    # ------------------------------------------------------------------
    # ANALYZE B3: Finite-Graph Z_EM(q, u), U(1) Gauge Invariance & Hosotani Control
    # ------------------------------------------------------------------
    def _cont_hosotani_pi0(L_box: tuple[float, ...], uv: float, n_cut: int = 8) -> dict[str, float]:
        # Exact full periodic T^5 continuum Matsubara/winding sum (closing R1 High 1) + leading 1D K_{5/2} term
        L0, L1, L2, L3, L4 = L_box
        Vol_b = L0 * L1 * L2 * L3 * L4
        mB2 = BASE_M0 * BASE_M0 + (BASE_YB**2) * uv
        mF2 = BASE_M0 * BASE_M0 + (BASE_YF**2) * uv
        mB, mF = math.sqrt(mB2), math.sqrt(mF2)
        g0 = (2.0 * math.pi * np.arange(-n_cut, n_cut + 1) / L0) ** 2
        g2 = (2.0 * math.pi * np.arange(-n_cut, n_cut + 1) / L2) ** 2
        g3 = (2.0 * math.pi * np.arange(-n_cut, n_cut + 1) / L3) ** 2
        g4 = (2.0 * math.pi * np.arange(-n_cut, n_cut + 1) / L4) ** 2
        k2 = g0[:, None, None, None] + g2[None, :, None, None] + g3[None, None, :, None] + g4[None, None, None, :]
        eB = np.exp(-L1 * np.sqrt(k2 + mB2))
        eF = np.exp(-L1 * np.sqrt(k2 + mF2))
        piB_full = float(4.0 * (L1**2) / Vol_b * np.sum(eB / ((1.0 - eB) ** 2)))
        piF_full = float(-4.0 * (L1**2) / Vol_b * np.sum(eF / ((1.0 - eF) ** 2)))
        piB_1d = float(8.0 * (L1**2) * ((mB / (2.0 * math.pi * L1)) ** 2.5) * kv(2.5, mB * L1))
        piF_1d = float(-8.0 * (L1**2) * ((mF / (2.0 * math.pi * L1)) ** 2.5) * kv(2.5, mF * L1))
        return {
            "exact_full_T5_pi_2CSc": piB_full,
            "exact_full_T5_pi_1Di": piF_full,
            "exact_full_T5_pi_tot": piB_full + piF_full,
            "leading_1d_winding_K52_pi_tot": piB_1d + piF_1d,
            "n_cut": int(n_cut),
        }

    def _summarize_zem_box(prefix: str, L_box: tuple[float, ...], N_box: int, q_pos: list[int]) -> dict[str, Any]:
        q1_b = 2.0 * math.pi / L_box[0]
        prof = []
        for iu, uv in enumerate(u_wall_grid):
            p0_vals = [zem_res[f"{prefix}_s{s}"]["by_q"][0]["pi_tot"][iu] for s in range(6)]
            p0_m, p0_se = _mean_se(p0_vals)
            q_stats: dict[str, Any] = {}
            for qm in q_pos:
                zraw_v = [zem_res[f"{prefix}_s{s}"]["by_q"][qm]["Z_tot"][iu] for s in range(6)]
                zsub_v = [zem_res[f"{prefix}_s{s}"]["by_q"][qm]["Z_sub_tot"][iu] for s in range(6)]
                rm, rse = _mean_se(zraw_v)
                sm, sse = _mean_se(zsub_v)
                q_stats[f"q{qm}"] = {
                    "q_ell": float(qm * q1_b * BASE_ELL),
                    "Z_raw_mean": rm,
                    "Z_raw_se": rse,
                    "Z_sub_mean": sm,
                    "Z_sub_se": sse,
                    "per_seed_Z_raw": zraw_v,
                    "per_seed_Z_sub": zsub_v,
                }
            entry: dict[str, Any] = {
                "u": uv,
                "pi_q0_mean": p0_m,
                "pi_q0_se": p0_se,
                "per_seed_pi_q0": p0_vals,
                "cont_T5_hosotani_pi0": _cont_hosotani_pi0(L_box, uv),
                "by_q": q_stats,
                "stage_c_imposed_Z4": float((1.0 - uv / BASE_XB) ** 2),
            }
            if 1 in q_pos and 2 in q_pos:
                z0_raw_s = [(4.0 * zem_res[f"{prefix}_s{s}"]["by_q"][1]["Z_tot"][iu] - zem_res[f"{prefix}_s{s}"]["by_q"][2]["Z_tot"][iu]) / 3.0 for s in range(6)]
                z0_sub_s = [(4.0 * zem_res[f"{prefix}_s{s}"]["by_q"][1]["Z_sub_tot"][iu] - zem_res[f"{prefix}_s{s}"]["by_q"][2]["Z_sub_tot"][iu]) / 3.0 for s in range(6)]
                r0m, r0se = _mean_se(z0_raw_s)
                s0m, s0se = _mean_se(z0_sub_s)
                entry["Z_raw_q0_extrap_2pt_mean"] = r0m
                entry["Z_raw_q0_extrap_2pt_se"] = r0se
                entry["Z_sub_q0_extrap_2pt_mean"] = s0m
                entry["Z_sub_q0_extrap_2pt_se"] = s0se
                entry["per_seed_Z_sub_q0_2pt"] = z0_sub_s
            prof.append(entry)
        z1_raw_0 = prof[0]["by_q"]["q1"]["Z_raw_mean"]
        z1_sub_0 = prof[0]["by_q"]["q1"]["Z_sub_mean"]
        for row in prof:
            row["ratio_raw_q1_to_u0"] = float(row["by_q"]["q1"]["Z_raw_mean"] / z1_raw_0)
            row["ratio_sub_q1_to_u0"] = float(row["by_q"]["q1"]["Z_sub_mean"] / z1_sub_0)
            if "Z_sub_q0_extrap_2pt_mean" in row:
                row["ratio_raw_q0_to_u0"] = float(row["Z_raw_q0_extrap_2pt_mean"] / prof[0]["Z_raw_q0_extrap_2pt_mean"])
                row["ratio_sub_q0_to_u0"] = float(row["Z_sub_q0_extrap_2pt_mean"] / prof[0]["Z_sub_q0_extrap_2pt_mean"])
        out_b: dict[str, Any] = {
            "L_vec": list(L_box),
            "N": N_box,
            "rho": float(N_box / float(np.prod(L_box))),
            "q1_ell": float(q1_b * BASE_ELL),
            "wall_profile": prof,
            "pi_q0_at_u0p4_mean": prof[-1]["pi_q0_mean"],
            "raw_q1_ratio_at_u0p4": prof[-1]["ratio_raw_q1_to_u0"],
            "sub_q1_ratio_at_u0p4": prof[-1]["ratio_sub_q1_to_u0"],
            "monotone_sub_q1": bool(all(prof[i]["by_q"]["q1"]["Z_sub_mean"] > prof[i + 1]["by_q"]["q1"]["Z_sub_mean"] for i in range(len(prof) - 1))),
        }
        if "Z_sub_q0_extrap_2pt_mean" in prof[0]:
            out_b["q0_raw_ratio_at_u0p4"] = prof[-1]["ratio_raw_q0_to_u0"]
            out_b["q0_sub_ratio_at_u0p4"] = prof[-1]["ratio_sub_q0_to_u0"]
            out_b["monotone_sub_q0"] = bool(
                all(prof[i]["Z_sub_q0_extrap_2pt_mean"] > prof[i + 1]["Z_sub_q0_extrap_2pt_mean"] for i in range(len(prof) - 1))
            )
        return out_b

    b3_L4 = _summarize_zem_box("zem_L4", (BASE_L5,) * 5, BASE_N, [1])
    b3_L8 = _summarize_zem_box("zem_L8", L_elong, N_elong, [1, 2, 3])
    b3_L66 = _summarize_zem_box("zem_L66", L_66, N_66, [1, 2])
    b3_L48 = _summarize_zem_box("zem_L48", L_48, N_48, [1, 2])
    step_half_diff = max(
        abs(zem_res["zem_L4_s0"]["by_q"][1]["Z_tot"][iu] - zem_res["zem_L4_s0_halfstep"]["by_q"][1]["Z_tot"][iu])
        for iu in range(len(u_wall_grid))
    )
    b3_L4["hA_step_halving_max_abs_diff"] = float(step_half_diff)
    pg_L4_max = max(abs(x) for x in zem_res["zem_L4_s0_puregauge"]["by_q"][1]["pi_tot"])
    pg_L66_max = max(abs(x) for x in zem_res["zem_L66_s0_puregauge"]["by_q"][1]["pi_tot"])
    hosotani_supp_4_to_8 = float(abs(b3_L8["pi_q0_at_u0p4_mean"]) / max(abs(b3_L48["pi_q0_at_u0p4_mean"]), 1e-15))
    hosotani_supp_4_to_6 = float(abs(b3_L8["pi_q0_at_u0p4_mean"]) / max(abs(b3_L66["pi_q0_at_u0p4_mean"]), 1e-15))

    exp_b3 = {
        "pure_gauge_A0_L4_max_abs_pi": float(pg_L4_max),
        "pure_gauge_A0_L66_max_abs_pi": float(pg_L66_max),
        "hosotani_L1_suppression_4_to_6": hosotani_supp_4_to_6,
        "hosotani_L1_suppression_4_to_8": hosotani_supp_4_to_8,
        "L4_N192_q1ell_0p9425": b3_L4,
        "L8_shortL1_N384_hosotani_diag": b3_L8,
        "L66_wideL1_N432_multi_q": b3_L66,
        "L48_wideL1_N384_multi_q": b3_L48,
    }

    # ------------------------------------------------------------------
    # ANALYZE B4: Matched Geodesic 3D Reference + 12-Seed & Low-q 5D TT
    # ------------------------------------------------------------------
    # Direct 7^3 real-space vs Fourier cross-check for matched geodesic (scalar & spinor)
    g1_7 = np.linspace(0.0, L3, 7, endpoint=False)
    X0_7, X1_7, X2_7 = np.meshgrid(g1_7, g1_7, g1_7, indexing="ij")
    pts_7 = np.stack([X0_7.ravel(), X1_7.ravel(), X2_7.ravel()], axis=1)
    q1_3 = 2.0 * math.pi / L3
    h3_c = 4e-3
    L7_0, MW7_0, _ = _assemble_3d_rgg_grav(pts_7, L3, ell3, rW_3, 0.0, 0.0)
    L7_p, MW7_p, _ = _assemble_3d_rgg_grav(pts_7, L3, ell3, rW_3, q1_3, +h3_c)
    L7_m, MW7_m, _ = _assemble_3d_rgg_grav(pts_7, L3, ell3, rW_3, q1_3, -h3_c)
    b7_0 = float(np.sum(np.log(np.maximum(sla.eigvalsh(L7_0), 0.0) + m0_3**2))) / (L3**3)
    b7_p = float(np.sum(np.log(np.maximum(sla.eigvalsh(L7_p), 0.0) + m0_3**2))) / (L3**3)
    b7_m = float(np.sum(np.log(np.maximum(sla.eigvalsh(L7_m), 0.0) + m0_3**2))) / (L3**3)
    f7_0 = -0.5 * _logdet_hpd_from_m(MW7_0, m0_3**2) / (L3**3)
    f7_p = -0.5 * _logdet_hpd_from_m(MW7_p, m0_3**2) / (L3**3)
    f7_m = -0.5 * _logdet_hpd_from_m(MW7_m, m0_3**2) / (L3**3)
    pb7_r = (b7_p - 2.0 * b7_0 + b7_m) / (h3_c**2)
    pf7_r = (f7_p - 2.0 * f7_0 + f7_m) / (h3_c**2)
    fb7_0, ff7_0 = _eval_3d_geodesic_fourier(7, 7, L3, ell3, m0_3, rW_3, 0.0, 0.0)
    fb7_p, ff7_p = _eval_3d_geodesic_fourier(7, 7, L3, ell3, m0_3, rW_3, q1_3, +h3_c)
    fb7_m, ff7_m = _eval_3d_geodesic_fourier(7, 7, L3, ell3, m0_3, rW_3, q1_3, -h3_c)
    pb7_f = (fb7_p - 2.0 * fb7_0 + fb7_m) / (h3_c**2)
    pf7_f = (ff7_p - 2.0 * ff7_0 + ff7_m) / (h3_c**2)
    spec3_ref = _eval_3d_spectral_ref(L3, ell3, m0_3, rW_3, M0=20, Mp=18)

    rgg3_by_N: dict[str, Any] = {}
    for N3 in (256, 512):
        sub = sorted([r for r in rgg3_res if r["N"] == N3], key=lambda x: x["seed"])
        row_n: dict[str, Any] = {"N": N3, "herm_max_err": max(r["herm_err"] for r in sub), "per_seed": sub}
        for qk in ("q1", "q2"):
            pb_m, pb_se = _mean_se([r["modes"][qk]["pi_1CSc"] for r in sub])
            pf_m, pf_se = _mean_se([r["modes"][qk]["pi_1Di"] for r in sub])
            pt_m, pt_se = _mean_se([r["modes"][qk]["pi_tot"] for r in sub])
            m3_m, m3_se = _mean_se([r["modes"][qk]["M3_tot"] for r in sub])
            ref_g = geo3_res[24][qk]
            ref_s = spec3_ref[qk]
            row_n[qk] = {
                "pi_1CSc_mean": pb_m,
                "pi_1CSc_se": pb_se,
                "pi_1Di_mean": pf_m,
                "pi_1Di_se": pf_se,
                "pi_tot_mean": pt_m,
                "pi_tot_se": pt_se,
                "M3_tot_mean": m3_m,
                "M3_tot_se": m3_se,
                "rel_err_vs_geodesic_M24": float(abs(m3_m - ref_g["M3_tot"]) / ref_g["M3_tot"]),
                "rel_err_vs_spectral_M20": float(abs(m3_m - ref_s["M3_tot"]) / ref_s["M3_tot"]),
                "scalar_rel_err_vs_geodesic_M24": float(abs(pb_m - ref_g["pi_1CSc"]) / ref_g["pi_1CSc"]),
                "scalar_rel_err_vs_spectral_M20": float(abs(pb_m - ref_s["pi_1CSc"]) / ref_s["pi_1CSc"]),
            }
        rgg3_by_N[f"N_{N3}"] = row_n

    # 12-seed L=4, N=192 5D TT gravity
    l4_12_per_seed = []
    for s in range(12):
        r0 = grav_res[f"g5_L4_s{s}_q0"]
        r1 = grav_res[f"g5_L4_s{s}_q1"]
        r2 = grav_res[f"g5_L4_s{s}_q2"]
        l4_12_per_seed.append({
            "seed": s,
            "split": "original" if s < 6 else "heldout",
            "pi_q0": r0["pi_tot"],
            "pi_q1": r1["pi_tot"],
            "pi_q1_2CSc": r1["pi_2CSc"],
            "pi_q1_1Di": r1["pi_1Di"],
            "pi_q2": r2["pi_tot"],
            "pi_q2_2CSc": r2["pi_2CSc"],
            "pi_q2_1Di": r2["pi_1Di"],
            "paired_shear_corr_res": float(r2["pi_tot"] - 4.0 * r1["pi_tot"] + 1.5 * r0["pi_tot"]),
            "herm_max_err": float(max(r0["herm_err"], r1["herm_err"], r2["herm_err"])),
        })
    p0_12_m, p0_12_se = _mean_se([r["pi_q0"] for r in l4_12_per_seed])
    p1_12_m, p1_12_se = _mean_se([r["pi_q1"] for r in l4_12_per_seed])
    p2_12_m, p2_12_se = _mean_se([r["pi_q2"] for r in l4_12_per_seed])
    pres_12_m, pres_12_se = _mean_se([r["paired_shear_corr_res"] for r in l4_12_per_seed])
    q1_l4 = 2.0 * math.pi / BASE_L5

    # Elongated L0=8.0, Lperp=4.0, N=384 low-(q ell) 5D TT gravity (q0, q1, q2, q3)
    l8_per_seed = []
    q1_l8 = 2.0 * math.pi / L_elong[0]
    for s in range(6):
        rs = [grav_res[f"g5_L8_s{s}_q{qm}"] for qm in range(4)]
        # Shear-corrected q^2 + c4 q^4 fit using q1 and q2:
        #   y1 = pi(q1) - 0.5*pi(0) = a*q1^2 + c4*q1^4, y2 = pi(q2) - 0.5*pi(0) = 4*a*q1^2 + 16*c4*q1^4
        #   => a = (16 y1 - y2) / (12 q1^2) => M5^3_IR = 4 a.
        y1 = rs[1]["pi_tot"] - 0.5 * rs[0]["pi_tot"]
        y2 = rs[2]["pi_tot"] - 0.5 * rs[0]["pi_tot"]
        y3 = rs[3]["pi_tot"] - 0.5 * rs[0]["pi_tot"]
        a_ir = (16.0 * y1 - y2) / (12.0 * (q1_l8**2))
        c4_ir = (y2 - 4.0 * y1) / (12.0 * (q1_l8**4))
        l8_per_seed.append({
            "seed": s,
            "pi_q0": rs[0]["pi_tot"],
            "pi_q1": rs[1]["pi_tot"],
            "pi_q1_2CSc": rs[1]["pi_2CSc"],
            "pi_q1_1Di": rs[1]["pi_1Di"],
            "pi_q2": rs[2]["pi_tot"],
            "pi_q2_2CSc": rs[2]["pi_2CSc"],
            "pi_q2_1Di": rs[2]["pi_1Di"],
            "pi_q3": rs[3]["pi_tot"],
            "M53_q1_raw": float(4.0 * rs[1]["pi_tot"] / (q1_l8**2)),
            "M53_IR_q2_c4_fit": float(4.0 * a_ir),
            "c4_higher_deriv": float(c4_ir),
            "shear_corr_y1": float(y1),
            "shear_corr_y2": float(y2),
            "shear_corr_y3": float(y3),
            "herm_max_err": float(max(r["herm_err"] for r in rs)),
        })
    p0_8_m, p0_8_se = _mean_se([r["pi_q0"] for r in l8_per_seed])
    p1_8_m, p1_8_se = _mean_se([r["pi_q1"] for r in l8_per_seed])
    p2_8_m, p2_8_se = _mean_se([r["pi_q2"] for r in l8_per_seed])
    p3_8_m, p3_8_se = _mean_se([r["pi_q3"] for r in l8_per_seed])
    m5_ir_m, m5_ir_se = _mean_se([r["M53_IR_q2_c4_fit"] for r in l8_per_seed])
    c4_ir_m, c4_ir_se = _mean_se([r["c4_higher_deriv"] for r in l8_per_seed])
    ratio_l8_raw = float(p2_8_m / p1_8_m)
    ratio_l8_sc = float((p2_8_m - 0.5 * p0_8_m) / (p1_8_m - 0.5 * p0_8_m))
    ratio_l4_raw = float(p2_12_m / p1_12_m)
    ratio_l4_sc = float((p2_12_m - 0.5 * p0_12_m) / (p1_12_m - 0.5 * p0_12_m))

    # Leave-one-out jackknife SE of the ratio-of-means shear-corrected dispersion ratio (closing R1 Medium 4)
    def _ratio_jk_se(p0_l: list[float], p1_l: list[float], p2_l: list[float]) -> float:
        m_n = len(p0_l)
        jk = []
        for idx_k in range(m_n):
            m0 = sum(v for i, v in enumerate(p0_l) if i != idx_k) / (m_n - 1)
            m1 = sum(v for i, v in enumerate(p1_l) if i != idx_k) / (m_n - 1)
            m2 = sum(v for i, v in enumerate(p2_l) if i != idx_k) / (m_n - 1)
            jk.append((m2 - 0.5 * m0) / (m1 - 0.5 * m0))
        jk_m = sum(jk) / m_n
        return float(math.sqrt(((m_n - 1) / m_n) * sum((v - jk_m) ** 2 for v in jk)))

    ratio_l4_sc_se = _ratio_jk_se(
        [r["pi_q0"] for r in l4_12_per_seed],
        [r["pi_q1"] for r in l4_12_per_seed],
        [r["pi_q2"] for r in l4_12_per_seed],
    )
    ratio_l8_sc_se = _ratio_jk_se(
        [r["pi_q0"] for r in l8_per_seed],
        [r["pi_q1"] for r in l8_per_seed],
        [r["pi_q2"] for r in l8_per_seed],
    )

    exp_b4 = {
        "r2_h1_m1_exactness": r2_h1_m1,
        "r2_h2_crystal_corrected": r2_h2_crystal,
        "benchmark_3d_matched_geodesic": {
            "realspace_7cubed_vs_fourier_scalar_err": float(abs(pb7_r - pb7_f)),
            "realspace_7cubed_vs_fourier_spinor_err": float(abs(pf7_r - pf7_f)),
            "matched_geodesic_M16": geo3_res[16],
            "matched_geodesic_M24": geo3_res[24],
            "M16_vs_M24_M3_rel_diff_q1": float(abs(geo3_res[24]["q1"]["M3_tot"] - geo3_res[16]["q1"]["M3_tot"]) / geo3_res[24]["q1"]["M3_tot"]),
            "M16_vs_M24_M3_rel_diff_q2": float(abs(geo3_res[24]["q2"]["M3_tot"] - geo3_res[16]["q2"]["M3_tot"]) / geo3_res[24]["q2"]["M3_tot"]),
            "unmatched_spectral_M20_Mp18": spec3_ref,
            "rgg_3d_ladder": rgg3_by_N,
        },
        "five_d_12seed_L4_N192": {
            "q1_ell": float(q1_l4 * BASE_ELL),
            "pi_q0_mean": p0_12_m,
            "pi_q0_se": p0_12_se,
            "pi_q1_mean": p1_12_m,
            "pi_q1_se": p1_12_se,
            "pi_q2_mean": p2_12_m,
            "pi_q2_se": p2_12_se,
            "M53_q1_mean": float(4.0 * p1_12_m / (q1_l4**2)),
            "M53_q1_se": float(4.0 * p1_12_se / (q1_l4**2)),
            "pi_q2_over_pi_q1_raw": ratio_l4_raw,
            "pi_q2_over_pi_q1_shear_corr": ratio_l4_sc,
            "pi_q2_over_pi_q1_shear_corr_se": ratio_l4_sc_se,
            "paired_shear_corr_res_mean": pres_12_m,
            "paired_shear_corr_res_se": pres_12_se,
            "all_12_positive_q1_q2": bool(all(r["pi_q1"] > 0.0 and r["pi_q2"] > 0.0 for r in l4_12_per_seed)),
            "herm_max_err": float(max(r["herm_max_err"] for r in l4_12_per_seed)),
            "per_seed": l4_12_per_seed,
        },
        "five_d_low_q_elongated_L8_N384": {
            "L_vec": list(L_elong),
            "N": N_elong,
            "q1_ell": float(q1_l8 * BASE_ELL),
            "q2_ell": float(2.0 * q1_l8 * BASE_ELL),
            "q3_ell": float(3.0 * q1_l8 * BASE_ELL),
            "pi_q0_mean": p0_8_m,
            "pi_q0_se": p0_8_se,
            "pi_q1_mean": p1_8_m,
            "pi_q1_se": p1_8_se,
            "pi_q2_mean": p2_8_m,
            "pi_q2_se": p2_8_se,
            "pi_q3_mean": p3_8_m,
            "pi_q3_se": p3_8_se,
            "M53_q1_raw_mean": float(4.0 * p1_8_m / (q1_l8**2)),
            "M53_q1_raw_se": float(4.0 * p1_8_se / (q1_l8**2)),
            "M53_IR_q2_c4_fit_mean": m5_ir_m,
            "M53_IR_q2_c4_fit_se": m5_ir_se,
            "c4_higher_deriv_mean": c4_ir_m,
            "c4_higher_deriv_se": c4_ir_se,
            "pi_q2_over_pi_q1_raw": ratio_l8_raw,
            "pi_q2_over_pi_q1_shear_corr": ratio_l8_sc,
            "pi_q2_over_pi_q1_shear_corr_se": ratio_l8_sc_se,
            "all_6_positive_q1_q2_q3": bool(all(r["pi_q1"] > 0.0 and r["pi_q2"] > 0.0 and r["pi_q3"] > 0.0 for r in l8_per_seed)),
            "herm_max_err": float(max(r["herm_err"] for r in [grav_res[f"g5_L8_s{s}_q{qm}"] for s in range(6) for qm in range(4)])),
            "per_seed": l8_per_seed,
        },
    }

    # ------------------------------------------------------------------
    # ANALYZE B5: Low-Mode Dirac Kinetic Refinement (N = 192 -> 3072)
    # ------------------------------------------------------------------
    A_cont_q1 = float((math.pi / 2.0) * math.exp(-0.5 * (BASE_ELL * math.pi / 2.0) ** 2))
    dirac_ladder = []
    res_means = []
    for Nd in dirac_N_list:
        sub = sorted([r for r in dirac_res if r["N"] == Nd], key=lambda x: x["seed"])
        n0_m, n0_se = _mean_se([r["norm_D_S0_over_2"] for r in sub])
        a_m, a_se = _mean_se([r["A_fit"] for r in sub])
        r1_m, r1_se = _mean_se([r["resid_D_S1_over_2"] for r in sub])
        res_means.append(r1_m)
        entry: dict[str, Any] = {
            "N": Nd,
            "norm_D_S0_over_2_mean": n0_m,
            "norm_D_S0_over_2_se": n0_se,
            "A_fit_mean": a_m,
            "A_fit_se": a_se,
            "A_rel_err_vs_cont": float(abs(a_m - A_cont_q1) / A_cont_q1),
            "resid_D_S1_over_2_mean": r1_m,
            "resid_D_S1_over_2_se": r1_se,
            "per_seed": sub,
        }
        if Nd == BASE_N:
            entry["max_dense_vs_separable_err"] = float(max(r["dense_check_err"] for r in sub))
        dirac_ladder.append(entry)
    dirac_decay_exp = float(-np.polyfit(np.log(np.array(dirac_N_list, dtype=np.float64)), np.log(np.array(res_means)), 1)[0])
    exp_b5 = {
        "A_cont_analytic": A_cont_q1,
        "ladder": dirac_ladder,
        "dense_check_max_err_N192": dirac_ladder[0]["max_dense_vs_separable_err"],
        "resid_decay_N_exponent": dirac_decay_exp,
        "monotone_decreasing_resid": bool(all(res_means[i] > res_means[i + 1] for i in range(len(res_means) - 1))),
    }

    return {
        "n_workers_used": n_workers,
        "B1_physical_grains_fixed_density_cw": exp_b1,
        "B2_fixed_volume_discretization_cw": exp_b2,
        "B3_finite_graph_zem_wall_profile": exp_b3,
        "B4_gravity_matched_geodesic_and_low_q": exp_b4,
        "B5_dirac_low_mode_refinement": exp_b5,
        "runtime_s": round(time.perf_counter() - t0, 3),
    }


# ==============================================================================
# MODULE P50BC: EVIDENCE INTEGRITY VALIDATION + UNIFORM 6-GATE VERDICT MATRIX
# ==============================================================================
EXPECTED_P50BA_KEYS = frozenset({
    "S1_fixed_volume_density_limit_and_uv_matching",
    "S2_counterterm_linearity_invV_shift_and_minimum",
    "S3_exact_geodesic_Ja1_and_crystal_commutator",
    "S4_geodesic_vs_spectral_vertex_identity",
    "S5_perturbative_1loop_zem_wall_positivity",
    "S6_continuum_gaussian_dirac_dispersion_symbol",
})


def _num_ok(x: Any) -> bool:
    return isinstance(x, (int, float)) and not isinstance(x, bool) and math.isfinite(float(x))


def _eq_num(a: Any, b: Any, tol: float = 1e-8) -> bool:
    if not (_num_ok(a) and _num_ok(b)):
        return False
    fa, fb = float(a), float(b)
    return abs(fa - fb) <= tol * max(1.0, abs(fa), abs(fb))


def validate_evidence_integrity(p50ba: dict[str, Any], p50bb: dict[str, Any]) -> dict[str, Any]:
    """
    Independent raw-evidence integrity validator separating malformed/contradictory
    records from genuine physical gate pass/fail outcomes (closing R2 High 1, 2, 3).
    Invalid evidence ALWAYS fails run_valid and is never credited to a must-fail control.
    """
    checks: dict[str, bool] = {}

    # 1. P50BA exact key set & strict boolean flags (rejects truthy strings & substituted proof keys)
    proofs = p50ba.get("proofs", {})
    s5_p = proofs.get("S5_perturbative_1loop_zem_wall_positivity", {}) if isinstance(proofs, dict) else {}
    checks["P50BA_schema_and_flags"] = bool(
        isinstance(proofs, dict)
        and set(proofs.keys()) == EXPECTED_P50BA_KEYS
        and all(isinstance(v, dict) and v.get("passed") is True for v in proofs.values())
        and p50ba.get("all_passed") is True
        and p50ba.get("passed_count") == 6
        and p50ba.get("total_count") == 6
        and s5_p.get("universal_symbolic_positive") is True
        and s5_p.get("universal_symbolic_strictly_decreasing") is True
    )

    b1 = p50bb.get("B1_physical_grains_fixed_density_cw", {})
    b2 = p50bb.get("B2_fixed_volume_discretization_cw", {})
    b3 = p50bb.get("B3_finite_graph_zem_wall_profile", {})
    b4 = p50bb.get("B4_gravity_matched_geodesic_and_low_q", {})
    b5 = p50bb.get("B5_dirac_low_mode_refinement", {})

    # 2. G1 / Crystal & 5D Hermiticity raw-vs-summary consistency (closing R2 High 1 & High 2)
    crys = b4.get("r2_h2_crystal_corrected", {})
    g12 = b4.get("five_d_12seed_L4_N192", {})
    g8 = b4.get("five_d_low_q_elongated_L8_N384", {})
    ps_l4 = g12.get("per_seed", [])
    ps_l8 = g8.get("per_seed", [])
    crys_ok = False
    if all(_num_ok(crys.get(k)) for k in ("pi_tt_q1_1Di_real3d_x_bloch2d", "pi_tt_q1_1Di_corrected", "pi_tt_q1_1Di_legacy_omitted", "real3d_vs_bloch_hessian_err", "pi_tt_q1_1Di_shift", "real_vs_bloch_commutator_err")):
        re_diff = abs(float(crys["pi_tt_q1_1Di_real3d_x_bloch2d"]) - float(crys["pi_tt_q1_1Di_corrected"]))
        re_shift = float(crys["pi_tt_q1_1Di_corrected"]) - float(crys["pi_tt_q1_1Di_legacy_omitted"])
        crys_ok = bool(
            _eq_num(re_diff, crys["real3d_vs_bloch_hessian_err"], 1e-8)
            and _eq_num(re_shift, crys["pi_tt_q1_1Di_shift"], 1e-8)
            and re_diff < 1e-8
            and re_shift < -0.05  # Exact +h'^2/16 sign lowers fermion Hessian
            and float(crys["pi_tt_q1_1Di_corrected"]) > 0.0
        )
    herm_ok = False
    if len(ps_l4) == 12 and len(ps_l8) == 6 and all(_num_ok(r.get("herm_max_err")) for r in ps_l4) and all(_num_ok(r.get("herm_max_err")) for r in ps_l8):
        h12_re = max(float(r["herm_max_err"]) for r in ps_l4)
        h8_re = max(float(r["herm_max_err"]) for r in ps_l8)
        herm_ok = bool(
            _eq_num(h12_re, g12.get("herm_max_err"), 1e-8)
            and _eq_num(h8_re, g8.get("herm_max_err"), 1e-8)
            and h12_re < 1e-13
            and h8_re < 1e-13
        )
    checks["B4_crystal_and_hermiticity_integrity"] = bool(crys_ok and herm_ok)

    # 3. B1 Held-out per-seed integrity across ALL 5 held-out sizes (closing R2 High 2 rows 3-4)
    ho_all = b1.get("heldout_by_N", {})
    b1_ok = True
    ho_ns_exp = [96, 192, 384, 512, 640]
    re_stds = []
    for N_v in ho_ns_exp:
        rec = ho_all.get(f"N_{N_v}", {})
        ps = rec.get("per_seed", [])
        if len(ps) != 6:
            b1_ok = False
            break
        try:
            dvs_inf = [float(r["frozen_inf_dV_xb"]) for r in ps]
            dvs_192 = [float(r["frozen_N192_dV_xb"]) for r in ps]
            bars_ind = [float(r["indiv_barrier"]) for r in ps]
            eff_bars = [float(r["frozen_inf_eff_barrier"]) for r in ps]
            tw_inf = sum(1 for r in ps if r.get("frozen_inf_has_two_wells") is True)
            tw_192 = sum(1 for r in ps if r.get("frozen_N192_has_two_wells") is True)
        except (KeyError, TypeError, ValueError):
            b1_ok = False
            break
        # Every seed claiming two wells must have positive effective barrier and a valid displaced minimum u_star
        for r in ps:
            if not (isinstance(r.get("frozen_inf_has_two_wells"), bool) and isinstance(r.get("frozen_N192_has_two_wells"), bool)):
                b1_ok = False
            if r.get("frozen_inf_has_two_wells") is True:
                if not (_num_ok(r.get("frozen_inf_eff_barrier")) and float(r["frozen_inf_eff_barrier"]) > 0.0 and _num_ok(r.get("frozen_inf_u_star"))):
                    b1_ok = False
            if r.get("frozen_N192_has_two_wells") is True:
                if not (_num_ok(r.get("frozen_N192_eff_barrier")) and float(r["frozen_N192_eff_barrier"]) > 0.0):
                    b1_ok = False
            if r.get("indiv_certified") is True:
                if not (_num_ok(r.get("indiv_cert_margin")) and float(r["indiv_cert_margin"]) > 0.0 and r.get("indiv_cert_kind") == "floating_point_lipschitz_remainder"):
                    b1_ok = False
        minf, seinf = _mean_se(dvs_inf)
        m192, se192 = _mean_se(dvs_192)
        std_inf = float(np.std(dvs_inf, ddof=1))
        bar_m = float(np.mean(bars_ind))
        re_stds.append(std_inf)
        f_inf = rec.get("frozen_vol_extrap", {})
        f_192 = rec.get("frozen_N192", {})
        if not (
            _eq_num(minf, f_inf.get("mean_dV_xb"), 1e-8)
            and _eq_num(seinf, f_inf.get("se_dV_xb"), 1e-8)
            and _eq_num(std_inf, f_inf.get("std_dV_xb"), 1e-8)
            and _eq_num(float(np.mean(eff_bars)), f_inf.get("mean_eff_barrier"), 1e-8)
            and tw_inf == f_inf.get("two_well_count")
            and _eq_num(m192, f_192.get("mean_dV_xb"), 1e-8)
            and _eq_num(se192, f_192.get("se_dV_xb"), 1e-8)
            and tw_192 == f_192.get("two_well_count")
            and _eq_num(bar_m, rec.get("indiv_barrier_mean"), 1e-8)
        ):
            b1_ok = False
    if b1_ok and len(re_stds) == 5:
        re_sc_exp = float(-np.polyfit(np.log(np.array(ho_ns_exp, dtype=np.float64)), np.log(np.maximum(np.array(re_stds), 1e-30)), 1)[0])
        if not _eq_num(re_sc_exp, b1.get("heldout_scatter_N_decay_exponent"), 1e-7):
            b1_ok = False
    checks["B1_heldout_and_scatter_integrity"] = bool(b1_ok)

    # 4. B2 ALL 4 preparations raw-evidence integrity (closing R2 High 2 row 5, High 3, Medium 3)
    yB_star_exp = math.sqrt((2.0 / (BASE_ELL**2) + BASE_M0**2) / ((BASE_RW**2) / (BASE_ELL**2) + BASE_M0**2))
    rW_star_exp = BASE_ELL * math.sqrt(0.25 * (2.0 / (BASE_ELL**2) + BASE_M0**2) - BASE_M0**2)
    b2_specs = [
        ("Control_Unmatched_Original", BASE_YB, BASE_RW, False),
        ("Cand_UVMatched_yB", yB_star_exp, BASE_RW, False),
        ("Cand_UVMatched_rW", BASE_YB, rW_star_exp, False),
        ("Cand_DiagSubtracted", BASE_YB, BASE_RW, True),
    ]
    preps = b2.get("preparations", {})
    b2_ok = True
    for pname, exp_yB, exp_rW, exp_sub in b2_specs:
        pr = preps.get(pname, {})
        lad = pr.get("ladder", [])
        orig6 = pr.get("orig6_per_seed", [])
        if len(lad) != 6 or len(orig6) != 6:
            b2_ok = False
            break
        if not (_eq_num(pr.get("yB"), exp_yB, 1e-9) and _eq_num(pr.get("r_W"), exp_rW, 1e-9) and pr.get("subtract_uv_diag") is exp_sub and pr.get("cert_kind") == "floating_point_lipschitz_remainder"):
            b2_ok = False
            break
        rhos_r, u3s_r = [], []
        lad_cert_re = True
        for row in lad:
            ps = row.get("per_seed", [])
            if len(ps) != 4 or not _num_ok(row.get("rho")):
                b2_ok = False
                break
            if not all(_num_ok(s.get("u3")) and _num_ok(s.get("c4")) and _num_ok(s.get("cert_margin")) and isinstance(s.get("cw_certified"), bool) and s.get("cert_kind") == "floating_point_lipschitz_remainder" for s in ps):
                b2_ok = False
                break
            for s in ps:
                if s["cw_certified"] is True and not (float(s["cert_margin"]) > 0.0 and float(s["c4"]) > 0.0):
                    b2_ok = False
                if s["cw_certified"] is not True:
                    lad_cert_re = False
            um = float(np.mean([float(s["u3"]) for s in ps]))
            if not _eq_num(um, row.get("u3_mean"), 1e-8):
                b2_ok = False
                break
            rhos_r.append(float(row["rho"]))
            u3s_r.append(um)
        if not b2_ok:
            break
        sl192 = float(np.polyfit(np.array(rhos_r[1:]), np.array(u3s_r[1:]), 1)[0])
        sl288 = float(np.polyfit(np.array(rhos_r[2:]), np.array(u3s_r[2:]), 1)[0])
        drift = float(abs(u3s_r[-1] - u3s_r[1]) / max(abs(u3s_r[1]), 1e-30))
        if not (
            _eq_num(sl192, pr.get("u3_slope_vs_rho_N192_640"), 1e-7)
            and _eq_num(sl288, pr.get("u3_slope_vs_rho_N288_640"), 1e-7)
            and _eq_num(drift, pr.get("u3_rel_change_N192_to_640"), 1e-7)
            and lad_cert_re is pr.get("ladder_all_certified")
        ):
            b2_ok = False
            break
        orig_cnt = 0
        for s in orig6:
            if not (isinstance(s.get("cw_certified"), bool) and _num_ok(s.get("cert_margin")) and _num_ok(s.get("c4")) and s.get("cert_kind") == "floating_point_lipschitz_remainder"):
                b2_ok = False
                break
            if s["cw_certified"] is True:
                if not (float(s["cert_margin"]) > 0.0 and float(s["c4"]) > 0.0):
                    b2_ok = False
                    break
                orig_cnt += 1
        if orig_cnt != pr.get("orig6_certified_count"):
            b2_ok = False
            break
    rw_zem = b2.get("cand_rW_star_6seed_Z_EM_u0", {})
    rw_t = rw_zem.get("per_seed_Z_tot", [])
    rw_d = rw_zem.get("per_seed_Z_1Di", [])
    if not (
        len(rw_t) == 6
        and len(rw_d) == 6
        and all(_num_ok(x) for x in rw_t)
        and all(_num_ok(x) for x in rw_d)
        and _eq_num(float(np.mean(rw_t)), rw_zem.get("Z_tot_mean"), 1e-8)
        and _eq_num(float(np.mean(rw_d)), rw_zem.get("Z_1Di_mean"), 1e-8)
        and (all(float(x) > 0.0 for x in rw_t) and all(float(x) > 0.0 for x in rw_d)) is rw_zem.get("all_6_seeds_positive")
    ):
        b2_ok = False
    checks["B2_all_preps_and_certs_integrity"] = bool(b2_ok)

    # 5. B4 3D RGG & 5D L4/L8 raw-evidence integrity (closing R2 High 2 rows 6-7)
    b3d = b4.get("benchmark_3d_matched_geodesic", {})
    g24 = b3d.get("matched_geodesic_M24", {})
    sp20 = b3d.get("unmatched_spectral_M20_Mp18", {})
    b4_ok = True
    for n_key in ("N_256", "N_512"):
        rn = b3d.get("rgg_3d_ladder", {}).get(n_key, {})
        ps3 = rn.get("per_seed", [])
        if len(ps3) != 6:
            b4_ok = False
            break
        for qk in ("q1", "q2"):
            try:
                m3_l = [float(r["modes"][qk]["M3_tot"]) for r in ps3]
                pb_l = [float(r["modes"][qk]["pi_1CSc"]) for r in ps3]
                pf_l = [float(r["modes"][qk]["pi_1Di"]) for r in ps3]
                pt_l = [float(r["modes"][qk]["pi_tot"]) for r in ps3]
            except (KeyError, TypeError, ValueError):
                b4_ok = False
                break
            if not all(_eq_num(pb_l[i] + pf_l[i], pt_l[i], 1e-8) for i in range(6)):
                b4_ok = False
                break
            m3_m, _ = _mean_se(m3_l)
            pb_m, _ = _mean_se(pb_l)
            rg = float(g24[qk]["M3_tot"])
            rs = float(sp20[qk]["M3_tot"])
            rgb = float(g24[qk]["pi_1CSc"])
            rsb = float(sp20[qk]["pi_1CSc"])
            qrec = rn.get(qk, {})
            if not (
                _eq_num(m3_m, qrec.get("M3_tot_mean"), 1e-8)
                and _eq_num(pb_m, qrec.get("pi_1CSc_mean"), 1e-8)
                and _eq_num(abs(m3_m - rg) / rg, qrec.get("rel_err_vs_geodesic_M24"), 1e-7)
                and _eq_num(abs(m3_m - rs) / rs, qrec.get("rel_err_vs_spectral_M20"), 1e-7)
                and _eq_num(abs(pb_m - rgb) / rgb, qrec.get("scalar_rel_err_vs_geodesic_M24"), 1e-7)
                and _eq_num(abs(pb_m - rsb) / rsb, qrec.get("scalar_rel_err_vs_spectral_M20"), 1e-7)
            ):
                b4_ok = False
                break
    # Verify L8 per-seed IR fit directly from raw pi_q0, pi_q1, pi_q2
    q1_l8 = 2.0 * math.pi / 8.0
    if len(ps_l4) == 12 and len(ps_l8) == 6:
        try:
            m5_re_l = []
            for r in ps_l8:
                y1_re = float(r["pi_q1"]) - 0.5 * float(r["pi_q0"])
                y2_re = float(r["pi_q2"]) - 0.5 * float(r["pi_q0"])
                m5_re = 4.0 * (16.0 * y1_re - y2_re) / (12.0 * (q1_l8**2))
                if not (_eq_num(y1_re, r.get("shear_corr_y1"), 1e-8) and _eq_num(y2_re, r.get("shear_corr_y2"), 1e-8) and _eq_num(m5_re, r.get("M53_IR_q2_c4_fit"), 1e-8)):
                    b4_ok = False
                m5_re_l.append(m5_re)
            m5_m, m5_se = _mean_se(m5_re_l)
            if not (_eq_num(m5_m, g8.get("M53_IR_q2_c4_fit_mean"), 1e-8) and _eq_num(m5_se, g8.get("M53_IR_q2_c4_fit_se"), 1e-8)):
                b4_ok = False
            p0_12, p1_12, p2_12 = [float(r["pi_q0"]) for r in ps_l4], [float(r["pi_q1"]) for r in ps_l4], [float(r["pi_q2"]) for r in ps_l4]
            p0_8, p1_8, p2_8 = [float(r["pi_q0"]) for r in ps_l8], [float(r["pi_q1"]) for r in ps_l8], [float(r["pi_q2"]) for r in ps_l8]
            r4_sc = (float(np.mean(p2_12)) - 0.5 * float(np.mean(p0_12))) / (float(np.mean(p1_12)) - 0.5 * float(np.mean(p0_12)))
            r8_sc = (float(np.mean(p2_8)) - 0.5 * float(np.mean(p0_8))) / (float(np.mean(p1_8)) - 0.5 * float(np.mean(p0_8)))
            if not (_eq_num(r4_sc, g12.get("pi_q2_over_pi_q1_shear_corr"), 1e-7) and _eq_num(r8_sc, g8.get("pi_q2_over_pi_q1_shear_corr"), 1e-7)):
                b4_ok = False
        except (KeyError, TypeError, ValueError, ZeroDivisionError):
            b4_ok = False
    else:
        b4_ok = False
    checks["B4_3d_and_5d_gravity_integrity"] = bool(b4_ok)

    # 6. B5 Dirac raw-evidence integrity (closing R2 High 2 rows 8-9)
    b5_lad = b5.get("ladder", [])
    b5_ok = False
    exp_dirac_N = [192, 384, 768, 1536, 3072]
    if len(b5_lad) == 5:
        b5_ok = True
        rm_re = []
        for idx_n, (row, exp_N) in enumerate(zip(b5_lad, exp_dirac_N)):
            ps = row.get("per_seed", [])
            if row.get("N") != exp_N or len(ps) != 6:
                b5_ok = False
                break
            if not all(s.get("N") == exp_N and _num_ok(s.get("resid_D_S1_over_2")) and _num_ok(s.get("A_fit")) for s in ps):
                b5_ok = False
                break
            rm_v = float(np.mean([float(s["resid_D_S1_over_2"]) for s in ps]))
            am_v = float(np.mean([float(s["A_fit"]) for s in ps]))
            if not (_eq_num(rm_v, row.get("resid_D_S1_over_2_mean"), 1e-8) and _eq_num(am_v, row.get("A_fit_mean"), 1e-8)):
                b5_ok = False
                break
            if idx_n == 0:
                if not all(_num_ok(s.get("dense_check_err")) for s in ps):
                    b5_ok = False
                    break
                dc_max = max(float(s["dense_check_err"]) for s in ps)
                if not (_eq_num(dc_max, b5.get("dense_check_max_err_N192"), 1e-9) and _eq_num(dc_max, row.get("max_dense_vs_separable_err"), 1e-9)):
                    b5_ok = False
                    break
            rm_re.append(rm_v)
        if b5_ok:
            d_exp_re = float(-np.polyfit(np.log(np.array(exp_dirac_N, dtype=np.float64)), np.log(np.maximum(np.array(rm_re), 1e-30)), 1)[0])
            if not _eq_num(d_exp_re, b5.get("resid_decay_N_exponent"), 1e-7):
                b5_ok = False
    checks["B5_dirac_ladder_and_dense_integrity"] = bool(b5_ok)

    # 7. B3 Z_EM & Hosotani full raw-evidence integrity (closing R2 High 2 rows 10-11 & q2 counterexample)
    b3_ok = True
    b3_box_specs = [
        ("L4_N192_q1ell_0p9425", [1]),
        ("L8_shortL1_N384_hosotani_diag", [1, 2, 3]),
        ("L66_wideL1_N432_multi_q", [1, 2]),
        ("L48_wideL1_N384_multi_q", [1, 2]),
    ]
    pi0_u04_re: dict[str, float] = {}
    for bkey, q_list in b3_box_specs:
        box = b3.get(bkey, {})
        wp = box.get("wall_profile", [])
        L_box = box.get("L_vec", [])
        if len(wp) != 5 or len(L_box) != 5:
            b3_ok = False
            break
        q1_b = 2.0 * math.pi / float(L_box[0])
        sub_q0_means, raw_q1_means = [], []
        for row in wp:
            p0_ps = row.get("per_seed_pi_q0", [])
            if len(p0_ps) != 6 or not all(_num_ok(x) for x in p0_ps):
                b3_ok = False
                break
            p0_m = float(np.mean([float(x) for x in p0_ps]))
            if not _eq_num(p0_m, row.get("pi_q0_mean"), 1e-8):
                b3_ok = False
                break
            by_q = row.get("by_q", {})
            for qm in q_list:
                qrec = by_q.get(f"q{qm}", {})
                pr = qrec.get("per_seed_Z_raw", [])
                ps = qrec.get("per_seed_Z_sub", [])
                if len(pr) != 6 or len(ps) != 6 or not (all(_num_ok(x) for x in pr) and all(_num_ok(x) for x in ps)):
                    b3_ok = False
                    break
                q_em = qm * q1_b
                # Exact algebraic identity: Z_sub = Z_raw - pi_q0 / q_em^2
                if not all(_eq_num(float(pr[i]) - float(p0_ps[i]) / (q_em * q_em), float(ps[i]), 1e-7) for i in range(6)):
                    b3_ok = False
                    break
                if not (_eq_num(float(np.mean(pr)), qrec.get("Z_raw_mean"), 1e-8) and _eq_num(float(np.mean(ps)), qrec.get("Z_sub_mean"), 1e-8)):
                    b3_ok = False
                    break
            if not b3_ok:
                break
            raw_q1_means.append(float(np.mean(by_q["q1"]["per_seed_Z_raw"])))
            if 1 in q_list and 2 in q_list:
                z1_s = by_q["q1"]["per_seed_Z_sub"]
                z2_s = by_q["q2"]["per_seed_Z_sub"]
                z0_s = row.get("per_seed_Z_sub_q0_2pt", [])
                if len(z0_s) != 6 or not all(_eq_num((4.0 * float(z1_s[i]) - float(z2_s[i])) / 3.0, float(z0_s[i]), 1e-7) for i in range(6)):
                    b3_ok = False
                    break
                z0_m = float(np.mean([float(x) for x in z0_s]))
                if not _eq_num(z0_m, row.get("Z_sub_q0_extrap_2pt_mean"), 1e-8):
                    b3_ok = False
                    break
                sub_q0_means.append(z0_m)
        if not b3_ok:
            break
        pi0_u04_re[bkey] = float(np.mean([float(x) for x in wp[-1]["per_seed_pi_q0"]]))
        if not _eq_num(pi0_u04_re[bkey], box.get("pi_q0_at_u0p4_mean"), 1e-8):
            b3_ok = False
            break
        if abs(raw_q1_means[0]) < 1e-15 or not _eq_num(raw_q1_means[-1] / raw_q1_means[0], box.get("raw_q1_ratio_at_u0p4"), 1e-7):
            b3_ok = False
            break
        if sub_q0_means:
            if abs(sub_q0_means[0]) < 1e-15 or not _eq_num(sub_q0_means[-1] / sub_q0_means[0], box.get("q0_sub_ratio_at_u0p4"), 1e-7):
                b3_ok = False
                break
    if b3_ok:
        supp46 = abs(pi0_u04_re["L8_shortL1_N384_hosotani_diag"]) / max(abs(pi0_u04_re["L66_wideL1_N432_multi_q"]), 1e-15)
        supp48 = abs(pi0_u04_re["L8_shortL1_N384_hosotani_diag"]) / max(abs(pi0_u04_re["L48_wideL1_N384_multi_q"]), 1e-15)
        if not (_eq_num(supp46, b3.get("hosotani_L1_suppression_4_to_6"), 1e-7) and _eq_num(supp48, b3.get("hosotani_L1_suppression_4_to_8"), 1e-7)):
            b3_ok = False
    checks["B3_zem_q2_and_hosotani_integrity"] = bool(b3_ok)

    return {"all_valid": bool(all(checks.values())), "checks": checks}


def derive_p50bc_matrix(p50ba: dict[str, Any], p50bb: dict[str, Any]) -> dict[str, Any]:
    integrity = validate_evidence_integrity(p50ba, p50bb)
    ev_valid = bool(integrity["all_valid"])

    b1 = p50bb["B1_physical_grains_fixed_density_cw"]
    b2 = p50bb["B2_fixed_volume_discretization_cw"]
    b3 = p50bb["B3_finite_graph_zem_wall_profile"]
    b4 = p50bb["B4_gravity_matched_geodesic_and_low_q"]
    b5 = p50bb["B5_dirac_low_mode_refinement"]

    # G1: Exact geodesic Ja1/20-pt-GL closure (R2 H1), 5-axis diagonal symmetry (R2 M1),
    #     genuine 3D real-space x 2D Bloch crystal commutator verification (R1/R2 High 1-2), & Hermiticity
    h1m1 = b4["r2_h1_m1_exactness"]
    crys = b4["r2_h2_crystal_corrected"]
    g12 = b4["five_d_12seed_L4_N192"]
    g8 = b4["five_d_low_q_elongated_L8_N384"]
    crys_re_diff = abs(float(crys["pi_tt_q1_1Di_real3d_x_bloch2d"]) - float(crys["pi_tt_q1_1Di_corrected"]))
    crys_re_shift = float(crys["pi_tt_q1_1Di_corrected"]) - float(crys["pi_tt_q1_1Di_legacy_omitted"])
    g1_exact = bool(
        h1m1["r2_h1_link_3_7_err_eps1e2"] < 1e-5
        and abs(h1m1["r2_h1_link_3_7_cubic_ratio"] - 8.0) < 0.05
        and abs(h1m1["all_36672_links_cubic_ratio"] - 8.0) < 0.1
        and h1m1["r2_m1_5axis_diag_perm_err"] < 1e-14
        and h1m1["r2_m1_5axis_eig_perm_err"] < 1e-13
        and h1m1["shared_flat_operator_max_diff"] < 1e-14
        and crys["real_vs_bloch_commutator_err"] < 1e-12
        and crys_re_diff < 1e-8
        and crys_re_shift < -0.05
        and float(crys["pi_tt_q1_1Di_corrected"]) > 0.0
        and max(float(r["herm_max_err"]) for r in g12["per_seed"]) < 1e-13
        and max(float(r["herm_max_err"]) for r in g8["per_seed"]) < 1e-13
    )

    # G2: Physical grains fixed-density frozen universal (c2, c4) — SYMMETRIC criterion applied identically to
    #     candidate (vol_extrap) and control (frozen_N192): |mean dV(N=640)| < 0.75 * indiv_barrier AND >= 4/6 two-well,
    #     plus scatter shrinkage & training anchor for the candidate (closing R2 Medium 1; finite-box residual +3.47 SE disclosed)
    ho640 = b1["heldout_by_N"]["N_640"]
    ho96 = b1["heldout_by_N"]["N_96"]
    ps640 = ho640["per_seed"]
    ps96 = ho96["per_seed"]
    ho640_inf_m, _ = _mean_se([float(r["frozen_inf_dV_xb"]) for r in ps640])
    ho640_192_m, _ = _mean_se([float(r["frozen_N192_dV_xb"]) for r in ps640])
    ho640_std = float(np.std([float(r["frozen_inf_dV_xb"]) for r in ps640], ddof=1))
    ho96_std = float(np.std([float(r["frozen_inf_dV_xb"]) for r in ps96], ddof=1))
    ho640_2w_inf = sum(1 for r in ps640 if r["frozen_inf_has_two_wells"] is True)
    ho640_2w_192 = sum(1 for r in ps640 if r["frozen_N192_has_two_wells"] is True)
    ho640_bar = float(np.mean([float(r["indiv_barrier"]) for r in ps640]))

    def _g2_symmetric_bias_and_wells(mean_dv: float, two_well_cnt: int) -> bool:
        return bool(abs(mean_dv) < 0.75 * ho640_bar and two_well_cnt >= 4)

    g2_phys_extrap = bool(
        b1["training_N192_pair"]["c4_diff_vs_probe50_v2"] < 1e-6
        and _g2_symmetric_bias_and_wells(ho640_inf_m, ho640_2w_inf)
        and abs(ho640_inf_m) < abs(ho640_192_m)
        and ho640_std < ho96_std
        and b1["heldout_scatter_N_decay_exponent"] > 0.20
    )
    g2_ctrl_naive192 = _g2_symmetric_bias_and_wells(ho640_192_m, ho640_2w_192)

    # G3: Fixed-volume discretization refinement over tested finite ladder (a/ell >= 1.83, N=192..640)
    #     Pure physical discriminator (integrity is gated separately by validate_evidence_integrity)
    u3_an = float(b2["analytic_unmatched_u3_slope_per_rho"])
    p_orig = b2["preparations"]["Control_Unmatched_Original"]
    p_yb = b2["preparations"]["Cand_UVMatched_yB"]
    p_rw = b2["preparations"]["Cand_UVMatched_rW"]
    p_sub = b2["preparations"]["Cand_DiagSubtracted"]

    def _g3_eval_prep(pr: dict[str, Any], require_certs: bool) -> bool:
        lad = pr["ladder"]
        rhos_r = [float(row["rho"]) for row in lad]
        u3s_r = [float(np.mean([float(s["u3"]) for s in row["per_seed"]])) for row in lad]
        sl192 = float(np.polyfit(np.array(rhos_r[1:]), np.array(u3s_r[1:]), 1)[0])
        sl288 = float(np.polyfit(np.array(rhos_r[2:]), np.array(u3s_r[2:]), 1)[0])
        drift = float(abs(u3s_r[-1] - u3s_r[1]) / max(abs(u3s_r[1]), 1e-30))
        bounded = bool(abs(sl192) < 0.25 * u3_an and abs(sl288) < 0.25 * u3_an and drift < 0.025)
        if not require_certs:
            return bounded
        orig_ok = all(s["cw_certified"] is True and float(s["cert_margin"]) > 0.0 and float(s["c4"]) > 0.0 for s in pr["orig6_per_seed"])
        lad_ok = all(s["cw_certified"] is True and float(s["cert_margin"]) > 0.0 and float(s["c4"]) > 0.0 for row in lad for s in row["per_seed"])
        return bool(bounded and orig_ok and lad_ok)

    rw_zem = b2["cand_rW_star_6seed_Z_EM_u0"]
    rw_zem_ok = bool(all(float(z) > 0.0 for z in rw_zem["per_seed_Z_tot"]) and all(float(z) > 0.0 for z in rw_zem["per_seed_Z_1Di"]))
    g3_ctrl_unmatched = _g3_eval_prep(p_orig, require_certs=False) if integrity["checks"]["B2_all_preps_and_certs_integrity"] else False
    g3_yb = _g3_eval_prep(p_yb, require_certs=True) if integrity["checks"]["B2_all_preps_and_certs_integrity"] else False
    g3_rw = bool(_g3_eval_prep(p_rw, require_certs=True) and rw_zem_ok) if integrity["checks"]["B2_all_preps_and_certs_integrity"] else False
    g3_sub = _g3_eval_prep(p_sub, require_certs=True) if integrity["checks"]["B2_all_preps_and_certs_integrity"] else False

    # G4: Matched geodesic 3D scalar+spinor convergence + 12-seed 5D + low-(q ell) elongated 5D IR gravity
    b3d = b4["benchmark_3d_matched_geodesic"]
    r256, r512 = b3d["rgg_3d_ladder"]["N_256"], b3d["rgg_3d_ladder"]["N_512"]
    g4_grav = False
    g4_ctrl_spectral = False
    if integrity["checks"]["B4_3d_and_5d_gravity_integrity"]:
        g24_q2 = b3d["matched_geodesic_M24"]["q2"]
        sp20_q2 = b3d["unmatched_spectral_M20_Mp18"]["q2"]
        m3_256 = float(np.mean([float(r["modes"]["q2"]["M3_tot"]) for r in r256["per_seed"]]))
        m3_512 = float(np.mean([float(r["modes"]["q2"]["M3_tot"]) for r in r512["per_seed"]]))
        sc_512 = float(np.mean([float(r["modes"]["q2"]["pi_1CSc"]) for r in r512["per_seed"]]))
        err_g256 = abs(m3_256 - float(g24_q2["M3_tot"])) / float(g24_q2["M3_tot"])
        err_g512 = abs(m3_512 - float(g24_q2["M3_tot"])) / float(g24_q2["M3_tot"])
        err_sg512 = abs(sc_512 - float(g24_q2["pi_1CSc"])) / float(g24_q2["pi_1CSc"])
        err_sp512 = abs(m3_512 - float(sp20_q2["M3_tot"])) / float(sp20_q2["M3_tot"])
        err_ssp512 = abs(sc_512 - float(sp20_q2["pi_1CSc"])) / float(sp20_q2["pi_1CSc"])

        ps_l4 = g12["per_seed"]
        ps_l8 = g8["per_seed"]
        l4_p0_m, l4_p0_se = _mean_se([float(r["pi_q0"]) for r in ps_l4])
        l4_p1_m, _ = _mean_se([float(r["pi_q1"]) for r in ps_l4])
        l4_p2_m, _ = _mean_se([float(r["pi_q2"]) for r in ps_l4])
        l8_p0_m, l8_p0_se = _mean_se([float(r["pi_q0"]) for r in ps_l8])
        l8_p1_m, _ = _mean_se([float(r["pi_q1"]) for r in ps_l8])
        l8_p2_m, _ = _mean_se([float(r["pi_q2"]) for r in ps_l8])
        q1_l8 = 2.0 * math.pi / 8.0
        l8_m5_m, l8_m5_se = _mean_se([4.0 * (16.0 * (float(r["pi_q1"]) - 0.5 * float(r["pi_q0"])) - (float(r["pi_q2"]) - 0.5 * float(r["pi_q0"]))) / (12.0 * q1_l8**2) for r in ps_l8])
        l4_rat_sc = (l4_p2_m - 0.5 * l4_p0_m) / (l4_p1_m - 0.5 * l4_p0_m)
        l8_rat_sc = (l8_p2_m - 0.5 * l8_p0_m) / (l8_p1_m - 0.5 * l8_p0_m)
        g4_grav = bool(
            b3d["realspace_7cubed_vs_fourier_scalar_err"] < 1e-9
            and b3d["realspace_7cubed_vs_fourier_spinor_err"] < 1e-9
            and b3d["M16_vs_M24_M3_rel_diff_q1"] < 0.02
            and b3d["M16_vs_M24_M3_rel_diff_q2"] < 0.02
            and err_g512 < err_g256
            and err_g512 < 0.15
            and err_sg512 < 0.06
            and all(float(r["pi_q1"]) > 0.0 and float(r["pi_q2"]) > 0.0 for r in ps_l4)
            and abs(l4_p0_m) < 3.0 * max(l4_p0_se, 1e-5)
            and all(float(r["pi_q1"]) > 0.0 and float(r["pi_q2"]) > 0.0 and float(r["pi_q3"]) > 0.0 for r in ps_l8)
            and abs(l8_p0_m) < 3.0 * max(l8_p0_se, 1e-5)
            and l8_m5_m > 3.0 * max(l8_m5_se, 1e-5)
            and 2.0 < l4_rat_sc < 5.0
            and 2.0 < l8_rat_sc < 5.0
            and abs(l8_rat_sc - 4.0) < abs(l4_rat_sc - 4.0)
        )
        g4_ctrl_spectral = bool(err_sp512 < 0.15 and err_ssp512 < 0.15)
    g4_ctrl_crystal = bool(
        abs(float(crys["pi_shear_q0_tot"])) < 5e-3
        and float(crys["pi_tt_q1_2CSc"]) > 0.0
        and float(crys["pi_tt_q2_2CSc"]) > 0.0
    )

    # G5: Low-mode Dirac kinetic refinement (N = 192 -> 3072)
    b5_lad = b5["ladder"]
    g5_dirac = False
    g5_ctrl_coarse_N192 = False
    if integrity["checks"]["B5_dirac_ladder_and_dense_integrity"]:
        ns_d = [float(row["N"]) for row in b5_lad]
        rm_d = [float(np.mean([float(s["resid_D_S1_over_2"]) for s in row["per_seed"]])) for row in b5_lad]
        am_fin = float(np.mean([float(s["A_fit"]) for s in b5_lad[-1]["per_seed"]]))
        dc_max = max(float(s["dense_check_err"]) for s in b5_lad[0]["per_seed"])
        a_err_fin = abs(am_fin - float(b5["A_cont_analytic"])) / float(b5["A_cont_analytic"])
        d_exp = float(-np.polyfit(np.log(np.array(ns_d)), np.log(np.maximum(np.array(rm_d), 1e-30)), 1)[0])
        mono_d = all(rm_d[i] > rm_d[i + 1] for i in range(len(rm_d) - 1))
        g5_dirac = bool(dc_max < 1e-12 and mono_d and a_err_fin < 0.005 and 0.40 < d_exp < 0.60 and rm_d[-1] < 0.30)
        g5_ctrl_coarse_N192 = bool(rm_d[0] < 0.30)

    # G6: Direct finite-graph Z_EM(q -> 0, u) wall profile — recomputed directly from raw q1 & q2 per_seed records
    g6_zem_honest = False
    g6_ctrl_pert_z4_zero = False
    if integrity["checks"]["B3_zem_q2_and_hosotani_integrity"]:
        def _eval_zem_box(box: dict[str, Any]) -> tuple[bool, float, float]:
            wp = box["wall_profile"]
            raw_m = [float(np.mean(row["by_q"]["q1"]["per_seed_Z_raw"])) for row in wp]
            sub_m = [
                float(np.mean([(4.0 * float(row["by_q"]["q1"]["per_seed_Z_sub"][i]) - float(row["by_q"]["q2"]["per_seed_Z_sub"][i])) / 3.0 for i in range(6)]))
                for row in wp
            ]
            mono_ok = all(sub_m[i] > sub_m[i + 1] for i in range(len(sub_m) - 1))
            return mono_ok, raw_m[-1] / raw_m[0], sub_m[-1] / sub_m[0]

        m_l66, raw_l66, sub_l66 = _eval_zem_box(b3["L66_wideL1_N432_multi_q"])
        m_l48, raw_l48, sub_l48 = _eval_zem_box(b3["L48_wideL1_N384_multi_q"])
        p0_l8 = abs(float(np.mean(b3["L8_shortL1_N384_hosotani_diag"]["wall_profile"][-1]["per_seed_pi_q0"])))
        p0_l48 = abs(float(np.mean(b3["L48_wideL1_N384_multi_q"]["wall_profile"][-1]["per_seed_pi_q0"])))
        supp48_re = p0_l8 / max(p0_l48, 1e-15)
        g6_zem_honest = bool(
            b3["pure_gauge_A0_L4_max_abs_pi"] < 1e-9
            and b3["pure_gauge_A0_L66_max_abs_pi"] < 1e-9
            and b3["L4_N192_q1ell_0p9425"]["hA_step_halving_max_abs_diff"] < 1e-6
            and supp48_re > 8.0
            and m_l66
            and m_l48
            and 0.25 < raw_l66 < 0.70
            and 0.25 < sub_l66 < 0.70
            and 0.25 < raw_l48 < 0.70
            and 0.25 < sub_l48 < 0.70
        )
        g6_ctrl_pert_z4_zero = bool(sub_l48 < 0.05 and sub_l66 < 0.05)

    legacy_gl4_lin_err_eps1e2 = float(h1m1["legacy_gl4_r2_h1_err_eps1e2"])
    g1_ctrl_legacy_gl4 = bool(legacy_gl4_lin_err_eps1e2 < 1e-6)

    # Uniform derived rows: None = inapplicable; INVALID_EVIDENCE whenever integrity fails (closing R2 High 3)
    gate_keys = [
        "G1_ExactGeodesic_5Axis_Closure",
        "G2_PhysicalGrains_BiasReduction_TwoWell",
        "G3_FixedVol_ReducedUVDrift",
        "G4_MatchedGeodesic_And_LowQ_Grav",
        "G5_Dirac_LowMode_Refinement",
        "G6_Perturbative_Zem_Wall_Scope",
    ]
    raw_rows = [
        ("Path1_PhysicalGrains_VolExtrap_FrozenCW", "viable", (g1_exact, g2_phys_extrap, None, g4_grav, g5_dirac, g6_zem_honest), None),
        ("Path2_Discretization_UVMatched_yB", "viable", (g1_exact, None, g3_yb, None, g5_dirac, None), None),
        ("Path2_Discretization_UVMatched_rW", "viable", (g1_exact, None, g3_rw, None, g5_dirac, None), None),
        ("Path2_Discretization_DiagSubtracted", "viable", (g1_exact, None, g3_sub, g4_grav, g5_dirac, g6_zem_honest), None),
        ("Ctrl_Legacy_4ptGL_Geodesic_H1", "must_fail", (g1_ctrl_legacy_gl4, None, None, None, None, None), "G1_ExactGeodesic_5Axis_Closure"),
        ("Ctrl_Naive_FrozenN192_Bias_Sec1", "must_fail", (None, g2_ctrl_naive192, None, None, None, None), "G2_PhysicalGrains_BiasReduction_TwoWell"),
        ("Ctrl_FixedVol_Unmatched_Original_Sec2", "must_fail", (None, None, g3_ctrl_unmatched, None, None, None), "G3_FixedVol_ReducedUVDrift"),
        ("Ctrl_Unmatched_3D_SpectralRef_Sec4", "must_fail", (None, None, None, g4_ctrl_spectral, None, None), "G4_MatchedGeodesic_And_LowQ_Grav"),
        ("Ctrl_5D_Crystal_CorrectedH2", "must_fail", (None, None, None, g4_ctrl_crystal, None, None), "G4_MatchedGeodesic_And_LowQ_Grav"),
        ("Ctrl_Coarse_N192_Dirac_Resid_Sec5", "must_fail", (None, None, None, None, g5_ctrl_coarse_N192, None), "G5_Dirac_LowMode_Refinement"),
        ("Ctrl_Perturbative_Z4_Zero_Bulk_Sec3", "must_fail", (None, None, None, None, None, g6_ctrl_pert_z4_zero), "G6_Perturbative_Zem_Wall_Scope"),
    ]

    rows: list[dict[str, Any]] = []
    for name, role, gvals, target_gate in raw_rows:
        gmap = dict(zip(gate_keys, gvals))
        eval_vals = [v for v in gvals if v is not None]
        if not ev_valid:
            verdict = "INVALID_EVIDENCE"
        elif role == "viable":
            verdict = "PASS_SCOPED" if (len(eval_vals) > 0 and all(eval_vals)) else "FAIL_VIABLE"
        else:
            verdict = "KILLED_AS_EXPECTED" if (target_gate is not None and gmap[target_gate] is False) else "UNEXPECTED_SURVIVAL"
        row_d: dict[str, Any] = {"candidate": name, "role": role, "target_discriminator": target_gate, "verdict": verdict}
        row_d.update(gmap)
        rows.append(row_d)

    viable_passed = bool(ev_valid and all(r["verdict"] == "PASS_SCOPED" for r in rows if r["role"] == "viable"))
    controls_killed = bool(ev_valid and all(r["verdict"] == "KILLED_AS_EXPECTED" for r in rows if r["role"] == "must_fail"))
    each_gate_falsified = bool(
        ev_valid
        and all(
            any(r[gk] is False for r in rows if r["role"] == "must_fail" and r["target_discriminator"] == gk)
            for gk in gate_keys
        )
    )
    return {
        "evidence_integrity": integrity,
        "legacy_gl4_r2_h1_err_eps1e2": legacy_gl4_lin_err_eps1e2,
        "rows": rows,
        "viable_passed": viable_passed,
        "controls_all_killed": controls_killed,
        "each_gate_falsified": each_gate_falsified,
    }


def format_stdout(payload: dict[str, Any]) -> str:
    p_a = payload["modules"]["P50BA"]
    p_b = payload["modules"]["P50BB"]
    p_c = payload["modules"]["P50BC"]
    b1 = p_b["B1_physical_grains_fixed_density_cw"]
    b2 = p_b["B2_fixed_volume_discretization_cw"]
    b3 = p_b["B3_finite_graph_zem_wall_profile"]
    b4 = p_b["B4_gravity_matched_geodesic_and_low_q"]
    b5 = p_b["B5_dirac_low_mode_refinement"]

    ho192 = b1["heldout_by_N"]["N_192"]
    ho512 = b1["heldout_by_N"]["N_512"]
    ho640 = b1["heldout_by_N"]["N_640"]
    h1m1 = b4["r2_h1_m1_exactness"]
    crys = b4["r2_h2_crystal_corrected"]
    b3d = b4["benchmark_3d_matched_geodesic"]
    g12 = b4["five_d_12seed_L4_N192"]
    g8 = b4["five_d_low_q_elongated_L8_N384"]

    lines = [
        "=" * 78,
        f"PROBE 50B ({SCHEMA_VERSION}) -- STAGE B2 FINITE-GRAIN SCALING & MATCHING SUITE",
        "=" * 78,
        f"Workers used   : {p_b['n_workers_used']} CPU(s) | Total runtime: {payload['runtime_s']:.2f}s",
        f"P50BA SymPy    : {p_a['passed_count']}/{p_a['total_count']} symbolic identities verified ({p_a['runtime_s']:.2f}s)",
        (
            f"  S1-S6 Anchor : yB*={p_a['proofs']['S1_fixed_volume_density_limit_and_uv_matching']['yB_star_exact']:.8f}, "
            f"rW*={p_a['proofs']['S1_fixed_volume_density_limit_and_uv_matching']['rW_star_exact']:.8f}, "
            f"u3/rho={p_a['proofs']['S1_fixed_volume_density_limit_and_uv_matching']['u3_per_rho_analytic']:.6f}, "
            f"Igeo/Ispec(q2)={p_a['proofs']['S4_geodesic_vs_spectral_vertex_identity']['ratio_at_3d_q2_ell0p75']:.5f}, "
            f"ZEM_cont(0.4|m0=.5/.7)={p_a['proofs']['S5_perturbative_1loop_zem_wall_positivity']['continuum_ZEM_ratio_u0p4_m0p5']:.4f}/"
            f"{p_a['proofs']['S5_perturbative_1loop_zem_wall_positivity']['continuum_ZEM_ratio_u0p4_m0p7']:.4f}"
        ),
        "",
        "--- B1: PATH 1 PHYSICAL GRAINS (FIXED rho=3/16, FROZEN UNIVERSAL c2,c4) ---",
        (
            f"  Train Fits   : N192=({b1['training_N192_pair']['c2']:.6f}, {b1['training_N192_pair']['c4']:.6f}) "
            f"[d_c4 vs P50={b1['training_N192_pair']['c4_diff_vs_probe50_v2']:.1e}] | "
            f"VolExtrap_inf=({b1['training_vol_extrap_pair']['c2_inf']:.6f}, {b1['training_vol_extrap_pair']['c4_inf']:.6f})"
        ),
        (
            f"  HeldOut N192 : frozen192 dV={ho192['frozen_N192']['mean_dV_xb']*1e3:+.3f}+-{ho192['frozen_N192']['se_dV_xb']*1e3:.3f}e-3 | "
            f"volExtrap dV={ho192['frozen_vol_extrap']['mean_dV_xb']*1e3:+.3f}+-{ho192['frozen_vol_extrap']['se_dV_xb']*1e3:.3f}e-3 "
            f"(2well={ho192['frozen_vol_extrap']['two_well_count']}/6)"
        ),
        (
            f"  HeldOut N512 : frozen192 dV={ho512['frozen_N192']['mean_dV_xb']*1e3:+.3f}+-{ho512['frozen_N192']['se_dV_xb']*1e3:.3f}e-3 | "
            f"volExtrap dV={ho512['frozen_vol_extrap']['mean_dV_xb']*1e3:+.3f}+-{ho512['frozen_vol_extrap']['se_dV_xb']*1e3:.3f}e-3 "
            f"(rms={ho512['frozen_vol_extrap']['rms_dV_xb']*1e3:.3f}e-3, 2well={ho512['frozen_vol_extrap']['two_well_count']}/6)"
        ),
        (
            f"  HeldOut N640 : frozen192 dV={ho640['frozen_N192']['mean_dV_xb']*1e3:+.3f}+-{ho640['frozen_N192']['se_dV_xb']*1e3:.3f}e-3 | "
            f"volExtrap dV={ho640['frozen_vol_extrap']['mean_dV_xb']*1e3:+.3f}+-{ho640['frozen_vol_extrap']['se_dV_xb']*1e3:.3f}e-3 "
            f"({ho640['frozen_vol_extrap']['mean_over_se']:+.2f} SE, 2well={ho640['frozen_vol_extrap']['two_well_count']}/6)"
        ),
        (
            f"  V->inf & Tilt: HO_Vinf(N>=192)={b1['heldout_Vinf_multi_window']['Nge192']['vol_extrap']['Vinf_dV']*1e3:+.3f}+-"
            f"{b1['heldout_Vinf_multi_window']['Nge192']['vol_extrap']['Vinf_se_heldout_only']*1e3:.3f}e-3 "
            f"(N>=96/384={b1['heldout_Vinf_multi_window']['Nge96']['vol_extrap']['Vinf_dV']*1e3:+.3f}/"
            f"{b1['heldout_Vinf_multi_window']['Nge384']['vol_extrap']['Vinf_dV']*1e3:+.3f}e-3) | "
            f"N640 rms/effBar={ho640['frozen_vol_extrap']['rms_over_frozen_eff_barrier']:.3f} "
            f"(vs StageA_pk={b1['slab_tilt_budgets']['stage_a_eps_over_peak_barrier']:.4f}, "
            f"Arch2_pk={b1['slab_tilt_budgets']['arch2_h8_eps_over_peak_barrier']:.4f}) | scatter~N^-{b1['heldout_scatter_N_decay_exponent']:.2f}"
        ),
        "",
        "--- B2: PATH 2 FIXED-VOLUME REFINEMENT (L=4, N=96..640, a/ell>=1.83) ---",
        f"  Analytic Ref : unmatched d([u^3]V)/d(rho) = {b2['analytic_unmatched_u3_slope_per_rho']:.6f}",
    ]
    for pname in ("Control_Unmatched_Original", "Cand_UVMatched_yB", "Cand_UVMatched_rW", "Cand_DiagSubtracted"):
        pr = b2["preparations"][pname]
        lines.append(
            f"  {pname:27s}: slope192={pr['u3_slope_vs_rho_N192_640']:+.5f}, slope288={pr['u3_slope_vs_rho_N288_640']:+.5f}, "
            f"u3(192->640)={pr['ladder'][1]['u3_mean']:.5f}->{pr['ladder'][-1]['u3_mean']:.5f}, "
            f"dV02={100*pr['v02_rel_change_N192_to_640']:.1f}%, lad_cert={pr['ladder_all_certified']}"
        )
    lines.extend([
        (
            f"  Extra Checks : Cand_rW* 6-seed Z_EM(u=0)={b2['cand_rW_star_6seed_Z_EM_u0']['Z_tot_mean']:.4e} "
            f"(1Di={b2['cand_rW_star_6seed_Z_EM_u0']['Z_1Di_mean']:.3e}, all_pos={b2['cand_rW_star_6seed_Z_EM_u0']['all_6_seeds_positive']}); "
            f"Cand_yB* N512 frozen192 mean_dV={b2['cand_yB_star_heldout_N512_frozen192_mean_dV']*1e3:+.3f}e-3"
        ),
        "",
        "--- B3: FINITE-GRAPH Z_EM(q, u), U(1) GAUGE INVARIANCE & HOSOTANI CONTROL ---",
        (
            f"  Gauge & Step : pureGauge_A0 max|Pi|=({b3['pure_gauge_A0_L4_max_abs_pi']:.1e}, {b3['pure_gauge_A0_L66_max_abs_pi']:.1e}) | "
            f"halfstep_diff={b3['L4_N192_q1ell_0p9425']['hA_step_halving_max_abs_diff']:.1e} | "
            f"Hosotani supp L1(4->6/8)={b3['hosotani_L1_suppression_4_to_6']:.1f}x/{b3['hosotani_L1_suppression_4_to_8']:.1f}x"
        ),
        (
            f"  L8 shortL1=4 : Pi0(.4)={b3['L8_shortL1_N384_hosotani_diag']['pi_q0_at_u0p4_mean']:+.3e} "
            f"(T5_full={b3['L8_shortL1_N384_hosotani_diag']['wall_profile'][-1]['cont_T5_hosotani_pi0']['exact_full_T5_pi_tot']:+.3e}) -> "
            f"raw(q1)={b3['L8_shortL1_N384_hosotani_diag']['raw_q1_ratio_at_u0p4']:+.4f}, "
            f"sub(q->0)={b3['L8_shortL1_N384_hosotani_diag']['q0_sub_ratio_at_u0p4']:+.4f}"
        ),
        (
            f"  L66 wideL1=6 : Pi0(.4)={b3['L66_wideL1_N432_multi_q']['pi_q0_at_u0p4_mean']:+.3e} "
            f"(T5_full={b3['L66_wideL1_N432_multi_q']['wall_profile'][-1]['cont_T5_hosotani_pi0']['exact_full_T5_pi_tot']:+.3e}) | "
            f"raw(q1,.4)={b3['L66_wideL1_N432_multi_q']['raw_q1_ratio_at_u0p4']:.4f}, sub(q->0)="
            + "/".join(f"{r['ratio_sub_q0_to_u0']:.4f}" for r in b3["L66_wideL1_N432_multi_q"]["wall_profile"])
        ),
        (
            f"  L48 wideL1=8 : Pi0(.4)={b3['L48_wideL1_N384_multi_q']['pi_q0_at_u0p4_mean']:+.3e} "
            f"(T5_full={b3['L48_wideL1_N384_multi_q']['wall_profile'][-1]['cont_T5_hosotani_pi0']['exact_full_T5_pi_tot']:+.3e}) | "
            f"raw(q1,.4)={b3['L48_wideL1_N384_multi_q']['raw_q1_ratio_at_u0p4']:.4f}, sub(q->0)="
            + "/".join(f"{r['ratio_sub_q0_to_u0']:.4f}" for r in b3["L48_wideL1_N384_multi_q"]["wall_profile"])
        ),
        "",
        "--- B4: R2 CLOSURES, MATCHED GEODESIC 3D REF, 12-SEED & LOW-(q ell) 5D TT ---",
        (
            f"  R2 H1 & M1   : link(3,7) err(1e-2)={h1m1['r2_h1_link_3_7_err_eps1e2']:.2e} "
            f"(cubic={h1m1['r2_h1_link_3_7_cubic_ratio']:.3f}; legacy_4ptGL={h1m1['legacy_gl4_r2_h1_err_eps1e2']:.2e}) | "
            f"all36672 cubic={h1m1['all_36672_links_cubic_ratio']:.3f}, w5_max={h1m1['all_36672_links_weighted_max_eps1e2']:.2e} | 5axis_diag={h1m1['r2_m1_5axis_diag_perm_err']:.1e}"
        ),
        (
            f"  R2 H2 Cryst  : real3d_err={crys['real3d_vs_bloch_hessian_err']:.1e}, comm_err={crys['real_vs_bloch_commutator_err']:.1e}, "
            f"q1_1Di(corr/old)={crys['pi_tt_q1_1Di_corrected']:.5f}/{crys['pi_tt_q1_1Di_legacy_omitted']:.5f}, "
            f"shear={crys['pi_shear_q0_tot']:+.4f}, q1_2CSc={crys['pi_tt_q1_2CSc']:+.4f}"
        ),
        (
            f"  3D MatchRef  : 7^3 real-vs-FFT=({b3d['realspace_7cubed_vs_fourier_scalar_err']:.1e}, "
            f"{b3d['realspace_7cubed_vs_fourier_spinor_err']:.1e}) | GeoM24 M3(q1/q2)="
            f"{b3d['matched_geodesic_M24']['q1']['M3_tot']:.4f}/{b3d['matched_geodesic_M24']['q2']['M3_tot']:.4f} "
            f"vs SpecM20={b3d['unmatched_spectral_M20_Mp18']['q1']['M3_tot']:.4f}/{b3d['unmatched_spectral_M20_Mp18']['q2']['M3_tot']:.4f}"
        ),
        (
            f"  3D RGG Conv  : N256->N512 M3(q2)={b3d['rgg_3d_ladder']['N_256']['q2']['M3_tot_mean']:.4f}->"
            f"{b3d['rgg_3d_ladder']['N_512']['q2']['M3_tot_mean']:.4f} "
            f"(err vs GeoM24={100*b3d['rgg_3d_ladder']['N_256']['q2']['rel_err_vs_geodesic_M24']:.1f}%->"
            f"{100*b3d['rgg_3d_ladder']['N_512']['q2']['rel_err_vs_geodesic_M24']:.1f}%, "
            f"vs Spec={100*b3d['rgg_3d_ladder']['N_512']['q2']['rel_err_vs_spectral_M20']:.1f}%)"
        ),
        (
            f"  5D 12-Seed   : Pi(0)={g12['pi_q0_mean']:+.5f}+-{g12['pi_q0_se']:.5f}, "
            f"M5^3(q1)={g12['M53_q1_mean']:.5f}+-{g12['M53_q1_se']:.5f}, "
            f"Pi(q2)/Pi(q1)[sc]={g12['pi_q2_over_pi_q1_shear_corr']:.3f}+-{g12['pi_q2_over_pi_q1_shear_corr_se']:.3f} "
            f"(raw={g12['pi_q2_over_pi_q1_raw']:.3f}), all12_pos={g12['all_12_positive_q1_q2']}"
        ),
        (
            f"  5D Low-q L8  : q1l={g8['q1_ell']:.3f}, Pi(0)={g8['pi_q0_mean']:+.5f}+-{g8['pi_q0_se']:.5f}, "
            f"M5^3_IR={g8['M53_IR_q2_c4_fit_mean']:.5f}+-{g8['M53_IR_q2_c4_fit_se']:.5f}, "
            f"Pi(q2)/Pi(q1)[sc]={g8['pi_q2_over_pi_q1_shear_corr']:.3f}+-{g8['pi_q2_over_pi_q1_shear_corr_se']:.3f} "
            f"(raw={g8['pi_q2_over_pi_q1_raw']:.3f})"
        ),
        "",
        "--- B5: LOW-MODE DIRAC KINETIC REFINEMENT (N = 192 -> 3072, 6 SEEDS) ---",
        (
            f"  Dirac Conv   : dense_err(192)={b5['dense_check_max_err_N192']:.1e} | "
            f"A_cont={b5['A_cont_analytic']:.6f}, A(192->3072)={b5['ladder'][0]['A_fit_mean']:.5f}->"
            f"{b5['ladder'][-1]['A_fit_mean']:.5f} | resid(192->3072)={b5['ladder'][0]['resid_D_S1_over_2_mean']:.4f}->"
            f"{b5['ladder'][-1]['resid_D_S1_over_2_mean']:.4f} (~N^-{b5['resid_decay_N_exponent']:.3f})"
        ),
        "",
        "--- P50BC DERIVED 11-ROW VERDICT MATRIX (EXPLICIT N/A FOR INAPPLICABLE GATES) ---",
    ])
    gkeys = [
        "G1_ExactGeodesic_5Axis_Closure",
        "G2_PhysicalGrains_BiasReduction_TwoWell",
        "G3_FixedVol_ReducedUVDrift",
        "G4_MatchedGeodesic_And_LowQ_Grav",
        "G5_Dirac_LowMode_Refinement",
        "G6_Perturbative_Zem_Wall_Scope",
    ]

    def _gfmt(val: bool | None) -> str:
        return "-" if val is None else ("1" if val else "0")

    for r in p_c["rows"]:
        gs = " ".join(f"G{i+1}={_gfmt(r[gk])}" for i, gk in enumerate(gkeys))
        lines.append(f"  [{r['verdict']:18s}] {r['candidate']:40s} | {gs}")
    lines.extend([
        "",
        f"Evidence Valid   : {p_c['evidence_integrity']['all_valid']}",
        f"Overall RUN_VALID: {payload['run_valid']}",
        f"Payload SHA-256  : {payload['payload_sha256']}",
    ])
    return "\n".join(lines) + "\n"


def _strip_runtime_only(obj: Any) -> Any:
    if isinstance(obj, dict):
        return {k: _strip_runtime_only(v) for k, v in obj.items() if k != "runtime_s"}
    if isinstance(obj, list):
        return [_strip_runtime_only(x) for x in obj]
    return obj


def main() -> int:
    t0 = time.perf_counter()
    if not PROBE50_JSON.exists():
        raise FileNotFoundError(f"Required Probe 50 v2 reference missing: {PROBE50_JSON}")
    if not STAGE_C_JSON.exists():
        raise FileNotFoundError(f"Required Stage C v4d reference missing: {STAGE_C_JSON}")

    # Read upstream reference bytes ONCE before computation and validate embedded provenance chain (closing R2 Low 1)
    script_bytes = pathlib.Path(__file__).read_bytes()
    probe50_bytes = PROBE50_JSON.read_bytes()
    stage_c_bytes = STAGE_C_JSON.read_bytes()
    script_sha256 = _sha256_bytes(script_bytes)
    probe50_file_sha256 = _sha256_bytes(probe50_bytes)
    stage_c_file_sha256 = _sha256_bytes(stage_c_bytes)

    probe50_data = json.loads(probe50_bytes.decode("utf-8"))
    stage_c_data = json.loads(stage_c_bytes.decode("utf-8"))

    # Independently recompute Probe 50 canonical payload digest and cross-verify Stage C's reference hash
    p50_core = {k: probe50_data[k] for k in ("schema_version", "run_valid", "script_sha256", "modules")}
    p50_recomp_sha = _sha256_bytes(
        json.dumps(_strip_runtime_only(p50_core), sort_keys=True, separators=(",", ":"), allow_nan=False).encode("utf-8")
    )
    upstream_verified = bool(
        probe50_data.get("run_valid") is True
        and p50_recomp_sha == probe50_data.get("payload_sha256")
        and stage_c_data.get("run_valid") is True
        and stage_c_data.get("id_set_exact_ok") is True
        and stage_c_data.get("provenance_meta_ok") is True
        and stage_c_data.get("reference_json_sha256", {}).get("probe50_results_json") == probe50_file_sha256
    )

    try:
        avail_cpus = len(os.sched_getaffinity(0))
    except AttributeError:
        avail_cpus = os.cpu_count() or 1
    n_workers = max(1, avail_cpus)

    p50ba = run_p50ba_sympy_proofs()
    p50bb = run_p50bb_numerics(stage_c_data, probe50_data, n_workers)
    p50bc = derive_p50bc_matrix(p50ba, p50bb)

    run_valid = bool(
        upstream_verified
        and p50bc["evidence_integrity"]["all_valid"]
        and p50bc["viable_passed"]
        and p50bc["controls_all_killed"]
        and p50bc["each_gate_falsified"]
    )

    core_payload: dict[str, Any] = {
        "schema_version": SCHEMA_VERSION,
        "run_valid": run_valid,
        "provenance": {
            "script_sha256": script_sha256,
            "probe50_json_sha256": probe50_file_sha256,
            "probe50_payload_sha256": p50_recomp_sha,
            "stage_c_json_sha256": stage_c_file_sha256,
            "stage_c_payload_sha256": stage_c_data.get("payload_sha256"),
            "upstream_provenance_verified": upstream_verified,
            "python_version": platform.python_version(),
            "numpy_version": np.__version__,
            "scipy_version": scipy.__version__,
            "sympy_version": sp.__version__,
        },
        "modules": {"P50BA": p50ba, "P50BB": p50bb, "P50BC": p50bc},
    }
    payload_sha256 = _sha256_bytes(_canonical_json_bytes(core_payload))
    full_payload = dict(core_payload)
    full_payload["runtime_s"] = round(time.perf_counter() - t0, 4)
    full_payload["payload_sha256"] = payload_sha256

    out_text = format_stdout(full_payload)
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    pid = os.getpid()
    tmp_json = JSON_OUT.with_name(f"{JSON_OUT.name}.tmp.{pid}")
    tmp_txt = STDOUT_OUT.with_name(f"{STDOUT_OUT.name}.tmp.{pid}")
    tmp_json.write_bytes((json.dumps(full_payload, indent=2, sort_keys=False, allow_nan=False) + "\n").encode("utf-8"))
    tmp_txt.write_bytes(out_text.encode("utf-8"))
    os.replace(tmp_json, JSON_OUT)
    os.replace(tmp_txt, STDOUT_OUT)
    sys.stdout.write(out_text)
    return 0 if run_valid else 1


if __name__ == "__main__":
    raise SystemExit(main())
