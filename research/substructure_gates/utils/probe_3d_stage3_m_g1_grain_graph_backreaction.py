#!/usr/bin/env python3
"""
Probe 53 (probe53_v6): Track 1 (M-G1) -- Microscopic Grain-Level Gravity
Backreaction Showdown on Finite Disordered Random Geometric Graphs.

Evaluates whether the cross-linked Einstein-Hilbert differential gear between
local clock pacing N = exp(phi) and spatial step-reach a = exp(-psi) emerges
directly from the discrete eigenvalues of finite disordered n_s = 2 n_f
random geometric graphs (interpreted as touching-grain neighborhoods; zero
continuum sqrt(g) R inserted into the graph eigensolver), alongside matched
controls and live reciprocal wave backreaction.

Modules:
  P53A   : 5 first-principles SymPy derivations + 1 symbolic conjugation and
           3-point numerical Bessel K0 identity check (T1-T6).
  P53B.1 : Continuum Bloch multi-mode reference in D=4 (3+1D) and D=5 (4+1D)
           evaluated directly on the common L=16, M=40 box (k_max=15.708) for
           all modes m=1..5, plus L=8,12,16 scaling and single-species controls.
  P53B.2 : Full Euclidean spacetime finite disordered graphs in D=3, D=4, D=5
           with exact Bessel-series constant-proper-density z-mapping, covariant
           reverse Spin(D) parallel transport U_{j->i} = U_{m->i} U_{j->m} with
           separate half-link integrals, link-level AND continuously rotated
           connection RK4 covariance plus 20-edge actual xi=-1/0 checks in
           D=3,4,5, archived per-seed Hessians with ordered seed IDs, raw H(q)
           vs H(0) vs H_sub = H(q) - 0.5 H(0) in the common T1 cosine
           convention, unconfounded fixed-density L_perp scaling plus fixed-box
           density scaling (D=4 N=416), 2x2 factorial separating coordinate
           redistribution (remap_z) from global volume compensation (use_c0),
           paired 8-seed controls (xi=0, xi=-1, q2 UV, r_W=0.5, eps=0.02), and
           balanced n_s = 2 n_f 4^4 crystal vs per-seed RGG shear control.
  P53B.3 : (G5a) Stationary induced-metric test-packet and 2D stripe-optics
           (transverse displacement and central propagation delay) at matched
           physical momenta (q_PDE == q_measured) with matched curved/flat
           timesteps, synchronized Verlet forward velocity, flat spectral
           backward-branch energy fraction, all 4 cells of the 2x2 density
           factorial measured optically, and 480-grid refinements;
           (G5b) Live self-consistent two-body reciprocal trapped-packet PDE
           with centered link energy, integer-step synchronized constraint
           update, discriminating live-vs-frozen control, unequal-mass WEP /
           Newton-3rd-law check, raw finite-graph D=4 matched box, wrong-sign
           control, and timestep refinement;
           (G6) Prescribed Schwarzschild/BI compatibility benchmark (arithmetic
           only, epistemically decoupled from derived gates G1-G5b).
  P53C   : Derived 9-row Track-1 showdown matrix cleanly separating execution,
           derived evidence, and prescribed G6 integrity from physical gate and
           mechanism verdicts, backed by structured defensive validation and
           full reconstructed-quantity / PDE replay adjudication.
"""

from __future__ import annotations

import builtins
import concurrent.futures as cf
import hashlib
import json
import math
import os
import platform
import re
import sys
import time
from pathlib import Path
from typing import Any

import numpy as np
import scipy
import scipy.linalg as sla
import scipy.special as sps
import sympy as sp

PROBE_ID = "probe53_v6"
REPO_ROOT = Path(__file__).resolve().parents[3]
SCRIPT_PATH = Path(__file__).resolve()
RESULTS_DIR = REPO_ROOT / "research" / "substructure_gates" / "results"
DEFAULT_JSON_PATH = RESULTS_DIR / "probe53_3d_stage3_m_g1_grain_graph_backreaction_results.json"
DEFAULT_STDOUT_PATH = RESULTS_DIR / "probe53_3d_stage3_m_g1_grain_graph_backreaction_stdout.txt"

UPSTREAM_P52_JSON = RESULTS_DIR / "probe52_3d_stage3_gravity_mechanism_showdown_results.json"
PINNED_P52_FILE_SHA256 = "c1a8947e2a4ca58dfcb27efbf182242e03a0bdbe5d928fa003cf651e3f2b7364"
PINNED_P52_PAYLOAD_SHA256 = "9001559b9d224a10dc493f2a96432a21bbca5e4f038cfb5eab0a5081355851fa"
PINNED_P52_M_PLUS = 0.013955134294380604
PINNED_P52_M_CROSS = 0.013752620902561173

GL12_X, GL12_W_RAW = np.polynomial.legendre.leggauss(12)
GL12_S = 0.5 * (GL12_X + 1.0)
GL12_W = 0.5 * GL12_W_RAW
GL8_X, GL8_W_RAW = np.polynomial.legendre.leggauss(8)
GL8_S1 = 0.25 * (GL8_X + 1.0)
GL8_W1 = 0.25 * GL8_W_RAW
GL8_S2 = 0.5 + 0.25 * (GL8_X + 1.0)
GL8_W2 = 0.25 * GL8_W_RAW

_VER_RE = re.compile(r"^[0-9]+\.[0-9]+(?:\.[0-9]+)?(?:(?:a|b|rc)[0-9]+|\.post[0-9]+|\.dev[0-9]+)?\Z", re.ASCII)
_HEX64_RE = re.compile(r"^[0-9a-f]{64}\Z", re.ASCII)
_WARN_CAT_RE = re.compile(r"^[A-Za-z_][A-Za-z0-9_]*\Z", re.ASCII)
_ASCII_DIGITS_RE = re.compile(r"^[0-9]+\Z", re.ASCII)
_MAX_CONTAINER_DEPTH = 48
_MAX_SAFE_INT = 1 << 53
_MAX_SAFE_FLOAT = 1e100
_MAX_WORKERS = 8
_MAX_RUNTIME_S = 1e7

CANONICAL_CLOSURE_NOTE = (
    "Nonrelativistic energy-density-only quasistatic saddle recurrence with integer-step "
    "fixed-point constraint synchronization, centered link gradient energy (not a full "
    "variational stress-tensor integrator), and Fourier projection (2/L_box); initial "
    "spatial-stress-to-energy diagnostic archived per run."
)

CANONICAL_G6_EPISTEMIC_NOTE = (
    "Prescribed isotropic-Schwarzschild and Born-Infeld arithmetic compatibility check; "
    "no microscopic loading ODE is solved."
)

CANONICAL_OPEN_SEAMS = [
    "Track2_M-G2: Colliding asymmetric spin-0 / spin-1/2 4D bulks (Version 1 vs Version 2A/2B) testing zero-bare-Lambda_5 origin of l_AdS ~ 512 H.",
    "M-G1_Lorentzian_and_Continuum: Real-time Lorentzian causal-set graph relaxation (replacing the quasistatic Euclidean stationary-saddle update), N -> infinity / L_perp -> infinity continuum equivalence (including D=3 finite-N clock residual at -2.51/-3.79 SE, shared TrLog/SmoothK0 realizations, 8-seed q2 point-estimate softening SE, and production midpoint-commuting half-link Magnus-1 noncommuting error), and full tensor graviton dynamics.",
    "M-G3: Sourced slab-thickness susceptibility d(ln H)/d(Phi), extended-body breathing screening, non-perturbative bulk EM confinement (Z_4 -> 0), and dynamical light-light / fermionic Peierls sign.",
    "E06-2: Live 4+1D dynamical two-body 0PN free fall and Millikan hover on the warped slab.",
]


# ==============================================================================
# UTILITY, TYPE-EXACTNESS & EXACT-PATH PROVENANCE HELPERS
# ==============================================================================


def _is_int(x: Any) -> bool:
    return type(x) is int and abs(x) <= _MAX_SAFE_INT


def _is_num(x: Any) -> bool:
    if type(x) is int:
        return abs(x) <= _MAX_SAFE_INT
    if type(x) is float:
        return math.isfinite(x) and abs(x) <= _MAX_SAFE_FLOAT
    return False


def _is_nonneg_num(x: Any) -> bool:
    return _is_num(x) and float(x) >= 0.0


def _floats_match(sv: Any, rv: float, rel_tol: float = 1e-9, abs_tol: float = 1e-14) -> bool:
    """Scale-aware, sign-consistent, exact-zero-preserving float comparison (resolves R3-C1 & R3-H1)."""
    if not _is_num(sv):
        return False
    sf = float(sv)
    if rv == 0.0:
        return sf == 0.0
    if abs(rv) > abs_tol and ((sf > 0.0) != (rv > 0.0)):
        return False
    return abs(sf - rv) <= rel_tol * abs(rv) + abs_tol


def _exact_equal(a: Any, b: Any) -> bool:
    if type(a) is not type(b):
        return False
    if isinstance(a, dict):
        if a.keys() != b.keys():
            return False
        return all(_exact_equal(a[k], b[k]) for k in a)
    if isinstance(a, list):
        if len(a) != len(b):
            return False
        return all(_exact_equal(x, y) for x, y in zip(a, b))
    return bool(a == b)


def _check_depth_and_types(obj: Any, depth: int = 0) -> bool:
    if depth > _MAX_CONTAINER_DEPTH:
        return False
    t = type(obj)
    if obj is None or t is bool or t is str:
        return True
    if t is int:
        return abs(obj) <= _MAX_SAFE_INT
    if t is float:
        return math.isfinite(obj) and abs(obj) <= _MAX_SAFE_FLOAT
    if t is list:
        return all(_check_depth_and_types(v, depth + 1) for v in obj)
    if t is dict:
        return all(type(k) is str and _check_depth_and_types(v, depth + 1) for k, v in obj.items())
    return False


def _file_sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        while True:
            chunk = f.read(65536)
            if not chunk:
                break
            h.update(chunk)
    return h.hexdigest()


def _canonical_json_bytes(obj: Any) -> bytes:
    return json.dumps(obj, sort_keys=True, separators=(",", ":"), allow_nan=False).encode("utf-8")


def _strip_exact_runtime_paths(results: dict[str, Any]) -> dict[str, Any]:
    """
    Strip ONLY the two explicitly enumerated timing paths inside results:
      - results["P53A"]["p53a_runtime_s"]
      - results["P53B"]["p53b_runtime_s"]
    No recursive key-name exclusion is performed (resolves R2-L1).
    """
    out: dict[str, Any] = {}
    for k, v in results.items():
        if k == "P53A" and type(v) is dict:
            out[k] = {sk: sv for sk, sv in v.items() if sk != "p53a_runtime_s"}
        elif k == "P53B" and type(v) is dict:
            out[k] = {sk: sv for sk, sv in v.items() if sk != "p53b_runtime_s"}
        else:
            out[k] = v
    return out


def _compute_payload_sha256(results: dict[str, Any]) -> str:
    return hashlib.sha256(_canonical_json_bytes(_strip_exact_runtime_paths(results))).hexdigest()


def _compute_envelope_digest(
    probe_id: str, provenance: dict[str, Any], n_workers_used: int, payload_sha256: str
) -> str:
    obj = {
        "probe_id": probe_id,
        "provenance": provenance,
        "n_workers_used": int(n_workers_used),
        "payload_sha256": payload_sha256,
    }
    return hashlib.sha256(_canonical_json_bytes(obj)).hexdigest()


def _mean_se(vals: list[float] | np.ndarray) -> tuple[float, float]:
    arr = np.asarray(vals, dtype=np.float64)
    m = float(np.mean(arr))
    if arr.size <= 1:
        return m, 0.0
    return m, float(np.std(arr, ddof=1) / math.sqrt(arr.size))


def _det_uniform_box(tag: str, n_pts: int, Ls: list[float]) -> np.ndarray:
    dim = len(Ls)
    out = np.empty((n_pts, dim), dtype=np.float64)
    for i in range(n_pts):
        for c in range(dim):
            h = hashlib.sha256(f"{tag}:{i}:{c}".encode("utf-8")).digest()
            u = int.from_bytes(h[:8], "big") / float(1 << 64)
            out[i, c] = u * Ls[c]
    return out


def _crystal_4d(n_side: int, Ls: list[float]) -> np.ndarray:
    grids = [np.linspace(0.0, L, n_side, endpoint=False) for L in Ls]
    mg = np.meshgrid(*grids, indexing="ij")
    return np.stack([g.ravel() for g in mg], axis=1)


def _min_image_box(d: np.ndarray, Ls: np.ndarray) -> np.ndarray:
    return d - Ls * np.round(d / Ls)


def _check_upstream_pin() -> dict[str, Any]:
    if not UPSTREAM_P52_JSON.is_file():
        return {"verified": False, "error": "missing upstream probe52 JSON"}
    fsha = _file_sha256(UPSTREAM_P52_JSON)
    raw = json.loads(UPSTREAM_P52_JSON.read_text(encoding="utf-8"))
    psha = str(raw.get("payload_sha256", ""))
    p52_rgg = (
        raw.get("modules", {})
        .get("P52B", {})
        .get("finite_graphs", {})
        .get("rgg_N288_fixed_rho_4seeds", {})
    )
    p52_ok = bool(raw.get("run_valid") is True and raw.get("modules", {}).get("P52C", {}).get("run_valid") is True)
    mp = p52_rgg.get("M_plus_mean")
    mc = p52_rgg.get("M_cross_mean")
    verified = bool(
        fsha == PINNED_P52_FILE_SHA256
        and psha == PINNED_P52_PAYLOAD_SHA256
        and p52_ok
        and _is_num(mp) and abs(float(mp) - PINNED_P52_M_PLUS) < 1e-15
        and _is_num(mc) and abs(float(mc) - PINNED_P52_M_CROSS) < 1e-15
    )
    return {
        "p52_file_sha256": fsha,
        "p52_payload_sha256": psha,
        "p52_run_valid": p52_ok,
        "p52_rgg288_M_plus": float(mp) if _is_num(mp) else 0.0,
        "p52_rgg288_M_cross": float(mc) if _is_num(mc) else 0.0,
        "verified": verified,
    }


def _check_warnoptions_strict(warnopts: Any) -> bool:
    if type(warnopts) is not list or len(warnopts) == 0:
        return False
    has_global_error = False
    for entry in warnopts:
        if type(entry) is not str:
            return False
        if "\n" in entry or "\r" in entry:
            return False
        s = entry.strip()
        if s == "error":
            has_global_error = True
            continue
        parts = s.split(":")
        if len(parts) > 5 or parts[0].strip() != "error":
            return False
        if len(parts) >= 3 and parts[2].strip() != "":
            cat_name = parts[2].strip()
            if not _WARN_CAT_RE.fullmatch(cat_name):
                return False
            cat_cls = getattr(builtins, cat_name, None)
            if not (isinstance(cat_cls, type) and issubclass(cat_cls, Warning)):
                return False
        if len(parts) == 5 and parts[4].strip() != "":
            ln_str = parts[4].strip()
            if not _ASCII_DIGITS_RE.fullmatch(ln_str) or len(ln_str) > 7 or int(ln_str) > 1_000_000:
                return False
    return has_global_error


def _check_version_str(v: Any) -> bool:
    return type(v) is str and bool(_VER_RE.fullmatch(v))


# ==============================================================================
# P53A: FIRST-PRINCIPLES SYMPY DERIVATIONS & IDENTITY CHECKS (T1 - T6)
# ==============================================================================


def run_p53a_symbolic() -> dict[str, Any]:
    t0 = time.perf_counter()

    eps, q, rho_q, M_D = sp.symbols("eps q rho_q M_D", real=True, positive=True)
    ep_s, es_s = sp.symbols("ep_s es_s", real=True)
    t1_dims: dict[str, Any] = {}
    t1_ok = True
    for dv in [2, 3, 4]:
        D = dv + 1
        coords = [sp.Symbol(f"x{k}", real=True) for k in range(D)]
        zv = coords[-1]
        ph = sp.Function("ph")(zv)
        ps = sp.Function("ps")(zv)
        g = sp.diag(sp.exp(2 * ph), *[sp.exp(2 * ps) for _ in range(dv)])
        ginv = g.inv()
        sqrtg = sp.exp(ph + dv * ps)
        Gam = [[[sp.Integer(0) for _ in range(D)] for _ in range(D)] for _ in range(D)]
        for a in range(D):
            for b in range(D):
                for c in range(D):
                    acc = sp.Integer(0)
                    for m in range(D):
                        if ginv[a, m] == 0:
                            continue
                        acc += sp.Rational(1, 2) * ginv[a, m] * (
                            sp.diff(g[m, b], coords[c])
                            + sp.diff(g[m, c], coords[b])
                            - sp.diff(g[b, c], coords[m])
                        )
                    Gam[a][b][c] = sp.simplify(acc)
        R = sp.Integer(0)
        for b in range(D):
            for c in range(D):
                if ginv[b, c] == 0:
                    continue
                Rbc = sp.Integer(0)
                for a in range(D):
                    Rbc += sp.diff(Gam[a][b][c], coords[a]) - sp.diff(Gam[a][b][a], coords[c])
                    for m in range(D):
                        Rbc += Gam[a][a][m] * Gam[m][b][c] - Gam[a][c][m] * Gam[m][b][a]
                R += ginv[b, c] * Rbc
        sR = sp.simplify(sqrtg * R)
        sub_sR = sR.subs({ph: eps * ep_s * sp.cos(q * zv), ps: eps * es_s * sp.cos(q * zv)}).doit()
        c2 = sp.expand(sp.series(sub_sR, eps, 0, 3).removeO().coeff(eps, 2))
        avg = sp.simplify(sp.integrate(c2, (zv, 0, 2 * sp.pi / q)) * q / (2 * sp.pi))
        SE = sp.expand(-sp.Rational(1, 2) * M_D * avg)
        H_pp = sp.simplify(sp.diff(SE, ep_s, 2))
        H_ps = sp.simplify(sp.diff(SE, ep_s, es_s))
        H_ss = sp.simplify(sp.diff(SE, es_s, 2))
        det_H = sp.simplify(H_pp * H_ss - H_ps**2)
        exp_H_ps = -sp.Rational(dv - 1, 2) * M_D * q**2
        exp_H_ss = -sp.Rational((dv - 1) * (dv - 2), 2) * M_D * q**2
        dim_pass = bool(
            H_pp == 0
            and sp.simplify(H_ps - exp_H_ps) == 0
            and sp.simplify(H_ss - exp_H_ss) == 0
            and sp.simplify(det_H + exp_H_ps**2) == 0
        )
        t1_ok = t1_ok and dim_pass
        t1_dims[f"D{D}_d{dv}"] = {
            "H_pp": str(H_pp),
            "H_ps": str(H_ps),
            "H_ss": str(H_ss),
            "H_ss_over_H_ps": float(dv - 2),
            "gamma_exact": (float(1.0 / (dv - 2)) if dv > 2 else None),
            "saddle_det_negative": bool(sp.simplify(det_H / (M_D**2 * q**4)) < 0),
            "passed": dim_pass,
        }

    # T2: Symbolic Dirac flat-measure conjugation + 3-point Bessel K0 integral identity check
    z_sym, d_sym = sp.symbols("z_sym d_sym", real=True)
    ph_f = sp.Function("ph_f")(z_sym)
    ps_f = sp.Function("ps_f")(z_sym)
    chi_f = sp.Function("chi_f")(z_sym)
    lhs = sp.exp((ph_f + d_sym * ps_f) / 2) * sp.exp(-ps_f) * (
        sp.diff(sp.exp(-(ph_f + d_sym * ps_f) / 2) * chi_f, z_sym)
        + sp.Rational(1, 2) * (sp.diff(ph_f, z_sym) + (d_sym - 1) * sp.diff(ps_f, z_sym))
        * sp.exp(-(ph_f + d_sym * ps_f) / 2) * chi_f
    )
    rhs = sp.exp(-ps_f / 2) * sp.diff(sp.exp(-ps_f / 2) * chi_f, z_sym)
    dirac_conj_diff = sp.simplify(lhs - rhs)

    u_grid = np.linspace(-7.0, 7.0, 2001)
    du = float(u_grid[1] - u_grid[0])
    s_grid = np.exp(u_grid)
    k0_errs = []
    for a_val, lam_val in [(0.35, 0.9), (0.65, 2.3), (1.10, 4.7)]:
        num_int = float(math.fsum(np.exp(-(a_val**2) / s_grid - lam_val * s_grid).tolist()) * du)
        ana_k0 = float(2.0 * sps.k0(2.0 * a_val * math.sqrt(lam_val)))
        k0_errs.append(abs(num_int - ana_k0) / abs(ana_k0))
    k0_rel_err = float(max(k0_errs))
    t2_ok = bool(dirac_conj_diff == 0 and 0.0 <= k0_rel_err < 1e-13)

    # T3: O(eps^2) geodesic distance (transverse + longitudinal chords) & isotropic c0 invariance
    s_t, r_t, dz_t, psp_0 = sp.symbols("s_t r_t dz_t psp_0", real=True)
    z1_t = -sp.Rational(1, 2) * psp_0 * (r_t**2) * s_t * (1 - s_t)
    L_trans = sp.exp(2 * eps * psp_0 * (eps * z1_t)) * (r_t**2) + sp.exp(2 * eps * psp_0 * (eps * z1_t)) * (
        sp.diff(eps * z1_t, s_t) ** 2
    )
    I_trans = sp.integrate(sp.series(L_trans, eps, 0, 3).removeO(), (s_t, 0, 1))
    d2_trans_exact = sp.simplify(I_trans - (r_t**2 - sp.Rational(1, 12) * (eps**2) * (psp_0**2) * (r_t**4)))

    a_L, b_L = sp.symbols("a_L b_L", real=True)
    psi_lin = (1 - s_t) * a_L + s_t * b_L
    e_avg = sp.integrate(sp.series(sp.exp(2 * eps * psi_lin), eps, 0, 3).removeO(), (s_t, 0, 1))
    e_s_avg = sp.integrate(sp.series(sp.exp(eps * psi_lin), eps, 0, 3).removeO(), (s_t, 0, 1))
    d2_long_exact = sp.simplify(e_s_avg**2 - (e_avg - sp.Rational(1, 12) * (eps**2) * (b_L - a_L) ** 2))
    d2_long_series_err = sp.series(d2_long_exact, eps, 0, 3).removeO()

    c0_sym = sp.Symbol("c0_sym", real=True)
    zv4 = sp.Symbol("zv4", real=True)
    ph4 = eps * ep_s * sp.cos(q * zv4) + eps**2 * c0_sym
    ps4 = eps * es_s * sp.cos(q * zv4) + eps**2 * c0_sym
    sR4_c0 = 2 * sp.exp(ph4 + ps4) * (2 * sp.diff(ph4, zv4) * sp.diff(ps4, zv4) + sp.diff(ps4, zv4) ** 2)
    c2_c0 = sp.expand(sp.series(sR4_c0, eps, 0, 3).removeO().coeff(eps, 2))
    c0_deriv = sp.simplify(sp.diff(c2_c0, c0_sym))
    t3_ok = bool(d2_trans_exact == 0 and sp.simplify(d2_long_series_err) == 0 and c0_deriv == 0)

    # T4: Conditional local T_ij = 0 directional law vs stipulated cross-linked Hessian
    alpha_b, T00, C_s, d_int = sp.symbols("alpha_b T00 C_s d_int", real=True, positive=True)
    dphi_2b = -alpha_b * T00
    dpsi_2b = sp.Rational(1, 3) * alpha_b * sp.Integer(0)
    gam_2b_laue = sp.simplify(-dpsi_2b / dphi_2b)
    H_r1 = -C_s * sp.Matrix([[0, 1], [1, d_int - 2]])
    sol_r1 = H_r1.LUsolve(sp.Matrix([-T00, 0]))
    U_r1 = sp.simplify(-sol_r1[0])
    V_r1 = sp.simplify(sol_r1[1])
    gam_r1 = sp.simplify(V_r1 / U_r1)
    t4_ok = bool(
        gam_2b_laue == 0
        and sp.simplify(gam_r1 - 1 / (d_int - 2)) == 0
        and sp.simplify(U_r1 - (d_int - 2) * T00 / C_s) == 0
        and sp.simplify(V_r1 - T00 / C_s) == 0
    )

    # T5: Linear angular selection rule for an isotropic scalar shift vs traceless shear
    h_sh, th_sh = sp.symbols("h_sh th_sh", real=True)
    G_sh = sp.diag(sp.exp(h_sh), sp.exp(-h_sh))
    det_shear = sp.simplify(G_sh.det())
    avg_plus = sp.simplify(sp.integrate(sp.cos(2 * th_sh), (th_sh, 0, 2 * sp.pi)))
    avg_cross = sp.simplify(sp.integrate(sp.sin(2 * th_sh), (th_sh, 0, 2 * sp.pi)))
    t5_ok = bool(det_shear == 1 and sp.diff(det_shear, h_sh) == 0 and avg_plus == 0 and avg_cross == 0)

    # T6: Multi-mode linear response (K_eff, gamma) and weak-field optical factor (1 + gamma)
    h00, h01, h11 = sp.symbols("h00 h01 h11", real=True)
    H_gen = sp.Matrix([[h00, h01], [h01, h11]])
    sol_gen = H_gen.LUsolve(sp.Matrix([-rho_q, 0]))
    U_gen = sp.simplify(-sol_gen[0])
    V_gen = sp.simplify(sol_gen[1])
    eff_stiff = sp.simplify(rho_q / U_gen)
    eff_stiff_expected = sp.simplify(h00 - h01**2 / h11)
    gam_gen = sp.simplify(V_gen / U_gen)
    bend_gen = sp.simplify(1 + gam_gen)
    t6_ok = bool(
        sp.simplify(eff_stiff - eff_stiff_expected) == 0
        and sp.simplify(gam_gen - h01 / h11) == 0
        and sp.simplify(bend_gen.subs({h00: 0, h01: -C_s, h11: -C_s}) - 2) == 0
        and sp.simplify(bend_gen.subs({h00: 0, h01: -C_s, h11: -2 * C_s}) - sp.Rational(3, 2)) == 0
    )

    all_passed = bool(t1_ok and t2_ok and t3_ok and t4_ok and t5_ok and t6_ok)
    return {
        "T1_raw_christoffel_eh_hessian": {"dims": t1_dims, "passed": t1_ok},
        "T2_dirac_conjugation_and_bessel": {
            "dirac_conj_diff_zero": bool(dirac_conj_diff == 0),
            "k0_identity_rel_err": k0_rel_err,
            "k0_test_points": 3,
            "passed": t2_ok,
        },
        "T3_geodesic_o2_and_iso_c0": {
            "transverse_o2_exact": bool(d2_trans_exact == 0),
            "longitudinal_o2_exact": bool(sp.simplify(d2_long_series_err) == 0),
            "c0_invariance_exact": bool(c0_deriv == 0),
            "passed": t3_ok,
        },
        "T4_rule2_laue_obstruction_vs_rule1": {
            "rule2b_gamma_for_laue_mass": float(gam_2b_laue),
            "rule1_gamma_formula": str(gam_r1),
            "scope_note": "Evaluates local T_ij = 0 constitutive law; Laue balance constrains integrated stress.",
            "passed": t4_ok,
        },
        "T5_rule3_scalar_relinking_obstruction": {
            "det_const_vol_shear": float(det_shear),
            "linear_plus_avg_zero": bool(avg_plus == 0),
            "linear_cross_avg_zero": bool(avg_cross == 0),
            "scope_note": "Establishes zero linear isotropic scalar-shear coupling; quadratic shear stiffness is not excluded.",
            "passed": t5_ok,
        },
        "T6_self_consistent_attraction_and_bending": {
            "eff_stiff_formula": str(eff_stiff_expected),
            "gamma_formula": str(gam_gen),
            "d4_eh_bend_factor": 2.0,
            "d5_eh_bend_factor": 1.5,
            "passed": t6_ok,
        },
        "passed_count": int(sum([t1_ok, t2_ok, t3_ok, t4_ok, t5_ok, t6_ok])),
        "all_passed": all_passed,
        "p53a_runtime_s": float(time.perf_counter() - t0),
    }


# ==============================================================================
# P53B.1: CONTINUUM BLOCH GRAIN-SEA (phi, psi) HESSIAN (COMMON BOX L=16, M=40)
# ==============================================================================


def _bloch_mode_worker(args: tuple[int, float, int, int]) -> dict[str, Any]:
    dv, L, M, mode_idx = args
    D = dv + 1
    q_base = 2.0 * math.pi / L
    q = mode_idx * q_base
    m0 = 0.7
    a_cut = 0.5
    eps = 0.02

    nz = 2 * M + 1
    z_g = np.linspace(0.0, L, nz, endpoint=False)
    kz = np.fft.fftfreq(nz, d=L / nz) * 2.0 * math.pi
    F = np.exp(-1j * np.outer(kz, z_g)) / math.sqrt(nz)
    Fh = F.conj().T

    def _op_mult(f_z: np.ndarray) -> np.ndarray:
        return F @ (f_z[:, None] * Fh)

    n_gl = 22
    gx, gw = np.polynomial.legendre.leggauss(n_gl)
    s_gl = 0.5 * (gx + 1.0)
    w_gl = 0.5 * gw
    kmax = 8.0 / a_cut
    w_pts = s_gl * kmax
    dw_w = w_gl * kmax
    kp_pts = s_gl * kmax
    dkp_w = w_gl * kmax
    area_s = 2.0 * math.pi if dv == 3 else 4.0 * math.pi
    vol_pref = (2.0 / (2.0 * math.pi)) * (area_s / ((2.0 * math.pi) ** (dv - 1)))

    n_sc_real = 4.0
    dirac_mult = 2.0

    def _eval_pair(ep: float, es: float) -> tuple[float, float, float]:
        ph = ep * np.cos(q * z_g)
        ps = es * np.cos(q * z_g)
        sqrtg = np.exp(ph + dv * ps)
        inv_s = 1.0 / np.sqrt(sqrtg)
        M_t = _op_mult(np.exp(-2.0 * ph))
        M_p = _op_mult(np.exp(-2.0 * ps))
        M_s = _op_mult(inv_s)
        M_g = _op_mult(sqrtg * np.exp(-2.0 * ps))
        Dz = np.diag(1j * kz)
        K_z = -M_s @ Dz @ M_g @ Dz @ M_s
        K_z = 0.5 * (K_z + K_z.conj().T)

        M_em = _op_mult(np.exp(-0.5 * ps))
        P_z = M_em @ np.diag(kz) @ M_em
        P_z = 0.5 * (P_z + P_z.conj().T)
        M_ep_h = _op_mult(np.exp(-ph))
        M_es_h = _op_mult(np.exp(-ps))
        M_ep_h = 0.5 * (M_ep_h + M_ep_h.conj().T)
        M_es_h = 0.5 * (M_es_h + M_es_h.conj().T)

        I_n = np.eye(nz, dtype=np.complex128)
        gb = 0.0
        gf = 0.0
        for iw in range(n_gl):
            wv = w_pts[iw]
            wt_w = dw_w[iw]
            for ip in range(n_gl):
                kpv = kp_pts[ip]
                wt = vol_pref * wt_w * dkp_w[ip] * (kpv ** (dv - 2))
                Hb = K_z + (wv * wv) * M_t + (kpv * kpv) * M_p + (m0 * m0) * I_n
                eb = np.maximum(sla.eigvalsh(0.5 * (Hb + Hb.conj().T)), 1e-30)
                gb += wt * (-n_sc_real * float(np.sum(sps.k0(2.0 * a_cut * np.sqrt(eb))))) / L

                off = wv * M_ep_h - 1j * kpv * M_es_h
                Hd = np.block([[P_z, off], [off.conj().T, -P_z]])
                ed = sla.eigvalsh(0.5 * (Hd + Hd.conj().T))
                ef2 = ed * ed + m0 * m0
                gf += wt * (+dirac_mult * float(np.sum(sps.k0(2.0 * a_cut * np.sqrt(ef2))))) / L
        return gb, gf, gb + gf

    pts = [
        (0.0, 0.0), (eps, 0.0), (-eps, 0.0), (0.0, eps), (0.0, -eps),
        (eps, eps), (eps, -eps), (-eps, eps), (-eps, -eps),
    ]
    vals = [_eval_pair(ep, es) for ep, es in pts]
    out_species: dict[str, Any] = {}
    for idx, sname in enumerate(["sc4", "dirac1", "mult"]):
        v00, vp, vm, sp1, sm1, vpp, vpm, vmp, vmm = [v[idx] for v in vals]
        hpp = (vp - 2.0 * v00 + vm) / (eps * eps)
        hps = (vpp - vpm - vmp + vmm) / (4.0 * eps * eps)
        hss = (sp1 - 2.0 * v00 + sm1) / (eps * eps)
        gam = hps / hss if abs(hss) > 1e-18 else None
        rpp = hpp / hps if abs(hps) > 1e-18 else None
        rss = hss / hps if abs(hps) > 1e-18 else None
        m_ind = -2.0 * hps / ((dv - 1) * q * q)
        eff_stiff = hpp - (hps * hps) / hss if abs(hss) > 1e-18 else None
        out_species[sname] = {
            "g0": float(v00),
            "H_pp": float(hpp),
            "H_ps": float(hps),
            "H_ss": float(hss),
            "gamma": (float(gam) if gam is not None else None),
            "H_pp_over_H_ps": (float(rpp) if rpp is not None else None),
            "H_ss_over_H_ps": (float(rss) if rss is not None else None),
            "M_ind": float(m_ind),
            "eff_stiff_phi": (float(eff_stiff) if eff_stiff is not None else None),
        }
    return {
        "D": int(D),
        "d": int(dv),
        "L": float(L),
        "M": int(M),
        "mode": int(mode_idx),
        "q": float(q),
        "k_max": float(q_base * M),
        "species": out_species,
    }


def run_p53b1_continuum_bloch(ex: cf.ProcessPoolExecutor) -> dict[str, Any]:
    jobs = [
        (3, 8.0, 20, 1),
        (3, 12.0, 30, 1),
        (3, 16.0, 40, 1),
        (3, 16.0, 40, 2),
        (3, 16.0, 40, 3),
        (3, 16.0, 40, 4),
        (3, 16.0, 40, 5),
        (4, 8.0, 20, 1),
        (4, 12.0, 30, 1),
        (4, 16.0, 40, 1),
        (4, 16.0, 40, 2),
        (4, 16.0, 40, 3),
        (4, 16.0, 40, 4),
        (4, 16.0, 40, 5),
    ]
    rows = list(ex.map(_bloch_mode_worker, jobs))
    return {
        "a_cut": 0.5,
        "m0": 0.7,
        "species_convention": "4 real scalars + 1 four-component Dirac field (4 real scalar DOF = 4 real Dirac spinor DOF)",
        "D4_scaling_L8_12_16": [rows[0], rows[1], rows[2]],
        "D5_scaling_L8_12_16": [rows[7], rows[8], rows[9]],
        "D4_L16_modes_1_to_5": [rows[2], rows[3], rows[4], rows[5], rows[6]],
        "D5_L16_modes_1_to_5": [rows[9], rows[10], rows[11], rows[12], rows[13]],
    }


# ==============================================================================
# P53B.2: FINITE DISORDERED RANDOM GEOMETRIC GRAPHS (D = 3, 4, 5 + CONTROLS)
# ==============================================================================


def _exact_bessel_const_vol_z_map(
    u_z: np.ndarray, Lz: float, q: float, ep: float, es: float, dv: int
) -> tuple[np.ndarray, float, float]:
    D = dv + 1
    A = ep + dv * es
    if q == 0.0:
        return u_z.copy(), -A / D, 0.0
    if abs(A) < 1e-15:
        return u_z.copy(), 0.0, 0.0
    I0 = float(sps.iv(0, A))
    c0 = -math.log(I0) / D
    n_arr = np.arange(1, 25, dtype=np.float64)
    coefs = (2.0 / q) * ((sps.iv(n_arr, A) / I0) / n_arr)
    z = u_z.copy()
    for _ in range(12):
        qz = q * z
        F_val = z + np.sum(coefs[None, :] * np.sin(qz[:, None] * n_arr[None, :]), axis=1)
        Fp = np.exp(A * np.cos(qz)) / I0
        dz = (F_val - u_z) / Fp
        z = z - dz
        if float(np.max(np.abs(dz))) < 1e-15:
            break
    qz = q * z
    F_chk = z + np.sum(coefs[None, :] * np.sin(qz[:, None] * n_arr[None, :]), axis=1)
    max_res = float(np.max(np.abs(F_chk - u_z)))
    return np.mod(z, Lz), c0, max_res


def _gamma_mats(D: int) -> tuple[list[np.ndarray], np.ndarray]:
    sx = np.array([[0, 1], [1, 0]], dtype=np.complex128)
    sy = np.array([[0, -1j], [1j, 0]], dtype=np.complex128)
    sz = np.array([[1, 0], [0, -1]], dtype=np.complex128)
    I2 = np.eye(2, dtype=np.complex128)
    Z2 = np.zeros((2, 2), dtype=np.complex128)
    if D == 3:
        return [sx, sy, sz], I2
    g0 = np.block([[Z2, I2], [I2, Z2]])
    g1 = np.block([[Z2, -1j * sx], [1j * sx, Z2]])
    g2 = np.block([[Z2, -1j * sy], [1j * sy, Z2]])
    g3 = np.block([[Z2, -1j * sz], [1j * sz, Z2]])
    g4 = np.block([[I2, Z2], [Z2, -I2]])
    I4 = np.eye(4, dtype=np.complex128)
    return ([g0, g1, g2, g3] if D == 4 else [g0, g1, g2, g3, g4]), I4


def _spin_exp_from_a(
    a_list: list[np.ndarray], gen_z: list[np.ndarray], Id: np.ndarray, sign_dir: float
) -> np.ndarray:
    an = np.sqrt(sum(am * am for am in a_list))
    ca = np.cos(an)
    sa = np.where(an > 1e-12, np.sin(an) / np.where(an > 1e-12, an, 1.0), 1.0 - an * an / 6.0)
    return ca[:, :, None, None] * Id + sign_dir * sum(
        (sa * a_list[k])[:, :, None, None] * gen_z[k] for k in range(len(a_list))
    )


def _build_D_rgg_operators(
    u_pts: np.ndarray,
    Ls: list[float],
    ell: float,
    m0: float,
    r_W: float,
    q: float,
    ep: float,
    es: float,
    remap_z: bool,
    use_c0: bool,
    xi: float,
) -> tuple[np.ndarray, np.ndarray, dict[str, Any]]:
    """
    Construct the discrete normalized scalar Laplacian L_sc and Wilson-Dirac
    operator H_D on a finite disordered random geometric graph in D = 3, 4, 5.
    Separates coordinate redistribution (remap_z) from global proper-volume
    normalization (use_c0) for clean 2x2 factorial attribution (resolves R2-M2).
    """
    N, D = u_pts.shape
    dv = D - 1
    Ls_arr = np.array(Ls, dtype=np.float64)[None, None, :]
    pts = u_pts.copy()
    z_mapped, c0_exact, inv_res_raw = _exact_bessel_const_vol_z_map(u_pts[:, -1], Ls[-1], q, ep, es, dv)
    if remap_z:
        pts[:, -1] = z_mapped
    c0 = c0_exact if use_c0 else 0.0
    inv_res = inv_res_raw if remap_z else 0.0

    dx = _min_image_box(pts[None, :, :] - pts[:, None, :], Ls_arr)
    dtau = dx[:, :, 0]
    dperp = dx[:, :, 1:-1]
    dz = dx[:, :, -1]
    z_i = pts[:, -1][:, None]
    r2_perp = np.sum(dperp * dperp, axis=2)

    if q == 0.0:
        phi_c = ep + c0
        psi_c = es + c0
        d2 = (dtau**2) * math.exp(2.0 * phi_c) + (r2_perp + dz**2) * math.exp(2.0 * psi_c)
        e_list = [math.exp(phi_c) * dtau]
        for k in range(dv - 1):
            e_list.append(math.exp(psi_c) * dperp[:, :, k])
        e_list.append(math.exp(psi_c) * dz)
        a_h1 = [np.zeros((N, N), dtype=np.float64) for _ in range(D - 1)]
        a_h2 = [np.zeros((N, N), dtype=np.float64) for _ in range(D - 1)]
    else:
        z_s = z_i[:, :, None] + dz[:, :, None] * GL12_S[None, None, :]
        phi_s = ep * np.cos(q * z_s) + c0
        psi_s = es * np.cos(q * z_s) + c0

        arg = (q * dz[:, :, None] * GL12_S[None, None, :]) / (2.0 * math.pi)
        G_s = (
            -q
            * GL12_S[None, None, :]
            * np.sin(q * (z_i[:, :, None] + 0.5 * dz[:, :, None] * GL12_S[None, None, :]))
            * np.sinc(arg)
        )
        G_mean = np.sum(G_s * GL12_W[None, None, :], axis=2, keepdims=True)
        z1p_s = (G_s - G_mean) * (ep * (dtau[:, :, None] ** 2) + es * (r2_perp[:, :, None] - dz[:, :, None] ** 2))

        inv_e2phi = np.sum(np.exp(-2.0 * phi_s) * GL12_W[None, None, :], axis=2)
        inv_e2psi = np.sum(np.exp(-2.0 * psi_s) * GL12_W[None, None, :], axis=2)
        e2psi_avg = np.sum(np.exp(2.0 * psi_s) * GL12_W[None, None, :], axis=2)
        dz_corr = np.sum((z1p_s**2) * GL12_W[None, None, :], axis=2)
        d2_raw = (dtau**2) / inv_e2phi + r2_perp / inv_e2psi + (dz**2) * e2psi_avg - dz_corr
        d2 = np.maximum(0.5 * (d2_raw + d2_raw.T), 0.0)

        z_m = z_i + 0.5 * dz
        phi_m = ep * np.cos(q * z_m) + c0
        psi_m = es * np.cos(q * z_m) + c0
        G_m = -q * 0.5 * np.sin(q * (z_i + 0.25 * dz)) * np.sinc((q * dz * 0.5) / (2.0 * math.pi))
        z1p_m = (G_m - G_mean[:, :, 0]) * (ep * (dtau**2) + es * (r2_perp - dz**2))
        z1p_m = 0.5 * (z1p_m - z1p_m.T)

        e_list = [np.exp(-phi_m) * (dtau / inv_e2phi)]
        for k in range(dv - 1):
            e_list.append(np.exp(-psi_m) * (dperp[:, :, k] / inv_e2psi))
        e_list.append(np.exp(psi_m) * (dz + z1p_m))
        e_list = [0.5 * (em - em.T) for em in e_list]
        e2_sum = sum(em * em for em in e_list)
        t_mask = e2_sum > 1e-18
        t_scale = np.where(t_mask, np.sqrt(d2 / np.where(t_mask, e2_sum, 1.0)), 1.0)
        e_list = [em * t_scale for em in e_list]

        def _int_a(sn: np.ndarray, wn: np.ndarray) -> list[np.ndarray]:
            zs = z_i[:, :, None] + dz[:, :, None] * sn[None, None, :]
            phs = ep * np.cos(q * zs) + c0
            pss = es * np.cos(q * zs) + c0
            phps = -ep * q * np.sin(q * zs)
            psps = -es * q * np.sin(q * zs)
            wp = np.sum(np.exp(-phs - pss) * phps * wn[None, None, :], axis=2)
            ws = np.sum(np.exp(-2.0 * pss) * psps * wn[None, None, :], axis=2)
            res = [xi * 0.5 * (dtau / inv_e2phi) * wp]
            for k in range(dv - 1):
                res.append(xi * 0.5 * (dperp[:, :, k] / inv_e2psi) * ws)
            return res

        raw_h1 = _int_a(GL8_S1, GL8_W1)
        raw_h2 = _int_a(GL8_S2, GL8_W2)
        a_h1 = [0.5 * (h1 - h2.T) for h1, h2 in zip(raw_h1, raw_h2)]
        a_h2 = [0.5 * (h2 - h1.T) for h1, h2 in zip(raw_h1, raw_h2)]

    K = np.exp(-d2 / (2.0 * ell * ell))
    np.fill_diagonal(K, 0.0)
    deg = np.sum(K, axis=1)
    inv_sq = 1.0 / np.sqrt(deg)
    Wn = K * inv_sq[:, None] * inv_sq[None, :]
    L_sc = (2.0 / (ell * ell)) * (np.eye(N) - Wn)

    g_dirs, Id = _gamma_mats(D)
    g_z = g_dirs[-1]
    gen_z = [g_dirs[k] @ g_z for k in range(D - 1)]
    U_h1 = _spin_exp_from_a(a_h1, gen_z, Id, +1.0)
    U_h2 = _spin_exp_from_a(a_h2, gen_z, Id, +1.0)
    U_full = U_h1 @ U_h2

    E_mat = sum(e_list[k][:, :, None, None] * g_dirs[k] for k in range(D))
    w_coef = r_W / ell
    idx = np.arange(N)
    sdim = Id.shape[0]
    if D == 4:
        g4 = np.block([[np.eye(2), np.zeros((2, 2))], [np.zeros((2, 2)), -np.eye(2)]]).astype(np.complex128)
        K_blk = (1j / (ell * ell)) * Wn[:, :, None, None] * (U_h1 @ E_mat @ U_h2)
        W_blk = -w_coef * Wn[:, :, None, None] * (g4 @ U_full)
        W_blk[idx, idx] += (m0 + w_coef) * g4
        H_D = (K_blk + W_blk).transpose(0, 2, 1, 3).reshape(sdim * N, sdim * N)
    else:
        K_blk = (1.0 / (ell * ell)) * Wn[:, :, None, None] * (U_h1 @ E_mat @ U_h2)
        W_blk = -w_coef * Wn[:, :, None, None] * U_full
        W_blk[idx, idx] += (m0 + w_coef) * Id
        H_D = (K_blk + W_blk).transpose(0, 2, 1, 3).reshape(sdim * N, sdim * N)

    meta = {
        "mean_deg": float(np.mean(deg)),
        "inv_res": float(inv_res),
        "Wn": Wn,
        "E_mat": E_mat,
        "U_h1": U_h1,
        "U_h2": U_h2,
        "U_full": U_full,
        "K_blk": K_blk,
        "W_blk": W_blk,
    }
    return L_sc, H_D, meta


def _eval_D_rgg_point(
    u_pts: np.ndarray,
    Ls: list[float],
    ell: float,
    m0: float,
    r_W: float,
    a_cut: float,
    q: float,
    ep: float,
    es: float,
    remap_z: bool,
    use_c0: bool,
    xi: float,
) -> tuple[tuple[float, float, float], tuple[float, float, float], float, float]:
    D = u_pts.shape[1]
    Vol = float(np.prod(Ls))
    L_sc, H_D, meta = _build_D_rgg_operators(u_pts, Ls, ell, m0, r_W, q, ep, es, remap_z, use_c0, xi)
    e_sc = np.maximum(sla.eigvalsh(0.5 * (L_sc + L_sc.T)), 0.0)
    c_uv_b = 2.0 / (ell * ell) + m0 * m0
    n_sc_real = 2.0 if D == 3 else 4.0
    gb_log = 0.5 * n_sc_real * float(np.sum(np.log((e_sc + m0 * m0) / c_uv_b))) / Vol
    gb_k0 = -n_sc_real * float(np.sum(sps.k0(2.0 * a_cut * np.sqrt(e_sc + m0 * m0)))) / Vol

    if D == 4:
        e_f = sla.eigvalsh(0.5 * (H_D + H_D.conj().T))
        e_f2 = e_f * e_f
    else:
        H2 = H_D.conj().T @ H_D
        e_f2 = np.maximum(sla.eigvalsh(0.5 * (H2 + H2.conj().T)), 1e-30)

    c_uv_f = (m0 + r_W / ell) ** 2
    gf_log = -0.5 * float(np.sum(np.log(np.maximum(e_f2, 1e-30) / c_uv_f))) / Vol
    gf_k0 = +1.0 * float(np.sum(sps.k0(2.0 * a_cut * np.sqrt(np.maximum(e_f2, 1e-30))))) / Vol
    return (gb_log, gf_log, gb_log + gf_log), (gb_k0, gf_k0, gb_k0 + gf_k0), meta["mean_deg"], meta["inv_res"]


def _rgg_seed_worker(
    args: tuple[str, int, int, list[float], float, float, float, float, int, bool, bool, float, float]
) -> tuple[np.ndarray, np.ndarray, float, float]:
    tag_prefix, seed, N, Ls, ell, m0, r_W, a_cut, q_mode, remap_z, use_c0, xi, eps = args
    u_pts = _det_uniform_box(f"{tag_prefix}_s{seed}", N, Ls)
    pts_eval = [
        (0.0, 0.0), (eps, 0.0), (-eps, 0.0), (0.0, eps), (0.0, -eps),
        (eps, eps), (eps, -eps), (-eps, eps), (-eps, -eps),
    ]
    qv = q_mode * 2.0 * math.pi / Ls[-1]
    vls, vks = [], []
    deg0 = 0.0
    max_inv_res = 0.0
    for idx_p, (ep, es) in enumerate(pts_eval):
        vl, vk, dg, ir = _eval_D_rgg_point(u_pts, Ls, ell, m0, r_W, a_cut, qv, ep, es, remap_z, use_c0, xi)
        vls.append(vl)
        vks.append(vk)
        if idx_p == 0:
            deg0 = dg
        max_inv_res = max(max_inv_res, ir)
    out_l = np.zeros((3, 3), dtype=np.float64)
    out_k = np.zeros((3, 3), dtype=np.float64)
    for out, vs in [(out_l, vls), (out_k, vks)]:
        for idx in range(3):
            v00, vp, vm, sp1, sm1, vpp, vpm, vmp, vmm = [v[idx] for v in vs]
            out[idx] = [
                (vp - 2.0 * v00 + vm) / (eps * eps),
                (vpp - vpm - vmp + vmm) / (4.0 * eps * eps),
                (sp1 - 2.0 * v00 + sm1) / (eps * eps),
            ]
    return out_l, out_k, deg0, max_inv_res


def _spin_covariance_and_rk4_checks() -> dict[str, Any]:
    """
    Non-tautological constituent-level local Spin(D) frame-rotation covariance
    test (rotating U_h1, E_mat, U_h2 with independent site S_i and midpoint S_m
    rotations before reassembling H_D'), actual xi=-1 builder comparison, and
    multi-edge (20 distinct edges) reverse RK4 intertwining tests in D = 3, 4, 5
    (resolves R2-M1).
    """
    out: dict[str, Any] = {}
    for D in (3, 4, 5):
        Ls = [4.0] * (D - 1) + [6.0]
        u_pts = _det_uniform_box(f"p53_cov_D{D}", 24, Ls)
        q = 2.0 * math.pi / 6.0
        ep, es = 0.06, -0.04
        ell, m0, r_W = 0.7, 1.4, 0.7
        _, H_D, meta = _build_D_rgg_operators(u_pts, Ls, ell, m0, r_W, q, ep, es, True, True, +1.0)
        _, _, meta_neg = _build_D_rgg_operators(u_pts, Ls, ell, m0, r_W, q, ep, es, True, True, -1.0)
        N = u_pts.shape[0]
        g_dirs, Id = _gamma_mats(D)
        sdim = Id.shape[0]

        if D == 4:
            herm_err = float(np.max(np.abs(H_D - H_D.conj().T)))
        else:
            K_mat = meta["K_blk"].transpose(0, 2, 1, 3).reshape(sdim * N, sdim * N)
            W_mat = meta["W_blk"].transpose(0, 2, 1, 3).reshape(sdim * N, sdim * N)
            herm_err = float(max(np.max(np.abs(K_mat + K_mat.conj().T)), np.max(np.abs(W_mat - W_mat.conj().T))))

        # Constituent-level local Spin(D) rotation: independent site S_i and symmetric edge-midpoint S_m(i,j)
        def _rand_spin(seed_tag: str) -> np.ndarray:
            gen = np.zeros((sdim, sdim), dtype=np.complex128)
            for a in range(D):
                for b in range(a + 1, D):
                    h = hashlib.sha256(f"{seed_tag}:{a}:{b}".encode()).digest()
                    ang = (int.from_bytes(h[:8], "big") / float(1 << 64) - 0.5) * 0.8
                    gen += 0.5 * ang * (g_dirs[a] @ g_dirs[b])
            return sla.expm(gen)

        S_sites = np.array([_rand_spin(f"p53_site:{D}:{i}") for i in range(N)], dtype=np.complex128)
        S_mid = np.zeros((N, N, sdim, sdim), dtype=np.complex128)
        for i in range(N):
            S_mid[i, i] = S_sites[i]
            for j in range(i + 1, N):
                sm = _rand_spin(f"p53_mid:{D}:{i}:{j}")
                S_mid[i, j] = sm
                S_mid[j, i] = sm

        # Transform constituents U_h1' = S_i U_h1 S_m^H, E' = S_m E S_m^H, U_h2' = S_m U_h2 S_j^H
        U_h1_p = np.einsum("iab,ijbc,ijdc->ijad", S_sites, meta["U_h1"], S_mid.conj())
        E_p = np.einsum("ijab,ijbc,ijdc->ijad", S_mid, meta["E_mat"], S_mid.conj())
        U_h2_p = np.einsum("ijab,ijbc,jdc->ijad", S_mid, meta["U_h2"], S_sites.conj())
        U_full_p = U_h1_p @ U_h2_p
        Wn = meta["Wn"]
        w_coef = r_W / ell
        idx = np.arange(N)
        if D == 4:
            g4 = np.block([[np.eye(2), np.zeros((2, 2))], [np.zeros((2, 2)), -np.eye(2)]]).astype(np.complex128)
            K_p = (1j / (ell * ell)) * Wn[:, :, None, None] * (U_h1_p @ E_p @ U_h2_p)
            W_p = -w_coef * Wn[:, :, None, None] * (g4 @ U_full_p)
            W_p[idx, idx] += (m0 + w_coef) * g4
        else:
            K_p = (1.0 / (ell * ell)) * Wn[:, :, None, None] * (U_h1_p @ E_p @ U_h2_p)
            W_p = -w_coef * Wn[:, :, None, None] * U_full_p
            W_p[idx, idx] += (m0 + w_coef) * Id
        H_D_reassembled = (K_p + W_p).transpose(0, 2, 1, 3).reshape(sdim * N, sdim * N)
        S_big = sla.block_diag(*[S_sites[i] for i in range(N)])
        constituent_cov_err = float(np.max(np.abs(H_D_reassembled - S_big @ H_D @ S_big.conj().T)))

        # Independent reverse RK4 checks on 20 distinct edges (0, j) for j = 1..20 using actual xi=+1 & xi=-1 outputs
        pts = u_pts.copy()
        pts[:, -1], c0, inv_res = _exact_bessel_const_vol_z_map(u_pts[:, -1], 6.0, q, ep, es, D - 1)
        Ls_arr = np.array(Ls)
        g_z = g_dirs[-1]
        gen_z = [g_dirs[k] @ g_z for k in range(D - 1)]
        V_j = np.array([0.4 - 0.1 * k for k in range(D)], dtype=np.float64)
        V_j_g = sum(V_j[k] * g_dirs[k] for k in range(D))

        rk4_errs, pos_errs, neg_errs, xi0_errs = [], [], [], []
        n_rk = 800
        h_step = -1.0 / n_rk
        for j_edge in range(1, 21):
            dx0j = _min_image_box(pts[j_edge] - pts[0], Ls_arr)
            z0, dz = float(pts[0, -1]), float(dx0j[-1])
            z_s = z0 + GL12_S * dz
            p_s = ep * np.cos(q * z_s) + c0
            s_s = es * np.cos(q * z_s) + c0
            p_tau = dx0j[0] / float(np.sum(np.exp(-2.0 * p_s) * GL12_W))
            p_perp = [dx0j[k] / float(np.sum(np.exp(-2.0 * s_s) * GL12_W)) for k in range(1, D - 1)]
            V = V_j.copy()
            U_rev = np.eye(sdim, dtype=np.complex128)

            def _om(sv: float) -> tuple[np.ndarray, np.ndarray]:
                zv = z0 + sv * dz
                ph = ep * math.cos(q * zv) + c0
                ps = es * math.cos(q * zv) + c0
                php = -ep * q * math.sin(q * zv)
                psp = -es * q * math.sin(q * zv)
                ws = [math.exp(-ph - ps) * php * p_tau] + [math.exp(-2.0 * ps) * psp * pk for pk in p_perp]
                Om = np.zeros((D, D), dtype=np.float64)
                As = np.zeros((sdim, sdim), dtype=np.complex128)
                for k in range(D - 1):
                    Om[k, D - 1] = ws[k]
                    Om[D - 1, k] = -ws[k]
                    As += 0.5 * ws[k] * gen_z[k]
                return Om, As

            for step in range(n_rk):
                s = 1.0 + step * h_step
                O1, A1 = _om(s)
                O2, A2 = _om(s + 0.5 * h_step)
                O4, A4 = _om(s + h_step)
                v1 = -O1 @ V
                v2 = -O2 @ (V + 0.5 * h_step * v1)
                v3 = -O2 @ (V + 0.5 * h_step * v2)
                v4 = -O4 @ (V + h_step * v3)
                V = V + (h_step / 6.0) * (v1 + 2.0 * v2 + 2.0 * v3 + v4)
                u1 = -A1 @ U_rev
                u2 = -A2 @ (U_rev + 0.5 * h_step * u1)
                u3 = -A2 @ (U_rev + 0.5 * h_step * u2)
                u4 = -A4 @ (U_rev + h_step * u3)
                U_rev = U_rev + (h_step / 6.0) * (u1 + 2.0 * u2 + 2.0 * u3 + u4)

            V_i_g = sum(V[k] * g_dirs[k] for k in range(D))
            U_pos = meta["U_full"][0, j_edge]
            U_neg = meta_neg["U_full"][0, j_edge]
            rk4_errs.append(float(np.max(np.abs(U_rev @ V_j_g @ U_rev.conj().T - V_i_g))))
            pos_errs.append(float(np.max(np.abs(U_pos @ V_j_g @ U_pos.conj().T - V_i_g))))
            neg_errs.append(float(np.max(np.abs(U_neg @ V_j_g @ U_neg.conj().T - V_i_g))))
            xi0_errs.append(float(np.max(np.abs(V_j_g - V_i_g))))

        # Genuine continuously rotated local Spin(D) connection RK4 test on edge (0, 1) (resolves R3-M2):
        # Reruns RK4 integration on both half-links using transformed connection A_rot(s) = S A S^H - dz (dS/dz) S^H
        # and rotated midpoint tangent v_m' = Lambda(z_m) v_m rather than assigning the half-link law.
        dx01 = _min_image_box(pts[1] - pts[0], Ls_arr)
        z0_1, dz_1 = float(pts[0, -1]), float(dx01[-1])
        z_s1 = z0_1 + GL12_S * dz_1
        p_s1 = ep * np.cos(q * z_s1) + c0
        s_s1 = es * np.cos(q * z_s1) + c0
        pt_1 = dx01[0] / float(np.sum(np.exp(-2.0 * p_s1) * GL12_W))
        pp_1 = [dx01[k] / float(np.sum(np.exp(-2.0 * s_s1) * GL12_W)) for k in range(1, D - 1)]
        g01 = 0.5 * (g_dirs[0] @ g_dirs[1])

        def _S_loc(zv: float) -> np.ndarray:
            th = 0.37 * math.sin(0.9 * zv + 0.2) + 0.19 * math.cos(0.5 * zv)
            return sla.expm(th * g01)

        def _dS_Sinv_loc(zv: float) -> np.ndarray:
            dth = 0.37 * 0.9 * math.cos(0.9 * zv + 0.2) - 0.19 * 0.5 * math.sin(0.5 * zv)
            return dth * g01

        def _Lam_loc(zv: float) -> np.ndarray:
            th = 0.37 * math.sin(0.9 * zv + 0.2) + 0.19 * math.cos(0.5 * zv)
            Lmat = np.eye(D, dtype=np.float64)
            cs, sn = math.cos(th), math.sin(th)
            Lmat[0, 0] = cs
            Lmat[0, 1] = sn
            Lmat[1, 0] = -sn
            Lmat[1, 1] = cs
            return Lmat

        def _A_orig_e1(sv: float) -> np.ndarray:
            zv = z0_1 + sv * dz_1
            ph = ep * math.cos(q * zv) + c0
            ps = es * math.cos(q * zv) + c0
            php = -ep * q * math.sin(q * zv)
            psp = -es * q * math.sin(q * zv)
            ws = [math.exp(-ph - ps) * php * pt_1] + [math.exp(-2.0 * ps) * psp * pk for pk in pp_1]
            As = np.zeros((sdim, sdim), dtype=np.complex128)
            for k in range(D - 1):
                As += 0.5 * ws[k] * gen_z[k]
            return As

        def _A_rot_e1(sv: float) -> np.ndarray:
            zv = z0_1 + sv * dz_1
            Sz = _S_loc(zv)
            return Sz @ _A_orig_e1(sv) @ Sz.conj().T - dz_1 * _dS_Sinv_loc(zv)

        def _rk4_seg(A_fn, s_start: float, s_end: float, steps: int = 400) -> np.ndarray:
            h_s = (s_end - s_start) / steps
            U_s = np.eye(sdim, dtype=np.complex128)
            for st in range(steps):
                sv = s_start + st * h_s
                k1 = -A_fn(sv) @ U_s
                k2 = -A_fn(sv + 0.5 * h_s) @ (U_s + 0.5 * h_s * k1)
                k3 = -A_fn(sv + 0.5 * h_s) @ (U_s + 0.5 * h_s * k2)
                k4 = -A_fn(sv + h_s) @ (U_s + h_s * k3)
                U_s = U_s + (h_s / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4)
            return U_s

        U_jm_o = _rk4_seg(_A_orig_e1, 1.0, 0.5)
        U_mi_o = _rk4_seg(_A_orig_e1, 0.5, 0.0)
        U_jm_r = _rk4_seg(_A_rot_e1, 1.0, 0.5)
        U_mi_r = _rk4_seg(_A_rot_e1, 0.5, 0.0)
        Si_l, Sm_l, Sj_l = _S_loc(z0_1), _S_loc(z0_1 + 0.5 * dz_1), _S_loc(z0_1 + dz_1)
        rot_h2_err = float(np.max(np.abs(U_jm_r - Sm_l @ U_jm_o @ Sj_l.conj().T)))
        rot_h1_err = float(np.max(np.abs(U_mi_r - Si_l @ U_mi_o @ Sm_l.conj().T)))
        vm_rot = _Lam_loc(z0_1 + 0.5 * dz_1) @ V_j
        Em_o = sum(V_j[a] * g_dirs[a] for a in range(D))
        Em_r = sum(vm_rot[a] * g_dirs[a] for a in range(D))
        D_o = U_mi_o @ (1j * Em_o - r_W * Id) @ U_jm_o
        D_r = U_mi_r @ (1j * Em_r - r_W * Id) @ U_jm_r
        rot_dirac_err = float(np.max(np.abs(D_r - Si_l @ D_o @ Sj_l.conj().T)))

        out[f"D{D}"] = {
            "n_edges_checked": 20,
            "herm_err": herm_err,
            "constituent_gauge_cov_err": constituent_cov_err,
            "rot_conn_rk4_h1_err": rot_h1_err,
            "rot_conn_rk4_h2_err": rot_h2_err,
            "rot_conn_dirac_cov_err": rot_dirac_err,
            "rk4_reverse_max_err": float(max(rk4_errs)),
            "edge01_U_j_to_i_err": pos_errs[0],
            "edge01_actual_xi_neg1_err": neg_errs[0],
            "edge01_xi0_err": xi0_errs[0],
            "max20_U_j_to_i_err": float(max(pos_errs)),
            "max20_actual_xi_neg1_err": float(max(neg_errs)),
            "max20_xi0_err": float(max(xi0_errs)),
            "max20_ratio_xi_neg1_over_pos1": float(max(neg_errs) / max(pos_errs)),
            "max20_ratio_xi0_over_pos1": float(max(xi0_errs) / max(pos_errs)),
            "bessel_map_inv_res": float(inv_res),
        }
    return out


def _eval_4d_balanced_static_shear_pol(
    pts: np.ndarray, Ls: list[float], ell: float, m0: float, r_W: float, pol: str, eps: float
) -> tuple[float, float, float]:
    N = pts.shape[0]
    Ls_arr = np.array(Ls, dtype=np.float64)[None, None, :]
    dx = _min_image_box(pts[None, :, :] - pts[:, None, :], Ls_arr)
    Vol = float(np.prod(Ls))
    c_uv_b = 2.0 / (ell * ell) + m0 * m0
    c_uv_f = (m0 + r_W / ell) ** 2
    g_dirs, _ = _gamma_mats(4)
    g0, g1, g2, g3 = g_dirs
    g4 = np.block([[np.eye(2), np.zeros((2, 2))], [np.zeros((2, 2)), -np.eye(2)]]).astype(np.complex128)
    idx = np.arange(N)

    def _f(ev: float) -> tuple[float, float, float]:
        if pol == "plus":
            e0 = dx[:, :, 0]
            e1 = dx[:, :, 1] * math.exp(0.5 * ev)
            e2 = dx[:, :, 2] * math.exp(-0.5 * ev)
            e3 = dx[:, :, 3]
        else:
            up = (dx[:, :, 1] + dx[:, :, 2]) / math.sqrt(2.0)
            um = (-dx[:, :, 1] + dx[:, :, 2]) / math.sqrt(2.0)
            e0 = dx[:, :, 0]
            e1 = (up * math.exp(0.5 * ev) - um * math.exp(-0.5 * ev)) / math.sqrt(2.0)
            e2 = (up * math.exp(0.5 * ev) + um * math.exp(-0.5 * ev)) / math.sqrt(2.0)
            e3 = dx[:, :, 3]
        d2 = e0 * e0 + e1 * e1 + e2 * e2 + e3 * e3
        K = np.exp(-d2 / (2.0 * ell * ell))
        np.fill_diagonal(K, 0.0)
        deg = np.sum(K, axis=1)
        inv_sq = 1.0 / np.sqrt(deg)
        Wn = K * inv_sq[:, None] * inv_sq[None, :]
        L_sc = (2.0 / (ell * ell)) * (np.eye(N) - Wn)
        e_sc = np.maximum(sla.eigvalsh(0.5 * (L_sc + L_sc.T)), 0.0)
        gb = 2.0 * float(np.sum(np.log((e_sc + m0 * m0) / c_uv_b))) / Vol
        E_m = e0[:, :, None, None] * g0 + e1[:, :, None, None] * g1 + e2[:, :, None, None] * g2 + e3[:, :, None, None] * g3
        Kb = (1j / (ell * ell)) * Wn[:, :, None, None] * E_m
        Wb = -(r_W / ell) * Wn[:, :, None, None] * g4
        Wb[idx, idx] += (m0 + r_W / ell) * g4
        HD = (Kb + Wb).transpose(0, 2, 1, 3).reshape(4 * N, 4 * N)
        ef = sla.eigvalsh(0.5 * (HD + HD.conj().T))
        gf = -0.5 * float(np.sum(np.log(np.maximum(ef * ef, 1e-30) / c_uv_f))) / Vol
        return gb, gf, gb + gf

    vp, v0, vm = _f(eps), _f(0.0), _f(-eps)
    return (
        float((vp[0] - 2.0 * v0[0] + vm[0]) / (eps * eps)),
        float((vp[1] - 2.0 * v0[1] + vm[1]) / (eps * eps)),
        float((vp[2] - 2.0 * v0[2] + vm[2]) / (eps * eps)),
    )


def _jackknife_ratio_se(num: np.ndarray, den: np.ndarray) -> float | None:
    n = num.size
    if n <= 1:
        return None
    s_num = float(np.sum(num))
    s_den = float(np.sum(den))
    jvals = []
    for i in range(n):
        dn = s_den - float(den[i])
        if abs(dn) <= 1e-18:
            return None
        jvals.append((s_num - float(num[i])) / dn)
    arr = np.asarray(jvals, dtype=np.float64)
    jm = float(np.mean(arr))
    return float(math.sqrt(((n - 1.0) / n) * float(np.sum((arr - jm) ** 2))))


def _jackknife_fn_se(H_arr: np.ndarray, fn) -> float | None:
    n = H_arr.shape[0]
    if n <= 1:
        return None
    s_all = np.sum(H_arr, axis=0)
    jvals = []
    for i in range(n):
        m_i = (s_all - H_arr[i]) / float(n - 1)
        v = fn(m_i)
        if v is None or not math.isfinite(v):
            return None
        jvals.append(v)
    arr = np.asarray(jvals, dtype=np.float64)
    jm = float(np.mean(arr))
    return float(math.sqrt(((n - 1.0) / n) * float(np.sum((arr - jm) ** 2))))


def _summarize_hessian_samples(H_arr: np.ndarray, dv: int, q: float) -> dict[str, Any]:
    ns = H_arr.shape[0]
    mc = [float(x) for x in np.mean(H_arr, axis=0)]
    sec = [float(x) for x in (np.std(H_arr, axis=0, ddof=1) / math.sqrt(ns))]
    hpp, hps, hss = mc
    det_h = hpp * hss - hps * hps
    det_se = _jackknife_fn_se(H_arr, lambda m: float(m[0] * m[2] - m[1] * m[1]))
    z_ps = hps / sec[1] if sec[1] > 1e-18 else 0.0
    z_pp = hpp / sec[0] if sec[0] > 1e-18 else 0.0
    hpp_over_hps = (float(hpp / hps) if abs(hps) > 1e-18 else None)
    hss_over_hps = (float(hss / hps) if abs(hps) > 1e-18 else None)
    hss_over_hps_se = _jackknife_ratio_se(H_arr[:, 2], H_arr[:, 1])
    gam = (float(hps / hss) if (dv > 2 and abs(hss) > 1e-18) else None)
    gam_se = _jackknife_ratio_se(H_arr[:, 1], H_arr[:, 2]) if dv > 2 else None
    m_ind = -2.0 * hps / ((dv - 1) * q * q) if q > 0.0 else 0.0
    eff_stiff = (float(hpp - (hps * hps) / hss) if abs(hss) > 1e-18 else None)
    eff_stiff_se = _jackknife_fn_se(H_arr, lambda m: (float(m[0] - (m[1] * m[1]) / m[2]) if abs(m[2]) > 1e-18 else None))
    return {
        "mean": mc,
        "se": sec,
        "det_H": float(det_h),
        "det_H_se": det_se,
        "z_H_ps": float(z_ps),
        "z_H_pp": float(z_pp),
        "H_pp_over_H_ps": hpp_over_hps,
        "H_ss_over_H_ps": hss_over_hps,
        "H_ss_over_H_ps_se": hss_over_hps_se,
        "gamma": gam,
        "gamma_se": gam_se,
        "M_ind": float(m_ind),
        "eff_stiff_phi": eff_stiff,
        "eff_stiff_phi_se": eff_stiff_se,
    }


def _summarize_rgg_pair(
    res0: list[tuple[np.ndarray, np.ndarray, float, float]],
    resq: list[tuple[np.ndarray, np.ndarray, float, float]],
    D: int,
    Ls: list[float],
    N: int,
    ell: float,
    m0: float,
    r_W: float,
    a_cut: float,
    q: float,
    remap_z: bool,
    use_c0: bool,
    xi: float,
    eps: float,
) -> dict[str, Any]:
    dv = D - 1
    ns = len(resq)
    out: dict[str, Any] = {
        "D": int(D),
        "d": int(dv),
        "N": int(N),
        "Ls": [float(x) for x in Ls],
        "rho": float(N / float(np.prod(Ls))),
        "ell": float(ell),
        "m0": float(m0),
        "r_W": float(r_W),
        "a_cut": float(a_cut),
        "q": float(q),
        "remap_z": bool(remap_z),
        "use_c0": bool(use_c0),
        "xi": float(xi),
        "eps": float(eps),
        "n_seeds": int(ns),
        "seed_ids": list(range(ns)),
        "mean_deg": float(np.mean([r[2] for r in resq])),
        "max_bessel_inv_res": float(max(max(r[3] for r in resq), max(r[3] for r in res0))),
    }
    for mname, mi in [("trlog", 0), ("smooth_k0", 1)]:
        H0 = np.array([r[mi] for r in res0], dtype=np.float64)
        Hq = np.array([r[mi] for r in resq], dtype=np.float64)
        Hsub = Hq - 0.5 * H0
        sp_dict: dict[str, Any] = {}
        for sname, si in [("sc", 0), ("dirac", 1), ("mult", 2)]:
            sp_dict[sname] = {
                "raw": _summarize_hessian_samples(Hq[:, si, :], dv, q),
                "H0": _summarize_hessian_samples(H0[:, si, :], dv, 0.0),
                "sub": _summarize_hessian_samples(Hsub[:, si, :], dv, q),
                "H0_seeds": [[float(v) for v in row] for row in H0[:, si, :]],
                "Hq_seeds": [[float(v) for v in row] for row in Hq[:, si, :]],
            }
        out[mname] = sp_dict
    return out


def _paired_gamma_and_mind_diff(
    blk_main: dict[str, Any], blk_ctrl: dict[str, Any], mn: str
) -> dict[str, Any]:
    """Compute exact paired difference on matching leading seeds (0..n_ctrl-1) with safe zero-denominator guards (R3-M5)."""
    ns = int(blk_ctrl["n_seeds"])
    dv = int(blk_main["d"])
    q_m = float(blk_main["q"])
    q_c = float(blk_ctrl["q"])
    A_m = np.array(blk_main[mn]["mult"]["Hq_seeds"][:ns], dtype=np.float64)
    A_c = np.array(blk_ctrl[mn]["mult"]["Hq_seeds"][:ns], dtype=np.float64)
    s_m = _summarize_hessian_samples(A_m, dv, q_m)
    s_c = _summarize_hessian_samples(A_c, dv, q_c)
    mg = s_m["gamma"]
    cg = s_c["gamma"]
    d_gam: float | None = (float(cg - mg) if (mg is not None and cg is not None) else None)
    # Paired delete-one jackknife SE on gamma_c - gamma_m (guarding every delete-one denominator)
    d_gam_se: float | None = None
    if ns > 1 and mg is not None and cg is not None:
        j_dg: list[float] = []
        sm_all, sc_all = np.sum(A_m, axis=0), np.sum(A_c, axis=0)
        ok_jk = True
        for i in range(ns):
            mm = (sm_all - A_m[i]) / float(ns - 1)
            mc = (sc_all - A_c[i]) / float(ns - 1)
            if abs(float(mm[2])) <= 1e-18 or abs(float(mc[2])) <= 1e-18:
                ok_jk = False
                break
            j_dg.append(float(mc[1] / mc[2] - mm[1] / mm[2]))
        if ok_jk and len(j_dg) == ns:
            arr_j = np.asarray(j_dg, dtype=np.float64)
            d_gam_se = float(math.sqrt(((ns - 1.0) / ns) * float(np.sum((arr_j - np.mean(arr_j)) ** 2))))
    mind_m_seeds = -2.0 * A_m[:, 1] / ((dv - 1) * q_m * q_m) if q_m > 0.0 else np.zeros(ns, dtype=np.float64)
    mind_c_seeds = -2.0 * A_c[:, 1] / ((dv - 1) * q_c * q_c) if q_c > 0.0 else np.zeros(ns, dtype=np.float64)
    dm, dm_se = _mean_se(mind_c_seeds - mind_m_seeds)
    return {
        "n_paired_seeds": int(ns),
        "main_gamma_paired": (float(mg) if mg is not None else None),
        "ctrl_gamma": (float(cg) if cg is not None else None),
        "delta_gamma": d_gam,
        "delta_gamma_se": d_gam_se,
        "main_M_ind_paired": float(s_m["M_ind"]),
        "ctrl_M_ind": float(s_c["M_ind"]),
        "delta_M_ind": dm,
        "delta_M_ind_se": dm_se,
    }


def run_p53b2_finite_graphs(ex: cf.ProcessPoolExecutor) -> dict[str, Any]:
    spin_cov = _spin_covariance_and_rk4_checks()
    futs: dict[str, list[cf.Future]] = {}

    def _sub(
        key: str, tag: str, ns: int, N: int, Ls: list[float], ell: float,
        m0: float, rW: float, ac: float, qm: int, rz: bool, uc: bool, xi: float, eps: float = 0.04,
    ) -> None:
        futs[key] = [
            ex.submit(_rgg_seed_worker, (tag, s, N, Ls, ell, m0, rW, ac, qm, rz, uc, xi, eps))
            for s in range(ns)
        ]

    # 1) Main larger-L_perp finite-graph ensembles (16 seeds each)
    Ls3 = [6.0, 6.0, 8.0]
    _sub("d3_q0", "p53_d3_256", 16, 256, Ls3, 0.72, 1.2, 0.7, 0.75, 0, True, True, 1.0)
    _sub("d3_q1", "p53_d3_256", 16, 256, Ls3, 0.72, 1.2, 0.7, 0.75, 1, True, True, 1.0)

    Ls4 = [5.2, 5.2, 5.2, 7.2]
    _sub("d4_q0", "p53_d4_big", 16, 320, Ls4, 0.65, 1.4, 0.7, 0.65, 0, True, True, 1.0)
    _sub("d4_q1", "p53_d4_big", 16, 320, Ls4, 0.65, 1.4, 0.7, 0.65, 1, True, True, 1.0)

    Ls5 = [4.6, 4.6, 4.6, 4.6, 6.4]
    _sub("d5_q0", "p53_d5_big", 16, 320, Ls5, 0.62, 1.4, 0.7, 0.62, 0, True, True, 1.0)
    _sub("d5_q1", "p53_d5_big", 16, 320, Ls5, 0.62, 1.4, 0.7, 0.62, 1, True, True, 1.0)

    # 2) Unconfounded fixed-density L_perp scaling + fixed-box higher-density test (resolves R2-H1)
    Ls4_sm = [4.4, 4.4, 4.4, 7.2]   # N=194 -> identical rho=0.316, Lz=7.2, ell=0.65, a_cut=0.65
    _sub("d4_sm_q0", "p53_d4A_194", 8, 194, Ls4_sm, 0.65, 1.4, 0.7, 0.65, 0, True, True, 1.0)
    _sub("d4_sm_q1", "p53_d4A_194", 8, 194, Ls4_sm, 0.65, 1.4, 0.7, 0.65, 1, True, True, 1.0)
    _sub("d4_hi_q0", "p53_d4B_416", 8, 416, Ls4, 0.65, 1.4, 0.7, 0.65, 0, True, True, 1.0)
    _sub("d4_hi_q1", "p53_d4B_416", 8, 416, Ls4, 0.65, 1.4, 0.7, 0.65, 1, True, True, 1.0)

    Ls5_sm = [3.8, 3.8, 3.8, 3.8, 6.4]  # N=149 -> identical rho=0.112, Lz=6.4, ell=0.62, a_cut=0.62
    _sub("d5_sm_q0", "p53_d5A_149", 8, 149, Ls5_sm, 0.62, 1.4, 0.7, 0.62, 0, True, True, 1.0)
    _sub("d5_sm_q1", "p53_d5A_149", 8, 149, Ls5_sm, 0.62, 1.4, 0.7, 0.62, 1, True, True, 1.0)

    # 3) Strictly paired D=4 controls + 2x2 factorial (remap_z x use_c0) (resolves R2-M2)
    _sub("d4_nocpd_q0", "p53_d4_big", 16, 320, Ls4, 0.65, 1.4, 0.7, 0.65, 0, False, False, 1.0)
    _sub("d4_nocpd_q1", "p53_d4_big", 16, 320, Ls4, 0.65, 1.4, 0.7, 0.65, 1, False, False, 1.0)
    _sub("d4_fac_TF_q1", "p53_d4_big", 8, 320, Ls4, 0.65, 1.4, 0.7, 0.65, 1, True, False, 1.0)
    _sub("d4_fac_FT_q1", "p53_d4_big", 8, 320, Ls4, 0.65, 1.4, 0.7, 0.65, 1, False, True, 1.0)
    _sub("d4_xi0_q1", "p53_d4_big", 8, 320, Ls4, 0.65, 1.4, 0.7, 0.65, 1, True, True, 0.0)
    _sub("d4_xin1_q1", "p53_d4_big", 8, 320, Ls4, 0.65, 1.4, 0.7, 0.65, 1, True, True, -1.0)
    _sub("d4_q2_q1", "p53_d4_big", 8, 320, Ls4, 0.65, 1.4, 0.7, 0.65, 2, True, True, 1.0)
    _sub("d4_rw05_q0", "p53_d4_big", 8, 320, Ls4, 0.65, 1.4, 0.5, 0.65, 0, True, True, 1.0)
    _sub("d4_rw05_q1", "p53_d4_big", 8, 320, Ls4, 0.65, 1.4, 0.5, 0.65, 1, True, True, 1.0)
    _sub("d4_eps02_q0", "p53_d4_big", 8, 320, Ls4, 0.65, 1.4, 0.7, 0.65, 0, True, True, 1.0, 0.02)
    _sub("d4_eps02_q1", "p53_d4_big", 8, 320, Ls4, 0.65, 1.4, 0.7, 0.65, 1, True, True, 1.0, 0.02)

    # 4) Balanced n_s = 2 n_f Crystal 4^4 vs per-seed balanced RGG static shear (resolves R2-M2 & R2-H4)
    Ls_crys = [5.4, 5.4, 5.4, 5.4]
    c_pts = _crystal_4d(4, Ls_crys)
    c_plus = _eval_4d_balanced_static_shear_pol(c_pts, Ls_crys, 0.65, 1.4, 0.7, "plus", 0.04)
    c_cross = _eval_4d_balanced_static_shear_pol(c_pts, Ls_crys, 0.65, 1.4, 0.7, "cross", 0.04)
    r_p_sc, r_x_sc, r_p_di, r_x_di, r_p_m, r_x_m = [], [], [], [], [], []
    for s in range(8):
        rp = _det_uniform_box(f"p53_crys_rgg_s{s}", 256, Ls_crys)
        vp = _eval_4d_balanced_static_shear_pol(rp, Ls_crys, 0.65, 1.4, 0.7, "plus", 0.04)
        vx = _eval_4d_balanced_static_shear_pol(rp, Ls_crys, 0.65, 1.4, 0.7, "cross", 0.04)
        r_p_sc.append(vp[0]); r_x_sc.append(vx[0])
        r_p_di.append(vp[1]); r_x_di.append(vx[1])
        r_p_m.append(vp[2]); r_x_m.append(vx[2])
    mp_sc, sep_sc = _mean_se(r_p_sc); mx_sc, sex_sc = _mean_se(r_x_sc)
    mp_di, sep_di = _mean_se(r_p_di); mx_di, sex_di = _mean_se(r_x_di)
    mp_m, sep_m = _mean_se(r_p_m); mx_m, sex_m = _mean_se(r_x_m)

    got = {k: [f.result() for f in fl] for k, fl in futs.items()}
    q3, q4, q5 = 2.0 * math.pi / Ls3[-1], 2.0 * math.pi / Ls4[-1], 2.0 * math.pi / Ls5[-1]

    blk_d4 = _summarize_rgg_pair(got["d4_q0"], got["d4_q1"], 4, Ls4, 320, 0.65, 1.4, 0.7, 0.65, q4, True, True, 1.0, 0.04)
    blk_nc = _summarize_rgg_pair(got["d4_nocpd_q0"], got["d4_nocpd_q1"], 4, Ls4, 320, 0.65, 1.4, 0.7, 0.65, q4, False, False, 1.0, 0.04)
    blk_tf = _summarize_rgg_pair(got["d4_nocpd_q0"][:8], got["d4_fac_TF_q1"], 4, Ls4, 320, 0.65, 1.4, 0.7, 0.65, q4, True, False, 1.0, 0.04)
    blk_ft = _summarize_rgg_pair(got["d4_q0"][:8], got["d4_fac_FT_q1"], 4, Ls4, 320, 0.65, 1.4, 0.7, 0.65, q4, False, True, 1.0, 0.04)
    blk_x0 = _summarize_rgg_pair(got["d4_q0"][:8], got["d4_xi0_q1"], 4, Ls4, 320, 0.65, 1.4, 0.7, 0.65, q4, True, True, 0.0, 0.04)
    blk_xn = _summarize_rgg_pair(got["d4_q0"][:8], got["d4_xin1_q1"], 4, Ls4, 320, 0.65, 1.4, 0.7, 0.65, q4, True, True, -1.0, 0.04)
    blk_q2 = _summarize_rgg_pair(got["d4_q0"][:8], got["d4_q2_q1"], 4, Ls4, 320, 0.65, 1.4, 0.7, 0.65, 2.0 * q4, True, True, 1.0, 0.04)
    blk_rw = _summarize_rgg_pair(got["d4_rw05_q0"], got["d4_rw05_q1"], 4, Ls4, 320, 0.65, 1.4, 0.5, 0.65, q4, True, True, 1.0, 0.04)
    blk_ep = _summarize_rgg_pair(got["d4_eps02_q0"], got["d4_eps02_q1"], 4, Ls4, 320, 0.65, 1.4, 0.7, 0.65, q4, True, True, 1.0, 0.02)

    paired_cmp = {
        cname: {mn: _paired_gamma_and_mind_diff(blk_d4, cblk, mn) for mn in ("trlog", "smooth_k0")}
        for cname, cblk in [
            ("coord_fixed_16s", blk_nc),
            ("factorial_remapT_c0F_8s", blk_tf),
            ("factorial_remapF_c0T_8s", blk_ft),
            ("xi0_8s", blk_x0),
            ("xi_neg1_8s", blk_xn),
            ("q2_uv_8s", blk_q2),
            ("rW0p5_8s", blk_rw),
            ("eps0p02_8s", blk_ep),
        ]
    }

    return {
        "spin_covariance_and_rk4": spin_cov,
        "D3_N256_Lz8": _summarize_rgg_pair(got["d3_q0"], got["d3_q1"], 3, Ls3, 256, 0.72, 1.2, 0.7, 0.75, q3, True, True, 1.0, 0.04),
        "D4_N320_Lp5p2_Lz7p2": blk_d4,
        "D5_N320_Lp4p6_Lz6p4": _summarize_rgg_pair(got["d5_q0"], got["d5_q1"], 5, Ls5, 320, 0.62, 1.4, 0.7, 0.62, q5, True, True, 1.0, 0.04),
        "D4_fixed_rho_small_Lp4p4_N194": _summarize_rgg_pair(got["d4_sm_q0"], got["d4_sm_q1"], 4, Ls4_sm, 194, 0.65, 1.4, 0.7, 0.65, q4, True, True, 1.0, 0.04),
        "D4_fixed_box_hi_rho_Lp5p2_N416": _summarize_rgg_pair(got["d4_hi_q0"], got["d4_hi_q1"], 4, Ls4, 416, 0.65, 1.4, 0.7, 0.65, q4, True, True, 1.0, 0.04),
        "D5_fixed_rho_small_Lp3p8_N149": _summarize_rgg_pair(got["d5_sm_q0"], got["d5_sm_q1"], 5, Ls5_sm, 149, 0.62, 1.4, 0.7, 0.62, q5, True, True, 1.0, 0.04),
        "D4_matched_coord_fixed_control": blk_nc,
        "D4_factorial_remapT_c0F": blk_tf,
        "D4_factorial_remapF_c0T": blk_ft,
        "D4_matched_xi0_control": blk_x0,
        "D4_matched_xi_neg1_control": blk_xn,
        "D4_matched_q2_uv": blk_q2,
        "D4_matched_rW0p5_sensitivity": blk_rw,
        "D4_matched_eps0p02_sensitivity": blk_ep,
        "paired_comparisons_vs_main_D4": paired_cmp,
        "crystal_4d_vs_rgg_static_shear": {
            "L": 5.4,
            "ell": 0.65,
            "m0": 1.4,
            "r_W": 0.7,
            "n_rgg_seeds": 8,
            "crystal_sc_plus": c_plus[0],
            "crystal_sc_cross": c_cross[0],
            "crystal_dirac_plus": c_plus[1],
            "crystal_dirac_cross": c_cross[1],
            "crystal_mult_plus": c_plus[2],
            "crystal_mult_cross": c_cross[2],
            "crystal_mult_opposite_sign": bool(c_plus[2] * c_cross[2] < 0.0),
            "rgg_sc_plus_seeds": r_p_sc,
            "rgg_sc_cross_seeds": r_x_sc,
            "rgg_dirac_plus_seeds": r_p_di,
            "rgg_dirac_cross_seeds": r_x_di,
            "rgg_mult_plus_seeds": r_p_m,
            "rgg_mult_cross_seeds": r_x_m,
            "rgg_sc_plus_mean": mp_sc,
            "rgg_sc_plus_se": sep_sc,
            "rgg_sc_cross_mean": mx_sc,
            "rgg_sc_cross_se": sex_sc,
            "rgg_dirac_plus_mean": mp_di,
            "rgg_dirac_plus_se": sep_di,
            "rgg_dirac_cross_mean": mx_di,
            "rgg_dirac_cross_se": sex_di,
            "rgg_mult_plus_mean": mp_m,
            "rgg_mult_plus_se": sep_m,
            "rgg_mult_cross_mean": mx_m,
            "rgg_mult_cross_se": sex_m,
        },
    }


# ==============================================================================
# P53B.3: (G5a) STATIONARY INDUCED-METRIC PACKET & STRIPE-OPTICS (MATCHED dt/q)
#         (G5b) LIVE SELF-CONSISTENT TWO-BODY RECIPROCAL PDE + FROZEN CONTROL
#         (G6)  PRESCRIBED STRONG-FIELD COMPATIBILITY BENCHMARK
# ==============================================================================


def _solve_backreacted_potentials_from_hessians(
    mode_hessians: list[tuple[float, float, float, float]],
    L_box: float,
    sigma_src: float,
    amp_scale: float,
) -> dict[str, Any]:
    modes_out: list[dict[str, float]] = []
    for qm, hpp, hps, hss in mode_hessians:
        rho_m = amp_scale * math.exp(-0.5 * (qm * sigma_src) ** 2)
        det = hpp * hss - hps * hps
        phi_m = (-rho_m * hss) / det
        psi_m = (+rho_m * hps) / det
        u_m = -phi_m
        v_m = +psi_m
        modes_out.append(
            {
                "q": float(qm),
                "rho_m": float(rho_m),
                "U_m": float(u_m),
                "V_m": float(v_m),
                "gamma_m": (float(v_m / u_m) if abs(u_m) > 1e-18 else None),
            }
        )
    u_sum = sum(m["U_m"] for m in modes_out)
    v_sum = sum(m["V_m"] for m in modes_out)
    return {
        "L_box": float(L_box),
        "sigma_src": float(sigma_src),
        "modes": modes_out,
        "U_at_origin": float(u_sum),
        "V_at_origin": float(v_sum),
        "gamma_at_origin": (float(v_sum / u_sum) if abs(u_sum) > 1e-18 else None),
    }


def _evolve_1d_trapped_packet_in_metric(
    modes: list[dict[str, float]],
    L_box: float,
    N_grid: int,
    z_start: float,
    t_end: float,
    n_steps: int,
    m_w: float = 10.0,
    sig_p: float = 1.00,
) -> dict[str, Any]:
    dz = L_box / N_grid
    z = np.linspace(-0.5 * L_box, 0.5 * L_box, N_grid, endpoint=False)
    U = np.zeros(N_grid, dtype=np.float64)
    V = np.zeros(N_grid, dtype=np.float64)
    dU_dz = np.zeros(N_grid, dtype=np.float64)
    for m in modes:
        qm = m["q"]
        U += m["U_m"] * np.cos(qm * z)
        V += m["V_m"] * np.cos(qm * z)
        dU_dz += -qm * m["U_m"] * np.sin(qm * z)

    N_f = np.exp(-U)
    a_f = np.exp(-V)
    c_f = N_f * a_f
    c_mid = 0.5 * (c_f + np.roll(c_f, -1))
    env = np.exp(-0.5 * ((z - z_start) / sig_p) ** 2)
    psi = env.astype(np.complex128)
    inv_c = 1.0 / c_f
    mass2 = (N_f**2) * (m_w**2)
    inv_dz2 = 1.0 / (dz * dz)

    def _accel(arr: np.ndarray) -> np.ndarray:
        dp = np.roll(arr, -1) - arr
        flux = c_mid * dp
        div = (flux - np.roll(flux, 1)) * inv_dz2
        return c_f * div - mass2 * arr

    pi = (-1j * N_f * m_w) * psi
    dt = t_end / n_steps

    def _observables(arr: np.ndarray, vel: np.ndarray) -> tuple[float, float, float]:
        q_pos = -np.imag(np.conj(arr) * vel) * inv_c
        q_tot = float(np.sum(q_pos) * dz)
        zc = float(np.sum(z * q_pos) * dz / q_tot)
        dp = np.roll(arr, -1) - arr
        en = float(
            0.5 * np.sum(inv_c * (np.abs(vel) ** 2) + c_mid * (np.abs(dp) ** 2) * inv_dz2 + inv_c * mass2 * (np.abs(arr) ** 2)) * dz
        )
        return zc, q_tot, en

    z0_c, q0, e0 = _observables(psi, pi)
    acc = _accel(psi)
    t_hist = [0.0]
    z_hist = [z0_c]
    for step in range(1, n_steps + 1):
        pi_half = pi + 0.5 * dt * acc
        psi = psi + dt * pi_half
        acc = _accel(psi)
        pi = pi_half + 0.5 * dt * acc
        if step % (n_steps // 20) == 0:
            zc_s, _, _ = _observables(psi, pi)
            t_hist.append(step * dt)
            z_hist.append(zc_s)

    zf_c, qf, ef = _observables(psi, pi)
    poly = np.polyfit(np.array(t_hist), np.array(z_hist), 2)
    a_meas = float(2.0 * poly[0])
    w0 = -np.imag(np.conj(env) * (-1j * N_f * m_w * env)) * inv_c
    a_pred = float(np.sum(w0 * (c_f**2) * dU_dz) / np.sum(w0))
    return {
        "N_grid": int(N_grid),
        "L_box": float(L_box),
        "m_w": float(m_w),
        "sig_p": float(sig_p),
        "t_end": float(t_end),
        "n_steps": int(n_steps),
        "init_type": "local_rest_frequency_approximation",
        "z_start": float(z0_c),
        "z_end": float(zf_c),
        "dz_shift": float(zf_c - z0_c),
        "a_meas": a_meas,
        "a_pred_from_U_grad": a_pred,
        "a_ratio": (float(a_meas / a_pred) if abs(a_pred) > 1e-12 else None),
        "attractive_toward_mass1": bool(a_meas < 0.0 and (zf_c - z0_c) < 0.0),
        "Q_rel_drift": float(abs(qf - q0) / abs(q0)),
        "E_rel_drift": float(abs(ef - e0) / abs(e0)),
    }


def _evolve_2d_stripe_optics_in_metric(
    modes: list[dict[str, float]],
    L_box: float,
    N_grid: int,
    y_impact: float,
    t_flight: float,
    n_steps: int,
    Lx: float = 32.0,
    x0: float = -4.0,
    k0: float = 7.0,
    sx_p: float = 2.2,
    sy_p: float = 1.2,
) -> dict[str, Any]:
    """
    2D scalar wave packet in a periodic refractive stripe c(y) = exp(-(U(y) + V(y))).
    Uses an explicit caller-supplied n_steps shared identically by every curved/flat
    pair (eliminating temporal-dispersion mismatch, R2-M3), exact synchronized Verlet
    forward velocity, and spectral backward-branch decomposition in Fourier space.
    """
    Nx = N_grid
    Ny = N_grid // 2
    dx = Lx / Nx
    dy = L_box / Ny
    x = np.linspace(-0.5 * Lx, 0.5 * Lx, Nx, endpoint=False)
    y = np.linspace(-0.5 * L_box, 0.5 * L_box, Ny, endpoint=False)

    U_y = np.zeros(Ny, dtype=np.float64)
    V_y = np.zeros(Ny, dtype=np.float64)
    dU_dy = np.zeros(Ny, dtype=np.float64)
    dV_dy = np.zeros(Ny, dtype=np.float64)
    for m in modes:
        qm = m["q"]
        U_y += m["U_m"] * np.cos(qm * y)
        V_y += m["V_m"] * np.cos(qm * y)
        dU_dy += -qm * m["U_m"] * np.sin(qm * y)
        dV_dy += -qm * m["V_m"] * np.sin(qm * y)

    c_y = np.exp(-(U_y + V_y))
    c_ymid = 0.5 * (c_y + np.roll(c_y, -1))
    inv_c = (1.0 / c_y)[None, :]
    c_2d = c_y[None, :]
    c_ymid_2d = c_ymid[None, :]
    inv_dx2 = 1.0 / (dx * dx)
    inv_dy2 = 1.0 / (dy * dy)

    X, Y = np.meshgrid(x, y, indexing="ij")
    env = np.exp(-0.5 * ((X - x0) / sx_p) ** 2 - 0.5 * ((Y - y_impact) / sy_p) ** 2)
    phi0 = np.real(env * np.exp(1j * k0 * (X - x0)))

    kx_f = 2.0 * math.pi * np.fft.fftfreq(Nx, d=dx)
    ky_f = 2.0 * math.pi * np.fft.fftfreq(Ny, d=dy)
    om_k = np.sqrt(
        (2.0 * np.sin(0.5 * kx_f[:, None] * dx) / dx) ** 2
        + (2.0 * np.sin(0.5 * ky_f[None, :] * dy) / dy) ** 2
    )
    iy_imp = int(np.argmin(np.abs(y - y_impact)))
    c_imp = float(c_y[iy_imp])
    dt = t_flight / n_steps
    arg_v = np.clip(0.5 * dt * c_imp * om_k, 0.0, 0.999)
    om_verlet = (2.0 / dt) * np.arcsin(arg_v)
    v_sync = np.sin(om_verlet * dt) / dt
    phi_hat = np.fft.fft2(phi0)
    sign_kx = np.where(kx_f[:, None] >= 0.0, 1.0, -1.0)
    pi0 = np.real(np.fft.ifft2((-1j * sign_kx * v_sync) * phi_hat))

    # Fast exact Fourier-x transverse recurrence (mathematically identical to 2D grid Verlet to ~1e-15).
    # Because c(y) is independent of x, each real-FFT x-mode decouples cleanly.
    kx_r = 2.0 * math.pi * np.fft.rfftfreq(Nx, d=dx)
    lap_x_eigs = -((2.0 * np.sin(0.5 * kx_r * dx) / dx) ** 2)[:, None]  # (Nx//2+1, 1)
    F_hat = np.fft.rfft(phi0, axis=0)
    P_hat = np.fft.rfft(pi0, axis=0)

    def _accel_rfft(arr_h: np.ndarray) -> np.ndarray:
        dy_p = np.roll(arr_h, -1, axis=1) - arr_h
        flux_y = c_ymid_2d * dy_p
        div_y = (flux_y - np.roll(flux_y, 1, axis=1)) * inv_dy2
        return c_2d * (c_2d * (lap_x_eigs * arr_h) + div_y)

    def _obs(arr: np.ndarray, vel: np.ndarray) -> tuple[float, float, float, float, float]:
        dx_p = np.roll(arr, -1, axis=0) - arr
        dy_p = np.roll(arr, -1, axis=1) - arr
        ex_link = c_2d * (dx_p * dx_p) * inv_dx2
        ey_link = c_ymid_2d * (dy_p * dy_p) * inv_dy2
        eden = 0.5 * (
            inv_c * (vel * vel)
            + 0.5 * (ex_link + np.roll(ex_link, 1, axis=0))
            + 0.5 * (ey_link + np.roll(ey_link, 1, axis=1))
        )
        etot = float(np.sum(eden) * dx * dy)
        xc = float(np.sum(X * eden) * dx * dy / etot)
        yc = float(np.sum(Y * eden) * dx * dy / etot)
        bmask = X < (x0 - 2.5 * sx_p)
        tail_frac = float(np.sum(eden[bmask]) * dx * dy / etot)
        # Exact spectral backward-branch energy fraction (using impact-point reference speed c_imp)
        fh = np.fft.fft2(arr)
        ph = np.fft.fft2(vel)
        nz_m = v_sync > 1e-12
        # Forward branch satisfies ph = -i * sign_kx * v_sync * fh; backward satisfies +i * sign_kx * v_sync * fh
        amp_fwd = np.where(nz_m, 0.5 * (ph + (-1j * sign_kx * v_sync) * fh), 0.0)
        amp_bwd = np.where(nz_m, 0.5 * (ph - (-1j * sign_kx * v_sync) * fh), 0.0)
        efwd = float(np.sum(np.abs(amp_fwd) ** 2))
        ebwd = float(np.sum(np.abs(amp_bwd) ** 2))
        spec_bwd = ebwd / (efwd + ebwd) if (efwd + ebwd) > 1e-30 else 0.0
        return xc, yc, etot, tail_frac, spec_bwd

    xc0, yc0, e0, _, _ = _obs(phi0, pi0)
    acc_h = _accel_rfft(F_hat)
    for _ in range(n_steps):
        P_half = P_hat + 0.5 * dt * acc_h
        F_hat = F_hat + dt * P_half
        acc_h = _accel_rfft(F_hat)
        P_hat = P_half + 0.5 * dt * acc_h
    phi_f = np.fft.irfft(F_hat, n=Nx, axis=0)
    pi_f = np.fft.irfft(P_hat, n=Nx, axis=0)
    xcf, ycf, ef, tail_frac, spec_bwd = _obs(phi_f, pi_f)

    w_y = np.sum(env * env, axis=0)
    w_y = w_y / np.sum(w_y)
    mean_dU = float(np.sum(w_y * dU_dy))
    mean_dV = float(np.sum(w_y * dV_dy))
    mean_U = float(np.sum(w_y * U_y))
    dy_1x_wkb = 0.5 * (t_flight**2) * mean_dU
    dy_full_wkb = 0.5 * (t_flight**2) * (mean_dU + mean_dV)
    dx_1x_wkb = -t_flight * mean_U
    return {
        "Nx": int(Nx),
        "Ny": int(Ny),
        "n_steps": int(n_steps),
        "L_box": float(L_box),
        "Lx": float(Lx),
        "t_flight": float(t_flight),
        "y_impact": float(y_impact),
        "y_start": float(yc0),
        "y_end": float(ycf),
        "dy_meas": float(ycf - yc0),
        "x_travel": float(xcf - xc0),
        "mean_U": float(mean_U),
        "dy_1x_wkb": float(dy_1x_wkb),
        "dy_full_wkb": float(dy_full_wkb),
        "dx_1x_wkb": float(dx_1x_wkb),
        "stripe_disp_vs_1x_wkb": (float((ycf - yc0) / dy_1x_wkb) if abs(dy_1x_wkb) > 1e-12 else None),
        "E_rel_drift": float(abs(ef - e0) / abs(e0)),
        "spatial_tail_energy_frac": float(tail_frac),
        "spectral_backward_branch_frac": float(spec_bwd),
    }


def _evolve_live_2body_reciprocal_pde(
    mode_hessians: list[tuple[float, float, float, float]],
    L_box: float,
    m1: float,
    m2: float,
    g_cpl: float,
    z1_0: float,
    z2_0: float,
    sig_p: float,
    t_end: float,
    N_grid: int = 512,
    n_steps: int = 1600,
    freeze_metric: bool = False,
) -> dict[str, Any]:
    """
    Live 1+1D two-body reciprocal trapped-packet backreaction PDE in canonical
    variables (Psi_k, P_k = (1/c) dPsi_k/dt) with centered link gradient energy
    (exact reflection symmetry -> R2-M4), 2-pass synchronized constraint update,
    explicitly archived spatial-stress-to-energy ratio (documenting the
    nonrelativistic density-only closure -> R2-H3), and optional freeze_metric
    control for direct live-vs-frozen discrimination.
    Fourier convention: rho_m = (2/L_box) int rho(z) cos/sin(q_m z) dz.
    """
    dz = L_box / N_grid
    z = np.linspace(-0.5 * L_box, 0.5 * L_box, N_grid, endpoint=False)
    inv_dz2 = 1.0 / (dz * dz)

    def _init_norm(z0: float, mw: float) -> np.ndarray:
        arr = np.exp(-0.5 * ((z - z0) / sig_p) ** 2).astype(np.complex128)
        dp = np.roll(arr, -1) - arr
        ef = float(0.5 * np.sum((mw * mw) * (np.abs(arr) ** 2) + (np.abs(dp) ** 2) * inv_dz2 + (mw * mw) * (np.abs(arr) ** 2)) * dz)
        return arr * math.sqrt(mw / ef)

    p1 = _init_norm(z1_0, m1)
    p2 = _init_norm(z2_0, m2)
    cos_m = np.array([np.cos(qm * z) for qm, *_ in mode_hessians], dtype=np.float64)
    sin_m = np.array([np.sin(qm * z) for qm, *_ in mode_hessians], dtype=np.float64)

    def _densities(q1: np.ndarray, P1c: np.ndarray, q2: np.ndarray, P2c: np.ndarray, Nc: np.ndarray, cc: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        cm = 0.5 * (cc + np.roll(cc, -1))
        g1 = cm * (np.abs(np.roll(q1, -1) - q1) ** 2) * inv_dz2
        g2 = cm * (np.abs(np.roll(q2, -1) - q2) ** 2) * inv_dz2
        g1_c = 0.5 * (g1 + np.roll(g1, 1))
        g2_c = 0.5 * (g2 + np.roll(g2, 1))
        k1 = cc * (np.abs(P1c) ** 2)
        k2 = cc * (np.abs(P2c) ** 2)
        m_1 = ((Nc * Nc) / cc) * (m1 * m1) * (np.abs(q1) ** 2)
        m_2 = ((Nc * Nc) / cc) * (m2 * m2) * (np.abs(q2) ** 2)
        e_tot = 0.5 * (k1 + g1_c + m_1 + k2 + g2_c + m_2)
        # Spatial metric derivative dH_m/dpsi = 0.5 * (-k - g + m) (archived to document nonrel closure)
        s_tot = 0.5 * (-k1 - g1_c + m_1 - k2 - g2_c + m_2)
        return g_cpl * e_tot, g_cpl * s_tot

    def _solve_metric(q1: np.ndarray, P1c: np.ndarray, q2: np.ndarray, P2c: np.ndarray, Nc: np.ndarray, cc: np.ndarray) -> tuple[np.ndarray, np.ndarray, float]:
        rho, s_psi = _densities(q1, P1c, q2, P2c, Nc, cc)
        U = np.zeros(N_grid, dtype=np.float64)
        V = np.zeros(N_grid, dtype=np.float64)
        e_norm2, s_norm2 = 0.0, 0.0
        for im, (_, hpp, hps, hss) in enumerate(mode_hessians):
            rc = (2.0 / L_box) * float(np.sum(rho * cos_m[im]) * dz)
            rs = (2.0 / L_box) * float(np.sum(rho * sin_m[im]) * dz)
            sc = (2.0 / L_box) * float(np.sum(s_psi * cos_m[im]) * dz)
            ss = (2.0 / L_box) * float(np.sum(s_psi * sin_m[im]) * dz)
            e_norm2 += rc * rc + rs * rs
            s_norm2 += sc * sc + ss * ss
            det = hpp * hss - hps * hps
            U += (rc * hss / det) * cos_m[im] + (rs * hss / det) * sin_m[im]
            V += (rc * hps / det) * cos_m[im] + (rs * hps / det) * sin_m[im]
        stress_ratio = math.sqrt(s_norm2 / e_norm2) if e_norm2 > 1e-30 else 0.0
        return U, V, stress_ratio

    N_f = np.ones(N_grid, dtype=np.float64)
    c_f = np.ones(N_grid, dtype=np.float64)
    init_stress_ratio = 0.0
    for _ in range(6):
        P1 = (-1j * (N_f / c_f) * m1) * p1
        P2 = (-1j * (N_f / c_f) * m2) * p2
        U, V, init_stress_ratio = _solve_metric(p1, P1, p2, P2, N_f, c_f)
        N_f = np.exp(-U)
        c_f = np.exp(-(U + V))
    P1 = (-1j * (N_f / c_f) * m1) * p1
    P2 = (-1j * (N_f / c_f) * m2) * p2
    U0 = U.copy()

    def _force(q_arr: np.ndarray, mw: float, Nc: np.ndarray, cc: np.ndarray) -> np.ndarray:
        cm = 0.5 * (cc + np.roll(cc, -1))
        dp = np.roll(q_arr, -1) - q_arr
        fl = cm * dp
        return (fl - np.roll(fl, 1)) * inv_dz2 - ((Nc * Nc) / cc) * (mw * mw) * q_arr

    def _obs(q1: np.ndarray, P1c: np.ndarray, q2: np.ndarray, P2c: np.ndarray) -> tuple[float, float, float, float]:
        qd1 = -np.imag(np.conj(q1) * P1c)
        qd2 = -np.imag(np.conj(q2) * P2c)
        Q1 = float(np.sum(qd1) * dz)
        Q2 = float(np.sum(qd2) * dz)
        return float(np.sum(z * qd1) * dz / Q1), float(np.sum(z * qd2) * dz / Q2), Q1, Q2

    z1_c0, z2_c0, Q1_0, Q2_0 = _obs(p1, P1, p2, P2)
    dt = t_end / n_steps
    f1 = _force(p1, m1, N_f, c_f)
    f2 = _force(p2, m2, N_f, c_f)
    t_h, z1_h, z2_h = [0.0], [z1_c0], [z2_c0]
    max_sync_res = 0.0
    for step in range(1, n_steps + 1):
        P1h = P1 + 0.5 * dt * f1
        P2h = P2 + 0.5 * dt * f2
        p1 = p1 + dt * (c_f * P1h)
        p2 = p2 + dt * (c_f * P2h)
        if not freeze_metric:
            # 5-pass integer-step fixed-point synchronization of (f, P, U, V) at t_{n+1} (resolves R3-M4)
            for _ in range(5):
                f1 = _force(p1, m1, N_f, c_f)
                f2 = _force(p2, m2, N_f, c_f)
                P1 = P1h + 0.5 * dt * f1
                P2 = P2h + 0.5 * dt * f2
                U, V, _ = _solve_metric(p1, P1, p2, P2, N_f, c_f)
                N_f = np.exp(-U)
                c_f = np.exp(-(U + V))
        f1 = _force(p1, m1, N_f, c_f)
        f2 = _force(p2, m2, N_f, c_f)
        P1 = P1h + 0.5 * dt * f1
        P2 = P2h + 0.5 * dt * f2
        if step % (n_steps // 20) == 0:
            c1, c2, _, _ = _obs(p1, P1, p2, P2)
            t_h.append(step * dt)
            z1_h.append(c1)
            z2_h.append(c2)
            if not freeze_metric:
                U_chk, _, _ = _solve_metric(p1, P1, p2, P2, N_f, c_f)
                max_sync_res = max(max_sync_res, float(np.max(np.abs(U_chk - U))))

    z1_cf, z2_cf, Q1_f, Q2_f = _obs(p1, P1, p2, P2)
    a1 = float(2.0 * np.polyfit(np.array(t_h), np.array(z1_h), 2)[0])
    a2 = float(2.0 * np.polyfit(np.array(t_h), np.array(z2_h), 2)[0])
    n3_den = abs(m1 * a1) + abs(m2 * a2)
    n3_err = float(abs(m1 * a1 + m2 * a2) / n3_den) if n3_den > 1e-18 else 1.0
    dsep = (z2_c0 - z1_c0) - (z2_cf - z1_cf)
    return {
        "L_box": float(L_box),
        "N_grid": int(N_grid),
        "n_steps": int(n_steps),
        "t_end": float(t_end),
        "m1": float(m1),
        "m2": float(m2),
        "g_cpl": float(g_cpl),
        "freeze_metric": bool(freeze_metric),
        "z1_start": float(z1_c0),
        "z1_end": float(z1_cf),
        "z2_start": float(z2_c0),
        "z2_end": float(z2_cf),
        "dsep_approach": float(dsep),
        "a1_meas": a1,
        "a2_meas": a2,
        "a2_over_a1": (float(a2 / a1) if abs(a1) > 1e-12 else None),
        "expected_a2_over_a1": float(-m1 / m2),
        "newton3_force_balance_err": n3_err,
        "mutually_attractive": bool(a1 > 0.0 and a2 < 0.0 and (z1_cf - z1_c0) > 0.0 and (z2_cf - z2_c0) < 0.0),
        "mutually_repulsive": bool(a1 < 0.0 and a2 > 0.0 and (z1_cf - z1_c0) < 0.0 and (z2_cf - z2_c0) > 0.0),
        "Q1_rel_drift": float(abs(Q1_f - Q1_0) / abs(Q1_0)),
        "Q2_rel_drift": float(abs(Q2_f - Q2_0) / abs(Q2_0)),
        "U_max_final": float(np.max(U)),
        "max_dU_from_t0": float(np.max(np.abs(U - U0))),
        "max_sync_field_res": float(max_sync_res),
        "init_spatial_stress_to_energy_ratio": float(init_stress_ratio),
    }


def _eval_g5a_case(
    name: str,
    modes_in: list[tuple[float, float, float, float]],
    L_box: float,
    sigma_src: float,
    amp_scale: float,
    z_drop: float,
    t_box: float,
    t_phot: float,
    n_steps_phot: int,
    m_w: float,
    sig_p: float,
    Lx: float,
    x0: float,
    k0: float,
    sx_p: float,
    sy_p: float,
    q_measured: float,
    n_grid_1d: int = 512,
    n_grid_2d: int = 384,
    override_modes: list[dict[str, float]] | None = None,
) -> dict[str, Any]:
    if override_modes is None:
        pot = _solve_backreacted_potentials_from_hessians(modes_in, L_box, sigma_src, amp_scale)
        modes = pot["modes"]
    else:
        modes = override_modes
        u0 = sum(m["U_m"] for m in modes)
        v0 = sum(m["V_m"] for m in modes)
        pot = {
            "L_box": float(L_box),
            "sigma_src": float(sigma_src),
            "modes": modes,
            "U_at_origin": float(u0),
            "V_at_origin": float(v0),
            "gamma_at_origin": (float(v0 / u0) if abs(u0) > 1e-18 else None),
        }
    box_res = _evolve_1d_trapped_packet_in_metric(modes, L_box, n_grid_1d, z_drop, t_box, 1600, m_w=m_w, sig_p=sig_p)
    phot_res = _evolve_2d_stripe_optics_in_metric(
        modes, L_box, n_grid_2d, z_drop, t_phot, n_steps_phot, Lx=Lx, x0=x0, k0=k0, sx_p=sx_p, sy_p=sy_p
    )
    return {
        "name": name,
        "q_measured": float(q_measured),
        "q_assigned": float(modes[0]["q"]),
        "potentials": pot,
        "trapped_packet_1d": box_res,
        "stripe_optics_2d": phot_res,
    }


def _g5a_matched_step_counts() -> dict[str, int]:
    """Fixed CFL-safe step counts shared identically by every curved/flat optical pair (R2-M3)."""
    return {
        "bloch_384": 170,
        "bloch_480": 212,
        "rgg_d4_384": 150,
        "rgg_d5_384": 168,
    }


def run_p53b3_live_backreaction(
    p53b1: dict[str, Any], p53b2: dict[str, Any], ex: cf.ProcessPoolExecutor
) -> dict[str, Any]:
    L_bl, sig_bl, z_bl = 16.0, 1.6, 3.5
    ns_map = _g5a_matched_step_counts()

    def _bloch_modes(row_list: list[dict[str, Any]], sp_key: str) -> list[tuple[float, float, float, float]]:
        return [
            (r["q"], r["species"][sp_key]["H_pp"], r["species"][sp_key]["H_ps"], r["species"][sp_key]["H_ss"])
            for r in row_list
        ]

    d4_mult_m = _bloch_modes(p53b1["D4_L16_modes_1_to_5"], "mult")
    d5_mult_m = _bloch_modes(p53b1["D5_L16_modes_1_to_5"], "mult")
    d4_dirac_m = _bloch_modes(p53b1["D4_L16_modes_1_to_5"], "dirac1")
    d4_sc4_m = _bloch_modes(p53b1["D4_L16_modes_1_to_5"], "sc4")

    def _amp(mlist: list[tuple[float, float, float, float]], Lb: float, ss: float) -> float:
        p0 = _solve_backreacted_potentials_from_hessians(mlist, Lb, ss, 1.0)
        return 0.008 / abs(p0["U_at_origin"])

    amp_d4 = _amp(d4_mult_m, L_bl, sig_bl)
    amp_d5 = _amp(d5_mult_m, L_bl, sig_bl)
    amp_dirac = _amp(d4_dirac_m, L_bl, sig_bl)
    amp_sc4 = _amp(d4_sc4_m, L_bl, sig_bl)

    b_d4 = p53b2["D4_N320_Lp5p2_Lz7p2"]
    b_d5 = p53b2["D5_N320_Lp4p6_Lz6p4"]
    b_nc = p53b2["D4_matched_coord_fixed_control"]
    b_tf = p53b2["D4_factorial_remapT_c0F"]
    b_ft = p53b2["D4_factorial_remapF_c0T"]
    L_d4, q_d4 = float(b_d4["Ls"][-1]), float(b_d4["q"])
    L_d5, q_d5 = float(b_d5["Ls"][-1]), float(b_d5["q"])

    h_rgg4_raw = b_d4["trlog"]["mult"]["raw"]["mean"]
    h_rgg5_raw = b_d5["trlog"]["mult"]["raw"]["mean"]
    h_nocpd_raw = b_nc["trlog"]["mult"]["raw"]["mean"]
    h_tf_raw = b_tf["trlog"]["mult"]["raw"]["mean"]
    h_ft_raw = b_ft["trlog"]["mult"]["raw"]["mean"]
    h_ws_raw = [-v for v in h_rgg4_raw]

    r1_d4_pot = _solve_backreacted_potentials_from_hessians(d4_mult_m, L_bl, sig_bl, amp_d4)
    r1_d5_pot = _solve_backreacted_potentials_from_hessians(d5_mult_m, L_bl, sig_bl, amp_d5)
    r2_override = [
        {"q": m["q"], "rho_m": m["rho_m"], "U_m": m["U_m"], "V_m": 0.0, "gamma_m": 0.0}
        for m in r1_d4_pot["modes"]
    ]
    flat_bl = [{"q": d4_mult_m[0][0], "rho_m": 0.0, "U_m": 0.0, "V_m": 0.0, "gamma_m": 0.0}]
    flat_d4 = [{"q": q_d4, "rho_m": 0.0, "U_m": 0.0, "V_m": 0.0, "gamma_m": 0.0}]
    flat_d5 = [{"q": q_d5, "rho_m": 0.0, "U_m": 0.0, "V_m": 0.0, "gamma_m": 0.0}]

    g5a_specs = [
        ("Rule1_Bloch_D4_Mult", d4_mult_m, L_bl, sig_bl, amp_d4, z_bl, 2.0, 4.5, ns_map["bloch_384"], 10.0, 1.0, 32.0, -4.0, 7.0, 2.2, 1.2, d4_mult_m[0][0], 512, 384, None),
        ("Rule1_Bloch_D5_Mult", d5_mult_m, L_bl, sig_bl, amp_d5, z_bl, 2.0, 4.5, ns_map["bloch_384"], 10.0, 1.0, 32.0, -4.0, 7.0, 2.2, 1.2, d5_mult_m[0][0], 512, 384, None),
        ("Rule1_FiniteRGG_D4_Raw", [(q_d4, *h_rgg4_raw)], L_d4, 0.1 * L_d4, _amp([(q_d4, *h_rgg4_raw)], L_d4, 0.1 * L_d4), 0.22 * L_d4, 1.2, 1.8, ns_map["rgg_d4_384"], 18.0, 0.075 * L_d4, 18.0, -2.0, 14.0, 1.2, 0.08 * L_d4, q_d4, 512, 384, None),
        ("Rule1_FiniteRGG_D5_Raw", [(q_d5, *h_rgg5_raw)], L_d5, 0.1 * L_d5, _amp([(q_d5, *h_rgg5_raw)], L_d5, 0.1 * L_d5), 0.22 * L_d5, 1.2, 1.8, ns_map["rgg_d5_384"], 18.0, 0.075 * L_d5, 18.0, -2.0, 14.0, 1.2, 0.08 * L_d5, q_d5, 512, 384, None),
        ("Rule2_WaitOnly_ImposedV0_D4", d4_mult_m, L_bl, sig_bl, amp_d4, z_bl, 2.0, 4.5, ns_map["bloch_384"], 10.0, 1.0, 32.0, -4.0, 7.0, 2.2, 1.2, d4_mult_m[0][0], 512, 384, r2_override),
        ("Control_FiniteRGG_CoordFixed_Raw", [(q_d4, *h_nocpd_raw)], L_d4, 0.1 * L_d4, _amp([(q_d4, *h_nocpd_raw)], L_d4, 0.1 * L_d4), 0.22 * L_d4, 1.2, 1.8, ns_map["rgg_d4_384"], 18.0, 0.075 * L_d4, 18.0, -2.0, 14.0, 1.2, 0.08 * L_d4, q_d4, 512, 384, None),
        ("Control_FiniteRGG_Fac_remapT_c0F_Raw", [(q_d4, *h_tf_raw)], L_d4, 0.1 * L_d4, _amp([(q_d4, *h_tf_raw)], L_d4, 0.1 * L_d4), 0.22 * L_d4, 1.2, 1.8, ns_map["rgg_d4_384"], 18.0, 0.075 * L_d4, 18.0, -2.0, 14.0, 1.2, 0.08 * L_d4, q_d4, 512, 384, None),
        ("Control_FiniteRGG_Fac_remapF_c0T_Raw", [(q_d4, *h_ft_raw)], L_d4, 0.1 * L_d4, _amp([(q_d4, *h_ft_raw)], L_d4, 0.1 * L_d4), 0.22 * L_d4, 1.2, 1.8, ns_map["rgg_d4_384"], 18.0, 0.075 * L_d4, 18.0, -2.0, 14.0, 1.2, 0.08 * L_d4, q_d4, 512, 384, None),
        ("Control_WrongSign_AntiGravity_D4", [(q_d4, *h_ws_raw)], L_d4, 0.1 * L_d4, _amp([(q_d4, *h_ws_raw)], L_d4, 0.1 * L_d4), 0.22 * L_d4, 1.2, 1.8, ns_map["rgg_d4_384"], 18.0, 0.075 * L_d4, 18.0, -2.0, 14.0, 1.2, 0.08 * L_d4, q_d4, 512, 384, None),
        ("Control_Bloch_1Dirac_Only", d4_dirac_m, L_bl, sig_bl, amp_dirac, z_bl, 2.0, 4.5, ns_map["bloch_384"], 10.0, 1.0, 32.0, -4.0, 7.0, 2.2, 1.2, d4_dirac_m[0][0], 512, 384, None),
        ("Control_Bloch_4RealSc_Only", d4_sc4_m, L_bl, sig_bl, amp_sc4, z_bl, 2.0, 4.5, ns_map["bloch_384"], 10.0, 1.0, 32.0, -4.0, 7.0, 2.2, 1.2, d4_sc4_m[0][0], 512, 384, None),
    ]
    f_g5a = [ex.submit(_eval_g5a_case, *sp_args) for sp_args in g5a_specs]

    f_fl_bl384 = ex.submit(_evolve_2d_stripe_optics_in_metric, flat_bl, L_bl, 384, z_bl, 4.5, ns_map["bloch_384"], 32.0, -4.0, 7.0, 2.2, 1.2)
    f_fl_bl480 = ex.submit(_evolve_2d_stripe_optics_in_metric, flat_bl, L_bl, 480, z_bl, 4.5, ns_map["bloch_480"], 32.0, -4.0, 7.0, 2.2, 1.2)
    f_fl_d4 = ex.submit(_evolve_2d_stripe_optics_in_metric, flat_d4, L_d4, 384, 0.22 * L_d4, 1.8, ns_map["rgg_d4_384"], 18.0, -2.0, 14.0, 1.2, 0.08 * L_d4)
    f_fl_d5 = ex.submit(_evolve_2d_stripe_optics_in_metric, flat_d5, L_d5, 384, 0.22 * L_d5, 1.8, ns_map["rgg_d5_384"], 18.0, -2.0, 14.0, 1.2, 0.08 * L_d5)

    f_fl_y0_384 = ex.submit(_evolve_2d_stripe_optics_in_metric, flat_bl, L_bl, 384, 0.0, 4.5, ns_map["bloch_384"], 32.0, -4.0, 7.0, 2.2, 1.2)
    f_fl_y0_480 = ex.submit(_evolve_2d_stripe_optics_in_metric, flat_bl, L_bl, 480, 0.0, 4.5, ns_map["bloch_480"], 32.0, -4.0, 7.0, 2.2, 1.2)
    f_cy0_d4_384 = ex.submit(_evolve_2d_stripe_optics_in_metric, r1_d4_pot["modes"], L_bl, 384, 0.0, 4.5, ns_map["bloch_384"], 32.0, -4.0, 7.0, 2.2, 1.2)
    f_cy0_d4_480 = ex.submit(_evolve_2d_stripe_optics_in_metric, r1_d4_pot["modes"], L_bl, 480, 0.0, 4.5, ns_map["bloch_480"], 32.0, -4.0, 7.0, 2.2, 1.2)
    f_cy0_d5_384 = ex.submit(_evolve_2d_stripe_optics_in_metric, r1_d5_pot["modes"], L_bl, 384, 0.0, 4.5, ns_map["bloch_384"], 32.0, -4.0, 7.0, 2.2, 1.2)
    f_cy0_r2_384 = ex.submit(_evolve_2d_stripe_optics_in_metric, r2_override, L_bl, 384, 0.0, 4.5, ns_map["bloch_384"], 32.0, -4.0, 7.0, 2.2, 1.2)

    f_ref_1d = ex.submit(_evolve_1d_trapped_packet_in_metric, r1_d4_pot["modes"], L_bl, 1024, z_bl, 2.0, 3200, 10.0, 1.0)
    f_ref_2d = ex.submit(_evolve_2d_stripe_optics_in_metric, r1_d4_pot["modes"], L_bl, 480, z_bl, 4.5, ns_map["bloch_480"], 32.0, -4.0, 7.0, 2.2, 1.2)

    # G5b: Live reciprocal 2-body PDEs + discriminating live-vs-frozen pair + dt refinement (resolves R2-H3 & R2-M4)
    d4_bloch_neg = [(qm, -hpp, -hps, -hss) for qm, hpp, hps, hss in d4_mult_m]
    f_2b_eq = ex.submit(_evolve_live_2body_reciprocal_pde, d4_mult_m, L_bl, 10.0, 10.0, 2.5e-5, -2.5, +2.5, 0.85, 2.5, 512, 1600, False)
    f_2b_eq_dt = ex.submit(_evolve_live_2body_reciprocal_pde, d4_mult_m, L_bl, 10.0, 10.0, 2.5e-5, -2.5, +2.5, 0.85, 2.5, 512, 3200, False)
    f_2b_uneq = ex.submit(_evolve_live_2body_reciprocal_pde, d4_mult_m, L_bl, 10.0, 15.0, 2.5e-5, -2.5, +2.5, 0.85, 2.5, 512, 1600, False)
    f_2b_rgg = ex.submit(_evolve_live_2body_reciprocal_pde, [(q_d4, *h_rgg4_raw)], L_d4, 18.0, 18.0, 4.0e-5, -1.2, +1.2, 0.45, 1.4, 512, 1600, False)
    f_2b_ws = ex.submit(_evolve_live_2body_reciprocal_pde, d4_bloch_neg, L_bl, 10.0, 10.0, 2.5e-5, -2.5, +2.5, 0.85, 2.5, 512, 1600, False)
    f_2b_disc_live = ex.submit(_evolve_live_2body_reciprocal_pde, d4_mult_m, L_bl, 10.0, 10.0, 1.3e-4, -2.5, +2.5, 0.85, 7.5, 512, 4000, False)
    f_2b_disc_froz = ex.submit(_evolve_live_2body_reciprocal_pde, d4_mult_m, L_bl, 10.0, 10.0, 1.3e-4, -2.5, +2.5, 0.85, 7.5, 512, 4000, True)

    fl_bl384 = f_fl_bl384.result()
    fl_bl480 = f_fl_bl480.result()
    fl_d4 = f_fl_d4.result()
    fl_d5 = f_fl_d5.result()
    fl_y0_384 = f_fl_y0_384.result()
    fl_y0_480 = f_fl_y0_480.result()

    flat_by_L = {L_bl: fl_bl384, L_d4: fl_d4, L_d5: fl_d5}
    g5a_cases: dict[str, Any] = {}
    for fut in f_g5a:
        res = fut.result()
        fl_ref = flat_by_L[res["potentials"]["L_box"]]
        dx_sh = res["stripe_optics_2d"]["x_travel"] - fl_ref["x_travel"]
        dx_1x = res["stripe_optics_2d"]["dx_1x_wkb"]
        res["stripe_optics_2d"]["delay_dx"] = float(dx_sh)
        res["stripe_optics_2d"]["delay_vs_1x_wkb"] = (float(dx_sh / dx_1x) if abs(dx_1x) > 1e-12 else None)
        res["stripe_optics_2d"]["gamma_from_disp"] = float(res["stripe_optics_2d"]["stripe_disp_vs_1x_wkb"] - 1.0)
        g5a_cases[res["name"]] = res

    central_delay_y0: dict[str, Any] = {}
    for sname, fut in [
        ("Rule1_Bloch_D4_Mult", f_cy0_d4_384),
        ("Rule1_Bloch_D5_Mult", f_cy0_d5_384),
        ("Rule2_WaitOnly_ImposedV0_D4", f_cy0_r2_384),
    ]:
        sr = fut.result()
        dx_sh = sr["x_travel"] - fl_y0_384["x_travel"]
        dx_1x_lat = -fl_y0_384["x_travel"] * sr["mean_U"]
        sr["delay_dx"] = float(dx_sh)
        sr["dx_1x_lat"] = float(dx_1x_lat)
        sr["central_delay_vs_1x_lat"] = float(dx_sh / dx_1x_lat)
        central_delay_y0[sname] = sr

    cy0_480 = f_cy0_d4_480.result()
    dx_sh_cy0_480 = cy0_480["x_travel"] - fl_y0_480["x_travel"]
    dx_1x_cy0_480 = -fl_y0_480["x_travel"] * cy0_480["mean_U"]
    cy0_480["delay_dx"] = float(dx_sh_cy0_480)
    cy0_480["dx_1x_lat"] = float(dx_1x_cy0_480)
    cy0_480["central_delay_vs_1x_lat"] = float(dx_sh_cy0_480 / dx_1x_cy0_480)

    ref_1d = f_ref_1d.result()
    ref_2d = f_ref_2d.result()
    dx_sh_480 = ref_2d["x_travel"] - fl_bl480["x_travel"]
    ref_2d["delay_dx"] = float(dx_sh_480)
    ref_2d["delay_vs_1x_wkb"] = float(dx_sh_480 / ref_2d["dx_1x_wkb"])
    ref_2d["gamma_from_disp"] = float(ref_2d["stripe_disp_vs_1x_wkb"] - 1.0)

    r_eq = f_2b_eq.result()
    r_eq_dt = f_2b_eq_dt.result()
    r_un = f_2b_uneq.result()
    r_rg = f_2b_rgg.result()
    r_ws = f_2b_ws.result()
    r_dl = f_2b_disc_live.result()
    r_df = f_2b_disc_froz.result()
    live_2body = {
        "closure_note": CANONICAL_CLOSURE_NOTE,
        "Live2Body_Bloch_D4_EqualMass": r_eq,
        "Live2Body_Bloch_D4_EqualMass_dt3200": r_eq_dt,
        "Live2Body_Bloch_D4_UnequalMass": r_un,
        "Live2Body_FiniteRGG_D4_Raw_EqualMass": r_rg,
        "Live2Body_WrongSign_AntiGravity": r_ws,
        "Live2Body_Discrim_Live": r_dl,
        "Live2Body_Discrim_Frozen": r_df,
        "wep_unequal_vs_equal_a2_ratio": float(r_un["a2_meas"] / r_eq["a2_meas"]),
        "dt_refinement_a1_rel_diff": float(abs(r_eq_dt["a1_meas"] - r_eq["a1_meas"]) / abs(r_eq_dt["a1_meas"])),
        "live_vs_frozen_dsep_rel_diff": float((r_dl["dsep_approach"] - r_df["dsep_approach"]) / abs(r_df["dsep_approach"])),
    }

    # G6 prescribed compatibility benchmark (arithmetic only)
    hybrid_curve = []
    max_cloc_err = 0.0
    for frac in [0.01, 0.10, 0.50, 0.90, 0.98]:
        N_h = (1.0 - frac) / (1.0 + frac)
        a_h = 1.0 / ((1.0 + frac) ** 2)
        c_coord = N_h * a_h
        c_loc = c_coord / (N_h * a_h)
        max_cloc_err = max(max_cloc_err, abs(c_loc - 1.0))
        v_bi = math.sqrt(max(1.0 - frac * frac, 0.0))
        hybrid_curve.append(
            {
                "load_frac": float(frac),
                "grav_clock_N": float(N_h),
                "grav_reach_a": float(a_h),
                "grav_c_coord": float(c_coord),
                "grav_c_loc": float(c_loc),
                "bi_twist_speed": float(v_bi),
            }
        )
    f_w = 1e-4
    N_w = (1.0 - f_w) / (1.0 + f_w)
    a_w = 1.0 / ((1.0 + f_w) ** 2)
    weak_slope_ratio = (1.0 - N_w * a_w) / (1.0 - N_w)

    dx_sh_384 = g5a_cases["Rule1_Bloch_D4_Mult"]["stripe_optics_2d"]["delay_dx"]
    return {
        "flat_references": {
            "bloch_384": fl_bl384,
            "bloch_480": fl_bl480,
            "rgg_d4_384": fl_d4,
            "rgg_d5_384": fl_d5,
            "bloch_y0_384": fl_y0_384,
            "bloch_y0_480": fl_y0_480,
        },
        "g5a_stationary_induced_metric_cases": g5a_cases,
        "g5a_central_delay_y0": central_delay_y0,
        "g5a_refinement_Rule1_Bloch_D4": {
            "box_1024": ref_1d,
            "stripe_offaxis_480": ref_2d,
            "central_y0_480": cy0_480,
            "a_ratio_diff": float(abs(ref_1d["a_ratio"] - g5a_cases["Rule1_Bloch_D4_Mult"]["trapped_packet_1d"]["a_ratio"])),
            "disp_diff": float(abs(ref_2d["stripe_disp_vs_1x_wkb"] - g5a_cases["Rule1_Bloch_D4_Mult"]["stripe_optics_2d"]["stripe_disp_vs_1x_wkb"])),
            "offaxis_delay_rel_diff": float(abs(dx_sh_480 - dx_sh_384) / abs(dx_sh_480)),
            "central_y0_delay_diff": float(abs(cy0_480["central_delay_vs_1x_lat"] - central_delay_y0["Rule1_Bloch_D4_Mult"]["central_delay_vs_1x_lat"])),
        },
        "g5b_live_2body_reciprocal_pde": live_2body,
        "g6_prescribed_ceiling_benchmark": {
            "epistemic_note": CANONICAL_G6_EPISTEMIC_NOTE,
            "curve": hybrid_curve,
            "max_c_loc_err": float(max_cloc_err),
            "weak_field_c_to_clock_ratio": float(weak_slope_ratio),
            "clock_at_0p98": float(hybrid_curve[-1]["grav_clock_N"]),
            "bi_speed_at_0p98": float(hybrid_curve[-1]["bi_twist_speed"]),
        },
        "open_seams": list(CANONICAL_OPEN_SEAMS),
    }


# ==============================================================================
# P53C: STRUCTURED DEFENSIVE VALIDATOR (EXECUTION / DERIVED / G6 SEPARATION)
#       AND INDEPENDENT RECONSTRUCTED-QUANTITY GATE ADJUDICATION
# ==============================================================================


def _compare_dict_fields(
    saved: Any, replayed: dict[str, Any], rel_tol: float = 1e-9, abs_tol: float = 1e-15
) -> list[str]:
    """Compare every field of a replayed dict against saved dict (type-exact + sign-consistent)."""
    if type(saved) is not dict:
        return ["expected dict"]
    mismatches: list[str] = []
    for k, rv in replayed.items():
        if k not in saved:
            mismatches.append(f"missing {k}")
            continue
        sv = saved[k]
        if rv is None:
            if sv is not None:
                mismatches.append(f"{k} expected None")
        elif type(rv) is bool or type(rv) is int or type(rv) is str:
            if type(sv) is not type(rv) or sv != rv:
                mismatches.append(f"{k} mismatch")
        elif type(rv) is float:
            if not _floats_match(sv, rv, rel_tol=rel_tol, abs_tol=abs_tol):
                mismatches.append(f"{k} float mismatch")
    return mismatches


def _safe_replay(fn, *args: Any, label: str = "replay") -> tuple[dict[str, Any] | None, str | None]:
    """Execute a numerical PDE replay under strict floating-point error trapping (resolves R3-M5)."""
    try:
        with np.errstate(all="raise"):
            out = fn(*args)
        if not _check_depth_and_types(out) or type(out) is not dict:
            return None, f"{label} produced non-finite or malformed output"
        return out, None
    except (FloatingPointError, OverflowError, ZeroDivisionError, ValueError, ArithmeticError) as exc:
        return None, f"{label} numerical instability: {type(exc).__name__}"


def _validate_evidence_integrity(
    p53a: Any, p53b: Any, upstream: Any, replay_pdes: bool = True
) -> tuple[list[str], list[str], list[str], dict[str, Any]]:
    """
    Validate structural/mathematical/replay integrity cleanly separated into:
      1. exec_errs : schema, types, finiteness, conservation drifts, algebraic
                     reconstructions, and full PDE replay of derived Track-1 layers
                     (P53A, P53B1, P53B2, G5a, G5b) with zero physical-outcome bias.
      2. prov_errs : upstream Probe 52 pin and canonical closure/open-seam notes.
      3. g6_errs   : independent internal algebraic consistency of prescribed G6.
      4. recon     : independently reconstructed summaries, pairings, potentials,
                     and PDE dicts used exclusively by derive_p53c_matrix (resolves
                     R3-C1, R3-H1, R3-H2, R3-H3, R3-M5).
    """
    exec_errs: list[str] = []
    prov_errs: list[str] = []
    g6_errs: list[str] = []
    recon: dict[str, Any] = {
        "b1": {},
        "spin_cov": {},
        "b2": {},
        "paired": {},
        "crystal": {},
        "flat_refs": {},
        "cases": {},
        "cy0": {},
        "ref": {},
        "l2b": {},
        "g6": {},
    }

    if not _check_depth_and_types(p53a) or not _check_depth_and_types(p53b) or not _check_depth_and_types(upstream):
        exec_errs.append("non-finite, out-of-range, over-deep, or invalid types in payload")
        return exec_errs, prov_errs, g6_errs, recon
    if type(p53a) is not dict or type(p53b) is not dict or type(upstream) is not dict:
        exec_errs.append("top-level sections must be dicts")
        return exec_errs, prov_errs, g6_errs, recon

    # Upstream Probe 52 pin integrity (provenance bucket)
    if (
        upstream.get("p52_file_sha256") != PINNED_P52_FILE_SHA256
        or upstream.get("p52_payload_sha256") != PINNED_P52_PAYLOAD_SHA256
        or upstream.get("p52_run_valid") is not True
        or upstream.get("verified") is not True
        or not _floats_match(upstream.get("p52_rgg288_M_plus"), PINNED_P52_M_PLUS, rel_tol=1e-12, abs_tol=1e-15)
        or not _floats_match(upstream.get("p52_rgg288_M_cross"), PINNED_P52_M_CROSS, rel_tol=1e-12, abs_tol=1e-15)
    ):
        prov_errs.append("upstream Probe 52 pin integrity failed")

    # P53A structural & canonical symbolic checks with aggregate-flag reconciliation (resolves R3-H2)
    if not _is_num(p53a.get("p53a_runtime_s")) or not (0.0 < float(p53a["p53a_runtime_s"]) <= _MAX_RUNTIME_S):
        exec_errs.append("P53A p53a_runtime_s invalid")
    if not _is_int(p53a.get("passed_count")) or not (0 <= p53a["passed_count"] <= 6) or type(p53a.get("all_passed")) is not bool:
        exec_errs.append("P53A passed_count/all_passed malformed")

    t1 = p53a.get("T1_raw_christoffel_eh_hessian")
    t1_dims = t1.get("dims") if type(t1) is dict else None
    exp_t1 = {
        "D3_d2": ("0", "-M_D*q**2/2", "0", 0.0, None),
        "D4_d3": ("0", "-M_D*q**2", "-M_D*q**2", 1.0, 1.0),
        "D5_d4": ("0", "-3*M_D*q**2/2", "-3*M_D*q**2", 2.0, 0.5),
    }
    if type(t1) is not dict or t1.get("passed") is not True or type(t1_dims) is not dict:
        exec_errs.append("P53A T1 malformed or aggregate passed != True")
    else:
        for dkey, (e_pp, e_ps, e_ss, e_r, e_g) in exp_t1.items():
            dd = t1_dims.get(dkey)
            if not (
                type(dd) is dict and dd.get("passed") is True
                and dd.get("H_pp") == e_pp and dd.get("H_ps") == e_ps and dd.get("H_ss") == e_ss
                and dd.get("saddle_det_negative") is True
                and _floats_match(dd.get("H_ss_over_H_ps"), e_r, rel_tol=1e-12, abs_tol=1e-14)
                and ((e_g is None and dd.get("gamma_exact") is None) or (e_g is not None and _floats_match(dd.get("gamma_exact"), e_g, rel_tol=1e-12, abs_tol=1e-14)))
            ):
                exec_errs.append(f"P53A T1 {dkey} canonical expressions invalid")

    t2 = p53a.get("T2_dirac_conjugation_and_bessel")
    if not (
        type(t2) is dict and t2.get("passed") is True and t2.get("dirac_conj_diff_zero") is True
        and _is_nonneg_num(t2.get("k0_identity_rel_err")) and float(t2["k0_identity_rel_err"]) < 1e-13
        and _is_int(t2.get("k0_test_points")) and t2["k0_test_points"] >= 3
    ):
        exec_errs.append("P53A T2 invalid")

    t3 = p53a.get("T3_geodesic_o2_and_iso_c0")
    if not (
        type(t3) is dict and t3.get("passed") is True
        and t3.get("transverse_o2_exact") is True and t3.get("longitudinal_o2_exact") is True and t3.get("c0_invariance_exact") is True
    ):
        exec_errs.append("P53A T3 invalid")

    t4 = p53a.get("T4_rule2_laue_obstruction_vs_rule1")
    if not (
        type(t4) is dict and t4.get("passed") is True
        and _floats_match(t4.get("rule2b_gamma_for_laue_mass"), 0.0, rel_tol=1e-12, abs_tol=1e-14)
        and t4.get("rule1_gamma_formula") == "1/(d_int - 2)"
    ):
        exec_errs.append("P53A T4 invalid")

    t5 = p53a.get("T5_rule3_scalar_relinking_obstruction")
    if not (
        type(t5) is dict and t5.get("passed") is True
        and _floats_match(t5.get("det_const_vol_shear"), 1.0, rel_tol=1e-12, abs_tol=1e-14)
        and t5.get("linear_plus_avg_zero") is True and t5.get("linear_cross_avg_zero") is True
    ):
        exec_errs.append("P53A T5 invalid")

    t6 = p53a.get("T6_self_consistent_attraction_and_bending")
    if not (
        type(t6) is dict and t6.get("passed") is True
        and t6.get("gamma_formula") == "h01/h11" and t6.get("eff_stiff_formula") == "h00 - h01**2/h11"
        and _floats_match(t6.get("d4_eh_bend_factor"), 2.0, rel_tol=1e-12, abs_tol=1e-14)
        and _floats_match(t6.get("d5_eh_bend_factor"), 1.5, rel_tol=1e-12, abs_tol=1e-14)
    ):
        exec_errs.append("P53A T6 invalid")

    t_keys = (
        "T1_raw_christoffel_eh_hessian",
        "T2_dirac_conjugation_and_bessel",
        "T3_geodesic_o2_and_iso_c0",
        "T4_rule2_laue_obstruction_vs_rule1",
        "T5_rule3_scalar_relinking_obstruction",
        "T6_self_consistent_attraction_and_bending",
    )
    rec_pass_cnt = sum(1 for tk in t_keys if type(p53a.get(tk)) is dict and p53a[tk].get("passed") is True)
    if p53a.get("passed_count") != rec_pass_cnt or p53a.get("all_passed") is not (rec_pass_cnt == 6) or rec_pass_cnt != 6:
        exec_errs.append("P53A aggregate passed_count/all_passed inconsistent")

    if not _is_num(p53b.get("p53b_runtime_s")) or not (0.0 < float(p53b["p53b_runtime_s"]) <= _MAX_RUNTIME_S):
        exec_errs.append("P53B p53b_runtime_s invalid")

    # P53B.1 structural, metadata, and exact reconstructed species ratios (NO outcome bias)
    b1 = p53b.get("P53B1")
    if type(b1) is not dict:
        exec_errs.append("missing P53B1")
        return exec_errs, prov_errs, g6_errs, recon
    if not (_floats_match(b1.get("a_cut"), 0.5, rel_tol=1e-12, abs_tol=1e-14) and _floats_match(b1.get("m0"), 0.7, rel_tol=1e-12, abs_tol=1e-14)):
        exec_errs.append("P53B1 regulator parameters invalid")

    def _check_bloch_row_integrity(
        r: Any, label: str, exp_D: int, exp_L: float, exp_M: int, exp_mode: int
    ) -> dict[str, Any] | None:
        if type(r) is not dict or type(r.get("species")) is not dict:
            exec_errs.append(f"P53B1 {label} malformed")
            return None
        exp_q = exp_mode * 2.0 * math.pi / exp_L
        exp_kmax = (2.0 * math.pi / exp_L) * exp_M
        if not (
            type(r.get("D")) is int and r["D"] == exp_D
            and type(r.get("d")) is int and r["d"] == exp_D - 1
            and _floats_match(r.get("L"), exp_L, rel_tol=1e-12, abs_tol=1e-14)
            and type(r.get("M")) is int and r["M"] == exp_M
            and type(r.get("mode")) is int and r["mode"] == exp_mode
            and _floats_match(r.get("q"), exp_q, rel_tol=1e-12, abs_tol=1e-14)
            and _floats_match(r.get("k_max"), exp_kmax, rel_tol=1e-10, abs_tol=1e-12)
        ):
            exec_errs.append(f"P53B1 {label} metadata mismatch")
            return None
        sp_m, sp_s, sp_d = r["species"].get("mult"), r["species"].get("sc4"), r["species"].get("dirac1")
        if not (type(sp_m) is dict and type(sp_s) is dict and type(sp_d) is dict):
            exec_errs.append(f"P53B1 {label} missing species")
            return None
        dv = exp_D - 1
        rec_sp: dict[str, dict[str, float]] = {}
        for sname, spd in (("mult", sp_m), ("sc4", sp_s), ("dirac1", sp_d)):
            for req in ("H_pp", "H_ps", "H_ss", "gamma", "H_pp_over_H_ps", "H_ss_over_H_ps", "M_ind", "eff_stiff_phi", "g0"):
                if not _is_num(spd.get(req)):
                    exec_errs.append(f"P53B1 {label} {sname} missing {req}")
                    return None
            hpp, hps, hss, g0v = float(spd["H_pp"]), float(spd["H_ps"]), float(spd["H_ss"]), float(spd["g0"])
            if abs(hss) <= 1e-18 or abs(hps) <= 1e-18:
                exec_errs.append(f"P53B1 {label} {sname} degenerate Hessian")
                return None
            r_gam = hps / hss
            r_pp = hpp / hps
            r_ss = hss / hps
            r_mind = -2.0 * hps / ((dv - 1) * exp_q * exp_q)
            r_keff = hpp - (hps * hps) / hss
            if (
                not _floats_match(spd["gamma"], r_gam, rel_tol=1e-9, abs_tol=1e-14)
                or not _floats_match(spd["H_pp_over_H_ps"], r_pp, rel_tol=1e-9, abs_tol=1e-14)
                or not _floats_match(spd["H_ss_over_H_ps"], r_ss, rel_tol=1e-9, abs_tol=1e-14)
                or not _floats_match(spd["M_ind"], r_mind, rel_tol=1e-9, abs_tol=1e-14)
                or not _floats_match(spd["eff_stiff_phi"], r_keff, rel_tol=1e-9, abs_tol=1e-14)
            ):
                exec_errs.append(f"P53B1 {label} {sname} reconstructed ratio/stiffness mismatch")
                return None
            rec_sp[sname] = {
                "H_pp": hpp,
                "H_ps": hps,
                "H_ss": hss,
                "g0": g0v,
                "gamma": r_gam,
                "H_pp_over_H_ps": r_pp,
                "H_ss_over_H_ps": r_ss,
                "M_ind": r_mind,
                "eff_stiff_phi": r_keff,
            }
        for c in ("H_pp", "H_ps", "H_ss", "g0"):
            if abs((rec_sp["sc4"][c] + rec_sp["dirac1"][c]) - rec_sp["mult"][c]) > 1e-10 * max(1.0, abs(rec_sp["mult"][c])):
                exec_errs.append(f"P53B1 {label} sc4+dirac1 != mult for {c}")
                return None
        return {"D": exp_D, "d": dv, "L": exp_L, "M": exp_M, "mode": exp_mode, "q": exp_q, "species": rec_sp}

    for key, mkey, exp_D in [("D4_scaling_L8_12_16", "D4_L16_modes_1_to_5", 4), ("D5_scaling_L8_12_16", "D5_L16_modes_1_to_5", 5)]:
        rows = b1.get(key)
        rec_rows: list[dict[str, Any]] = []
        if type(rows) is not list or len(rows) != 3:
            exec_errs.append(f"P53B1 {key} malformed")
        else:
            for idx_r, (r, (eL, eM)) in enumerate(zip(rows, [(8.0, 20), (12.0, 30), (16.0, 40)])):
                rr = _check_bloch_row_integrity(r, f"{key}[{idx_r}]", exp_D, eL, eM, 1)
                if rr is not None:
                    rec_rows.append(rr)
        recon["b1"][key] = rec_rows
        mrows = b1.get(mkey)
        rec_mrows: list[dict[str, Any]] = []
        if type(mrows) is not list or len(mrows) != 5:
            exec_errs.append(f"P53B1 {mkey} malformed")
        else:
            for idx_m, mr in enumerate(mrows):
                rmr = _check_bloch_row_integrity(mr, f"{mkey}[{idx_m}]", exp_D, 16.0, 40, idx_m + 1)
                if rmr is not None:
                    rec_mrows.append(rmr)
            if type(rows) is list and len(rows) == 3 and not _exact_equal(mrows[0], rows[2]):
                exec_errs.append(f"P53B1 {mkey}[0] != {key}[2]")
        recon["b1"][mkey] = rec_mrows

    # P53B.2 structural, metadata, cross-field, per-seed reconstruction & paired consistency (NO outcome bias)
    b2 = p53b.get("P53B2")
    if type(b2) is not dict:
        exec_errs.append("missing P53B2")
        return exec_errs, prov_errs, g6_errs, recon

    scov = b2.get("spin_covariance_and_rk4")
    if type(scov) is not dict:
        exec_errs.append("P53B2 missing spin_covariance_and_rk4")
    else:
        for dk in ("D3", "D4", "D5"):
            cd = scov.get(dk)
            req_cov_keys = (
                "herm_err", "constituent_gauge_cov_err",
                "rot_conn_rk4_h1_err", "rot_conn_rk4_h2_err", "rot_conn_dirac_cov_err",
                "rk4_reverse_max_err",
                "edge01_U_j_to_i_err", "edge01_actual_xi_neg1_err", "edge01_xi0_err",
                "max20_U_j_to_i_err", "max20_actual_xi_neg1_err", "max20_xi0_err",
                "max20_ratio_xi_neg1_over_pos1", "max20_ratio_xi0_over_pos1", "bessel_map_inv_res",
            )
            if not (
                type(cd) is dict
                and type(cd.get("n_edges_checked")) is int and cd["n_edges_checked"] == 20
                and all(_is_nonneg_num(cd.get(fk)) for fk in req_cov_keys)
                and float(cd["max20_U_j_to_i_err"]) > 0.0
                and float(cd["edge01_U_j_to_i_err"]) <= float(cd["max20_U_j_to_i_err"]) + 1e-15
                and float(cd["edge01_actual_xi_neg1_err"]) <= float(cd["max20_actual_xi_neg1_err"]) + 1e-15
                and float(cd["edge01_xi0_err"]) <= float(cd["max20_xi0_err"]) + 1e-15
                and _floats_match(cd["max20_ratio_xi_neg1_over_pos1"], float(cd["max20_actual_xi_neg1_err"]) / float(cd["max20_U_j_to_i_err"]), rel_tol=1e-6, abs_tol=1e-14)
                and _floats_match(cd["max20_ratio_xi0_over_pos1"], float(cd["max20_xi0_err"]) / float(cd["max20_U_j_to_i_err"]), rel_tol=1e-6, abs_tol=1e-14)
                and float(cd["bessel_map_inv_res"]) < 1e-13
            ):
                exec_errs.append(f"P53B2 spin_covariance_and_rk4.{dk} malformed or cross-field inconsistent")
            else:
                recon["spin_cov"][dk] = {fk: float(cd[fk]) for fk in req_cov_keys}

    def _check_rgg_block_integrity(
        blk: Any, label: str, exp_D: int, exp_N: int, exp_Ls: list[float], exp_ell: float,
        exp_m0: float, exp_rW: float, exp_ac: float, exp_q: float,
        exp_rz: bool, exp_uc: bool, exp_xi: float, exp_ns: int, exp_eps: float,
    ) -> None:
        if type(blk) is not dict:
            exec_errs.append(f"missing {label}")
            return
        exp_rho = float(exp_N / float(np.prod(exp_Ls)))
        if not (
            type(blk.get("D")) is int and blk["D"] == exp_D
            and type(blk.get("d")) is int and blk["d"] == exp_D - 1
            and type(blk.get("N")) is int and blk["N"] == exp_N
            and type(blk.get("Ls")) is list and len(blk["Ls"]) == exp_D
            and all(_floats_match(a, b, rel_tol=1e-12, abs_tol=1e-14) for a, b in zip(blk["Ls"], exp_Ls))
            and _floats_match(blk.get("rho"), exp_rho, rel_tol=1e-10, abs_tol=1e-14)
            and _floats_match(blk.get("ell"), exp_ell, rel_tol=1e-12, abs_tol=1e-14)
            and _floats_match(blk.get("m0"), exp_m0, rel_tol=1e-12, abs_tol=1e-14)
            and _floats_match(blk.get("r_W"), exp_rW, rel_tol=1e-12, abs_tol=1e-14)
            and _floats_match(blk.get("a_cut"), exp_ac, rel_tol=1e-12, abs_tol=1e-14)
            and _floats_match(blk.get("q"), exp_q, rel_tol=1e-10, abs_tol=1e-14)
            and blk.get("remap_z") is exp_rz and blk.get("use_c0") is exp_uc
            and _floats_match(blk.get("xi"), exp_xi, rel_tol=1e-12, abs_tol=1e-14)
            and _floats_match(blk.get("eps"), exp_eps, rel_tol=1e-12, abs_tol=1e-14)
            and type(blk.get("n_seeds")) is int and blk["n_seeds"] == exp_ns
            and _exact_equal(blk.get("seed_ids"), list(range(exp_ns)))
            and _is_num(blk.get("mean_deg")) and 0.2 < float(blk["mean_deg"]) <= float(exp_N - 1)
            and _is_nonneg_num(blk.get("max_bessel_inv_res")) and float(blk["max_bessel_inv_res"]) < 1e-13
        ):
            exec_errs.append(f"{label} metadata invalid")
            return
        dv = exp_D - 1
        rec_blk: dict[str, Any] = {"D": exp_D, "d": dv, "N": exp_N, "q": exp_q, "n_seeds": exp_ns}
        for mn in ("trlog", "smooth_k0"):
            md = blk.get(mn)
            if type(md) is not dict:
                exec_errs.append(f"{label} {mn} missing")
                continue
            rec_mn: dict[str, Any] = {}
            seed_ok = True
            for sname in ("sc", "dirac", "mult"):
                sd = md.get(sname)
                if type(sd) is not dict:
                    exec_errs.append(f"{label} {mn} {sname} missing")
                    seed_ok = False
                    continue
                h0_s, hq_s = sd.get("H0_seeds"), sd.get("Hq_seeds")
                if not (
                    type(h0_s) is list and len(h0_s) == exp_ns
                    and type(hq_s) is list and len(hq_s) == exp_ns
                    and all(type(r) is list and len(r) == 3 and all(_is_num(v) and abs(float(v)) <= 1e6 for v in r) for r in h0_s)
                    and all(type(r) is list and len(r) == 3 and all(_is_num(v) and abs(float(v)) <= 1e6 for v in r) for r in hq_s)
                ):
                    exec_errs.append(f"{label} {mn} {sname} per-seed arrays invalid")
                    seed_ok = False
                    continue
                A0 = np.array(h0_s, dtype=np.float64)
                Aq = np.array(hq_s, dtype=np.float64)
                Asub = Aq - 0.5 * A0
                rec_sp: dict[str, Any] = {"H0_seeds": h0_s, "Hq_seeds": hq_s}
                for sub_k, arr_k, q_k in (("raw", Aq, exp_q), ("H0", A0, 0.0), ("sub", Asub, exp_q)):
                    rec = _summarize_hessian_samples(arr_k, dv, q_k)
                    rec_sp[sub_k] = rec
                    saved = sd.get(sub_k)
                    if type(saved) is not dict:
                        exec_errs.append(f"{label} {mn} {sname} {sub_k} missing")
                        continue
                    for fk in (
                        "det_H", "det_H_se", "z_H_ps", "z_H_pp", "H_pp_over_H_ps", "H_ss_over_H_ps",
                        "H_ss_over_H_ps_se", "gamma", "gamma_se", "M_ind", "eff_stiff_phi", "eff_stiff_phi_se",
                    ):
                        sv, rv = saved.get(fk), rec.get(fk)
                        if rv is None:
                            if sv is not None:
                                exec_errs.append(f"{label} {mn} {sname} {sub_k} {fk} expected None")
                        elif not _floats_match(sv, float(rv), rel_tol=1e-8, abs_tol=1e-14):
                            exec_errs.append(f"{label} {mn} {sname} {sub_k} {fk} mismatch")
                    for ak in ("mean", "se"):
                        sa, ra = saved.get(ak), rec[ak]
                        if not (type(sa) is list and len(sa) == 3 and all(_floats_match(x, y, rel_tol=1e-10, abs_tol=1e-14) for x, y in zip(sa, ra))):
                            exec_errs.append(f"{label} {mn} {sname} {sub_k} {ak} mismatch")
                rec_mn[sname] = rec_sp
            if seed_ok:
                for sk in ("H0_seeds", "Hq_seeds"):
                    Asc = np.array(md["sc"][sk], dtype=np.float64)
                    Adi = np.array(md["dirac"][sk], dtype=np.float64)
                    Amu = np.array(md["mult"][sk], dtype=np.float64)
                    scale = max(1.0, float(np.max(np.abs(Amu))))
                    if float(np.max(np.abs((Asc + Adi) - Amu))) > 1e-10 * scale:
                        exec_errs.append(f"{label} {mn} sc+dirac != mult for {sk}")
            rec_blk[mn] = rec_mn
        recon["b2"][label] = rec_blk

    Ls3 = [6.0, 6.0, 8.0]
    Ls4 = [5.2, 5.2, 5.2, 7.2]
    Ls5 = [4.6, 4.6, 4.6, 4.6, 6.4]
    Ls4_sm = [4.4, 4.4, 4.4, 7.2]
    Ls5_sm = [3.8, 3.8, 3.8, 3.8, 6.4]
    q3, q4, q5 = 2.0 * math.pi / 8.0, 2.0 * math.pi / 7.2, 2.0 * math.pi / 6.4
    block_specs = [
        ("D3_N256_Lz8", 3, 256, Ls3, 0.72, 1.2, 0.7, 0.75, q3, True, True, 1.0, 16, 0.04),
        ("D4_N320_Lp5p2_Lz7p2", 4, 320, Ls4, 0.65, 1.4, 0.7, 0.65, q4, True, True, 1.0, 16, 0.04),
        ("D5_N320_Lp4p6_Lz6p4", 5, 320, Ls5, 0.62, 1.4, 0.7, 0.62, q5, True, True, 1.0, 16, 0.04),
        ("D4_fixed_rho_small_Lp4p4_N194", 4, 194, Ls4_sm, 0.65, 1.4, 0.7, 0.65, q4, True, True, 1.0, 8, 0.04),
        ("D4_fixed_box_hi_rho_Lp5p2_N416", 4, 416, Ls4, 0.65, 1.4, 0.7, 0.65, q4, True, True, 1.0, 8, 0.04),
        ("D5_fixed_rho_small_Lp3p8_N149", 5, 149, Ls5_sm, 0.62, 1.4, 0.7, 0.62, q5, True, True, 1.0, 8, 0.04),
        ("D4_matched_coord_fixed_control", 4, 320, Ls4, 0.65, 1.4, 0.7, 0.65, q4, False, False, 1.0, 16, 0.04),
        ("D4_factorial_remapT_c0F", 4, 320, Ls4, 0.65, 1.4, 0.7, 0.65, q4, True, False, 1.0, 8, 0.04),
        ("D4_factorial_remapF_c0T", 4, 320, Ls4, 0.65, 1.4, 0.7, 0.65, q4, False, True, 1.0, 8, 0.04),
        ("D4_matched_xi0_control", 4, 320, Ls4, 0.65, 1.4, 0.7, 0.65, q4, True, True, 0.0, 8, 0.04),
        ("D4_matched_xi_neg1_control", 4, 320, Ls4, 0.65, 1.4, 0.7, 0.65, q4, True, True, -1.0, 8, 0.04),
        ("D4_matched_q2_uv", 4, 320, Ls4, 0.65, 1.4, 0.7, 0.65, 2.0 * q4, True, True, 1.0, 8, 0.04),
        ("D4_matched_rW0p5_sensitivity", 4, 320, Ls4, 0.65, 1.4, 0.5, 0.65, q4, True, True, 1.0, 8, 0.04),
        ("D4_matched_eps0p02_sensitivity", 4, 320, Ls4, 0.65, 1.4, 0.7, 0.65, q4, True, True, 1.0, 8, 0.02),
    ]
    for sp_b in block_specs:
        _check_rgg_block_integrity(b2.get(sp_b[0]), *sp_b)

    # Bind species-level shared H0_seeds, scalar invariance across xi/r_W, both-regulator spin distinctness, and paired diffs (R3-H2, R3-C1)
    if not exec_errs:
        main_d4 = b2["D4_N320_Lp5p2_Lz7p2"]
        nc_d4 = b2["D4_matched_coord_fixed_control"]
        for ck in ("D4_factorial_remapF_c0T", "D4_matched_xi0_control", "D4_matched_xi_neg1_control", "D4_matched_q2_uv"):
            for mn in ("trlog", "smooth_k0"):
                for spk in ("sc", "dirac", "mult"):
                    if not _exact_equal(b2[ck][mn][spk]["H0_seeds"], main_d4[mn][spk]["H0_seeds"][:8]):
                        exec_errs.append(f"P53B2 {ck}.{mn}.{spk} H0_seeds not paired with main D4[:8]")
        for mn in ("trlog", "smooth_k0"):
            for spk in ("sc", "dirac", "mult"):
                if not _exact_equal(b2["D4_factorial_remapT_c0F"][mn][spk]["H0_seeds"], nc_d4[mn][spk]["H0_seeds"][:8]):
                    exec_errs.append(f"P53B2 D4_factorial_remapT_c0F.{mn}.{spk} H0_seeds not paired with CoordFixed[:8]")
            # Scalar Laplacian is independent of Dirac parameters xi and r_W: bind exact row-by-row sc equality
            for ck in ("D4_matched_xi0_control", "D4_matched_xi_neg1_control", "D4_matched_rW0p5_sensitivity"):
                if not _exact_equal(b2[ck][mn]["sc"]["Hq_seeds"], main_d4[mn]["sc"]["Hq_seeds"][:8]):
                    exec_errs.append(f"P53B2 {ck}.{mn}.sc Hq_seeds decoupled from main D4[:8]")
            if not _exact_equal(b2["D4_matched_rW0p5_sensitivity"][mn]["sc"]["H0_seeds"], main_d4[mn]["sc"]["H0_seeds"][:8]):
                exec_errs.append(f"P53B2 D4_matched_rW0p5_sensitivity.{mn}.sc H0_seeds decoupled from main D4[:8]")
            # Pairwise distinctness of (xi=+1, 0, -1) on BOTH regulators and both dirac/mult
            for spk in ("dirac", "mult"):
                a_m8 = np.array(main_d4[mn][spk]["Hq_seeds"][:8], dtype=np.float64)
                a_x0 = np.array(b2["D4_matched_xi0_control"][mn][spk]["Hq_seeds"], dtype=np.float64)
                a_xn = np.array(b2["D4_matched_xi_neg1_control"][mn][spk]["Hq_seeds"], dtype=np.float64)
                if float(np.max(np.abs(a_m8 - a_x0))) < 1e-7 or float(np.max(np.abs(a_m8 - a_xn))) < 1e-7 or float(np.max(np.abs(a_x0 - a_xn))) < 1e-7:
                    exec_errs.append(f"P53B2 spin controls (xi=+1, 0, -1) not pairwise distinct in {mn}.{spk}")

        pc_saved = b2.get("paired_comparisons_vs_main_D4")
        if type(pc_saved) is not dict:
            exec_errs.append("P53B2 missing paired_comparisons_vs_main_D4")
        else:
            for pname, bkey in [
                ("coord_fixed_16s", "D4_matched_coord_fixed_control"),
                ("factorial_remapT_c0F_8s", "D4_factorial_remapT_c0F"),
                ("factorial_remapF_c0T_8s", "D4_factorial_remapF_c0T"),
                ("xi0_8s", "D4_matched_xi0_control"),
                ("xi_neg1_8s", "D4_matched_xi_neg1_control"),
                ("q2_uv_8s", "D4_matched_q2_uv"),
                ("rW0p5_8s", "D4_matched_rW0p5_sensitivity"),
                ("eps0p02_8s", "D4_matched_eps0p02_sensitivity"),
            ]:
                pd = pc_saved.get(pname)
                recon["paired"][pname] = {}
                if type(pd) is not dict:
                    exec_errs.append(f"P53B2 paired_comparisons missing {pname}")
                    continue
                for mn in ("trlog", "smooth_k0"):
                    rec_p = _paired_gamma_and_mind_diff(main_d4, b2[bkey], mn)
                    recon["paired"][pname][mn] = rec_p
                    mm = _compare_dict_fields(pd.get(mn), rec_p, rel_tol=1e-8, abs_tol=1e-14)
                    if mm:
                        exec_errs.append(f"P53B2 paired {pname}.{mn} mismatch: {mm[0]}")

    # Crystal 4^4 preparation metadata & per-seed RGG shear reconstruction (NO outcome bias; binds L/ell/m0/r_W -> R3-H2)
    cr = b2.get("crystal_4d_vs_rgg_static_shear")
    if not (
        type(cr) is dict
        and _floats_match(cr.get("L"), 5.4, rel_tol=1e-12, abs_tol=1e-14)
        and _floats_match(cr.get("ell"), 0.65, rel_tol=1e-12, abs_tol=1e-14)
        and _floats_match(cr.get("m0"), 1.4, rel_tol=1e-12, abs_tol=1e-14)
        and _floats_match(cr.get("r_W"), 0.7, rel_tol=1e-12, abs_tol=1e-14)
        and type(cr.get("n_rgg_seeds")) is int and cr["n_rgg_seeds"] == 8
    ):
        exec_errs.append("P53B2 crystal_4d_vs_rgg_static_shear metadata malformed")
    else:
        cr_ok = True
        for req_s in ("crystal_sc_plus", "crystal_sc_cross", "crystal_dirac_plus", "crystal_dirac_cross", "crystal_mult_plus", "crystal_mult_cross"):
            if not _is_num(cr.get(req_s)):
                exec_errs.append(f"P53B2 crystal missing {req_s}")
                cr_ok = False
        rec_cr: dict[str, Any] = {}
        if cr_ok:
            csp, csc = float(cr["crystal_sc_plus"]), float(cr["crystal_sc_cross"])
            cdp, cdc = float(cr["crystal_dirac_plus"]), float(cr["crystal_dirac_cross"])
            cmp_v, cmc_v = float(cr["crystal_mult_plus"]), float(cr["crystal_mult_cross"])
            if not _floats_match(cmp_v, csp + cdp, rel_tol=1e-10, abs_tol=1e-12):
                exec_errs.append("P53B2 crystal plus additivity mismatch")
            if not _floats_match(cmc_v, csc + cdc, rel_tol=1e-10, abs_tol=1e-12):
                exec_errs.append("P53B2 crystal cross additivity mismatch")
            opp_sig = bool(cmp_v * cmc_v < 0.0)
            if cr.get("crystal_mult_opposite_sign") is not opp_sig:
                exec_errs.append("P53B2 crystal_mult_opposite_sign inconsistent")
            rec_cr.update(
                {
                    "crystal_sc_plus": csp,
                    "crystal_sc_cross": csc,
                    "crystal_mult_plus": cmp_v,
                    "crystal_mult_cross": cmc_v,
                    "crystal_mult_opposite_sign": opp_sig,
                }
            )
        seed_cr_ok = True
        for prefix in ("rgg_sc_plus", "rgg_sc_cross", "rgg_dirac_plus", "rgg_dirac_cross", "rgg_mult_plus", "rgg_mult_cross"):
            s_arr = cr.get(f"{prefix}_seeds")
            if not (type(s_arr) is list and len(s_arr) == 8 and all(_is_num(v) and abs(float(v)) <= 1e6 for v in s_arr)):
                exec_errs.append(f"P53B2 crystal {prefix}_seeds invalid")
                seed_cr_ok = False
                continue
            rm, rse = _mean_se(s_arr)
            if not _floats_match(cr.get(f"{prefix}_mean"), rm, rel_tol=1e-10, abs_tol=1e-14):
                exec_errs.append(f"P53B2 crystal {prefix}_mean mismatch")
            if not _floats_match(cr.get(f"{prefix}_se"), rse, rel_tol=1e-10, abs_tol=1e-14):
                exec_errs.append(f"P53B2 crystal {prefix}_se mismatch")
            rec_cr[f"{prefix}_mean"] = rm
            rec_cr[f"{prefix}_se"] = rse
        if seed_cr_ok:
            for pol_k in ("plus", "cross"):
                asc = np.array(cr[f"rgg_sc_{pol_k}_seeds"], dtype=np.float64)
                adi = np.array(cr[f"rgg_dirac_{pol_k}_seeds"], dtype=np.float64)
                amu = np.array(cr[f"rgg_mult_{pol_k}_seeds"], dtype=np.float64)
                if float(np.max(np.abs((asc + adi) - amu))) > 1e-10 * max(1.0, float(np.max(np.abs(amu)))):
                    exec_errs.append(f"P53B2 crystal rgg {pol_k} per-seed additivity mismatch")
        recon["crystal"] = rec_cr

    # P53B.3: Complete structural & full PDE replay verification + separate G6 bucket
    b3 = p53b.get("P53B3")
    if type(b3) is not dict:
        exec_errs.append("missing P53B3")
        return exec_errs, prov_errs, g6_errs, recon

    frefs = b3.get("flat_references")
    cases = b3.get("g5a_stationary_induced_metric_cases")
    cy0 = b3.get("g5a_central_delay_y0")
    ref = b3.get("g5a_refinement_Rule1_Bloch_D4")
    l2b = b3.get("g5b_live_2body_reciprocal_pde")
    hyb = b3.get("g6_prescribed_ceiling_benchmark")
    if not all(type(x) is dict for x in (frefs, cases, cy0, ref, l2b)):
        exec_errs.append("P53B3 missing core derived sections")
    else:
        # Canonical closure note & open seams (provenance bucket)
        if l2b.get("closure_note") != CANONICAL_CLOSURE_NOTE:
            prov_errs.append("P53B3 g5b closure_note does not match canonical closure note")
        if not _exact_equal(b3.get("open_seams"), CANONICAL_OPEN_SEAMS):
            prov_errs.append("P53B3 open_seams do not match canonical open-seam ledger")

    if not exec_errs:
        L_bl, sig_bl, z_bl, L_d4, L_d5 = 16.0, 1.6, 3.5, 7.2, 6.4
        ns_map = _g5a_matched_step_counts()

        def _bm(rows_m: list[dict[str, Any]], spk: str) -> list[tuple[float, float, float, float]]:
            return [(float(r["q"]), float(r["species"][spk]["H_pp"]), float(r["species"][spk]["H_ps"]), float(r["species"][spk]["H_ss"])) for r in rows_m]

        def _re_pot(mlist: list[tuple[float, float, float, float]], Lb: float, ss: float) -> dict[str, Any] | None:
            for _, hpp, hps, hss in mlist:
                if abs(hpp * hss - hps * hps) <= 1e-18:
                    return None
            p0 = _solve_backreacted_potentials_from_hessians(mlist, Lb, ss, 1.0)
            if abs(p0["U_at_origin"]) <= 1e-18:
                return None
            amp = 0.008 / abs(p0["U_at_origin"])
            ep = _solve_backreacted_potentials_from_hessians(mlist, Lb, ss, amp)
            if sum(abs(m["U_m"]) + abs(m["V_m"]) for m in ep["modes"]) > 2.0:
                return None
            return ep

        h4_r = recon["b2"]["D4_N320_Lp5p2_Lz7p2"]["trlog"]["mult"]["raw"]["mean"]
        h5_r = recon["b2"]["D5_N320_Lp4p6_Lz6p4"]["trlog"]["mult"]["raw"]["mean"]
        hnc_r = recon["b2"]["D4_matched_coord_fixed_control"]["trlog"]["mult"]["raw"]["mean"]
        htf_r = recon["b2"]["D4_factorial_remapT_c0F"]["trlog"]["mult"]["raw"]["mean"]
        hft_r = recon["b2"]["D4_factorial_remapF_c0T"]["trlog"]["mult"]["raw"]["mean"]
        hws_r = [-v for v in h4_r]
        d4_bl_m = _bm(recon["b1"]["D4_L16_modes_1_to_5"], "mult")
        d5_bl_m = _bm(recon["b1"]["D5_L16_modes_1_to_5"], "mult")
        r1d4_ep = _re_pot(d4_bl_m, L_bl, sig_bl)
        r1d5_ep = _re_pot(d5_bl_m, L_bl, sig_bl)
        if r1d4_ep is None or r1d5_ep is None:
            exec_errs.append("P53B3 degenerate or inadmissible Bloch Hessian potentials")
        else:
            r2_ep = {
                "L_box": L_bl,
                "sigma_src": sig_bl,
                "modes": [{"q": m["q"], "rho_m": m["rho_m"], "U_m": m["U_m"], "V_m": 0.0, "gamma_m": 0.0} for m in r1d4_ep["modes"]],
                "U_at_origin": r1d4_ep["U_at_origin"],
                "V_at_origin": 0.0,
                "gamma_at_origin": 0.0,
            }
            flat_bl = [{"q": d4_bl_m[0][0], "rho_m": 0.0, "U_m": 0.0, "V_m": 0.0, "gamma_m": 0.0}]
            flat_d4 = [{"q": q4, "rho_m": 0.0, "U_m": 0.0, "V_m": 0.0, "gamma_m": 0.0}]
            flat_d5 = [{"q": q5, "rho_m": 0.0, "U_m": 0.0, "V_m": 0.0, "gamma_m": 0.0}]

            # 1) Verify all 6 flat references (exact replay with abs_tol=1e-15 -> closes R3-H1)
            flat_specs = [
                ("bloch_384", flat_bl, L_bl, 384, z_bl, 4.5, ns_map["bloch_384"], 32.0, -4.0, 7.0, 2.2, 1.2, 1e-4),
                ("bloch_480", flat_bl, L_bl, 480, z_bl, 4.5, ns_map["bloch_480"], 32.0, -4.0, 7.0, 2.2, 1.2, 1e-4),
                ("rgg_d4_384", flat_d4, L_d4, 384, 0.22 * L_d4, 1.8, ns_map["rgg_d4_384"], 18.0, -2.0, 14.0, 1.2, 0.08 * L_d4, 1e-4),
                ("rgg_d5_384", flat_d5, L_d5, 384, 0.22 * L_d5, 1.8, ns_map["rgg_d5_384"], 18.0, -2.0, 14.0, 1.2, 0.08 * L_d5, 1e-4),
                ("bloch_y0_384", flat_bl, L_bl, 384, 0.0, 4.5, ns_map["bloch_384"], 32.0, -4.0, 7.0, 2.2, 1.2, 1e-12),
                ("bloch_y0_480", flat_bl, L_bl, 480, 0.0, 4.5, ns_map["bloch_480"], 32.0, -4.0, 7.0, 2.2, 1.2, 1e-12),
            ]
            for fk, fmod, eLb, eN, eYi, eTf, eNs, eLx, ex0, ek0, esx, esy, dy_tol in flat_specs:
                fl = frefs.get(fk)
                if not (
                    type(fl) is dict and type(fl.get("Nx")) is int and fl["Nx"] == eN
                    and type(fl.get("Ny")) is int and fl["Ny"] == eN // 2
                    and type(fl.get("n_steps")) is int and fl["n_steps"] == eNs
                    and _is_num(fl.get("x_travel")) and 0.7 * eTf < float(fl["x_travel"]) <= 1.05 * eTf
                    and _is_num(fl.get("dy_meas")) and abs(float(fl["dy_meas"])) < dy_tol
                    and _is_nonneg_num(fl.get("E_rel_drift")) and float(fl["E_rel_drift"]) < 1e-4
                    and _is_nonneg_num(fl.get("spatial_tail_energy_frac"))
                    and _is_nonneg_num(fl.get("spectral_backward_branch_frac"))
                ):
                    exec_errs.append(f"P53B3 flat_references.{fk} invalid")
                    continue
                if replay_pdes:
                    rep_fl, rerr = _safe_replay(_evolve_2d_stripe_optics_in_metric, fmod, eLb, eN, eYi, eTf, eNs, eLx, ex0, ek0, esx, esy, label=f"flat.{fk}")
                    if rerr is not None or rep_fl is None:
                        exec_errs.append(f"P53B3 flat_references.{fk} {rerr}")
                        continue
                    mm = _compare_dict_fields(fl, rep_fl, rel_tol=1e-9, abs_tol=1e-15)
                    if mm:
                        exec_errs.append(f"P53B3 flat_references.{fk} replay mismatch: {mm[0]}")
                    recon["flat_refs"][fk] = rep_fl
                else:
                    recon["flat_refs"][fk] = dict(fl)

            # 2) Verify all 11 G5a stationary cases (potentials incl. gamma_at_origin + 1D & 2D replay)
            case_meta = [
                ("Rule1_Bloch_D4_Mult", r1d4_ep, d4_bl_m[0][0], z_bl, 2.0, 4.5, ns_map["bloch_384"], 10.0, 1.0, 32.0, -4.0, 7.0, 2.2, 1.2, "bloch_384"),
                ("Rule1_Bloch_D5_Mult", r1d5_ep, d5_bl_m[0][0], z_bl, 2.0, 4.5, ns_map["bloch_384"], 10.0, 1.0, 32.0, -4.0, 7.0, 2.2, 1.2, "bloch_384"),
                ("Rule1_FiniteRGG_D4_Raw", _re_pot([(q4, *h4_r)], L_d4, 0.1 * L_d4), q4, 0.22 * L_d4, 1.2, 1.8, ns_map["rgg_d4_384"], 18.0, 0.075 * L_d4, 18.0, -2.0, 14.0, 1.2, 0.08 * L_d4, "rgg_d4_384"),
                ("Rule1_FiniteRGG_D5_Raw", _re_pot([(q5, *h5_r)], L_d5, 0.1 * L_d5), q5, 0.22 * L_d5, 1.2, 1.8, ns_map["rgg_d5_384"], 18.0, 0.075 * L_d5, 18.0, -2.0, 14.0, 1.2, 0.08 * L_d5, "rgg_d5_384"),
                ("Rule2_WaitOnly_ImposedV0_D4", r2_ep, d4_bl_m[0][0], z_bl, 2.0, 4.5, ns_map["bloch_384"], 10.0, 1.0, 32.0, -4.0, 7.0, 2.2, 1.2, "bloch_384"),
                ("Control_FiniteRGG_CoordFixed_Raw", _re_pot([(q4, *hnc_r)], L_d4, 0.1 * L_d4), q4, 0.22 * L_d4, 1.2, 1.8, ns_map["rgg_d4_384"], 18.0, 0.075 * L_d4, 18.0, -2.0, 14.0, 1.2, 0.08 * L_d4, "rgg_d4_384"),
                ("Control_FiniteRGG_Fac_remapT_c0F_Raw", _re_pot([(q4, *htf_r)], L_d4, 0.1 * L_d4), q4, 0.22 * L_d4, 1.2, 1.8, ns_map["rgg_d4_384"], 18.0, 0.075 * L_d4, 18.0, -2.0, 14.0, 1.2, 0.08 * L_d4, "rgg_d4_384"),
                ("Control_FiniteRGG_Fac_remapF_c0T_Raw", _re_pot([(q4, *hft_r)], L_d4, 0.1 * L_d4), q4, 0.22 * L_d4, 1.2, 1.8, ns_map["rgg_d4_384"], 18.0, 0.075 * L_d4, 18.0, -2.0, 14.0, 1.2, 0.08 * L_d4, "rgg_d4_384"),
                ("Control_WrongSign_AntiGravity_D4", _re_pot([(q4, *hws_r)], L_d4, 0.1 * L_d4), q4, 0.22 * L_d4, 1.2, 1.8, ns_map["rgg_d4_384"], 18.0, 0.075 * L_d4, 18.0, -2.0, 14.0, 1.2, 0.08 * L_d4, "rgg_d4_384"),
                ("Control_Bloch_1Dirac_Only", _re_pot(_bm(recon["b1"]["D4_L16_modes_1_to_5"], "dirac1"), L_bl, sig_bl), d4_bl_m[0][0], z_bl, 2.0, 4.5, ns_map["bloch_384"], 10.0, 1.0, 32.0, -4.0, 7.0, 2.2, 1.2, "bloch_384"),
                ("Control_Bloch_4RealSc_Only", _re_pot(_bm(recon["b1"]["D4_L16_modes_1_to_5"], "sc4"), L_bl, sig_bl), d4_bl_m[0][0], z_bl, 2.0, 4.5, ns_map["bloch_384"], 10.0, 1.0, 32.0, -4.0, 7.0, 2.2, 1.2, "bloch_384"),
            ]
            for cname, epot, q_m, z_dr, t_bx, t_ph, nsp, mw_v, sp_v, Lx_v, x0_v, k0_v, sx_v, sy_v, fkey in case_meta:
                c = cases.get(cname)
                if type(c) is not dict or epot is None:
                    exec_errs.append(f"P53B3 missing case or inadmissible potential for {cname}")
                    continue
                if not (_floats_match(c.get("q_measured"), q_m, rel_tol=1e-10, abs_tol=1e-14) and _floats_match(c.get("q_assigned"), q_m, rel_tol=1e-10, abs_tol=1e-14)):
                    exec_errs.append(f"P53B3 {cname} q mismatch")
                spot = c.get("potentials")
                e_gao = epot["gamma_at_origin"]
                gao_ok = (e_gao is None and type(spot) is dict and spot.get("gamma_at_origin") is None) or (
                    e_gao is not None and type(spot) is dict and _floats_match(spot.get("gamma_at_origin"), float(e_gao), rel_tol=1e-10, abs_tol=1e-14)
                )
                if not (
                    type(spot) is dict and type(spot.get("modes")) is list and len(spot["modes"]) == len(epot["modes"])
                    and _floats_match(spot.get("L_box"), epot["L_box"], rel_tol=1e-12, abs_tol=1e-14)
                    and _floats_match(spot.get("sigma_src"), epot["sigma_src"], rel_tol=1e-12, abs_tol=1e-14)
                    and _floats_match(spot.get("U_at_origin"), epot["U_at_origin"], rel_tol=1e-11, abs_tol=1e-14)
                    and _floats_match(spot.get("V_at_origin"), epot["V_at_origin"], rel_tol=1e-11, abs_tol=1e-14)
                    and gao_ok
                ):
                    exec_errs.append(f"P53B3 {cname} potentials decoupled")
                    continue
                for sm, em in zip(spot["modes"], epot["modes"]):
                    if not (
                        type(sm) is dict
                        and all(_floats_match(sm.get(k), float(em[k]), rel_tol=1e-11, abs_tol=1e-14) for k in ("q", "rho_m", "U_m", "V_m"))
                        and (
                            (em["gamma_m"] is None and sm.get("gamma_m") is None)
                            or (em["gamma_m"] is not None and _floats_match(sm.get("gamma_m"), float(em["gamma_m"]), rel_tol=1e-11, abs_tol=1e-14))
                        )
                    ):
                        exec_errs.append(f"P53B3 {cname} mode potentials decoupled")
                        break
                bx, ph = c.get("trapped_packet_1d"), c.get("stripe_optics_2d")
                if not (
                    type(bx) is dict and type(ph) is dict
                    and type(bx.get("N_grid")) is int and bx["N_grid"] == 512
                    and type(bx.get("n_steps")) is int and bx["n_steps"] == 1600
                    and _is_num(bx.get("a_meas")) and _is_num(bx.get("a_pred_from_U_grad")) and abs(float(bx["a_pred_from_U_grad"])) > 1e-12
                    and _is_num(bx.get("z_start")) and _is_num(bx.get("z_end")) and _is_num(bx.get("dz_shift"))
                    and _floats_match(bx["dz_shift"], float(bx["z_end"]) - float(bx["z_start"]), rel_tol=1e-10, abs_tol=1e-14)
                    and _floats_match(bx.get("a_ratio"), float(bx["a_meas"]) / float(bx["a_pred_from_U_grad"]), rel_tol=1e-6, abs_tol=1e-14)
                    and bx.get("attractive_toward_mass1") is bool(float(bx["a_meas"]) < 0.0 and float(bx["dz_shift"]) < 0.0)
                    and _is_nonneg_num(bx.get("Q_rel_drift")) and float(bx["Q_rel_drift"]) < 1e-12
                    and _is_nonneg_num(bx.get("E_rel_drift")) and float(bx["E_rel_drift"]) < 1e-4
                    and type(ph.get("Nx")) is int and ph["Nx"] == 384 and type(ph.get("Ny")) is int and ph["Ny"] == 192
                    and type(ph.get("n_steps")) is int and ph["n_steps"] == nsp
                    and _is_num(ph.get("dy_meas")) and _is_num(ph.get("dy_1x_wkb")) and abs(float(ph["dy_1x_wkb"])) > 1e-12
                    and _floats_match(ph.get("stripe_disp_vs_1x_wkb"), float(ph["dy_meas"]) / float(ph["dy_1x_wkb"]), rel_tol=1e-6, abs_tol=1e-14)
                    and _floats_match(ph.get("gamma_from_disp"), float(ph["stripe_disp_vs_1x_wkb"]) - 1.0, rel_tol=1e-6, abs_tol=1e-14)
                    and _is_num(ph.get("x_travel")) and 0.7 * t_ph < float(ph["x_travel"]) <= 1.05 * t_ph
                    and _is_num(ph.get("delay_dx")) and _is_num(ph.get("dx_1x_wkb")) and abs(float(ph["dx_1x_wkb"])) > 1e-12
                    and _floats_match(ph.get("delay_vs_1x_wkb"), float(ph["delay_dx"]) / float(ph["dx_1x_wkb"]), rel_tol=1e-6, abs_tol=1e-14)
                    and _is_nonneg_num(ph.get("E_rel_drift")) and float(ph["E_rel_drift"]) < 1e-4
                ):
                    exec_errs.append(f"P53B3 {cname} numerics/conservation invalid")
                    continue
                fl_rec = recon["flat_refs"].get(fkey)
                if fl_rec is not None and not _floats_match(ph["delay_dx"], float(ph["x_travel"]) - float(fl_rec["x_travel"]), rel_tol=1e-9, abs_tol=1e-14):
                    exec_errs.append(f"P53B3 {cname} delay_dx mismatch")
                if replay_pdes:
                    rep_bx, eb = _safe_replay(_evolve_1d_trapped_packet_in_metric, epot["modes"], epot["L_box"], 512, z_dr, t_bx, 1600, mw_v, sp_v, label=f"{cname}.1d")
                    rep_ph, ep_err = _safe_replay(_evolve_2d_stripe_optics_in_metric, epot["modes"], epot["L_box"], 384, z_dr, t_ph, nsp, Lx_v, x0_v, k0_v, sx_v, sy_v, label=f"{cname}.2d")
                    if eb is not None or rep_bx is None:
                        exec_errs.append(f"P53B3 {cname} {eb}")
                        continue
                    if ep_err is not None or rep_ph is None:
                        exec_errs.append(f"P53B3 {cname} {ep_err}")
                        continue
                    mm_b = _compare_dict_fields(bx, rep_bx, rel_tol=1e-9, abs_tol=1e-15)
                    if mm_b:
                        exec_errs.append(f"P53B3 {cname} 1D replay mismatch: {mm_b[0]}")
                    mm_p = _compare_dict_fields(ph, rep_ph, rel_tol=1e-9, abs_tol=1e-15)
                    if mm_p:
                        exec_errs.append(f"P53B3 {cname} 2D replay mismatch: {mm_p[0]}")
                    if fl_rec is not None:
                        dx_sh_r = float(rep_ph["x_travel"]) - float(fl_rec["x_travel"])
                        rep_ph["delay_dx"] = dx_sh_r
                        rep_ph["delay_vs_1x_wkb"] = (dx_sh_r / float(rep_ph["dx_1x_wkb"]) if abs(float(rep_ph["dx_1x_wkb"])) > 1e-12 else None)
                        rep_ph["gamma_from_disp"] = (float(rep_ph["stripe_disp_vs_1x_wkb"]) - 1.0 if rep_ph["stripe_disp_vs_1x_wkb"] is not None else None)
                    recon["cases"][cname] = {"potentials": epot, "trapped_packet_1d": rep_bx, "stripe_optics_2d": rep_ph}
                else:
                    recon["cases"][cname] = {"potentials": epot, "trapped_packet_1d": dict(bx), "stripe_optics_2d": dict(ph)}

            # 3) Verify central y=0 propagation delay cases (NO sign check on mean_U -> resolves R3-H3)
            fl_y0_rec = recon["flat_refs"].get("bloch_y0_384")
            fl_y0_x = float(fl_y0_rec["x_travel"]) if fl_y0_rec is not None else None
            for sname, epot in [("Rule1_Bloch_D4_Mult", r1d4_ep), ("Rule1_Bloch_D5_Mult", r1d5_ep), ("Rule2_WaitOnly_ImposedV0_D4", r2_ep)]:
                sr = cy0.get(sname)
                if not (
                    type(sr) is dict and type(sr.get("Nx")) is int and sr["Nx"] == 384 and type(sr.get("Ny")) is int and sr["Ny"] == 192
                    and type(sr.get("n_steps")) is int and sr["n_steps"] == ns_map["bloch_384"]
                    and _is_num(sr.get("dy_meas")) and abs(float(sr["dy_meas"])) < 1e-12
                    and _is_num(sr.get("x_travel")) and 3.0 < float(sr["x_travel"]) <= 4.75
                    and _is_num(sr.get("mean_U")) and abs(float(sr["mean_U"])) > 1e-12
                    and _is_num(sr.get("delay_dx")) and _is_num(sr.get("dx_1x_lat")) and abs(float(sr["dx_1x_lat"])) > 1e-12
                    and _is_num(sr.get("central_delay_vs_1x_lat"))
                    and fl_y0_x is not None
                    and _floats_match(sr["delay_dx"], float(sr["x_travel"]) - fl_y0_x, rel_tol=1e-9, abs_tol=1e-14)
                    and _floats_match(sr["dx_1x_lat"], -fl_y0_x * float(sr["mean_U"]), rel_tol=1e-9, abs_tol=1e-14)
                    and _floats_match(sr["central_delay_vs_1x_lat"], float(sr["delay_dx"]) / float(sr["dx_1x_lat"]), rel_tol=1e-6, abs_tol=1e-14)
                    and _is_nonneg_num(sr.get("E_rel_drift")) and float(sr["E_rel_drift"]) < 1e-4
                ):
                    exec_errs.append(f"P53B3 central_delay_y0.{sname} invalid")
                    continue
                if replay_pdes:
                    rep_cy, ec = _safe_replay(_evolve_2d_stripe_optics_in_metric, epot["modes"], L_bl, 384, 0.0, 4.5, ns_map["bloch_384"], 32.0, -4.0, 7.0, 2.2, 1.2, label=f"cy0.{sname}")
                    if ec is not None or rep_cy is None:
                        exec_errs.append(f"P53B3 central_delay_y0.{sname} {ec}")
                        continue
                    mm_c = _compare_dict_fields(sr, rep_cy, rel_tol=1e-9, abs_tol=1e-15)
                    if mm_c:
                        exec_errs.append(f"P53B3 central_delay_y0.{sname} replay mismatch: {mm_c[0]}")
                    dx_sh_c = float(rep_cy["x_travel"]) - fl_y0_x
                    dx_1x_c = -fl_y0_x * float(rep_cy["mean_U"])
                    rep_cy["delay_dx"] = dx_sh_c
                    rep_cy["dx_1x_lat"] = dx_1x_c
                    rep_cy["central_delay_vs_1x_lat"] = (dx_sh_c / dx_1x_c if abs(dx_1x_c) > 1e-12 else None)
                    recon["cy0"][sname] = rep_cy
                else:
                    recon["cy0"][sname] = dict(sr)

            # 4) Verify refinement outputs (full replay of box_1024, stripe_offaxis_480, central_y0_480)
            rb, rp, rc = ref.get("box_1024"), ref.get("stripe_offaxis_480"), ref.get("central_y0_480")
            fl480_rec = recon["flat_refs"].get("bloch_480")
            fly0480_rec = recon["flat_refs"].get("bloch_y0_480")
            fl480_x = float(fl480_rec["x_travel"]) if fl480_rec is not None else None
            fly0480_x = float(fly0480_rec["x_travel"]) if fly0480_rec is not None else None
            base_rec = recon["cases"].get("Rule1_Bloch_D4_Mult")
            cy0_rec = recon["cy0"].get("Rule1_Bloch_D4_Mult")
            if not (
                type(rb) is dict and type(rp) is dict and type(rc) is dict and base_rec is not None and cy0_rec is not None
                and type(rb.get("N_grid")) is int and rb["N_grid"] == 1024 and type(rb.get("n_steps")) is int and rb["n_steps"] == 3200
                and type(rp.get("Nx")) is int and rp["Nx"] == 480 and type(rp.get("Ny")) is int and rp["Ny"] == 240
                and type(rp.get("n_steps")) is int and rp["n_steps"] == ns_map["bloch_480"]
                and type(rc.get("Nx")) is int and rc["Nx"] == 480 and type(rc.get("Ny")) is int and rc["Ny"] == 240
                and type(rc.get("n_steps")) is int and rc["n_steps"] == ns_map["bloch_480"]
                and _is_nonneg_num(rb.get("Q_rel_drift")) and float(rb["Q_rel_drift"]) < 1e-12
                and _is_nonneg_num(rb.get("E_rel_drift")) and float(rb["E_rel_drift"]) < 1e-4
                and _is_nonneg_num(rp.get("E_rel_drift")) and float(rp["E_rel_drift"]) < 1e-4
                and _is_nonneg_num(rc.get("E_rel_drift")) and float(rc["E_rel_drift"]) < 1e-4
                and _is_num(rc.get("dy_meas")) and abs(float(rc["dy_meas"])) < 1e-12
                and _is_num(rb.get("a_ratio")) and _is_num(rp.get("stripe_disp_vs_1x_wkb"))
                and _is_num(rp.get("x_travel")) and _is_num(rp.get("delay_dx")) and abs(float(rp["delay_dx"])) > 1e-12
                and _is_num(rp.get("dx_1x_wkb")) and abs(float(rp["dx_1x_wkb"])) > 1e-12
                and _floats_match(rp.get("delay_vs_1x_wkb"), float(rp["delay_dx"]) / float(rp["dx_1x_wkb"]), rel_tol=1e-6, abs_tol=1e-14)
                and _floats_match(rp.get("gamma_from_disp"), float(rp["stripe_disp_vs_1x_wkb"]) - 1.0, rel_tol=1e-6, abs_tol=1e-14)
                and _is_num(rc.get("x_travel")) and _is_num(rc.get("mean_U")) and abs(float(rc["mean_U"])) > 1e-12
                and _is_num(rc.get("delay_dx")) and _is_num(rc.get("dx_1x_lat")) and abs(float(rc["dx_1x_lat"])) > 1e-12
                and _is_num(rc.get("central_delay_vs_1x_lat"))
                and fl480_x is not None and _floats_match(rp["delay_dx"], float(rp["x_travel"]) - fl480_x, rel_tol=1e-9, abs_tol=1e-14)
                and fly0480_x is not None and _floats_match(rc["delay_dx"], float(rc["x_travel"]) - fly0480_x, rel_tol=1e-9, abs_tol=1e-14)
                and _floats_match(rc["dx_1x_lat"], -fly0480_x * float(rc["mean_U"]), rel_tol=1e-9, abs_tol=1e-14)
                and _floats_match(rc["central_delay_vs_1x_lat"], float(rc["delay_dx"]) / float(rc["dx_1x_lat"]), rel_tol=1e-6, abs_tol=1e-14)
                and _is_nonneg_num(ref.get("a_ratio_diff")) and _is_nonneg_num(ref.get("disp_diff"))
                and _is_nonneg_num(ref.get("offaxis_delay_rel_diff")) and _is_nonneg_num(ref.get("central_y0_delay_diff"))
            ):
                exec_errs.append("P53B3 refinement structure invalid")
            else:
                if replay_pdes:
                    rep_rb, e1 = _safe_replay(_evolve_1d_trapped_packet_in_metric, r1d4_ep["modes"], L_bl, 1024, z_bl, 2.0, 3200, 10.0, 1.0, label="ref.box_1024")
                    rep_rp, e2 = _safe_replay(_evolve_2d_stripe_optics_in_metric, r1d4_ep["modes"], L_bl, 480, z_bl, 4.5, ns_map["bloch_480"], 32.0, -4.0, 7.0, 2.2, 1.2, label="ref.stripe_480")
                    rep_rc, e3 = _safe_replay(_evolve_2d_stripe_optics_in_metric, r1d4_ep["modes"], L_bl, 480, 0.0, 4.5, ns_map["bloch_480"], 32.0, -4.0, 7.0, 2.2, 1.2, label="ref.cy0_480")
                    if e1 or e2 or e3 or rep_rb is None or rep_rp is None or rep_rc is None:
                        exec_errs.append(f"P53B3 refinement replay error: {e1 or e2 or e3}")
                    else:
                        for lbl, sv_d, rv_d in (("box_1024", rb, rep_rb), ("stripe_offaxis_480", rp, rep_rp), ("central_y0_480", rc, rep_rc)):
                            mm_r = _compare_dict_fields(sv_d, rv_d, rel_tol=1e-9, abs_tol=1e-15)
                            if mm_r:
                                exec_errs.append(f"P53B3 refinement {lbl} replay mismatch: {mm_r[0]}")
                        rb_u, rp_u, rc_u = rep_rb, rep_rp, rep_rc
                        rp_u["delay_dx"] = float(rp_u["x_travel"]) - fl480_x
                        rc_u["delay_dx"] = float(rc_u["x_travel"]) - fly0480_x
                        rc_u["dx_1x_lat"] = -fly0480_x * float(rc_u["mean_U"])
                        rc_u["central_delay_vs_1x_lat"] = rc_u["delay_dx"] / rc_u["dx_1x_lat"]
                else:
                    rb_u, rp_u, rc_u = dict(rb), dict(rp), dict(rc)
                if not exec_errs:
                    b_bx, b_ph = base_rec["trapped_packet_1d"], base_rec["stripe_optics_2d"]
                    ard = abs(float(rb_u["a_ratio"]) - float(b_bx["a_ratio"]))
                    dsp = abs(float(rp_u["stripe_disp_vs_1x_wkb"]) - float(b_ph["stripe_disp_vs_1x_wkb"]))
                    odr = abs(float(rp_u["delay_dx"]) - float(b_ph["delay_dx"])) / abs(float(rp_u["delay_dx"]))
                    cyd = abs(float(rc_u["central_delay_vs_1x_lat"]) - float(cy0_rec["central_delay_vs_1x_lat"]))
                    if not _floats_match(ref["a_ratio_diff"], ard, rel_tol=1e-8, abs_tol=1e-14):
                        exec_errs.append("P53B3 refinement a_ratio_diff mismatch")
                    if not _floats_match(ref["disp_diff"], dsp, rel_tol=1e-8, abs_tol=1e-14):
                        exec_errs.append("P53B3 refinement disp_diff mismatch")
                    if not _floats_match(ref["offaxis_delay_rel_diff"], odr, rel_tol=1e-8, abs_tol=1e-14):
                        exec_errs.append("P53B3 refinement offaxis_delay_rel_diff mismatch")
                    if not _floats_match(ref["central_y0_delay_diff"], cyd, rel_tol=1e-8, abs_tol=1e-14):
                        exec_errs.append("P53B3 refinement central_y0_delay_diff mismatch")
                    recon["ref"] = {
                        "a_ratio_diff": ard,
                        "disp_diff": dsp,
                        "offaxis_delay_rel_diff": odr,
                        "central_y0_delay_diff": cyd,
                    }

            # 5) Verify all 7 G5b live & frozen two-body cases with domain admissibility & exact-zero check
            d4_bl_neg = [(qm, -hpp, -hps, -hss) for qm, hpp, hps, hss in d4_bl_m]
            l2b_specs = [
                ("Live2Body_Bloch_D4_EqualMass", d4_bl_m, L_bl, 10.0, 10.0, 2.5e-5, -2.5, +2.5, 0.85, 2.5, 512, 1600, False),
                ("Live2Body_Bloch_D4_EqualMass_dt3200", d4_bl_m, L_bl, 10.0, 10.0, 2.5e-5, -2.5, +2.5, 0.85, 2.5, 512, 3200, False),
                ("Live2Body_Bloch_D4_UnequalMass", d4_bl_m, L_bl, 10.0, 15.0, 2.5e-5, -2.5, +2.5, 0.85, 2.5, 512, 1600, False),
                ("Live2Body_FiniteRGG_D4_Raw_EqualMass", [(q4, *h4_r)], L_d4, 18.0, 18.0, 4.0e-5, -1.2, +1.2, 0.45, 1.4, 512, 1600, False),
                ("Live2Body_WrongSign_AntiGravity", d4_bl_neg, L_bl, 10.0, 10.0, 2.5e-5, -2.5, +2.5, 0.85, 2.5, 512, 1600, False),
                ("Live2Body_Discrim_Live", d4_bl_m, L_bl, 10.0, 10.0, 1.3e-4, -2.5, +2.5, 0.85, 7.5, 512, 4000, False),
                ("Live2Body_Discrim_Frozen", d4_bl_m, L_bl, 10.0, 10.0, 1.3e-4, -2.5, +2.5, 0.85, 7.5, 512, 4000, True),
            ]
            for lname, mlist, Lb, m1v, m2v, gc, z1i, z2i, sigv, tev, ngv, nsv, frz in l2b_specs:
                lr = l2b.get(lname)
                if not (
                    type(lr) is dict
                    and type(lr.get("N_grid")) is int and lr["N_grid"] == ngv
                    and type(lr.get("n_steps")) is int and lr["n_steps"] == nsv
                    and _floats_match(lr.get("L_box"), Lb, rel_tol=1e-12, abs_tol=1e-14)
                    and _floats_match(lr.get("t_end"), tev, rel_tol=1e-12, abs_tol=1e-14)
                    and _floats_match(lr.get("m1"), m1v, rel_tol=1e-12, abs_tol=1e-14)
                    and _floats_match(lr.get("m2"), m2v, rel_tol=1e-12, abs_tol=1e-14)
                    and _floats_match(lr.get("g_cpl"), gc, rel_tol=1e-12, abs_tol=1e-16)
                    and lr.get("freeze_metric") is frz
                    and _is_num(lr.get("a1_meas")) and abs(float(lr["a1_meas"])) > 1e-12
                    and _is_num(lr.get("a2_meas"))
                    and _is_num(lr.get("z1_start")) and _is_num(lr.get("z1_end"))
                    and _is_num(lr.get("z2_start")) and _is_num(lr.get("z2_end"))
                    and _is_num(lr.get("dsep_approach"))
                    and _floats_match(lr.get("a2_over_a1"), float(lr["a2_meas"]) / float(lr["a1_meas"]), rel_tol=1e-6, abs_tol=1e-14)
                    and _floats_match(lr.get("expected_a2_over_a1"), -m1v / m2v, rel_tol=1e-12, abs_tol=1e-14)
                    and _is_nonneg_num(lr.get("newton3_force_balance_err"))
                    and _is_nonneg_num(lr.get("Q1_rel_drift")) and float(lr["Q1_rel_drift"]) < 1e-12
                    and _is_nonneg_num(lr.get("Q2_rel_drift")) and float(lr["Q2_rel_drift"]) < 1e-12
                    and _is_num(lr.get("U_max_final")) and _is_nonneg_num(lr.get("max_dU_from_t0"))
                    and (not frz or float(lr["max_dU_from_t0"]) == 0.0)
                    and _is_nonneg_num(lr.get("max_sync_field_res"))
                    and _is_nonneg_num(lr.get("init_spatial_stress_to_energy_ratio"))
                    and lr.get("mutually_attractive") is bool(float(lr["a1_meas"]) > 0.0 and float(lr["a2_meas"]) < 0.0 and (float(lr["z1_end"]) - float(lr["z1_start"])) > 0.0 and (float(lr["z2_end"]) - float(lr["z2_start"])) < 0.0)
                    and lr.get("mutually_repulsive") is bool(float(lr["a1_meas"]) < 0.0 and float(lr["a2_meas"]) > 0.0 and (float(lr["z1_end"]) - float(lr["z1_start"])) < 0.0 and (float(lr["z2_end"]) - float(lr["z2_start"])) > 0.0)
                ):
                    exec_errs.append(f"P53B3 {lname} malformed or conservation/param invalid")
                    continue
                exp_dsep = (float(lr["z2_start"]) - float(lr["z1_start"])) - (float(lr["z2_end"]) - float(lr["z1_end"]))
                if not _floats_match(lr["dsep_approach"], exp_dsep, rel_tol=1e-10, abs_tol=1e-14):
                    exec_errs.append(f"P53B3 {lname} dsep_approach mismatch")
                n3_den = abs(m1v * float(lr["a1_meas"])) + abs(m2v * float(lr["a2_meas"]))
                exp_n3 = abs(m1v * float(lr["a1_meas"]) + m2v * float(lr["a2_meas"])) / n3_den if n3_den > 1e-18 else 1.0
                if not _floats_match(lr["newton3_force_balance_err"], exp_n3, rel_tol=1e-8, abs_tol=1e-14):
                    exec_errs.append(f"P53B3 {lname} newton3_force_balance_err mismatch")
                # Replay-domain admissibility guard (prevents overflow in exp on rescaled Hessians -> R3-M5)
                admissible = True
                for _, hpp, hps, hss in mlist:
                    det = hpp * hss - hps * hps
                    if abs(det) <= 1e-18:
                        admissible = False
                        break
                    est_pot = (2.0 / Lb) * gc * (m1v + m2v) * (abs(hss) + abs(hps)) / abs(det)
                    if est_pot > 2.0:
                        admissible = False
                        break
                if not admissible:
                    exec_errs.append(f"P53B3 {lname} Hessian outside replay-domain admissibility bound")
                    continue
                if replay_pdes:
                    rep2, e2b = _safe_replay(_evolve_live_2body_reciprocal_pde, mlist, Lb, m1v, m2v, gc, z1i, z2i, sigv, tev, ngv, nsv, frz, label=f"l2b.{lname}")
                    if e2b is not None or rep2 is None:
                        exec_errs.append(f"P53B3 {lname} {e2b}")
                        continue
                    mm2 = _compare_dict_fields(lr, rep2, rel_tol=1e-9, abs_tol=1e-15)
                    if mm2:
                        exec_errs.append(f"P53B3 {lname} replay mismatch: {mm2[0]}")
                    recon["l2b"][lname] = rep2
                else:
                    recon["l2b"][lname] = dict(lr)

            if not exec_errs:
                eq_a2 = float(recon["l2b"]["Live2Body_Bloch_D4_EqualMass"]["a2_meas"])
                un_a2 = float(recon["l2b"]["Live2Body_Bloch_D4_UnequalMass"]["a2_meas"])
                eq_a1 = float(recon["l2b"]["Live2Body_Bloch_D4_EqualMass"]["a1_meas"])
                dt_a1 = float(recon["l2b"]["Live2Body_Bloch_D4_EqualMass_dt3200"]["a1_meas"])
                dl_d = float(recon["l2b"]["Live2Body_Discrim_Live"]["dsep_approach"])
                df_d = float(recon["l2b"]["Live2Body_Discrim_Frozen"]["dsep_approach"])
                if abs(eq_a2) <= 1e-12 or abs(dt_a1) <= 1e-12 or abs(df_d) <= 1e-12:
                    exec_errs.append("P53B3 G5b summary denominators degenerate")
                else:
                    r_wep = un_a2 / eq_a2
                    r_dt = abs(dt_a1 - eq_a1) / abs(dt_a1)
                    r_lvf = (dl_d - df_d) / abs(df_d)
                    if not _floats_match(l2b.get("wep_unequal_vs_equal_a2_ratio"), r_wep, rel_tol=1e-9, abs_tol=1e-14):
                        exec_errs.append("P53B3 wep_unequal_vs_equal_a2_ratio mismatch")
                    if not _floats_match(l2b.get("dt_refinement_a1_rel_diff"), r_dt, rel_tol=1e-9, abs_tol=1e-14):
                        exec_errs.append("P53B3 dt_refinement_a1_rel_diff mismatch")
                    if not _floats_match(l2b.get("live_vs_frozen_dsep_rel_diff"), r_lvf, rel_tol=1e-9, abs_tol=1e-14):
                        exec_errs.append("P53B3 live_vs_frozen_dsep_rel_diff mismatch")
                    recon["l2b"]["wep_unequal_vs_equal_a2_ratio"] = r_wep
                    recon["l2b"]["dt_refinement_a1_rel_diff"] = r_dt
                    recon["l2b"]["live_vs_frozen_dsep_rel_diff"] = r_lvf

    # 6) G6 prescribed benchmark internal algebraic consistency (strictly isolated in g6_errs -> resolves R3-H3)
    if type(hyb) is not dict:
        g6_errs.append("P53B3 missing g6_prescribed_ceiling_benchmark")
    else:
        if hyb.get("epistemic_note") != CANONICAL_G6_EPISTEMIC_NOTE:
            g6_errs.append("P53B3 g6 epistemic_note does not match canonical note")
        hcurve = hyb.get("curve")
        exp_fracs = [0.01, 0.10, 0.50, 0.90, 0.98]
        if not (
            type(hcurve) is list and len(hcurve) == 5
            and _is_nonneg_num(hyb.get("max_c_loc_err"))
            and _is_num(hyb.get("weak_field_c_to_clock_ratio"))
            and _is_num(hyb.get("clock_at_0p98")) and _is_num(hyb.get("bi_speed_at_0p98"))
        ):
            g6_errs.append("P53B3 g6_prescribed_ceiling_benchmark malformed")
        else:
            rec_curve: list[dict[str, float]] = []
            max_err_rec = 0.0
            for pt, ef in zip(hcurve, exp_fracs):
                if not (
                    type(pt) is dict
                    and _floats_match(pt.get("load_frac"), ef, rel_tol=1e-12, abs_tol=1e-14)
                    and _is_num(pt.get("grav_clock_N"))
                    and _is_num(pt.get("grav_reach_a"))
                    and _is_num(pt.get("grav_c_coord"))
                    and _is_num(pt.get("grav_c_loc"))
                    and _is_num(pt.get("bi_twist_speed"))
                ):
                    g6_errs.append("P53B3 g6 curve point malformed")
                    break
                nv, av, ccv, clv, biv = (
                    float(pt["grav_clock_N"]),
                    float(pt["grav_reach_a"]),
                    float(pt["grav_c_coord"]),
                    float(pt["grav_c_loc"]),
                    float(pt["bi_twist_speed"]),
                )
                if not _floats_match(ccv, nv * av, rel_tol=1e-12, abs_tol=1e-15):
                    g6_errs.append("P53B3 g6 curve grav_c_coord != grav_clock_N * grav_reach_a")
                    break
                max_err_rec = max(max_err_rec, abs(clv - 1.0))
                rec_curve.append(
                    {
                        "load_frac": ef,
                        "grav_clock_N": nv,
                        "grav_reach_a": av,
                        "grav_c_coord": ccv,
                        "grav_c_loc": clv,
                        "bi_twist_speed": biv,
                    }
                )
            if not g6_errs and len(rec_curve) == 5:
                if (
                    not _floats_match(hyb["max_c_loc_err"], max_err_rec, rel_tol=1e-12, abs_tol=1e-15)
                    or not _floats_match(hyb["clock_at_0p98"], rec_curve[-1]["grav_clock_N"], rel_tol=1e-12, abs_tol=1e-15)
                    or not _floats_match(hyb["bi_speed_at_0p98"], rec_curve[-1]["bi_twist_speed"], rel_tol=1e-12, abs_tol=1e-15)
                ):
                    g6_errs.append("P53B3 g6 summary inconsistent with curve points")
                else:
                    recon["g6"] = {
                        "curve": rec_curve,
                        "max_c_loc_err": max_err_rec,
                        "weak_field_c_to_clock_ratio": float(hyb["weak_field_c_to_clock_ratio"]),
                        "clock_at_0p98": rec_curve[-1]["grav_clock_N"],
                        "bi_speed_at_0p98": rec_curve[-1]["bi_twist_speed"],
                    }

    return exec_errs, prov_errs, g6_errs, recon


def derive_p53c_matrix(
    p53a: Any, p53b: Any, upstream: Any, replay_pdes: bool = True
) -> dict[str, Any]:
    """
    Structured defensive adjudication cleanly separating:
      1. execution_valid (derived computation schema, conservation, replay),
      2. evidence_valid (execution_valid + upstream pin and canonical notes),
      3. g6_evidence_valid (independent internal consistency of prescribed G6),
      4. independent physical gate booleans (G1-G6) evaluated strictly from
         independently reconstructed quantities (resolves R3-C1, R3-H1, R3-H3, R3-M5).
    """
    exec_errs, prov_errs, g6_errs, recon = _validate_evidence_integrity(
        p53a, p53b, upstream, replay_pdes=replay_pdes
    )
    execution_valid = len(exec_errs) == 0
    ev_ok = execution_valid and len(prov_errs) == 0
    g6_ev_ok = len(g6_errs) == 0

    g1_bloch_ok = False
    g2a_raw_sign_ok = False
    g2b_ratio_compat_ok = False
    g3_cpd_bal_ok = False
    g4_spin_iso_ok = False
    g5a_stationary_ok = False
    g5b_live_2body_ok = False
    g6_prescribed_ok = False

    ctrl_r2a_elim = False
    ctrl_r2b_elim = False
    ctrl_r3_elim = False
    ctrl_cpd_elim = False
    ctrl_cpd_opt_elim = False
    ctrl_species_elim = False
    ctrl_spin_elim = False
    ctrl_crys_elim = False

    if ev_ok:
        b1 = recon["b1"]
        b2 = recon["b2"]

        # G1: Continuum Bloch scaling & vacuum cancellation (from recon)
        def _bloch_dim_ok(key: str, tgt_gam: float, rpp_cap: float, gam_tol: float) -> bool:
            rows = b1[key]
            rpps = [abs(r["species"]["mult"]["H_pp_over_H_ps"]) for r in rows]
            gams = [r["species"]["mult"]["gamma"] for r in rows]
            return bool(
                all(abs(r["species"]["mult"]["g0"]) < 1e-12 and r["species"]["mult"]["H_ps"] < 0.0 and r["species"]["mult"]["M_ind"] > 0.0 for r in rows)
                and rpps[2] < rpps[1] < rpps[0] and rpps[2] < rpp_cap
                and abs(gams[2] - tgt_gam) < abs(gams[1] - tgt_gam) < abs(gams[0] - tgt_gam)
                and abs(gams[2] - tgt_gam) < gam_tol
            )

        g1_bloch_ok = bool(_bloch_dim_ok("D4_scaling_L8_12_16", 1.0, 0.02, 0.03) and _bloch_dim_ok("D5_scaling_L8_12_16", 0.5, 0.01, 0.02))

        # G2a & G2b: Strictly from independently reconstructed summaries & pairings, with _is_num guards
        d3_rt = b2["D3_N256_Lz8"]["trlog"]["mult"]["raw"]
        d3_rk = b2["D3_N256_Lz8"]["smooth_k0"]["mult"]["raw"]
        d4_rt = b2["D4_N320_Lp5p2_Lz7p2"]["trlog"]["mult"]["raw"]
        d4_rk = b2["D4_N320_Lp5p2_Lz7p2"]["smooth_k0"]["mult"]["raw"]
        d5_rt = b2["D5_N320_Lp4p6_Lz6p4"]["trlog"]["mult"]["raw"]
        d5_rk = b2["D5_N320_Lp4p6_Lz6p4"]["smooth_k0"]["mult"]["raw"]
        d4_hi_rt = b2["D4_fixed_box_hi_rho_Lp5p2_N416"]["trlog"]["mult"]["raw"]
        d4_hi_rk = b2["D4_fixed_box_hi_rho_Lp5p2_N416"]["smooth_k0"]["mult"]["raw"]
        h0_4s = abs(b2["D4_fixed_rho_small_Lp4p4_N194"]["trlog"]["mult"]["H0"]["mean"][1])
        h0_4l = abs(b2["D4_N320_Lp5p2_Lz7p2"]["trlog"]["mult"]["H0"]["mean"][1])
        h0_5s = abs(b2["D5_fixed_rho_small_Lp3p8_N149"]["trlog"]["mult"]["H0"]["mean"][1])
        h0_5l = abs(b2["D5_N320_Lp4p6_Lz6p4"]["trlog"]["mult"]["H0"]["mean"][1])
        q2_t_p = recon["paired"]["q2_uv_8s"]["trlog"]
        q2_k_p = recon["paired"]["q2_uv_8s"]["smooth_k0"]

        def _keff_pos(d: dict[str, Any]) -> bool:
            return _is_num(d.get("eff_stiff_phi")) and float(d["eff_stiff_phi"]) > 0.0

        def _abs_lt(val: Any, cap: float) -> bool:
            return _is_num(val) and abs(float(val)) < cap

        def _within_se(val: Any, se: Any, tgt: float, n_sig: float, abs_cap: float) -> bool:
            return _is_num(val) and _is_num(se) and abs(float(val) - tgt) <= n_sig * float(se) and abs(float(val) - tgt) < abs_cap

        g2a_raw_sign_ok = bool(
            d3_rt["z_H_ps"] < -5.0 and d3_rt["det_H"] < 0.0
            and d3_rk["z_H_ps"] < -5.0 and d3_rk["det_H"] < 0.0
            and d4_rt["z_H_ps"] < -5.0 and d4_rt["det_H"] < 0.0 and _keff_pos(d4_rt)
            and d4_rk["z_H_ps"] < -5.0 and d4_rk["det_H"] < 0.0 and _keff_pos(d4_rk)
            and d5_rt["z_H_ps"] < -5.0 and d5_rt["det_H"] < 0.0 and _keff_pos(d5_rt)
            and d5_rk["z_H_ps"] < -5.0 and d5_rk["det_H"] < 0.0 and _keff_pos(d5_rk)
            and d4_hi_rt["z_H_ps"] < -5.0 and d4_hi_rt["det_H"] < 0.0 and _keff_pos(d4_hi_rt)
            and d4_hi_rk["z_H_ps"] < -5.0 and d4_hi_rk["det_H"] < 0.0 and _keff_pos(d4_hi_rk)
            and h0_4s > 0.0 and h0_4l < 0.30 * h0_4s
            and h0_5s > 0.0 and h0_5l < 0.25 * h0_5s
            and 0.0 < q2_t_p["ctrl_M_ind"] < 0.85 * q2_t_p["main_M_ind_paired"]
            and 0.0 < q2_k_p["ctrl_M_ind"] < 0.85 * q2_k_p["main_M_ind_paired"]
        )
        g2b_ratio_compat_ok = bool(
            _abs_lt(d3_rt["H_pp_over_H_ps"], 0.30) and _abs_lt(d3_rk["H_pp_over_H_ps"], 0.30)
            and _within_se(d3_rt["H_ss_over_H_ps"], d3_rt["H_ss_over_H_ps_se"], 0.0, 2.5, 0.55)
            and _within_se(d3_rk["H_ss_over_H_ps"], d3_rk["H_ss_over_H_ps_se"], 0.0, 2.5, 0.55)
            and _abs_lt(d4_rt["H_pp_over_H_ps"], 0.25) and _abs_lt(d4_rk["H_pp_over_H_ps"], 0.25)
            and _within_se(d4_rt["gamma"], d4_rt["gamma_se"], 1.0, 2.5, 0.30)
            and _within_se(d4_rk["gamma"], d4_rk["gamma_se"], 1.0, 2.5, 0.30)
            and _abs_lt(d4_hi_rt["H_pp_over_H_ps"], 0.25) and _abs_lt(d4_hi_rk["H_pp_over_H_ps"], 0.25)
            and _within_se(d4_hi_rt["gamma"], d4_hi_rt["gamma_se"], 1.0, 2.5, 0.25)
            and _within_se(d4_hi_rk["gamma"], d4_hi_rk["gamma_se"], 1.0, 2.5, 0.25)
            and _abs_lt(d5_rt["H_pp_over_H_ps"], 0.25) and _abs_lt(d5_rk["H_pp_over_H_ps"], 0.25)
            and _within_se(d5_rt["gamma"], d5_rt["gamma_se"], 0.5, 2.5, 0.15)
            and _within_se(d5_rk["gamma"], d5_rk["gamma_se"], 0.5, 2.5, 0.15)
        )

        # G3: Matched 2x2 factorial density controls + single-species Bloch controls (from recon)
        nct = b2["D4_matched_coord_fixed_control"]["trlog"]["mult"]["raw"]
        nck = b2["D4_matched_coord_fixed_control"]["smooth_k0"]["mult"]["raw"]
        tft = b2["D4_factorial_remapT_c0F"]["trlog"]["mult"]["raw"]
        ftt = b2["D4_factorial_remapF_c0T"]["trlog"]["mult"]["raw"]
        sc_g = b1["D4_scaling_L8_12_16"][2]["species"]["sc4"]["gamma"]
        di_h = b1["D4_scaling_L8_12_16"][2]["species"]["dirac1"]["H_ps"]
        di_g = b1["D4_scaling_L8_12_16"][2]["species"]["dirac1"]["gamma"]

        def _far_from_1(d: dict[str, Any], min_diff: float, min_sig: float) -> bool:
            return _is_num(d.get("gamma")) and _is_num(d.get("gamma_se")) and abs(float(d["gamma"]) - 1.0) > min_diff and abs(float(d["gamma"]) - 1.0) > min_sig * float(d["gamma_se"])

        ctrl_cpd_elim = bool(
            _far_from_1(nct, 0.35, 5.0)
            and _far_from_1(nck, 0.30, 5.0)
            and _far_from_1(tft, 0.35, 5.0)
            and _far_from_1(ftt, 0.35, 5.0)
        )
        ctrl_species_elim = bool(abs(sc_g - 1.0) > 0.5 and di_h > 0.0 and abs(di_g - 1.0) > 0.5)
        g3_cpd_bal_ok = bool(ctrl_cpd_elim and ctrl_species_elim)

        # G4: Link-level + continuously rotated connection RK4 covariance + 20-edge actual xi=-1 + balanced crystal shear
        scov = recon["spin_cov"]
        cr = recon["crystal"]
        ctrl_spin_elim = bool(
            all(
                scov[dk]["herm_err"] < 1e-13
                and scov[dk]["constituent_gauge_cov_err"] < 1e-13
                and scov[dk]["rot_conn_rk4_h1_err"] < 1e-13
                and scov[dk]["rot_conn_rk4_h2_err"] < 1e-13
                and scov[dk]["rot_conn_dirac_cov_err"] < 1e-13
                and scov[dk]["rk4_reverse_max_err"] < 1e-13
                and scov[dk]["max20_U_j_to_i_err"] < 5e-5
                and scov[dk]["max20_actual_xi_neg1_err"] > 5e-3
                and scov[dk]["max20_xi0_err"] > 2e-3
                for dk in ("D3", "D4", "D5")
            )
        )
        ctrl_crys_elim = bool(
            cr["crystal_mult_opposite_sign"] is True
            and abs(cr["rgg_mult_plus_mean"]) < 0.10 * abs(cr["crystal_mult_plus"])
            and abs(cr["rgg_mult_cross_mean"]) < 0.10 * abs(cr["crystal_mult_cross"])
            and abs(cr["rgg_sc_plus_mean"]) < 0.10 * abs(cr["crystal_sc_plus"])
            and abs(cr["rgg_sc_cross_mean"]) < 0.10 * abs(cr["crystal_sc_cross"])
        )
        g4_spin_iso_ok = bool(ctrl_spin_elim and ctrl_crys_elim)
        ctrl_r3_elim = bool(p53a["T5_rule3_scalar_relinking_obstruction"]["passed"] is True)

        # G5a: Stationary induced-metric packet & matched-dt stripe-optics (strictly from recon replays)
        cases = recon["cases"]
        cy0 = recon["cy0"]
        rf = recon["ref"]
        fl384 = recon["flat_refs"]["bloch_384"]
        c4 = cases["Rule1_Bloch_D4_Mult"]
        cr4 = cases["Rule1_FiniteRGG_D4_Raw"]
        c5 = cases["Rule1_Bloch_D5_Mult"]
        cr5 = cases["Rule1_FiniteRGG_D5_Raw"]
        r2c = cases["Rule2_WaitOnly_ImposedV0_D4"]
        wsc = cases["Control_WrongSign_AntiGravity_D4"]

        def _in_band(val: Any, lo: float, hi: float) -> bool:
            return _is_num(val) and lo <= float(val) <= hi

        ctrl_r2a_elim = bool(
            _is_num(r2c["stripe_optics_2d"].get("stripe_disp_vs_1x_wkb"))
            and abs(float(r2c["stripe_optics_2d"]["stripe_disp_vs_1x_wkb"]) - 1.0) < 0.05
            and _is_num(cy0["Rule2_WaitOnly_ImposedV0_D4"].get("central_delay_vs_1x_lat"))
            and abs(float(cy0["Rule2_WaitOnly_ImposedV0_D4"]["central_delay_vs_1x_lat"]) - 1.0) < 0.05
            and float(cy0["Rule2_WaitOnly_ImposedV0_D4"]["mean_U"]) > 1e-4
        )
        ctrl_r2b_elim = bool(p53a["T4_rule2_laue_obstruction_vs_rule1"]["passed"] is True and ctrl_r2a_elim)
        fac_opt_keys = (
            "Control_FiniteRGG_CoordFixed_Raw",
            "Control_FiniteRGG_Fac_remapT_c0F_Raw",
            "Control_FiniteRGG_Fac_remapF_c0T_Raw",
        )
        ctrl_cpd_opt_elim = all(_in_band(cases[bk]["stripe_optics_2d"].get("stripe_disp_vs_1x_wkb"), 1.20, 1.55) for bk in fac_opt_keys)
        sp_opt_elim = all(_in_band(cases[bk]["stripe_optics_2d"].get("stripe_disp_vs_1x_wkb"), 1.20, 1.55) for bk in ("Control_Bloch_1Dirac_Only", "Control_Bloch_4RealSc_Only"))
        ref_ok = bool(
            rf["a_ratio_diff"] < 5e-3 and rf["disp_diff"] < 1e-2
            and rf["offaxis_delay_rel_diff"] < 2e-2 and rf["central_y0_delay_diff"] < 2e-2
            and fl384["spectral_backward_branch_frac"] < 1e-12
        )
        g5a_stationary_ok = bool(
            all(
                cc["trapped_packet_1d"]["attractive_toward_mass1"] is True
                and _is_num(cc["trapped_packet_1d"].get("a_ratio"))
                and abs(float(cc["trapped_packet_1d"]["a_ratio"]) - 1.0) < 0.05
                for cc in (c4, cr4, c5, cr5, r2c)
            )
            and wsc["trapped_packet_1d"]["attractive_toward_mass1"] is False
            and wsc["trapped_packet_1d"]["a_meas"] > 0.0
            and _is_num(wsc["trapped_packet_1d"].get("a_ratio"))
            and abs(float(wsc["trapped_packet_1d"]["a_ratio"]) - 1.0) < 0.05
            and _in_band(c4["stripe_optics_2d"].get("stripe_disp_vs_1x_wkb"), 1.90, 2.08)
            and _in_band(cr4["stripe_optics_2d"].get("stripe_disp_vs_1x_wkb"), 1.75, 2.30)
            and _in_band(c5["stripe_optics_2d"].get("stripe_disp_vs_1x_wkb"), 1.43, 1.56)
            and _in_band(cr5["stripe_optics_2d"].get("stripe_disp_vs_1x_wkb"), 1.38, 1.62)
            and float(cy0["Rule1_Bloch_D4_Mult"]["mean_U"]) > 1e-4
            and float(cy0["Rule1_Bloch_D5_Mult"]["mean_U"]) > 1e-4
            and _in_band(cy0["Rule1_Bloch_D4_Mult"].get("central_delay_vs_1x_lat"), 1.90, 2.08)
            and _in_band(cy0["Rule1_Bloch_D5_Mult"].get("central_delay_vs_1x_lat"), 1.43, 1.56)
            and ctrl_r2a_elim and ctrl_cpd_opt_elim and sp_opt_elim and ref_ok
        )

        # G5b: Live two-body reciprocal PDE + discriminating live-vs-frozen gate (strictly from recon replays)
        l2b = recon["l2b"]
        e_eq = l2b["Live2Body_Bloch_D4_EqualMass"]
        e_un = l2b["Live2Body_Bloch_D4_UnequalMass"]
        e_rg = l2b["Live2Body_FiniteRGG_D4_Raw_EqualMass"]
        e_ws = l2b["Live2Body_WrongSign_AntiGravity"]
        e_dl = l2b["Live2Body_Discrim_Live"]
        e_df = l2b["Live2Body_Discrim_Frozen"]
        g5b_live_2body_ok = bool(
            e_eq["mutually_attractive"] and e_eq["newton3_force_balance_err"] < 1e-9 and e_eq["max_sync_field_res"] < 1e-10
            and e_un["mutually_attractive"] and e_un["newton3_force_balance_err"] < 0.03 and e_un["max_sync_field_res"] < 1e-10
            and _is_num(e_un.get("a2_over_a1")) and abs(float(e_un["a2_over_a1"]) - float(e_un["expected_a2_over_a1"])) < 0.03
            and abs(l2b["wep_unequal_vs_equal_a2_ratio"] - 1.0) < 0.03
            and e_rg["mutually_attractive"] and e_rg["newton3_force_balance_err"] < 1e-8 and e_rg["max_sync_field_res"] < 1e-10
            and e_ws["mutually_repulsive"] and e_ws["newton3_force_balance_err"] < 1e-9 and e_ws["max_sync_field_res"] < 1e-10
            and l2b["dt_refinement_a1_rel_diff"] < 1e-3
            and e_dl["mutually_attractive"] and e_df["mutually_attractive"]
            and e_dl["max_dU_from_t0"] > 5e-3 and e_dl["max_sync_field_res"] < 1e-10
            and e_df["max_dU_from_t0"] == 0.0
            and l2b["live_vs_frozen_dsep_rel_diff"] > 0.10
        )

    # G6: Prescribed Schwarzschild/BI compatibility benchmark evaluated independently of ev_ok (resolves R3-H3)
    if g6_ev_ok:
        hy = recon["g6"]
        f_w = 1e-4
        exp_weak_slope = (1.0 - ((1.0 - f_w) / (1.0 + f_w)) / ((1.0 + f_w) ** 2)) / (1.0 - (1.0 - f_w) / (1.0 + f_w))
        law_ok = all(
            _floats_match(pt["grav_clock_N"], (1.0 - pt["load_frac"]) / (1.0 + pt["load_frac"]), rel_tol=1e-12, abs_tol=1e-14)
            and _floats_match(pt["grav_reach_a"], 1.0 / ((1.0 + pt["load_frac"]) ** 2), rel_tol=1e-12, abs_tol=1e-14)
            and _floats_match(pt["bi_twist_speed"], math.sqrt(1.0 - pt["load_frac"] ** 2), rel_tol=1e-12, abs_tol=1e-14)
            for pt in hy["curve"]
        )
        g6_prescribed_ok = bool(
            law_ok
            and hy["max_c_loc_err"] < 1e-14
            and _floats_match(hy["weak_field_c_to_clock_ratio"], exp_weak_slope, rel_tol=1e-9, abs_tol=1e-12)
            and abs(hy["weak_field_c_to_clock_ratio"] - 2.0) < 1e-3
        )

    derived_all = bool(
        ev_ok and g1_bloch_ok and g2a_raw_sign_ok and g2b_ratio_compat_ok
        and g3_cpd_bal_ok and g4_spin_iso_ok and g5a_stationary_ok and g5b_live_2body_ok
    )

    def _ctrl_row(
        name: str, elim_flag: bool, elim_verdict: str, gates: dict[str, bool | None], note_elim: str, note_unres: str
    ) -> dict[str, Any]:
        if not ev_ok:
            v, n = "INVALID", "Derived evidence integrity validation failed; control unadjudicated."
        elif elim_flag:
            v, n = elim_verdict, note_elim
        else:
            v, n = "UNRESOLVED", note_unres
        return {"name": name, "verdict": v, "gates": gates, "note": n}

    if not ev_ok:
        r0_verdict = "INVALID"
        r0_note = "Derived evidence integrity validation failed; Track-1 weak-field gates unadjudicated."
    elif derived_all:
        r0_verdict = "SCOPED_TRACK1_PASS_WEAK_FIELD"
        r0_note = "Passes G1-G5b from common-box Bloch and unsubtracted raw D=3,4,5 finite-graph eigenvalues; finite-N D=3 clock residual (-2.51/-3.79 SE), shared regulator realizations, 8-seed q2 SE, Lorentzian dynamics, and UV cap remain open seams."
    else:
        r0_verdict = "UNSUPPORTED"
        r0_note = "One or more derived Track-1 weak-field gates failed under valid derived evidence."

    if not (ev_ok and g6_ev_ok):
        r1_verdict = "INVALID"
        r1_note = "Derived or prescribed-G6 evidence integrity validation failed; combined benchmark unadjudicated."
    elif derived_all and g6_prescribed_ok:
        r1_verdict = "COMPATIBLE_PRESCRIBED_BENCHMARK"
        r1_note = "Rule 1 passes G1-G5b; G6 is strictly a prescribed Schwarzschild/BI arithmetic compatibility check (microscopic saturation ODE not solved)."
    else:
        r1_verdict = "UNSUPPORTED"
        r1_note = "Derived weak-field gates or prescribed G6 compatibility criteria failed under valid evidence."

    rows = [
        {
            "name": "Rule1_SelfConsistent_GrainSea_Eq",
            "verdict": r0_verdict,
            "gates": {
                "G1": g1_bloch_ok if ev_ok else None,
                "G2a": g2a_raw_sign_ok if ev_ok else None,
                "G2b": g2b_ratio_compat_ok if ev_ok else None,
                "G3": g3_cpd_bal_ok if ev_ok else None,
                "G4": g4_spin_iso_ok if ev_ok else None,
                "G5a": g5a_stationary_ok if ev_ok else None,
                "G5b": g5b_live_2body_ok if ev_ok else None,
                "G6": None,
            },
            "note": r0_note,
        },
        {
            "name": "Rule1_Plus_2B_Prescribed_Ceiling",
            "verdict": r1_verdict,
            "gates": {
                "G1": g1_bloch_ok if ev_ok else None,
                "G2a": g2a_raw_sign_ok if ev_ok else None,
                "G2b": g2b_ratio_compat_ok if ev_ok else None,
                "G3": g3_cpd_bal_ok if ev_ok else None,
                "G4": g4_spin_iso_ok if ev_ok else None,
                "G5a": g5a_stationary_ok if ev_ok else None,
                "G5b": g5b_live_2body_ok if ev_ok else None,
                "G6": g6_prescribed_ok if g6_ev_ok else None,
            },
            "note": r1_note,
        },
        _ctrl_row(
            "Rule2A_ImposedWaitOnly_V0_Control", ctrl_r2a_elim, "ELIMINATED_FOR_TESTED_V0_LAW",
            {"G1": None, "G2a": None, "G2b": None, "G3": None, "G4": None, "G5a": (False if ctrl_r2a_elim else None), "G5b": None, "G6": None},
            "Tested wait-only (imposed V=0) control yields ~1.0x stripe displacement and ~1.0x central delay (fails 2x optical response).",
            "Wait-only V=0 optical control did not separate from 2x optical target.",
        ),
        _ctrl_row(
            "Rule2B_LocalZeroStress_Tij0_Law", ctrl_r2b_elim, "ELIMINATED_FOR_TESTED_Tij0_LAW",
            {"G1": None, "G2a": None, "G2b": None, "G3": None, "G4": None, "G5a": (False if ctrl_r2b_elim else None), "G5b": None, "G6": (g6_prescribed_ok if g6_ev_ok else None)},
            "Tested local directional constitutive law at pointwise T_ij = 0 gives gamma = 0 (T4); finite-q internal stress profiles remain outside T4.",
            "Local zero-stress constitutive control did not satisfy elimination criteria.",
        ),
        _ctrl_row(
            "Rule3_LinearIsoScalarConductance", ctrl_r3_elim, "ELIMINATED_FOR_LINEAR_SHEAR_COUPLING",
            {"G1": None, "G2a": None, "G2b": None, "G3": None, "G4": (False if ctrl_r3_elim else None), "G5a": None, "G5b": None, "G6": None},
            "Linear isotropic scalar conductance shift has zero angular coupling to traceless constant-volume shear (T5); quadratic shear stiffness is not excluded.",
            "T5 linear shear selection check did not pass.",
        ),
        _ctrl_row(
            "Control_Matched_2x2_DensityFactorial", bool(ctrl_cpd_elim and ctrl_cpd_opt_elim), "ELIMINATED_ON_MATCHED_2x2_FACTORIAL",
            {"G1": None, "G2a": None, "G2b": None, "G3": (False if ctrl_cpd_elim else None), "G4": None, "G5a": (False if ctrl_cpd_opt_elim else None), "G5b": None, "G6": None},
            "On the identical D=4 N=320 box/seeds/q, disabling remap_z (0.309), use_c0 (0.360), or both (0.426) strongly separates from fixed target gamma=1.0 (>5 SE; paired separation from noisy 8-seed principal has larger SE) and lowers all three measured stripe displacements to 1.29x-1.41x.",
            "Matched 2x2 proper-density factorial controls did not separate from gamma = 1.0 and 2x optical response.",
        ),
        _ctrl_row(
            "Control_Unbalanced_SingleSpecies", ctrl_species_elim, "ELIMINATED_IN_BLOCH_CONTROL",
            {"G1": (False if ctrl_species_elim else None), "G2a": None, "G2b": None, "G3": (False if ctrl_species_elim else None), "G4": None, "G5a": (False if (ev_ok and sp_opt_elim) else None), "G5b": None, "G6": None},
            "4RealSc alone drops to gamma ~ 0.34; 1Dirac alone flips H_ps > 0 (broken cross-link, gamma ~ 0.33); both fail 2x stripe displacement (~1.32x).",
            "Unbalanced single-species Bloch controls did not separate from balanced target.",
        ),
        _ctrl_row(
            "Control_BrokenOrWrongSign_SpinConn", ctrl_spin_elim, "ELIMINATED_BY_SPIN_COVARIANCE_TEST",
            {"G1": None, "G2a": None, "G2b": None, "G3": None, "G4": (False if ctrl_spin_elim else None), "G5a": None, "G5b": None, "G6": None},
            "Disabling (xi=0) or reversing (xi=-1, actual builder) Spin(D) transport violates 20-edge reverse RK4 intertwining by >1e3x across D=3,4,5; continuously rotated connection RK4 covariance holds to <1e-14.",
            "Spin transport witness did not separate covariant xi=+1 from xi=0/-1 controls.",
        ),
        _ctrl_row(
            "Control_Balanced_Crystal_4D", ctrl_crys_elim, "ELIMINATED_BY_STATIC_SHEAR_ANISOTROPY",
            {"G1": None, "G2a": None, "G2b": None, "G3": None, "G4": (False if ctrl_crys_elim else None), "G5a": None, "G5b": None, "G6": None},
            "Full balanced n_s = 2 n_f 4^4 hypercubic lattice yields opposite-sign +/x static shear (>10x larger than 8-seed balanced RGG).",
            "Balanced 4^4 crystal shear control did not separate from disordered RGG.",
        ),
    ]

    return {
        "execution_valid": execution_valid,
        "evidence_valid": ev_ok,
        "g6_evidence_valid": g6_ev_ok,
        "execution_errors": exec_errs,
        "provenance_errors": prov_errs,
        "g6_errors": g6_errs,
        "evidence_errors": exec_errs + prov_errs,
        "gate_epistemic_tiers": {
            "G1": "derived_continuum_bloch_common_box_eigenvalues",
            "G2a": "derived_raw_finite_graph_saddle_sign_fixed_rho_Lperp_density_survival_and_point_est_q2",
            "G2b": "derived_raw_finite_N_dimensional_ratio_compatibility_not_continuum_equivalence",
            "G3": "derived_matched_2x2_proper_density_factorial_and_species_controls",
            "G4": "derived_link_and_rotated_connection_spinD_rk4_covariance_and_balanced_crystal_shear",
            "G5a": "derived_stationary_induced_metric_packet_and_matched_dt_stripe_optics",
            "G5b": "derived_live_quasistatic_density_only_two_body_pde_with_frozen_discrimination",
            "G6": "prescribed_strong_field_compatibility_benchmark_arithmetic_only",
        },
        "track1_rule1_weak_field_passed": derived_all,
        "rows": rows,
        "run_valid": bool(ev_ok and g6_ev_ok),
    }


def validate_envelope(
    payload: Any, check_live_script: bool = True, replay_pdes: bool = True
) -> tuple[bool, list[str]]:
    errs: list[str] = []
    if not _check_depth_and_types(payload) or type(payload) is not dict:
        return False, ["payload malformed, out-of-range, or non-finite"]
    exp_top = {
        "probe_id",
        "provenance",
        "results",
        "runtime_s",
        "n_workers_used",
        "payload_sha256",
        "envelope_digest_sha256",
    }
    if set(payload.keys()) != exp_top:
        errs.append("top-level key set mismatch")
    if payload.get("probe_id") != PROBE_ID:
        errs.append("probe_id mismatch")
    nw = payload.get("n_workers_used")
    if not _is_int(nw) or not (1 <= nw <= _MAX_WORKERS):
        errs.append("n_workers_used invalid or exceeds producer cap (1..8)")
    rt = payload.get("runtime_s")
    if not _is_num(rt) or not (0.0 < float(rt) <= _MAX_RUNTIME_S):
        errs.append("runtime_s invalid")

    prov = payload.get("provenance")
    exp_prov = {
        "script_path",
        "script_sha256",
        "python_version",
        "numpy_version",
        "scipy_version",
        "sympy_version",
        "warnoptions",
    }
    if type(prov) is not dict or set(prov.keys()) != exp_prov:
        errs.append("provenance missing or key set mismatch")
    else:
        if prov.get("script_path") != str(SCRIPT_PATH.relative_to(REPO_ROOT)):
            errs.append("script_path mismatch")
        for k in ("python_version", "numpy_version", "scipy_version", "sympy_version"):
            if not _check_version_str(prov.get(k)):
                errs.append(f"invalid version {k}")
        if not _check_warnoptions_strict(prov.get("warnoptions")):
            errs.append("warnoptions not strict -W error")
        sha = prov.get("script_sha256")
        if not (type(sha) is str and bool(_HEX64_RE.fullmatch(sha))):
            errs.append("invalid script_sha256")
        elif check_live_script:
            if not SCRIPT_PATH.is_file():
                errs.append("live script file missing")
            elif sha != _file_sha256(SCRIPT_PATH):
                errs.append("script_sha256 mismatch vs live script")

    res = payload.get("results")
    if type(res) is not dict or set(res.keys()) != {"upstream", "P53A", "P53B", "P53C"}:
        errs.append("missing results or invalid results key set")
        return False, errs

    psha = payload.get("payload_sha256")
    expected_sha = _compute_payload_sha256(res)
    if not (type(psha) is str and bool(_HEX64_RE.fullmatch(psha))) or psha != expected_sha:
        errs.append("payload_sha256 mismatch")

    edig = payload.get("envelope_digest_sha256")
    if type(prov) is dict and type(psha) is str and type(payload.get("probe_id")) is str and _is_int(nw):
        exp_edig = _compute_envelope_digest(payload["probe_id"], prov, int(nw), psha)
        if not (type(edig) is str and bool(_HEX64_RE.fullmatch(edig))) or edig != exp_edig:
            errs.append("envelope_digest_sha256 mismatch")
    else:
        errs.append("envelope_digest_sha256 invalid")

    if check_live_script:
        if not UPSTREAM_P52_JSON.is_file():
            errs.append("upstream pinned Probe 52 file missing")
        elif _file_sha256(UPSTREAM_P52_JSON) != PINNED_P52_FILE_SHA256:
            errs.append("live upstream Probe 52 file hash mismatch")

    re_p53c = derive_p53c_matrix(
        res.get("P53A", {}), res.get("P53B", {}), res.get("upstream", {}), replay_pdes=replay_pdes
    )
    saved_p53c = res.get("P53C")
    if not _exact_equal(saved_p53c, re_p53c):
        errs.append("saved P53C does not exactly match re-derived P53C")
    if re_p53c.get("run_valid") is not True:
        errs.append("re-derived P53C run_valid is not True")

    return len(errs) == 0, errs


def _fmt_f(val: Any, spec: str = ".4f") -> str:
    return format(float(val), spec) if _is_num(val) else "None"


def _fmt_ratio(num: Any, den: Any, spec: str = ".1f") -> str:
    if _is_num(num) and _is_num(den) and abs(float(den)) > 1e-18:
        return format(float(num) / float(den), spec) + "x"
    return "undef"


def format_stdout(payload: dict[str, Any], env_ok: bool | None = None) -> str:
    if env_ok is None:
        env_ok, _ = validate_envelope(payload, check_live_script=True, replay_pdes=True)
    res = payload["results"]
    up = res["upstream"]
    p53a = res["P53A"]
    b1 = res["P53B"]["P53B1"]
    b2 = res["P53B"]["P53B2"]
    b3 = res["P53B"]["P53B3"]
    p53c = res["P53C"]

    lines: list[str] = []
    lines.append("==============================================================================")
    lines.append(f"PROBE 53 ({PROBE_ID}) -- TRACK 1 (M-G1): GRAIN-LEVEL GRAVITY BACKREACTION SHOWDOWN")
    lines.append("==============================================================================")
    lines.append(f"Workers used   : {payload['n_workers_used']} CPU(s) | Total runtime: {payload['runtime_s']:.2f}s")
    lines.append(f"Upstream Pin   : Probe 52 v3 file + payload SHA-256 + M_+/x verified={up['verified']}")
    lines.append(f"P53A SymPy     : {p53a['passed_count']}/6 checks passed (5 symbolic + 1 conj/Bessel; {p53a['p53a_runtime_s']:.2f}s)")
    lines.append("")
    lines.append("--- P53B.1 CONTINUUM BLOCH COMMON-BOX (L=16, M=40) GRAIN-SEA HESSIAN ---")
    for label, rows in [("D=4 (3+1D)", b1["D4_scaling_L8_12_16"]), ("D=5 (4+1D)", b1["D5_scaling_L8_12_16"])]:
        gams = " -> ".join(_fmt_f(r["species"]["mult"]["gamma"], ".4f") for r in rows)
        rpps = " -> ".join(_fmt_f(r["species"]["mult"]["H_pp_over_H_ps"], "+.4f") for r in rows)
        r_last = rows[-1]["species"]
        lines.append(
            f"  {label} Mult : L=8->12->16 gamma={gams}, Hpp/Hps={rpps}, M_ind={_fmt_f(r_last['mult']['M_ind'], '.5f')}, g0={_fmt_f(r_last['mult']['g0'], '+.1e')}"
        )
        lines.append(
            f"  {label} Ctrls: 4RealSc gamma={_fmt_f(r_last['sc4']['gamma'], '.4f')} (broken), 1Dirac H_ps={_fmt_f(r_last['dirac1']['H_ps'], '+.4f')} (H_ps>0, gamma={_fmt_f(r_last['dirac1']['gamma'], '.4f')})"
        )
    lines.append("")
    lines.append("--- P53B.2 FINITE DISORDERED GRAPHS: CONSTITUENT & ROTATED-CONN RK4, RAW H(q), FACTORIAL ---")
    scov = b2["spin_covariance_and_rk4"]
    lines.append(
        f"  Spin(D) Cov  : D3/D4/D5 link_cov={_fmt_f(scov['D3']['constituent_gauge_cov_err'], '.1e')}/{_fmt_f(scov['D4']['constituent_gauge_cov_err'], '.1e')}/{_fmt_f(scov['D5']['constituent_gauge_cov_err'], '.1e')}, rot_conn_D={_fmt_f(scov['D3']['rot_conn_dirac_cov_err'], '.1e')}/{_fmt_f(scov['D4']['rot_conn_dirac_cov_err'], '.1e')}/{_fmt_f(scov['D5']['rot_conn_dirac_cov_err'], '.1e')}, D4 max20 U_j->i={_fmt_f(scov['D4']['max20_U_j_to_i_err'], '.2e')} vs actual xi=-1={_fmt_f(scov['D4']['max20_actual_xi_neg1_err'], '.2e')} ({_fmt_f(scov['D4']['max20_ratio_xi_neg1_over_pos1'], '.0f')}x)"
    )
    d3rt = b2["D3_N256_Lz8"]["trlog"]["mult"]["raw"]
    d3rk = b2["D3_N256_Lz8"]["smooth_k0"]["mult"]["raw"]
    lines.append(
        f"  D=3 RAW(16s) : TrLog H_ps={_fmt_f(d3rt['mean'][1], '+.3e')} ({_fmt_f(d3rt['z_H_ps'], '+.1f')}s, det<0={d3rt['det_H']<0}, Hss/Hps={_fmt_f(d3rt['H_ss_over_H_ps'], '+.3f')}±{_fmt_f(d3rt['H_ss_over_H_ps_se'], '.3f')}); K0 Hss/Hps={_fmt_f(d3rk['H_ss_over_H_ps'], '+.3f')}±{_fmt_f(d3rk['H_ss_over_H_ps_se'], '.3f')}"
    )
    d4rt = b2["D4_N320_Lp5p2_Lz7p2"]["trlog"]["mult"]["raw"]
    d4rk = b2["D4_N320_Lp5p2_Lz7p2"]["smooth_k0"]["mult"]["raw"]
    d4hi = b2["D4_fixed_box_hi_rho_Lp5p2_N416"]["trlog"]["mult"]["raw"]
    lines.append(
        f"  D=4 RAW(16s) : TrLog H_ps={_fmt_f(d4rt['mean'][1], '+.3e')} ({_fmt_f(d4rt['z_H_ps'], '+.1f')}s, Keff={_fmt_f(d4rt['eff_stiff_phi'], '+.2e')}), gam={_fmt_f(d4rt['gamma'], '.4f')}±{_fmt_f(d4rt['gamma_se'], '.4f')}; K0 gam={_fmt_f(d4rk['gamma'], '.4f')}±{_fmt_f(d4rk['gamma_se'], '.4f')}; hi-rho N=416(8s) gam={_fmt_f(d4hi['gamma'], '.4f')}±{_fmt_f(d4hi['gamma_se'], '.4f')}"
    )
    d5rt = b2["D5_N320_Lp4p6_Lz6p4"]["trlog"]["mult"]["raw"]
    d5rk = b2["D5_N320_Lp4p6_Lz6p4"]["smooth_k0"]["mult"]["raw"]
    lines.append(
        f"  D=5 RAW(16s) : TrLog H_ps={_fmt_f(d5rt['mean'][1], '+.3e')} ({_fmt_f(d5rt['z_H_ps'], '+.1f')}s, Keff={_fmt_f(d5rt['eff_stiff_phi'], '+.2e')}), gam={_fmt_f(d5rt['gamma'], '.4f')}±{_fmt_f(d5rt['gamma_se'], '.4f')}; K0 gam={_fmt_f(d5rk['gamma'], '.4f')}±{_fmt_f(d5rk['gamma_se'], '.4f')}"
    )
    h0_4s = abs(b2["D4_fixed_rho_small_Lp4p4_N194"]["trlog"]["mult"]["H0"]["mean"][1])
    h0_4l = abs(b2["D4_N320_Lp5p2_Lz7p2"]["trlog"]["mult"]["H0"]["mean"][1])
    h0_5s = abs(b2["D5_fixed_rho_small_Lp3p8_N149"]["trlog"]["mult"]["H0"]["mean"][1])
    h0_5l = abs(b2["D5_N320_Lp4p6_Lz6p4"]["trlog"]["mult"]["H0"]["mean"][1])
    lines.append(
        f"  Fixed-rho Lp : D4(rho=0.316) |H0_ps| {_fmt_f(h0_4s, '.2e')}->{_fmt_f(h0_4l, '.2e')} ({_fmt_ratio(h0_4s, h0_4l)}); D5(rho=0.112) |H0_ps| {_fmt_f(h0_5s, '.2e')}->{_fmt_f(h0_5l, '.2e')} ({_fmt_ratio(h0_5s, h0_5l)}); max_bessel_res={_fmt_f(b2['D4_matched_q2_uv']['max_bessel_inv_res'], '.1e')}"
    )
    nc = b2["D4_matched_coord_fixed_control"]["trlog"]["mult"]["raw"]
    tf = b2["D4_factorial_remapT_c0F"]["trlog"]["mult"]["raw"]
    ft = b2["D4_factorial_remapF_c0T"]["trlog"]["mult"]["raw"]
    q2p = b2["paired_comparisons_vs_main_D4"]["q2_uv_8s"]["trlog"]
    cr = b2["crystal_4d_vs_rgg_static_shear"]
    lines.append(
        f"  2x2 Factorial: (T,T)={_fmt_f(d4rt['gamma'], '.3f')}, (T,F)={_fmt_f(tf['gamma'], '.3f')}±{_fmt_f(tf['gamma_se'], '.3f')}, (F,T)={_fmt_f(ft['gamma'], '.3f')}±{_fmt_f(ft['gamma_se'], '.3f')}, (F,F)={_fmt_f(nc['gamma'], '.3f')}±{_fmt_f(nc['gamma_se'], '.3f')} | paired q2 M_ind={_fmt_f(q2p['ctrl_M_ind'], '.3e')} vs {_fmt_f(q2p['main_M_ind_paired'], '.3e')}"
    )
    lines.append(
        f"  Crystal 4^4  : balanced mult(+/x)={_fmt_f(cr['crystal_mult_plus'], '+.2e')}/{_fmt_f(cr['crystal_mult_cross'], '+.2e')} (opp_sign={cr['crystal_mult_opposite_sign']}) vs 8s RGG {_fmt_f(cr['rgg_mult_plus_mean'], '+.2e')}/{_fmt_f(cr['rgg_mult_cross_mean'], '+.2e')}"
    )
    lines.append("")
    lines.append("--- P53B.3 (G5a) STATIONARY INDUCED-METRIC PACKET & MATCHED-dt STRIPE-OPTICS ---")
    cases = b3["g5a_stationary_induced_metric_cases"]
    for cname in [
        "Rule1_Bloch_D4_Mult",
        "Rule1_FiniteRGG_D4_Raw",
        "Rule1_Bloch_D5_Mult",
        "Rule1_FiniteRGG_D5_Raw",
        "Rule2_WaitOnly_ImposedV0_D4",
        "Control_FiniteRGG_CoordFixed_Raw",
        "Control_FiniteRGG_Fac_remapT_c0F_Raw",
        "Control_FiniteRGG_Fac_remapF_c0T_Raw",
        "Control_WrongSign_AntiGravity_D4",
        "Control_Bloch_1Dirac_Only",
        "Control_Bloch_4RealSc_Only",
    ]:
        c = cases[cname]
        bx = c["trapped_packet_1d"]
        ph = c["stripe_optics_2d"]
        lines.append(
            f"  {cname:36s}: q={_fmt_f(c['q_assigned'], '.3f')}, attr={str(bx['attractive_toward_mass1']):5s}, a_rat={_fmt_f(bx['a_ratio'], '+.4f')}, disp={_fmt_f(ph['stripe_disp_vs_1x_wkb'], '+.4f')} (gam={_fmt_f(ph['gamma_from_disp'], '+.4f')})"
        )
    cy0 = b3["g5a_central_delay_y0"]
    rf = b3["g5a_refinement_Rule1_Bloch_D4"]
    fl384 = b3["flat_references"]["bloch_384"]
    lines.append(
        f"  Central y=0  : Rule1_D4={_fmt_f(cy0['Rule1_Bloch_D4_Mult']['central_delay_vs_1x_lat'], '.4f')}x, Rule1_D5={_fmt_f(cy0['Rule1_Bloch_D5_Mult']['central_delay_vs_1x_lat'], '.4f')}x, Rule2_V0={_fmt_f(cy0['Rule2_WaitOnly_ImposedV0_D4']['central_delay_vs_1x_lat'], '.4f')}x | flat spec_bwd={_fmt_f(fl384['spectral_backward_branch_frac'], '.1e')}"
    )
    lines.append(
        f"  Refinement   : 1D da={_fmt_f(rf['a_ratio_diff'], '.2e')}, off-axis ddisp={_fmt_f(rf['disp_diff'], '.2e')}, ddel_rel={_fmt_f(rf['offaxis_delay_rel_diff'], '.2e')}, central_y0 ddel={_fmt_f(rf['central_y0_delay_diff'], '.2e')}"
    )
    lines.append("")
    lines.append("--- P53B.3 (G5b) LIVE TWO-BODY RECIPROCAL PDE + FROZEN DISCRIMINATION ---")
    l2b = b3["g5b_live_2body_reciprocal_pde"]
    for lname in [
        "Live2Body_Bloch_D4_EqualMass",
        "Live2Body_Bloch_D4_UnequalMass",
        "Live2Body_FiniteRGG_D4_Raw_EqualMass",
        "Live2Body_WrongSign_AntiGravity",
        "Live2Body_Discrim_Live",
        "Live2Body_Discrim_Frozen",
    ]:
        lr = l2b[lname]
        lines.append(
            f"  {lname:36s}: a1={_fmt_f(lr['a1_meas'], '+.3e')}, a2={_fmt_f(lr['a2_meas'], '+.3e')}, a2/a1={_fmt_f(lr['a2_over_a1'], '+.4f')} (tgt {_fmt_f(lr['expected_a2_over_a1'], '+.4f')}), N3={_fmt_f(lr['newton3_force_balance_err'], '.1e')}, dsep={_fmt_f(lr['dsep_approach'], '+.4f')}, dU={_fmt_f(lr['max_dU_from_t0'], '.2e')}, sync={_fmt_f(lr['max_sync_field_res'], '.1e')}"
        )
    hy = b3["g6_prescribed_ceiling_benchmark"]
    lines.append(
        f"  Discrim/WEP  : live_vs_frozen={_fmt_f(l2b['live_vs_frozen_dsep_rel_diff'], '+.2%')}, WEP a2_rat={_fmt_f(l2b['wep_unequal_vs_equal_a2_ratio'], '.4f')}, dt_diff={_fmt_f(l2b['dt_refinement_a1_rel_diff'], '.2e')} | G6(prescribed) c_loc_err={_fmt_f(hy['max_c_loc_err'], '.1e')}"
    )
    lines.append("")
    lines.append("--- P53C DERIVED 9-ROW TRACK-1 SHOWDOWN MATRIX ('-' = UNEVALUATED) ---")
    for r in p53c["rows"]:
        g_str = " ".join(
            f"{gk}={'-' if r['gates'][gk] is None else ('1' if r['gates'][gk] else '0')}"
            for gk in ("G1", "G2a", "G2b", "G3", "G4", "G5a", "G5b", "G6")
        )
        lines.append(f"  [{r['verdict']:37s}] {r['name']:38s} | {g_str}")
    lines.append("")
    lines.append(
        f"Execution/Derived/G6 Valid: {p53c['execution_valid']}/{p53c['evidence_valid']}/{p53c['g6_evidence_valid']} | Rule1 Weak-Field Passed: {p53c['track1_rule1_weak_field_passed']}"
    )
    lines.append(f"Overall ENV_VALID: {bool(p53c['run_valid'] and env_ok)}")
    lines.append(f"Payload SHA-256  : {payload['payload_sha256']}")
    lines.append(f"Envelope Digest  : {payload['envelope_digest_sha256']}")
    return "\n".join(lines) + "\n"


def main() -> int:
    t0 = time.perf_counter()
    n_workers = min(_MAX_WORKERS, os.cpu_count() or 1)
    upstream = _check_upstream_pin()
    p53a = run_p53a_symbolic()

    tb0 = time.perf_counter()
    with cf.ProcessPoolExecutor(max_workers=n_workers) as ex:
        p53b1 = run_p53b1_continuum_bloch(ex)
        p53b2 = run_p53b2_finite_graphs(ex)
        p53b3 = run_p53b3_live_backreaction(p53b1, p53b2, ex)
    p53b = {
        "P53B1": p53b1,
        "P53B2": p53b2,
        "P53B3": p53b3,
        "p53b_runtime_s": float(time.perf_counter() - tb0),
    }

    p53c = derive_p53c_matrix(p53a, p53b, upstream, replay_pdes=True)
    results = {
        "upstream": upstream,
        "P53A": p53a,
        "P53B": p53b,
        "P53C": p53c,
    }
    provenance = {
        "script_path": str(SCRIPT_PATH.relative_to(REPO_ROOT)),
        "script_sha256": _file_sha256(SCRIPT_PATH),
        "python_version": platform.python_version(),
        "numpy_version": np.__version__,
        "scipy_version": scipy.__version__,
        "sympy_version": sp.__version__,
        "warnoptions": list(sys.warnoptions),
    }
    payload_sha = _compute_payload_sha256(results)
    envelope_digest = _compute_envelope_digest(PROBE_ID, provenance, n_workers, payload_sha)
    payload = {
        "probe_id": PROBE_ID,
        "provenance": provenance,
        "results": results,
        "runtime_s": float(time.perf_counter() - t0),
        "n_workers_used": int(n_workers),
        "payload_sha256": payload_sha,
        "envelope_digest_sha256": envelope_digest,
    }

    env_ok, env_errs = validate_envelope(payload, check_live_script=True, replay_pdes=True)
    out_json = Path(os.environ.get("PROBE53_JSON_OUT", str(DEFAULT_JSON_PATH)))
    out_stdout = Path(os.environ.get("PROBE53_STDOUT_OUT", str(DEFAULT_STDOUT_PATH)))
    out_json.parent.mkdir(parents=True, exist_ok=True)
    out_json.write_text(json.dumps(payload, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    text = format_stdout(payload, env_ok=env_ok)
    out_stdout.write_text(text, encoding="utf-8")
    sys.stdout.write(text)
    if not (p53c["run_valid"] and env_ok):
        sys.stderr.write(
            f"VALIDATION_FAILED: env_errs={env_errs}, exec_errs={p53c['execution_errors']}, "
            f"prov_errs={p53c['provenance_errors']}, g6_errs={p53c['g6_errors']}\n"
        )
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
