#!/usr/bin/env python3
"""
Probe Step 2 (Track 1 / Probe 1): Fixed-Grid Unitary QCA vs. Frame-Free Local-Proper-Time Causal Sets.

Directly probes the shared missing piece identified in ENTANGLED_BACKGROUND_HYPOTHESIS.md
and SYMPTOM_DIAGNOSTIC_PLAN.md (Track 1 / Probe 1): taking a discrete quantum substrate
OFF a rigid fixed Euclidean grid.

Zero Standard Model or GR field axioms imported. Pure numpy/scipy, 0 AST asserts,
deterministic RNG seed.

Sections:
  A. Locked Analytic Pole & Winding Controls (C2 ghost residue trap; C3 tachyon UHP
     Lipschitz-certified adaptive winding + fail-closed root-collision negative control).
  B. Model M1 — Fixed-Grid 3+1D Discrete Unitary Split-Step QCA (both chiral 1-substep
     and parity-symmetric 2-substep): exact unitarity, real-space L_inf cubic lightcone,
     O(k) chiral birefringence vs. irreducible O(k^2 a^2) cubic anisotropy, and exact
     full-BZ Dirac/Weyl doubling (8 corners for U1: 4 at w=0 and 4 at w=pi, plus zero &
     pi Weyl modes at (+-pi/2)^3; 32 zero-quasienergy momenta for Usym from
     cos(arg lambda) = prod cos(2 k_i)).
  C. Model M2 — Frame-Free Lorentz-Invariant Local-Proper-Time Causal-Set Operators
     (Benincasa-Dowker & Aslanbeigi-Saravani-Sorkin):
       - Cleanly separates (i) exact Lorentz invariance, (ii) classical retarded stability
         on scanned positively-oriented keyhole domains around [0, inf), (iii) quantum
         spectral positivity via cut discontinuity Im g(x + i0^+), and (iv) interacting
         loops (explicitly marked "undetermined").
       - 2D BD (exact closed form & quadrature cross-check): classically stable AND
         strictly Kallen-Lehmann spectrally positive on x > 0.
       - 4D minimal BD (L=3): classically UNSTABLE (+2 off-cut zeros, complex-conjugate
         runaway pair cross-checked across coarse/fine quadrature).
       - 4D generalized ASS L=4 (1-param sweep): zero stable members found on scanned
         R=160 keyhole grid.
       - 4D generalized ASS L=5 (explicit member b4=100, b5=-35): clears the scanned
         keyhole (0 off-cut zeros across 0.04 <= |z| <= 1500, |Im z| >= 1e-4; finite-domain
         numerical evidence, not a global analytic proof), YET STILL fails quantum spectral
         positivity by an exact 4D Alexandrov-volume sum rule for any Schwartz-class radial
         kernel f_4(tau) = F(V_4(tau)) that is C^1 in V_4 at V_4 = 0:
           (1 / 4pi^2) int_0^inf k^5 Im g4(k^2 + i0^+) dk = +nabla^2_{R^4} f_4(0) == 0.
  D. Real 1+1D Finite-Volume Poisson Sprinkling Test (literally zero grid):
       - Verifies bounded-memory vectorized causal-layer counter (with strict u,v checks)
         against O(N^2) brute force.
       - Measures finite-range bare fluctuation growth vs. mesoscopic nonlocality damping.
       - Tests BOTH (i) common active Lorentz boost of (diamond + plane wave) (exact
         continuum expectation invariant to ~1.8e-15!) and (ii) tilted finite diamond on
         a fixed plane wave (quantifying the tiny ~0.11% real / ~0.52% complex boundary shift).

Output JSON: research/substructure_gates/results/probe2_frame_free_causal_results.json
"""

import json
import math
import os
import time
import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.special import digamma, exp1, gamma, j1, kv

RESULTS_PATH = os.path.join(
    os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
    "results",
    "probe2_frame_free_causal_results.json",
)


def record_check(checks, name, passed, detail, metric=None):
    checks.append(
        {
            "name": name,
            "passed": bool(passed),
            "detail": detail,
            "metric": metric,
        }
    )
    status = "PASS" if passed else "FAIL"
    print(f"  [{status}] {name}: {detail}")


# ==============================================================================
# Adaptive Certified Winding Integrators
# ==============================================================================
def lipschitz_winding_segment(fn, param_fn, t0, t1, f0, f1, lip_fn, len_fn, depth=0, max_depth=16):
    """
    Analytically Lipschitz-certified argument increment along param_fn([t0, t1]).
    A segment is certified if L_max * ds < 0.5 * min(|f0|, |f1|) and |darg| < 0.25 rad,
    which rigorously guarantees f(z) cannot cross 0 along the sub-arc and arg(f1/f0)
    is the exact continuous winding increment. Fails closed if max_depth is reached.
    """
    ds = len_fn(t0, t1)
    L_max = lip_fn(t0, t1)
    min_abs = min(abs(f0), abs(f1))
    darg = float(np.angle(f1 / f0)) if (abs(f0) > 0.0 and abs(f1) > 0.0) else math.pi
    if min_abs > 1e-14 and (L_max * ds < 0.5 * min_abs) and abs(darg) < 0.25:
        return darg, True, abs(darg), 1
    if depth >= max_depth:
        return 0.0, False, abs(darg), 0
    tm = 0.5 * (t0 + t1)
    fm = fn(param_fn(tm))
    wL, cL, mL, nL = lipschitz_winding_segment(fn, param_fn, t0, tm, f0, fm, lip_fn, len_fn, depth + 1, max_depth)
    wR, cR, mR, nR = lipschitz_winding_segment(fn, param_fn, tm, t1, fm, f1, lip_fn, len_fn, depth + 1, max_depth)
    return (wL + wR), (cL and cR), max(mL, mR), (nL + nR)


def adaptive_winding_segment(fn, param_fn, t0, t1, f0, f1, depth=0, max_depth=14):
    """
    Heuristic adaptive midpoint-refinement argument increment for smooth keyhole
    contours (distinct from lipschitz_winding_segment above, which uses an analytic
    derivative bound; midpoint checks alone are numerical heuristics and do not
    constitute a rigorous global proof). Fails closed if max_depth is reached.
    """
    tm = 0.5 * (t0 + t1)
    fm = fn(param_fn(tm))
    min_abs = min(abs(f0), abs(fm), abs(f1))
    if min_abs < 1e-14:
        return 0.0, False, math.pi, 0
    d1 = float(np.angle(fm / f0))
    d2 = float(np.angle(f1 / fm))
    dt = float(np.angle(f1 / f0))
    chord_err = abs(fm - 0.5 * (f0 + f1))
    step_rel = max(abs(fm - f0), abs(f1 - fm)) / min_abs
    if (
        max(abs(d1), abs(d2)) < 0.20
        and step_rel < 0.25
        and chord_err < 0.05 * min_abs
        and abs((d1 + d2) - dt) < 1e-6
    ):
        return (d1 + d2), True, max(abs(d1), abs(d2)), 2
    if depth >= max_depth:
        return 0.0, False, max(abs(d1), abs(d2)), 0
    wL, cL, mL, nL = adaptive_winding_segment(fn, param_fn, t0, tm, f0, fm, depth + 1, max_depth)
    wR, cR, mR, nR = adaptive_winding_segment(fn, param_fn, tm, t1, fm, f1, depth + 1, max_depth)
    return (wL + wR), (cL and cR), max(mL, mR), (nL + nR)


# ==============================================================================
# Section A: Locked Analytic Pole & Winding Controls (C2 & C3)
# ==============================================================================
def run_section_a_controls(checks):
    print("\n=== Section A: Locked Analytic Pole & Winding Controls (C2 Ghost & C3 Tachyon) ===")
    out = {}

    # --- Control C2: Ghost-residue trap K(w, k) = s - s^2 / M^2 ---
    k_val = 1.0
    M_val = 2.0

    def K_s(s):
        return s - (s**2) / (M_val**2)

    def dK_ds(s):
        return 1.0 - 2.0 * s / (M_val**2)

    def K_w(w):
        s = w**2 - k_val**2
        return K_s(s)

    def dK_dw(w):
        s = w**2 - k_val**2
        return 2.0 * w * dK_ds(s)

    # Analytic residues in s-variable and positive-frequency w-variable via 1 / (dK/dvar)
    s_poles = [0.0, M_val**2]
    res_s_formula = [1.0 / dK_ds(sp) for sp in s_poles]

    w_poles = [abs(k_val), math.sqrt(k_val**2 + M_val**2)]
    res_w_formula = [1.0 / dK_dw(wp) for wp in w_poles]
    res_w_exact = [1.0 / (2.0 * abs(k_val)), -1.0 / (2.0 * math.sqrt(k_val**2 + M_val**2))]

    # Independent Cauchy contour verification of G = 1/K residues around each pole
    n_c = 256
    th = np.linspace(0.0, 2.0 * np.pi, n_c, endpoint=False)
    r_c = 0.05

    def cauchy_res(fn_K, z0):
        z = z0 + r_c * np.exp(1j * th)
        dz = 1j * r_c * np.exp(1j * th) * (2.0 * np.pi / n_c)
        return complex(np.sum((1.0 / fn_K(z)) * dz) / (2.0 * np.pi * 1j))

    res_s_cauchy = [cauchy_res(K_s, sp).real for sp in s_poles]
    res_w_cauchy = [cauchy_res(K_w, wp).real for wp in w_poles]

    err_s = max(abs(res_s_formula[0] - 1.0), abs(res_s_formula[1] + 1.0),
                abs(res_s_cauchy[0] - 1.0), abs(res_s_cauchy[1] + 1.0))
    err_w = max(abs(res_w_formula[i] - res_w_exact[i]) for i in range(2))
    err_w_cauchy = max(abs(res_w_cauchy[i] - res_w_exact[i]) for i in range(2))

    record_check(
        checks,
        "C2_ghost_residues_s_and_omega",
        (err_s < 1e-12) and (err_w < 1e-14) and (err_w_cauchy < 1e-12) and (res_w_formula[1] < 0.0),
        (
            f"s-residues=[{res_s_formula[0]:+.6f}, {res_s_formula[1]:+.6f}] (err={err_s:.2e}); "
            f"w-residues=[{res_w_formula[0]:+.6f}, {res_w_formula[1]:+.6f}] "
            f"(Cauchy err={err_w_cauchy:.2e}, ghost sign<0 detected)"
        ),
        metric={"err_s": float(err_s), "err_w_cauchy": float(err_w_cauchy)},
    )
    out["C2_ghost"] = {
        "k": k_val,
        "M": M_val,
        "s_poles": s_poles,
        "res_s_formula": res_s_formula,
        "res_s_cauchy": res_s_cauchy,
        "w_poles_positive": w_poles,
        "res_w_formula": res_w_formula,
        "res_w_exact": res_w_exact,
        "res_w_cauchy": res_w_cauchy,
    }

    # --- Control C3: Tachyon UHP trap K(w) = w^2 + 1 (nondimensionalized mu = 1) ---
    def K_tach(w):
        return w * w + 1.0

    # 1. UHP rectangle [-10, 10] x [0.05, 10] with exact Lipschitz bound |K'(w)| = 2|w|
    corners = [-10.0 + 0.05j, 10.0 + 0.05j, 10.0 + 10.0j, -10.0 + 10.0j]
    rect_darg = 0.0
    rect_cert = True
    rect_segs = 0
    for idx in range(4):
        zA = corners[idx]
        zB = corners[(idx + 1) % 4]
        seg_len = abs(zB - zA)

        def pfn(t, a=zA, b=zB):
            return a + t * (b - a)

        def lfn(t0, t1, a=zA, b=zB):
            # Max |w| on a straight segment occurs at its endpoints
            return 2.0 * max(abs(a + t0 * (b - a)), abs(a + t1 * (b - a)))

        def slen(t0, t1, L=seg_len):
            return L * abs(t1 - t0)

        w_i, c_i, _, n_i = lipschitz_winding_segment(
            K_tach, pfn, 0.0, 1.0, K_tach(zA), K_tach(zB), lfn, slen
        )
        rect_darg += w_i
        rect_cert = rect_cert and c_i
        rect_segs += n_i
    rect_wind = rect_darg / (2.0 * np.pi)

    # 2. Isolating circle |w - i| = r_iso = 0.1 with exact arc length r_iso * dtheta and M'_arc = 2(1 + r_iso) = 2.2
    r_iso = 0.1
    M_arc = 2.0 * (1.0 + r_iso)
    n_init_arc = 8
    iso_darg = 0.0
    iso_cert = True
    iso_segs = 0
    for j in range(n_init_arc):
        th0 = 2.0 * np.pi * j / n_init_arc
        th1 = 2.0 * np.pi * (j + 1) / n_init_arc

        def p_arc(t):
            return 1j + r_iso * np.exp(1j * t)

        w_i, c_i, _, n_i = lipschitz_winding_segment(
            K_tach,
            p_arc,
            th0,
            th1,
            K_tach(p_arc(th0)),
            K_tach(p_arc(th1)),
            lambda a, b, M=M_arc: M,
            lambda a, b, r=r_iso: r * abs(b - a),
        )
        iso_darg += w_i
        iso_cert = iso_cert and c_i
        iso_segs += n_i
    iso_wind = iso_darg / (2.0 * np.pi)

    # Newton localization from offset initial guess w = 0.3 + 1.4j
    w_root = 0.3 + 1.4j
    for _ in range(12):
        w_root = w_root - K_tach(w_root) / (2.0 * w_root)
    root_res = abs(K_tach(w_root))

    # 3. Fail-closed negative check: segment crossing directly through root w = i MUST return certified=False
    _, fc_cert, _, _ = lipschitz_winding_segment(
        K_tach,
        lambda t: (-1.0 + 1j) + t * 2.0,
        0.0,
        1.0,
        K_tach(-1.0 + 1j),
        K_tach(1.0 + 1j),
        lambda a, b: 2.0 * math.sqrt(2.0),
        lambda a, b: 2.0 * abs(b - a),
        max_depth=10,
    )

    record_check(
        checks,
        "C3_tachyon_certified_winding_and_fail_closed",
        (
            rect_cert
            and abs(rect_wind - 1.0) < 1e-12
            and iso_cert
            and abs(iso_wind - 1.0) < 1e-12
            and root_res < 1e-14
            and abs(w_root - 1j) < 1e-14
            and (not fc_cert)
        ),
        (
            f"UHP rect winding={rect_wind:+.6f} (cert={rect_cert}, segs={rect_segs}); "
            f"iso circle |w-i|=0.1 winding={iso_wind:+.6f} (cert={iso_cert}, segs={iso_segs}, M'={M_arc:.1f}); "
            f"root={w_root.real:+.2e}{w_root.imag:+.12f}i (|K|={root_res:.2e}); "
            f"root-crossing fail-closed={not fc_cert}"
        ),
        metric={"rect_wind": float(rect_wind), "iso_wind": float(iso_wind), "root_res": float(root_res)},
    )
    out["C3_tachyon"] = {
        "rect_winding": float(rect_wind),
        "rect_certified": bool(rect_cert),
        "rect_segments": int(rect_segs),
        "iso_radius": r_iso,
        "iso_M_prime": M_arc,
        "iso_winding": float(iso_wind),
        "iso_certified": bool(iso_cert),
        "iso_segments": int(iso_segs),
        "root_real": float(w_root.real),
        "root_imag": float(w_root.imag),
        "root_residual": float(root_res),
        "root_crossing_failed_closed": bool(not fc_cert),
    }
    return out


# ==============================================================================
# Section B: Model M1 — Fixed-Grid 3+1D Discrete Unitary Split-Step QCA
# ==============================================================================
def run_section_b_qca(checks):
    print("\n=== Section B: Model M1 — Fixed-Grid 3+1D Discrete Unitary Split-Step QCA ===")
    sx = np.array([[0, 1], [1, 0]], dtype=np.complex128)
    sy = np.array([[0, -1j], [1j, 0]], dtype=np.complex128)
    sz = np.array([[1, 0], [0, -1]], dtype=np.complex128)
    I2 = np.eye(2, dtype=np.complex128)
    I4 = np.eye(4, dtype=np.complex128)

    ax = np.kron(sx, sx)
    ay = np.kron(sx, sy)
    az = np.kron(sx, sz)
    beta = np.kron(sz, I2)

    # Verify Dirac Clifford algebra {alpha_i, alpha_j} = 2 delta_ij, {alpha_i, beta} = 0
    mats = [ax, ay, az, beta]
    clifford_err = 0.0
    for i in range(4):
        for j in range(4):
            anti = mats[i] @ mats[j] + mats[j] @ mats[i]
            target = 2.0 * I4 if i == j else np.zeros((4, 4))
            clifford_err = max(clifford_err, float(np.linalg.norm(anti - target)))

    def U_chiral(kx, ky, kz, m, reverse=False):
        Sx = math.cos(kx) * I4 - 1j * math.sin(kx) * ax
        Sy = math.cos(ky) * I4 - 1j * math.sin(ky) * ay
        Sz = math.cos(kz) * I4 - 1j * math.sin(kz) * az
        Cm = math.cos(m) * I4 - 1j * math.sin(m) * beta
        return (Cm @ Sx @ Sy @ Sz) if reverse else (Cm @ Sz @ Sy @ Sx)

    def U_sym(kx, ky, kz, m):
        # Parity-symmetric 2-substep unitary walk (each substep shifts by +-1 lattice unit)
        return U_chiral(kx, ky, kz, m, reverse=True) @ U_chiral(kx, ky, kz, m, reverse=False)

    # 1. Exact unitarity across random 3D BZ momenta and masses -> zero complex-omega instabilities
    rng = np.random.default_rng(20261208)
    max_unit_err_1 = 0.0
    max_unit_err_sym = 0.0
    max_mod_dev = 0.0
    for _ in range(250):
        kx, ky, kz, m = rng.uniform(-np.pi, np.pi, 4)
        U1 = U_chiral(kx, ky, kz, m)
        Us = U_sym(kx, ky, kz, m)
        max_unit_err_1 = max(max_unit_err_1, float(np.linalg.norm(U1.conj().T @ U1 - I4)))
        max_unit_err_sym = max(max_unit_err_sym, float(np.linalg.norm(Us.conj().T @ Us - I4)))
        ev = np.linalg.eigvals(Us)
        max_mod_dev = max(max_mod_dev, float(np.max(np.abs(np.abs(ev) - 1.0))))

    record_check(
        checks,
        "M1_exact_unitarity_zero_runaway",
        (clifford_err < 1e-14) and (max_unit_err_1 < 1e-14) and (max_unit_err_sym < 1e-14) and (max_mod_dev < 1e-14),
        (
            f"Clifford err={clifford_err:.2e}; ||U1^dag U1 - I||={max_unit_err_1:.2e}; "
            f"||Usym^dag Usym - I||={max_unit_err_sym:.2e}; max||eig|-1|={max_mod_dev:.2e}"
        ),
        metric={"max_unit_err_sym": max_unit_err_sym, "max_mod_dev": max_mod_dev},
    )

    # 2. Exact real-space causal support of 1 chiral step via 3D IFFT on N=8 periodic lattice
    N_lat = 8
    ks_lat = 2.0 * np.pi * np.fft.fftfreq(N_lat)
    U_k_grid = np.zeros((N_lat, N_lat, N_lat, 4, 4), dtype=np.complex128)
    for ix, kx in enumerate(ks_lat):
        for iy, ky in enumerate(ks_lat):
            for iz, kz in enumerate(ks_lat):
                U_k_grid[ix, iy, iz] = U_chiral(kx, ky, kz, 0.25)
    # Real-space kernel K(r) = IFFT_k(U(k)) acting on delta_0
    K_r = np.fft.ifftn(U_k_grid, axes=(0, 1, 2))
    norms_r = np.linalg.norm(K_r, axis=(3, 4))
    coords = np.arange(N_lat)
    coords = np.where(coords > N_lat // 2, coords - N_lat, coords)
    support_sites = []
    max_linf = 0
    max_l2 = 0.0
    max_outside = 0.0
    for ix in range(N_lat):
        for iy in range(N_lat):
            for iz in range(N_lat):
                dx, dy, dz = int(coords[ix]), int(coords[iy]), int(coords[iz])
                val = float(norms_r[ix, iy, iz])
                linf = max(abs(dx), abs(dy), abs(dz))
                if val > 1e-12:
                    support_sites.append((dx, dy, dz, val))
                    max_linf = max(max_linf, linf)
                    max_l2 = max(max_l2, math.sqrt(dx * dx + dy * dy + dz * dz))
                elif linf > 1:
                    max_outside = max(max_outside, val)

    record_check(
        checks,
        "M1_real_space_cubic_causal_support",
        (len(support_sites) == 8) and (max_linf == 1) and (abs(max_l2 - math.sqrt(3.0)) < 1e-12) and (max_outside < 1e-14),
        (
            f"1-step causal support = {len(support_sites)} cube corners (+-1,+-1,+-1): "
            f"L_inf radius={max_linf}, Euclidean diagonal reach={max_l2:.6f}=sqrt(3), "
            f"max leakage outside L_inf=1: {max_outside:.2e}"
        ),
        metric={"n_support": len(support_sites), "max_linf": max_linf, "max_l2": max_l2},
    )

    # 3. Chiral 1-substep O(k) birefringence vs. symmetric 2-substep irreducible O(k^2) cubic anisotropy
    dirs = {
        "[100]": np.array([1.0, 0.0, 0.0]),
        "[110]": np.array([1.0, 1.0, 0.0]) / math.sqrt(2.0),
        "[111]": np.array([1.0, 1.0, 1.0]) / math.sqrt(3.0),
    }

    chiral_m0 = {}
    for k0 in [0.1, 0.2]:
        row = {}
        for dname, dvec in dirs.items():
            kv = k0 * dvec
            ev = np.linalg.eigvals(U_chiral(kv[0], kv[1], kv[2], 0.0))
            ws = np.sort(np.abs(np.angle(ev)))
            row[dname] = {
                "c_ph_low": float(ws[0] / k0),
                "c_ph_high": float(ws[-1] / k0),
                "chiral_split": float((ws[-1] - ws[0]) / k0),
            }
        chiral_m0[f"k={k0:.1f}"] = row

    # Leading-order analytic prediction for chiral [111] O(k) split: Delta c_ph = 2 k / (3 sqrt(3)) + O(k^3)
    pred_chiral_02 = 2.0 * 0.2 / (3.0 * math.sqrt(3.0))
    meas_chiral_02 = chiral_m0["k=0.2"]["[111]"]["chiral_split"]
    chiral_ratio_2to1 = chiral_m0["k=0.2"]["[111]"]["chiral_split"] / chiral_m0["k=0.1"]["[111]"]["chiral_split"]

    sym_m0 = {}
    for k0 in [0.1, 0.2]:
        row = {}
        for dname, dvec in dirs.items():
            kv = k0 * dvec
            ev = np.linalg.eigvals(U_sym(kv[0], kv[1], kv[2], 0.0))
            ws = np.sort(np.abs(np.angle(ev))) / 2.0  # per substep
            # Numerical group velocity along direction dvec
            dk = 1e-5
            kv_p = (k0 + dk) * dvec
            kv_m = (k0 - dk) * dvec
            wp = float(np.mean(np.abs(np.angle(np.linalg.eigvals(U_sym(kv_p[0], kv_p[1], kv_p[2], 0.0))))) / 2.0)
            wm = float(np.mean(np.abs(np.angle(np.linalg.eigvals(U_sym(kv_m[0], kv_m[1], kv_m[2], 0.0))))) / 2.0)
            v_grp = (wp - wm) / (2.0 * dk)
            row[dname] = {
                "c_ph": float(np.mean(ws) / k0),
                "v_grp": float(v_grp),
                "chiral_split": float((ws[-1] - ws[0]) / k0),
                "anisotropy_vs_100": float(np.mean(ws) / k0 - 1.0),
            }
        sym_m0[f"k={k0:.1f}"] = row

    aniso_01 = abs(sym_m0["k=0.1"]["[111]"]["anisotropy_vs_100"])
    aniso_02 = abs(sym_m0["k=0.2"]["[111]"]["anisotropy_vs_100"])
    aniso_k2_ratio = aniso_02 / aniso_01
    max_sym_chiral_split = max(sym_m0["k=0.2"][d]["chiral_split"] for d in dirs)

    # Check IR relativistic dispersion at m=0.05, k=0.02 along [111]
    m_ir, k_ir = 0.05, 0.02
    kv_ir = k_ir * dirs["[111]"]
    w_ir_meas = float(np.mean(np.abs(np.angle(np.linalg.eigvals(U_sym(kv_ir[0], kv_ir[1], kv_ir[2], m_ir))))) / 2.0)
    w_ir_rel = math.sqrt(m_ir**2 + k_ir**2)
    ir_rel_err = abs(w_ir_meas - w_ir_rel) / w_ir_rel

    record_check(
        checks,
        "M1_chiral_birefringence_and_cubic_anisotropy",
        (
            abs(meas_chiral_02 - pred_chiral_02) / pred_chiral_02 < 5e-3
            and abs(chiral_ratio_2to1 - 2.0) < 0.02
            and max_sym_chiral_split < 1e-13
            and abs(aniso_k2_ratio - 4.0) < 0.05
            and ir_rel_err < 1e-3
        ),
        (
            f"1-substep O(k) [111] chiral split={meas_chiral_02:.4e} (leading 2k/3sqrt3={pred_chiral_02:.4e}, k-ratio={chiral_ratio_2to1:.3f}); "
            f"2-substep sym kills O(k) split ({max_sym_chiral_split:.1e}) but keeps O(k^2) cubic aniso: "
            f"[100]={sym_m0['k=0.2']['[100]']['c_ph']:.6f}, [111]={sym_m0['k=0.2']['[111]']['c_ph']:.6f} "
            f"(k^2 ratio={aniso_k2_ratio:.3f}); IR massive cone err={ir_rel_err:.2e}"
        ),
        metric={
            "chiral_split_k02": meas_chiral_02,
            "sym_aniso_111_k02": sym_m0["k=0.2"]["[111]"]["anisotropy_vs_100"],
            "sym_aniso_k2_ratio": aniso_k2_ratio,
        },
    )

    # 4. Exact BZ zero-quasienergy doubling:
    #    - U1 at {0, pi}^3: 4 w=0 + 4 w=pi cones; plus at (+-pi/2, +-pi/2, +-pi/2): 1 zero + 1 pi Weyl mode each.
    #    - Usym(k, m=0): exact analytic identity Re(eig(Usym)) = cos(2kx)cos(2ky)cos(2kz) -> 32 zero-quasienergy
    #      momenta on full periodic BZ {0, pi/2, pi, 3pi/2}^3 (caused by shift-order reversal, not just U1^2 folding!).
    corners_bz = [(a, b, c) for a in (0.0, np.pi) for b in (0.0, np.pi) for c in (0.0, np.pi)]
    doublers_u1_w0 = 0
    doublers_u1_wpi = 0
    for p in corners_bz:
        ang = np.abs(np.angle(np.linalg.eigvals(U_chiral(*p, 0.0))))
        if np.max(ang) < 1e-12:
            doublers_u1_w0 += 1
        elif np.max(np.abs(ang - np.pi)) < 1e-12:
            doublers_u1_wpi += 1
    doublers_u1_total = doublers_u1_w0 + doublers_u1_wpi

    # Check U1 at (+-pi/2, +-pi/2, +-pi/2): 2 eigenvalues at +1 (w=0 Weyl) and 2 at -1 (w=pi Weyl)
    u1_mid_eigs = np.sort(np.linalg.eigvals(U_chiral(0.5 * np.pi, 0.5 * np.pi, 0.5 * np.pi, 0.0)).real)
    u1_mid_weyl_ok = bool(np.max(np.abs(u1_mid_eigs - np.array([-1.0, -1.0, 1.0, 1.0]))) < 1e-13)

    # Verify Usym(k, 0) exact analytic dispersion Re(eig) = cos(2kx)cos(2ky)cos(2kz) and full-BZ 32 zero momenta
    usym_disp_err = 0.0
    for _ in range(100):
        kx_t, ky_t, kz_t = rng.uniform(0.0, 2.0 * np.pi, 3)
        ev_t = np.linalg.eigvals(U_sym(kx_t, ky_t, kz_t, 0.0))
        pred_re = math.cos(2.0 * kx_t) * math.cos(2.0 * ky_t) * math.cos(2.0 * kz_t)
        usym_disp_err = max(usym_disp_err, float(np.max(np.abs(ev_t.real - pred_re))))

    full_bz_grid = [0.0, 0.5 * np.pi, np.pi, 1.5 * np.pi]
    usym_full_bz_zeros = sum(
        1
        for a in full_bz_grid
        for b in full_bz_grid
        for c in full_bz_grid
        if np.max(np.abs(np.angle(np.linalg.eigvals(U_sym(a, b, c, 0.0))))) < 1e-12
    )
    record_check(
        checks,
        "M1_bz_doublers_and_usym_zero_modes",
        (
            doublers_u1_w0 == 4
            and doublers_u1_wpi == 4
            and doublers_u1_total == 8
            and u1_mid_weyl_ok
            and usym_disp_err < 1e-14
            and usym_full_bz_zeros == 32
        ),
        (
            f"U1 at {{0,pi}}^3: {doublers_u1_w0} w=0 + {doublers_u1_wpi} w=pi cones (+ zero & pi Weyl modes at (+-pi/2)^3); "
            f"Usym exact cos(arg lambda)=cos(2kx)cos(2ky)cos(2kz) (err={usym_disp_err:.2e}) gives {usym_full_bz_zeros} "
            f"zero-quasienergy momenta on full periodic BZ {{0,pi/2,pi,3pi/2}}^3"
        ),
        metric={
            "u1_w0_cones": doublers_u1_w0,
            "u1_wpi_cones": doublers_u1_wpi,
            "usym_disp_err": usym_disp_err,
            "usym_full_bz_zeros": usym_full_bz_zeros,
        },
    )

    return {
        "scope_note": (
            "Free discrete-time unitary QCA (g=0, no interacting self-energy). "
            "Fixed step dt and cubic grid Z^3 are preferred-frame microscopic inputs."
        ),
        "clifford_err": clifford_err,
        "max_unitarity_err_1step": max_unit_err_1,
        "max_unitarity_err_sym": max_unit_err_sym,
        "max_eigenvalue_modulus_dev": max_mod_dev,
        "causal_support_1step": {
            "count": len(support_sites),
            "max_linf": max_linf,
            "max_euclidean": max_l2,
            "max_outside_leakage": max_outside,
        },
        "chiral_1substep_m0": chiral_m0,
        "symmetric_2substep_m0": sym_m0,
        "ir_massive_check": {"m": m_ir, "k": k_ir, "w_meas": w_ir_meas, "w_rel": w_ir_rel, "rel_err": ir_rel_err},
        "doublers_u1_w0": doublers_u1_w0,
        "doublers_u1_wpi": doublers_u1_wpi,
        "u1_mid_octant_weyl_verified": u1_mid_weyl_ok,
        "usym_analytic_disp_err": usym_disp_err,
        "usym_full_bz_zeros": usym_full_bz_zeros,
    }


# ==============================================================================
# Section C: Model M2 — Frame-Free Lorentz-Invariant Causal-Set Operators
# ==============================================================================
def run_section_c_causal_sets(checks):
    print("\n=== Section C: Model M2 — Frame-Free Local-Proper-Time Causal-Set Operators (2D & 4D) ===")
    out = {}

    # --- Keyhole contour helper around positive real branch cut [0, R] ---
    def keyhole_winding(fn, R, delta0=0.04, eps=1e-4):
        th_out = math.asin(eps / R)
        th_in = math.asin(eps / delta0)
        x_out = math.sqrt(R * R - eps * eps)
        x_in = math.sqrt(delta0 * delta0 - eps * eps)
        pieces = [
            ("outer_ccw", lambda t: R * np.exp(1j * (th_out + t * (2.0 * np.pi - 2.0 * th_out))), 20),
            ("bot_ray", lambda t: math.exp(math.log(x_out) * (1.0 - t) + math.log(x_in) * t) - 1j * eps, 28),
            ("inner_cw", lambda t: delta0 * np.exp(1j * ((2.0 * np.pi - th_in) - t * (2.0 * np.pi - 2.0 * th_in))), 16),
            ("top_ray", lambda t: math.exp(math.log(x_in) * (1.0 - t) + math.log(x_out) * t) + 1j * eps, 28),
        ]
        total_darg = 0.0
        all_cert = True
        max_step = 0.0
        total_segs = 0
        piece_w = {}
        for name, pfn, n_init in pieces:
            ts = np.linspace(0.0, 1.0, n_init + 1)
            zs = np.array([pfn(float(t)) for t in ts], dtype=np.complex128)
            fs = fn(zs)
            pw = 0.0
            for i in range(n_init):
                w_i, cert_i, ms_i, ns_i = adaptive_winding_segment(
                    lambda z_s: fn(np.array([z_s], dtype=np.complex128))[0],
                    pfn,
                    float(ts[i]),
                    float(ts[i + 1]),
                    complex(fs[i]),
                    complex(fs[i + 1]),
                )
                pw += w_i
                all_cert = all_cert and cert_i
                max_step = max(max_step, ms_i)
                total_segs += ns_i
            piece_w[name] = float(pw / (2.0 * np.pi))
            total_darg += pw
        return {
            "R": float(R),
            "delta0": float(delta0),
            "eps": float(eps),
            "winding": float(total_darg / (2.0 * np.pi)),
            "converged_heuristic": bool(all_cert),
            "segments": int(total_segs),
            "max_darg": float(max_step),
            "piece_windings": piece_w,
        }

    # --- C1. 2D Minimal Benincasa-Dowker (d=2, L=2) ---
    # Exact closed form: g2(z) = z + (z^2 / 2) exp(-z/2) E1(-z/2), z = w^2 - k^2 (sign (-,+))
    def g2_closed(z_arr):
        z = np.asarray(z_arr, dtype=np.complex128)
        y = -0.5 * z
        out_arr = np.empty_like(z)
        large_pos = y.real > 400.0
        large_neg = y.real < -400.0
        mid = ~(large_pos | large_neg)
        if np.any(mid):
            ys = y[mid]
            zs = z[mid]
            out_arr[mid] = zs + 0.5 * (zs * zs) * np.exp(ys) * exp1(ys)
        if np.any(large_pos):
            # Cancelled exact asymptotic series for Re(y) > 400: g2(z) = -2 + 2 * sum_{k=2}^{12} (-1)^k k! / y^{k-1}
            yl = y[large_pos]
            inv_y = 1.0 / yl
            s_asymp = np.zeros_like(yl)
            fact = 1.0
            for k in range(2, 13):
                fact *= k
                sign = 1.0 if (k % 2 == 0) else -1.0
                s_asymp += sign * fact * (inv_y ** (k - 1))
            out_arr[large_pos] = -2.0 + 2.0 * s_asymp
        if np.any(large_neg):
            # For Re(y) < -400 (Re(z) > 800), exp(y) never overflows and remains float64-representable
            # down to Re(y) ~ -745; include the exact branch-cut jump -(i*pi/2)*z^2*exp(y)*sgn(Im y)
            # (on upper cut z = x + i0^+ -> Im y < 0 -> +(i*pi/2)*x^2*exp(-x/2)).
            yl = y[large_neg]
            zl = z[large_neg]
            inv_y = 1.0 / yl
            s_asymp = np.zeros_like(yl)
            fact = 1.0
            for k in range(2, 13):
                fact *= k
                sign = 1.0 if (k % 2 == 0) else -1.0
                s_asymp += sign * fact * (inv_y ** (k - 1))
            sgn_imy = np.where(yl.imag > 0.0, 1.0, np.where(yl.imag < 0.0, -1.0, 0.0))
            out_arr[large_neg] = -2.0 + 2.0 * s_asymp - 0.5j * math.pi * (zl * zl) * np.exp(yl) * sgn_imy
        return out_arr

    # Independent quadrature cross-check with tau = s^2 substitution (removes K0 ln(tau) singularity!)
    s_edges = np.linspace(0.0, 3.8, 24)
    tr_q, wr_q = leggauss(32)
    s2 = np.concatenate([0.5 * (b - a) * tr_q + 0.5 * (b + a) for a, b in zip(s_edges[:-1], s_edges[1:])])
    ws2 = np.concatenate([0.5 * (b - a) * wr_q for a, b in zip(s_edges[:-1], s_edges[1:])])
    tau2 = s2 * s2
    u2 = 0.5 * tau2 * tau2
    f2 = (4.0 - 8.0 * u2 + 2.0 * u2 * u2) * np.exp(-u2)
    # 2 tau f2(tau) dtau = 4 s^3 f2(s^2) ds
    wf2 = ws2 * 4.0 * (s2**3) * f2

    def g2_quad(z_arr):
        z = np.asarray(z_arr, dtype=np.complex128)
        q = np.sqrt(-z)
        return -2.0 + (kv(0, q[:, None] * tau2[None, :]) @ wf2)

    z_2d_test = np.array([-3.0, -0.5, -0.01, 0.5 + 0.3j, 2.0 + 1e-5j, 12.0 + 1e-5j], dtype=np.complex128)
    g2_qdiff = float(np.max(np.abs(g2_closed(z_2d_test) - g2_quad(z_2d_test))))
    g2_ir = complex(g2_closed(np.array([-1e-5]))[0] / (-1e-5))
    g2_uv = complex(g2_closed(np.array([-1e4]))[0])

    kh_2d_60 = keyhole_winding(g2_closed, R=60.0, delta0=0.04, eps=1e-4)
    kh_2d_200 = keyhole_winding(g2_closed, R=200.0, delta0=0.04, eps=1e-4)

    # Exact branch-cut spectral positivity check: Im g2(x + i0^+) = +(pi/2) x^2 e^{-x/2} > 0
    xs_2d = np.geomspace(1e-3, 60.0, 1000)
    g2_cut = g2_closed(xs_2d + 1j * 1e-12)
    g2_im_exact = 0.5 * np.pi * (xs_2d**2) * np.exp(-0.5 * xs_2d)
    g2_im_err = float(np.max(np.abs(g2_cut.imag - g2_im_exact)))
    g2_spec_min = float(np.min((-1.0 / g2_cut).imag))

    record_check(
        checks,
        "M2_2D_BD_stable_and_spectrally_positive",
        (
            g2_qdiff < 1e-12
            and abs(g2_ir.real - 1.0) < 1e-4
            and abs(g2_uv.real + 2.0) < 1e-3
            and kh_2d_60["converged_heuristic"]
            and kh_2d_200["converged_heuristic"]
            and abs(kh_2d_60["winding"]) < 1e-11
            and abs(kh_2d_200["winding"]) < 1e-11
            and g2_im_err < 1e-10
            and g2_spec_min > 0.0
        ),
        (
            f"quad-vs-closed diff={g2_qdiff:.2e}; IR g2(-1e-5)/(-1e-5)={g2_ir.real:.6f}; UV g2(-1e4)={g2_uv.real:.6f}; "
            f"keyhole winding(R=60,200)=({kh_2d_60['winding']:+.3e}, {kh_2d_200['winding']:+.3e}) "
            f"[inner_cw={kh_2d_200['piece_windings']['inner_cw']:+.4f}]; "
            f"Im[-1/g2(x+i0^+)] > 0 on (0,inf) (sampled grid min={g2_spec_min:.2e}; global inf=0)"
        ),
        metric={"g2_qdiff": g2_qdiff, "winding_200": kh_2d_200["winding"], "sampled_grid_spec_min": g2_spec_min},
    )
    out["BD_2D"] = {
        "quad_vs_closed_max_diff": g2_qdiff,
        "ir_ratio_z_minus_1e_neg5": float(g2_ir.real),
        "uv_val_z_minus_1e4": float(g2_uv.real),
        "keyhole_R60": kh_2d_60,
        "keyhole_R200": kh_2d_200,
        "cut_im_formula_err": g2_im_err,
        "min_sampled_grid_spectral_weight_Im_neg_inv_g": g2_spec_min,
        "global_spectral_weight_infimum": 0.0,
        "classical_stability": "pass",
        "quantum_spectral_positivity": "pass",
    }

    # --- C2. 4D Causal-Set Operators: Exact Moment System & Vectorized Evaluator ---
    c4 = math.pi / 24.0

    def solve_4d_constraints(L):
        ns = np.arange(L + 1, dtype=np.float64)
        invf = 1.0 / gamma(ns + 1.0)
        A = np.zeros((4, L + 1), dtype=np.float64)
        A[0] = invf * gamma(ns + 0.5)  # M1 = 0 (no 1/z pole)
        A[1] = 1.0  # M3 = 0 (no ln(z) IR divergence)
        A[2] = invf * gamma(ns + 1.5)  # M5 = 0 (no z ln(z) divergence)
        A[3] = (math.pi / 64.0) * (c4**-1.5) * invf * gamma(ns + 1.5) * (digamma(ns + 1.5) - math.log(c4))
        rhs = np.array([0.0, 0.0, 0.0, -1.0], dtype=np.float64)
        U, S, Vt = np.linalg.svd(A, full_matrices=True)
        b_part = Vt[:4].T @ ((U.T @ rhs) / S)
        null_basis = Vt[4:].T
        return A, rhs, b_part, null_basis

    def get_a4(b):
        ns = np.arange(len(b), dtype=np.float64)
        invf = 1.0 / gamma(ns + 1.0)
        L3 = (1.0 / 16.0) * (c4**-1.0) * np.sum(b * invf * gamma(ns + 1.0) * (digamma(ns + 1.0) - math.log(c4)))
        return float(-2.0 * math.pi * L3)

    def check_4d_moments(a, b):
        ns = np.arange(len(b), dtype=np.float64)
        invf = 1.0 / gamma(ns + 1.0)
        M1 = 0.25 * (c4**-0.5) * np.sum(b * invf * gamma(ns + 0.5))
        M3 = 0.25 * (c4**-1.0) * np.sum(b)
        M5 = 0.25 * (c4**-1.5) * np.sum(b * invf * gamma(ns + 1.5))
        L3 = (1.0 / 16.0) * (c4**-1.0) * np.sum(b * invf * gamma(ns + 1.0) * (digamma(ns + 1.0) - math.log(c4)))
        L5 = (1.0 / 16.0) * (c4**-1.5) * np.sum(b * invf * gamma(ns + 1.5) * (digamma(ns + 1.5) - math.log(c4)))
        return {
            "M1": float(M1),
            "M3": float(M3),
            "M5": float(M5),
            "const_err": float(a + 2.0 * math.pi * L3),
            "q2_coeff": float((math.pi / 4.0) * L5),
        }

    def make_quad4(n_panels, n_pts, tmax=10.5):
        ed = np.linspace(0.0, tmax, n_panels + 1)
        tr, wr = leggauss(n_pts)
        t = np.concatenate([0.5 * (b0 - a0) * tr + 0.5 * (b0 + a0) for a0, b0 in zip(ed[:-1], ed[1:])])
        w = np.concatenate([0.5 * (b0 - a0) * wr for a0, b0 in zip(ed[:-1], ed[1:])])
        return t, w

    t4_coarse, w4_coarse = make_quad4(16, 32)
    t4_fine, w4_fine = make_quad4(32, 32)

    def make_g4_eval(a, b, t_q, w_q):
        u_q = c4 * (t_q**4)
        eu_q = np.exp(-u_q)
        f_q = np.zeros_like(t_q)
        for n, bn in enumerate(b):
            f_q += bn * (u_q**n / gamma(n + 1.0)) * eu_q
        wf_q = w_q * (t_q**2) * f_q

        def fn(z_arr):
            z = np.asarray(z_arr, dtype=np.complex128)
            q = np.sqrt(-z)
            res = np.empty_like(z)
            for i in range(0, len(z), 128):
                qi = q[i : i + 128]
                res[i : i + 128] = a + (4.0 * math.pi / qi) * (kv(1, qi[:, None] * t_q[None, :]) @ wf_q)
            return res

        return fn, f_q

    # --- 4D Minimal BD (L=3) ---
    b_4d_min = (4.0 / math.sqrt(6.0)) * np.array([1.0, -9.0, 16.0, -8.0], dtype=np.float64)
    a_4d_min = -4.0 / math.sqrt(6.0)
    mom_min = check_4d_moments(a_4d_min, b_4d_min)
    g4_min_c, _ = make_g4_eval(a_4d_min, b_4d_min, t4_coarse, w4_coarse)
    g4_min_f, f4_min_fine = make_g4_eval(a_4d_min, b_4d_min, t4_fine, w4_fine)

    z_conv_pts = np.concatenate([np.geomspace(1e-2, 200.0, 120) + 1j * 1e-6, np.array([25.0 + 4.0j, -10.0])])
    qconv_min = float(np.max(np.abs(g4_min_c(z_conv_pts) - g4_min_f(z_conv_pts))))
    ir_min = float(g4_min_f(np.array([-1e-4]))[0].real / (-1e-4))

    kh_4d_min_80 = keyhole_winding(g4_min_c, R=80.0, delta0=0.04, eps=1e-4)
    kh_4d_min_200 = keyhole_winding(g4_min_c, R=200.0, delta0=0.04, eps=1e-4)

    # Locate the 4D minimal runaway zero pair via secant on h(z) = g4(z) / z on BOTH coarse & fine quadrature
    def find_z_star(eval_fn):
        def h_fn(z_val):
            return complex(eval_fn(np.array([z_val], dtype=np.complex128))[0] / z_val)
        za, zb = 25.0 + 3.5j, 25.5 + 4.0j
        fa, fb = h_fn(za), h_fn(zb)
        for _ in range(30):
            if abs(fb - fa) < 1e-18:
                break
            zc = zb - fb * (zb - za) / (fb - fa)
            za, fa = zb, fb
            zb, fb = zc, h_fn(zc)
            if abs(fb) < 1e-15:
                break
        return zb

    z_star = find_z_star(g4_min_f)
    z_star_coarse = find_z_star(g4_min_c)
    z_star_quad_diff = abs(z_star - z_star_coarse)
    g_star_res = abs(complex(g4_min_f(np.array([z_star]))[0]))
    # Map z_star = w^2 (at k=0) -> w with Im(w) > 0 (exponentially growing mode!)
    w_star = complex(np.sqrt(z_star))
    if w_star.imag < 0.0:
        w_star = -w_star
    # Also verify conjugate root z_star^* gives -w_star.real + i*w_star.imag (second UHP runaway!)
    g_star_conj_res = abs(complex(g4_min_f(np.array([z_star.conjugate()]))[0]))

    mom_min_err = max(abs(mom_min["M1"]), abs(mom_min["M3"]), abs(mom_min["M5"]),
                      abs(mom_min["const_err"]), abs(mom_min["q2_coeff"] + 1.0))
    record_check(
        checks,
        "M2_4D_minimal_BD_runaway_detected",
        (
            mom_min_err < 1e-12
            and qconv_min < 1e-11
            and abs(ir_min - 1.0) < 5e-3
            and kh_4d_min_80["converged_heuristic"]
            and kh_4d_min_200["converged_heuristic"]
            and abs(kh_4d_min_80["winding"] - 2.0) < 1e-8
            and abs(kh_4d_min_200["winding"] - 2.0) < 1e-8
            and g_star_res < 1e-13
            and g_star_conj_res < 1e-13
            and z_star_quad_diff < 1e-11
            and w_star.imag > 0.3
        ),
        (
            f"moments err={mom_min_err:.2e}; quad conv={qconv_min:.2e}; "
            f"keyhole winding(R=80,200)=({kh_4d_min_80['winding']:+.6f}, {kh_4d_min_200['winding']:+.6f}); "
            f"runaway pair z*={z_star.real:+.10f}+-{abs(z_star.imag):.10f}i "
            f"(quad residual={g_star_res:.2e}, coarse-vs-fine |dz*|={z_star_quad_diff:.2e}) "
            f"-> w_(k=0)=+-{abs(w_star.real):.8f}+{w_star.imag:.8f}i (Im w > 0 runaway!)"
        ),
        metric={
            "winding_200": kh_4d_min_200["winding"],
            "z_star_real": float(z_star.real),
            "z_star_imag": float(z_star.imag),
            "coarse_vs_fine_dz": float(z_star_quad_diff),
        },
    )

    # --- 4D Generalized L=4 (1-parameter family) dense sweep ---
    _, _, b4_part, n4_null = solve_4d_constraints(4)
    # Fast precomputed fixed keyhole on R=160 for L=4 sweep
    th_o = math.asin(1e-3 / 160.0)
    th_i = math.asin(1e-3 / 0.05)
    z_sw = np.concatenate([
        160.0 * np.exp(1j * np.linspace(th_o, 2.0 * np.pi - th_o, 120))[:-1],
        np.geomspace(160.0, 0.05, 120)[:-1] - 1j * 1e-3,
        0.05 * np.exp(1j * np.linspace(2.0 * np.pi - th_i, th_i, 80))[:-1],
        np.geomspace(0.05, 160.0, 120) + 1j * 1e-3,
    ])
    q_sw = np.sqrt(-z_sw)
    u4c = c4 * (t4_coarse**4)
    eu4c = np.exp(-u4c)
    K1_sw = kv(1, q_sw[:, None] * t4_coarse[None, :])
    basis_sw = np.zeros((5, len(z_sw)), dtype=np.complex128)
    for n in range(5):
        fn_q = (u4c**n / gamma(n + 1.0)) * eu4c
        basis_sw[n] = (4.0 * math.pi / q_sw) * (K1_sw @ (w4_coarse * (t4_coarse**2) * fn_q))

    lams_l4 = np.concatenate([-np.geomspace(1e-2, 1e4, 100), [0.0], np.geomspace(1e-2, 1e4, 100)])
    l4_windings = []
    for lam in lams_l4:
        b_try = b4_part + lam * n4_null[:, 0]
        a_try = get_a4(b_try)
        g_try = a_try + (b_try @ basis_sw)
        darg = np.angle(g_try[1:] / g_try[:-1])
        w_try = float((np.sum(darg) + np.angle(g_try[0] / g_try[-1])) / (2.0 * math.pi))
        l4_windings.append(w_try)
    l4_windings = np.array(l4_windings)
    l4_stable_count = int(np.sum(np.abs(l4_windings) < 0.5))

    record_check(
        checks,
        "M2_4D_L4_generalized_sweep_all_unstable",
        (l4_stable_count == 0) and (float(np.min(l4_windings)) > 1.9),
        (
            f"Scanned {len(lams_l4)} L=4 1-param members over lam in [-1e4, 1e4]: "
            f"{l4_stable_count} stable members found (winding range [{l4_windings.min():+.2f}, {l4_windings.max():+.2f}])"
        ),
        metric={"l4_stable_count": l4_stable_count, "min_winding": float(l4_windings.min())},
    )

    # --- 4D Generalized L=5 (b4=100.0, b5=-35.0; clears scanned keyhole up to R=1500) ---
    A5, rhs5, _, _ = solve_4d_constraints(5)
    b4_sel, b5_sel = 100.0, -35.0
    b_4d_st = np.concatenate([
        np.linalg.solve(A5[:, :4], rhs5 - A5[:, 4] * b4_sel - A5[:, 5] * b5_sel),
        [b4_sel, b5_sel],
    ])
    a_4d_st = get_a4(b_4d_st)
    mom_st = check_4d_moments(a_4d_st, b_4d_st)
    g4_st_c, _ = make_g4_eval(a_4d_st, b_4d_st, t4_coarse, w4_coarse)
    g4_st_f, f4_st_fine = make_g4_eval(a_4d_st, b_4d_st, t4_fine, w4_fine)

    qconv_st = float(np.max(np.abs(g4_st_c(z_conv_pts) - g4_st_f(z_conv_pts))))
    ir_st = float(g4_st_f(np.array([-1e-4]))[0].real / (-1e-4))
    kh_4d_st_120 = keyhole_winding(g4_st_c, R=120.0, delta0=0.04, eps=1e-4)
    kh_4d_st_1500 = keyhole_winding(g4_st_c, R=1500.0, delta0=0.04, eps=1e-4)

    # Sample outer-circle saturation at R=1500 and 500 grid points at Im z = 1e-6 along cut (finite-grid check only)
    z_out_1500 = 1500.0 * np.exp(1j * np.linspace(1e-3, 2.0 * np.pi - 1e-3, 180))
    asymp_dev_1500 = float(np.max(np.abs(g4_st_f(z_out_1500) - a_4d_st)))
    xs_cut_chk = np.geomspace(0.05, 500.0, 500)
    min_abs_cut_st = float(np.min(np.abs(g4_st_f(xs_cut_chk + 1j * 1e-6))))

    mom_st_err = max(abs(mom_st["M1"]), abs(mom_st["M3"]), abs(mom_st["M5"]),
                     abs(mom_st["const_err"]), abs(mom_st["q2_coeff"] + 1.0))
    record_check(
        checks,
        "M2_4D_L5_clears_scanned_keyhole",
        (
            mom_st_err < 1e-12
            and qconv_st < 1e-11
            and abs(ir_st - 1.0) < 5e-3
            and kh_4d_st_120["converged_heuristic"]
            and kh_4d_st_1500["converged_heuristic"]
            and abs(kh_4d_st_120["winding"]) < 1e-8
            and abs(kh_4d_st_1500["winding"]) < 1e-8
            and asymp_dev_1500 < 1e-4
            and min_abs_cut_st > 0.04
        ),
        (
            f"L=5 (b4=100, b5=-35, a={a_4d_st:.6f}): moments err={mom_st_err:.2e}; "
            f"scanned keyhole winding(R=120,1500)=({kh_4d_st_120['winding']:+.6f}, {kh_4d_st_1500['winding']:+.6f}) "
            f"[inner_cw={kh_4d_st_1500['piece_windings']['inner_cw']:+.4f}]; "
            f"max|g-a|_(R=1500)={asymp_dev_1500:.2e}; sampled cut min|g|={min_abs_cut_st:.4f} "
            f"(finite-domain numerical evidence; global analytic stability remains undetermined)"
        ),
        metric={"winding_1500": kh_4d_st_1500["winding"], "asymp_dev_1500": asymp_dev_1500},
    )

    # --- C3. 4D Alexandrov-Volume Spectral-Sign Obstruction Sum Rule ---
    # Analytic theorem: for any Schwartz-class radial kernel f_4 in S(R^4) (smooth, rapidly
    # decaying in all derivatives so differentiated Fourier inversion holds) of the form
    # f_4(tau) = F(V_4(tau)) with F C^1 in the 4D Alexandrov volume V_4 = (pi/24) tau^4 at V_4 = 0
    # (satisfied by all finite-layer ASS kernels; excludes discontinuous indicators such as the
    # unit ball and non-V4-regular functions such as exp(-tau^2)):
    #   Im g4(k^2 + i0^+) = -(2 pi^2 / k) int_0^inf tau^2 f_4(tau) J1(k tau) dtau
    #   (1 / 4pi^2) int_0^inf k^3 Im g4(k^2 + i0^+) dk = -f_4(0) = -b_0
    #   (1 / 4pi^2) int_0^inf k^5 Im g4(k^2 + i0^+) dk = +nabla^2_{R^4} f_4(0) == 0 (identically!)
    # Because k^5 > 0 on (0, inf), for any nonzero kernel satisfying these hypotheses, Im g4(k^2 + i0^+)
    # MUST take both positive and negative signs on (0, inf)!
    ked = np.linspace(0.0, 30.0, 60)
    tr_k, wr_k = leggauss(32)
    k_q = np.concatenate([0.5 * (b0 - a0) * tr_k + 0.5 * (b0 + a0) for a0, b0 in zip(ked[:-1], ked[1:])])
    wk_q = np.concatenate([0.5 * (b0 - a0) * wr_k for a0, b0 in zip(ked[:-1], ked[1:])])

    def analyze_4d_cut(label, b_vec, f_fine, g4_fn_fine):
        wf = w4_fine * (t4_fine**2) * f_fine
        # Cross-check Hankel J1 formula vs K1 analytic continuation
        ks_chk = np.array([1.0, 3.0, 5.0])
        im_hankel_chk = -(2.0 * math.pi**2 / ks_chk) * (j1(ks_chk[:, None] * t4_fine[None, :]) @ wf)
        im_kv_chk = g4_fn_fine(ks_chk**2 + 1j * 1e-9).imag
        hankel_diff = float(np.max(np.abs(im_hankel_chk - im_kv_chk)))

        # Compute sum rules over k in [0, 30]
        im_k = np.empty_like(k_q)
        for i in range(0, len(k_q), 128):
            ki = k_q[i : i + 128]
            im_k[i : i + 128] = -(2.0 * math.pi**2 / ki) * (j1(ki[:, None] * t4_fine[None, :]) @ wf)
        I3 = float(np.sum(wk_q * (k_q**3) * im_k) / (4.0 * math.pi**2))
        I5 = float(np.sum(wk_q * (k_q**5) * im_k) / (4.0 * math.pi**2))

        # Count sign changes and refine first crossing by bisection on the exact Hankel formula!
        xs_c = np.geomspace(1e-2, 200.0, 600)
        g_c = g4_fn_fine(xs_c + 1j * 1e-7)
        spec_c = (-1.0 / g_c).imag
        flip_indices = np.where(np.diff(np.sign(g_c.imag)) != 0)[0]
        sign_changes = int(len(flip_indices))
        x_lo = float(xs_c[flip_indices[0]])
        x_hi = float(xs_c[flip_indices[0] + 1])

        def im_hankel_x(x_val):
            kv_s = math.sqrt(x_val)
            return float(-(2.0 * math.pi**2 / kv_s) * np.dot(j1(kv_s * t4_fine), wf))

        f_lo = im_hankel_x(x_lo)
        for _ in range(50):
            x_mid = 0.5 * (x_lo + x_hi)
            f_mid = im_hankel_x(x_mid)
            if f_lo * f_mid <= 0.0:
                x_hi = x_mid
            else:
                x_lo = x_mid
                f_lo = f_mid
        first_flip_x = 0.5 * (x_lo + x_hi)
        return {
            "label": label,
            "hankel_vs_K1_diff": hankel_diff,
            "sum_rule_k3": I3,
            "expected_minus_b0": float(-b_vec[0]),
            "sum_rule_k3_err": float(abs(I3 + b_vec[0])),
            "sum_rule_k5_laplacian_at_0": I5,
            "im_g4_min": float(np.min(g_c.imag)),
            "im_g4_max": float(np.max(g_c.imag)),
            "min_spectral_weight": float(np.min(spec_c)),
            "sign_changes_0p01_to_200": sign_changes,
            "first_sign_flip_x_bisected": first_flip_x,
        }

    cut_min = analyze_4d_cut("4D_L3_minimal", b_4d_min, f4_min_fine, g4_min_f)
    cut_st = analyze_4d_cut("4D_L5_scanned_clear", b_4d_st, f4_st_fine, g4_st_f)

    record_check(
        checks,
        "M2_4D_alexandrov_volume_spectral_obstruction",
        (
            cut_min["hankel_vs_K1_diff"] < 1e-8
            and cut_st["hankel_vs_K1_diff"] < 1e-8
            and cut_min["sum_rule_k3_err"] < 1e-8
            and cut_st["sum_rule_k3_err"] < 1e-8
            and abs(cut_min["sum_rule_k5_laplacian_at_0"]) < 1e-6
            and abs(cut_st["sum_rule_k5_laplacian_at_0"]) < 1e-6
            and cut_st["min_spectral_weight"] < -0.05
            and cut_st["sign_changes_0p01_to_200"] >= 5
        ),
        (
            f"Exact 4D sum rules (V4-regular rapidly decaying kernels): L3 I3={cut_min['sum_rule_k3']:.6f} (-b0={-b_4d_min[0]:.6f}), "
            f"I5={cut_min['sum_rule_k5_laplacian_at_0']:+.2e}; "
            f"L5 I3={cut_st['sum_rule_k3']:.6f} (-b0={-b_4d_st[0]:.6f}), "
            f"I5={cut_st['sum_rule_k5_laplacian_at_0']:+.2e} -> forces both signs "
            f"({cut_st['sign_changes_0p01_to_200']} crossings on [0.01,200], bisected first at x={cut_st['first_sign_flip_x_bisected']:.6f}, "
            f"min sampled Im[-1/g4]={cut_st['min_spectral_weight']:.3f} < 0)"
        ),
        metric={"L5_I5": cut_st["sum_rule_k5_laplacian_at_0"], "L5_min_spectral_weight": cut_st["min_spectral_weight"]},
    )

    out["BD_4D_minimal_L3"] = {
        "a": float(a_4d_min),
        "b": [float(x) for x in b_4d_min],
        "moments": mom_min,
        "quad_convergence_max_diff": qconv_min,
        "ir_ratio_z_minus_1e_neg4": ir_min,
        "keyhole_R80": kh_4d_min_80,
        "keyhole_R200": kh_4d_min_200,
        "runaway_z_star": {
            "real": float(z_star.real),
            "imag": float(abs(z_star.imag)),
            "quad_evaluator_residual": float(g_star_res),
            "coarse_vs_fine_quad_diff": float(z_star_quad_diff),
        },
        "runaway_omega_k0": {"real": float(abs(w_star.real)), "imag": float(w_star.imag)},
        "cut_analysis": cut_min,
        "classical_stability": "fail",
        "quantum_spectral_positivity": "fail",
    }
    out["ASS_4D_L4_sweep"] = {
        "n_scanned": int(len(lams_l4)),
        "lam_range": [-1e4, 1e4],
        "keyhole_R_fixed_grid": 160.0,
        "stable_count": l4_stable_count,
        "min_winding": float(l4_windings.min()),
        "max_winding": float(l4_windings.max()),
    }
    out["ASS_4D_L5_scanned_clear"] = {
        "a": float(a_4d_st),
        "b": [float(x) for x in b_4d_st],
        "moments": mom_st,
        "quad_convergence_max_diff": qconv_st,
        "ir_ratio_z_minus_1e_neg4": ir_st,
        "keyhole_R120": kh_4d_st_120,
        "keyhole_R1500": kh_4d_st_1500,
        "outer_R1500_max_diff_from_a": asymp_dev_1500,
        "min_abs_g_on_cut_0p05_to_500": min_abs_cut_st,
        "cut_analysis": cut_st,
        "classical_stability_scanned_keyhole": "pass",
        "global_classical_stability_unbounded_plane": "undetermined",
        "quantum_spectral_positivity": "fail",
    }
    out["interacting_loops_scope"] = "undetermined (free continuum-averaged retarded symbols only)"
    return out


# ==============================================================================
# Section D: Real 1+1D Finite-Volume Poisson Sprinkling Test (Zero Grid!)
# ==============================================================================
def count_causal_layers_chunked(u, v, chunk=512):
    """
    Exact vectorized causal-layer count n(x) = #{y != x : u_x < u_y < 0 and v_x < v_y < 0}
    using sorted descending u and bounded-memory NumPy chunks (< 4 MB for N=6000),
    enforcing strict inequalities on both u and v (exact even if u-ties occur).
    Returns (order, u_ord, v_ord, n_layer).
    """
    N = len(u)
    order = np.argsort(-u)  # descending u: j < i implies u_ord[j] >= u_ord[i]
    u_ord = u[order]
    v_ord = v[order]
    n_layer = np.zeros(N, dtype=np.int32)
    for start in range(0, N, chunk):
        end = min(start + chunk, N)
        # Strict inequalities on both u and v against all earlier indices j in [0, end)
        u_blk = u_ord[start:end]
        v_blk = v_ord[start:end]
        u_prev = u_ord[:end]
        v_prev = v_ord[:end]
        cmp_mat = (u_prev[None, :] > u_blk[:, None]) & (v_prev[None, :] > v_blk[:, None])
        n_layer[start:end] = np.sum(cmp_mat, axis=1)
    return order, u_ord, v_ord, n_layer


def exact_finite_diamond_mean(rho_eff, Lu, Lv, w_pw, k_pw):
    """
    Exact continuum ensemble expectation E[B_{rho, eps} phi(0)] on finite causal diamond
    [-Lu, 0] x [-Lv, 0] for plane wave phi(t,x) = exp(-i w t + i k x).
    """
    p_p = (w_pw - k_pw) / math.sqrt(2.0)
    p_m = (w_pw + k_pw) / math.sqrt(2.0)
    tr, wr = leggauss(200)
    xs = 0.5 * Lu * (tr + 1.0)
    wx = 0.5 * Lu * wr
    lam = rho_eff * xs - 1j * p_m
    eL = np.exp(-lam * Lv)
    I0 = (1.0 - eL) / lam
    I1 = (1.0 - (1.0 + lam * Lv) * eL) / (lam**2)
    I2 = (2.0 - (2.0 + 2.0 * lam * Lv + (lam * Lv) ** 2) * eL) / (lam**3)
    inner = 4.0 * I0 - 8.0 * rho_eff * xs * I1 + 2.0 * ((rho_eff * xs) ** 2) * I2
    return complex(rho_eff * (-2.0 + rho_eff * np.sum(wx * np.exp(1j * p_p * xs) * inner)))


def run_section_d_sprinkling(checks):
    print("\n=== Section D: Real 1+1D Finite-Volume Poisson Sprinkling Test (Zero Grid!) ===")
    rng = np.random.default_rng(20261208)

    # 1. Cross-check chunked vectorized layer counter against O(N^2) brute force
    u_chk = rng.uniform(-4.0, 0.0, size=250)
    v_chk = rng.uniform(-4.0, 0.0, size=250)
    n_bf = np.sum((u_chk[None, :] > u_chk[:, None]) & (v_chk[None, :] > v_chk[:, None]), axis=1)
    ord_chk, _, _, n_vec = count_causal_layers_chunked(u_chk, v_chk, chunk=64)
    fw_diff = int(np.max(np.abs(n_vec - n_bf[ord_chk])))
    record_check(
        checks,
        "D0_causal_layer_counter_exact",
        fw_diff == 0,
        f"Chunked vectorized vs. O(N^2) brute force on N=250 sprinkled events: max_diff={fw_diff}",
        metric={"max_diff": fw_diff},
    )

    w_pw, k_pw = 0.8, 0.3
    z_box_exact = w_pw**2 - k_pw**2  # +0.55

    def eval_sprinkling_ensemble(rho, eps, Lu, Lv, n_trials, w_eval=w_pw, k_eval=k_pw):
        vals = np.empty(n_trials, dtype=np.complex128)
        mean_N = rho * Lu * Lv
        for i in range(n_trials):
            N = int(rng.poisson(mean_N))
            if N == 0:
                vals[i] = eps * rho * (-2.0)
                continue
            u = rng.uniform(-Lu, 0.0, size=N)
            v = rng.uniform(-Lv, 0.0, size=N)
            _, u_o, v_o, n_lay = count_causal_layers_chunked(u, v)
            t = (u_o + v_o) / math.sqrt(2.0)
            x = (u_o - v_o) / math.sqrt(2.0)
            phi = np.exp(-1j * w_eval * t + 1j * k_eval * x)
            if eps == 1.0:
                wn = np.where(n_lay == 0, 4.0, np.where(n_lay == 1, -8.0, np.where(n_lay == 2, 4.0, 0.0)))
                vals[i] = rho * (-2.0 + np.sum(wn * phi))
            else:
                q = 1.0 - eps
                nn = n_lay.astype(np.float64)
                fn = (q**nn) * (1.0 - 2.0 * eps * nn / q + 0.5 * (eps**2) * nn * (nn - 1.0) / (q**2))
                vals[i] = eps * rho * (-2.0 + 4.0 * eps * np.sum(fn * phi))
        mean_r = float(np.mean(vals.real))
        mean_i = float(np.mean(vals.imag))
        std_r = float(np.std(vals.real, ddof=1))
        std_i = float(np.std(vals.imag, ddof=1))
        se_r = std_r / math.sqrt(n_trials)
        se_i = std_i / math.sqrt(n_trials)
        return {
            "rho": float(rho),
            "eps": float(eps),
            "Lu": float(Lu),
            "Lv": float(Lv),
            "w_eval": float(w_eval),
            "k_eval": float(k_eval),
            "n_trials": int(n_trials),
            "mean_real": mean_r,
            "mean_imag": mean_i,
            "std_real": std_r,
            "std_imag": std_i,
            "se_real": se_r,
            "se_imag": se_i,
        }

    # 2. Test D1: Bare (eps=1) finite-range single-realization fluctuation growth across rho in [30, 60, 120, 240]
    L_bare = 3.5
    rhos_bare = [30.0, 60.0, 120.0, 240.0]
    bare_rows = []
    for r in rhos_bare:
        bare_rows.append(eval_sprinkling_ensemble(r, 1.0, L_bare, L_bare, n_trials=160))
    bare_stds = np.array([row["std_real"] for row in bare_rows])
    bare_slope = float(np.polyfit(np.log(rhos_bare), np.log(bare_stds), 1)[0])

    record_check(
        checks,
        "D1_bare_sprinkling_fluctuation_growth",
        (bare_slope > 0.90) and (bare_stds[-1] > 5.0 * bare_stds[0]),
        (
            f"Bare (eps=1) real-part std over finite range rho={rhos_bare}: "
            f"{[round(float(x), 1) for x in bare_stds]} (4-point empirical log-log slope={bare_slope:+.3f}; "
            f"rapid growth with density)"
        ),
        metric={"bare_slope": bare_slope, "std_rho240": float(bare_stds[-1])},
    )

    # 3. Test D2: Mesoscopic nonlocality damping (fixed rho_eff=4.0, ell_k=0.5) + exact common boost beta=0.6
    # Under active Lorentz boost u' = 2 u, v' = v / 2 (beta=0.6, gamma=1.25, e^{eta} = 2.0 exact):
    #   - Common boost of (diamond + wave) rescales null covectors reciprocally: p'_+ = p_+ / 2, p'_- = 2 p_-
    #     => w' = 1.225, k' = 0.975 (preserving w'^2 - k'^2 = 0.55 exactly!) and exact finite-diamond mean is
    #     IDENTICAL to machine precision!
    #   - We also report the tilted-diamond / fixed-wave expectation to show the tiny ~0.11% finite-boundary shift.
    rho_eff = 4.0
    L_sm = 4.0
    boost_factor = 2.0  # e^{arctanh(0.6)} = 2.0 exactly -> Lu'=8.0, Lv'=2.0, same V2 = 16.0!
    p_p0 = (w_pw - k_pw) / math.sqrt(2.0)
    p_m0 = (w_pw + k_pw) / math.sqrt(2.0)
    p_p_boost = p_p0 / boost_factor
    p_m_boost = p_m0 * boost_factor
    w_boost = (p_p_boost + p_m_boost) / math.sqrt(2.0)  # 1.225
    k_boost = (p_m_boost - p_p_boost) / math.sqrt(2.0)  # 0.975
    rhos_sm = [40.0, 80.0, 160.0, 320.0]

    # Exact continuum expectations: unboosted, common active boost (diamond+wave), and tilted diamond (fixed wave)
    z_dim = z_box_exact / rho_eff
    inf_past_mean = complex(rho_eff * (z_dim + 0.5 * (z_dim**2) * np.exp(-0.5 * z_dim) * exp1(-0.5 * z_dim - 1j * 1e-15)))
    exact_diam_b0 = exact_finite_diamond_mean(rho_eff, L_sm, L_sm, w_pw, k_pw)
    exact_diam_common_boost = exact_finite_diamond_mean(
        rho_eff, L_sm * boost_factor, L_sm / boost_factor, w_boost, k_boost
    )
    exact_diam_tilted_fixed_wave = exact_finite_diamond_mean(
        rho_eff, L_sm * boost_factor, L_sm / boost_factor, w_pw, k_pw
    )
    common_boost_exact_diff = abs(exact_diam_b0 - exact_diam_common_boost)

    sm_b0_rows = []
    sm_b6_common_rows = []
    for r in rhos_sm:
        eps_s = rho_eff / r
        n_tr = 360 if r == 320.0 else 240
        sm_b0_rows.append(eval_sprinkling_ensemble(r, eps_s, L_sm, L_sm, n_trials=n_tr, w_eval=w_pw, k_eval=k_pw))
        sm_b6_common_rows.append(
            eval_sprinkling_ensemble(
                r, eps_s, L_sm * boost_factor, L_sm / boost_factor, n_trials=n_tr, w_eval=w_boost, k_eval=k_boost
            )
        )

    stds_b0 = np.array([row["std_real"] for row in sm_b0_rows])
    stds_b6 = np.array([row["std_real"] for row in sm_b6_common_rows])
    slope_b0 = float(np.polyfit(np.log(rhos_sm), np.log(stds_b0), 1)[0])
    slope_b6 = float(np.polyfit(np.log(rhos_sm), np.log(stds_b6), 1)[0])

    # High-density comparison at rho=320 (eps=0.0125) under exact common boost
    r_hi_b0 = sm_b0_rows[-1]
    r_hi_b6 = sm_b6_common_rows[-1]
    z_b0_vs_exact = abs(r_hi_b0["mean_real"] - exact_diam_b0.real) / r_hi_b0["se_real"]
    z_b6_vs_exact = abs(r_hi_b6["mean_real"] - exact_diam_common_boost.real) / r_hi_b6["se_real"]
    z_boost_diff = abs(r_hi_b0["mean_real"] - r_hi_b6["mean_real"]) / math.sqrt(
        r_hi_b0["se_real"] ** 2 + r_hi_b6["se_real"] ** 2
    )
    std_boost_ratio = r_hi_b6["std_real"] / r_hi_b0["std_real"]

    record_check(
        checks,
        "D2_smeared_damping_and_common_boost_covariance",
        (
            common_boost_exact_diff < 1e-13
            and (-0.75 < slope_b0 < -0.35)
            and (-0.75 < slope_b6 < -0.35)
            and z_b0_vs_exact < 3.0
            and z_b6_vs_exact < 3.0
            and z_boost_diff < 3.0
            and (0.85 < std_boost_ratio < 1.15)
        ),
        (
            f"Common active boost (diamond+wave) exact continuum diff={common_boost_exact_diff:.2e} "
            f"(tilted-diamond fixed-wave boundary shift={abs(exact_diam_tilted_fixed_wave - exact_diam_b0):.2e}); "
            f"4-pt smeared std slopes: beta=0: {slope_b0:+.3f}, beta=0.6: {slope_b6:+.3f}; "
            f"rho=320: beta=0 mean={r_hi_b0['mean_real']:+.3f}+-{r_hi_b0['se_real']:.3f} (z={z_b0_vs_exact:.2f}), "
            f"beta=0.6 mean={r_hi_b6['mean_real']:+.3f}+-{r_hi_b6['se_real']:.3f} (z={z_b6_vs_exact:.2f}); "
            f"MC boost diff z={z_boost_diff:.2f}, std_b6/std_b0={std_boost_ratio:.3f}"
        ),
        metric={
            "common_boost_exact_diff": float(common_boost_exact_diff),
            "slope_b0": slope_b0,
            "slope_b6": slope_b6,
            "z_boost_diff": z_boost_diff,
            "std_boost_ratio": std_boost_ratio,
        },
    )

    return {
        "chunked_vs_bruteforce_diff": fw_diff,
        "plane_wave_unboosted": {"omega": w_pw, "k": k_pw, "exact_Box": z_box_exact},
        "plane_wave_common_boost_beta_0p6": {"omega": w_boost, "k": k_boost, "exact_Box": w_boost**2 - k_boost**2},
        "bare_scaling": {"L": L_bare, "rows": bare_rows, "std_loglog_slope_4pt": bare_slope},
        "smeared_boost_test": {
            "rho_eff": rho_eff,
            "ell_k": 1.0 / math.sqrt(rho_eff),
            "L_unboosted": L_sm,
            "boost_beta": 0.6,
            "boost_exp_eta": boost_factor,
            "exact_inf_past_mean": {"real": float(inf_past_mean.real), "imag": float(inf_past_mean.imag)},
            "exact_finite_diamond_b0": {"real": float(exact_diam_b0.real), "imag": float(exact_diam_b0.imag)},
            "exact_finite_diamond_common_boost_b6": {
                "real": float(exact_diam_common_boost.real),
                "imag": float(exact_diam_common_boost.imag),
            },
            "common_boost_exact_continuum_diff": float(common_boost_exact_diff),
            "exact_finite_diamond_tilted_fixed_wave_b6": {
                "real": float(exact_diam_tilted_fixed_wave.real),
                "imag": float(exact_diam_tilted_fixed_wave.imag),
            },
            "rows_beta_0": sm_b0_rows,
            "rows_common_boost_beta_0p6": sm_b6_common_rows,
            "std_slope_4pt_beta_0": slope_b0,
            "std_slope_4pt_common_boost_beta_0p6": slope_b6,
            "rho320_z_b0_vs_exact": z_b0_vs_exact,
            "rho320_z_b6_vs_exact": z_b6_vs_exact,
            "rho320_z_boost_diff": z_boost_diff,
            "rho320_std_boost_ratio": std_boost_ratio,
        },
    }


def main():
    t0 = time.time()
    print("Probe Step 2 (Track 1 / Probe 1): Fixed-Grid Unitary QCA vs. Frame-Free Causal Sets")
    checks = []

    sec_a = run_section_a_controls(checks)
    sec_b = run_section_b_qca(checks)
    sec_c = run_section_c_causal_sets(checks)
    sec_d = run_section_d_sprinkling(checks)

    n_pass = sum(1 for c in checks if c["passed"])
    n_total = len(checks)
    elapsed = time.time() - t0

    # Three-state physics verdicts (kept strictly separate from run_valid!)
    verdicts = {
        "M1_fixed_grid_QCA": {
            "unitarity_and_no_runaway": "pass",
            "exact_lorentz_invariance": "fail",
            "single_chirality_no_doublers": "fail",
            "interacting_loop_lorentz_protection": "undetermined",
        },
        "M2_2D_BD_causal_set": {
            "exact_lorentz_invariance": "pass",
            "classical_retarded_stability": "pass",
            "quantum_spectral_positivity": "pass",
            "single_realization_bare_local_damping_tested_range": "fail",
            "single_realization_smeared_damping_tested_range": "pass",
            "interacting_loop_lorentz_protection": "undetermined",
        },
        "M2_4D_minimal_BD_L3": {
            "exact_lorentz_invariance": "pass",
            "classical_retarded_stability": "fail",
            "quantum_spectral_positivity": "fail",
            "interacting_loop_lorentz_protection": "undetermined",
        },
        "M2_4D_generalized_ASS_L5": {
            "exact_lorentz_invariance": "pass",
            "classical_retarded_stability_scanned_keyhole": "pass",
            "global_classical_retarded_stability_unbounded_plane": "undetermined",
            "quantum_spectral_positivity": "fail",
            "interacting_loop_lorentz_protection": "undetermined",
        },
    }

    summary = {
        "probe": "probe2_frame_free_causal",
        "run_valid": (n_pass == n_total),
        "checks_passed": n_pass,
        "checks_total": n_total,
        "elapsed_seconds": round(elapsed, 3),
        "verdicts": verdicts,
        "checks": checks,
        "section_A_controls": sec_a,
        "section_B_M1_QCA": sec_b,
        "section_C_M2_causal_sets": sec_c,
        "section_D_1p1D_sprinkling": sec_d,
    }

    os.makedirs(os.path.dirname(RESULTS_PATH), exist_ok=True)
    with open(RESULTS_PATH, "w", encoding="utf-8") as fh:
        json.dump(summary, fh, indent=2)

    print(f"\n=== SUMMARY: {n_pass}/{n_total} checks PASS | run_valid={summary['run_valid']} | {elapsed:.2f}s ===")
    print(f"Results written to: {RESULTS_PATH}")
    return 0 if summary["run_valid"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
