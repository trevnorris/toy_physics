#!/usr/bin/env python3
"""
Probe Step 3 (Track 1 / Path 1): Propagator-First Causal Path Sums & Sorkin-Johnston Vacuum
(plus Exact 4D Smooth-Kernel Ghost No-Go & 4D Massive Link-Propagator Runaway Theorem).

Strictly non-Standard-Model, grid-free relativistic substrate probe. Zero SM/GR field axioms
imported. Pure numpy/scipy, 0 AST asserts, deterministic RNG seed.

Sections:
  A. Exact 4D Smooth-Kernel Spectral-Positivity No-Go (M_1 = 0) & tau^2-Gaussian Check:
       - Proves and verifies numerically that for any real, nonzero Schwartz-class interior
         past-light-cone kernel f_4(tau) avoiding an IR 1/z pole (M_1 = int_0^inf tau f_4(tau) dtau = 0),
           int_0^inf Im g_4(x + i0^+) dx = -4 pi^2 M_1 == 0;
         combined with injectivity of the 4D Hankel transform, this forces Im g_4(x + i0^+)
         to take both positive and negative signs on (0, inf).
       - Verifies on minimal 4D proper-time tau^2-Gaussian (a = -1, c = (3/pi)[1,-3,3,-1]):
         heuristic zero keyhole winding on 0.04 <= |z| <= 400, |Im z| >= 1e-4 (global
         unbounded-plane stability remains undetermined), escapes V_4 sum rule (I_5 = -48/pi != 0),
         yet matches exact Im g_4 = (pi/8) x^2 (6 - x) e^{-x/2} (flips negative for x > 6).
       - Verifies exact 4D null-cone identity: smooth f_4(tau) = -(1/(4pi))(tau^4 - 12 tau^2 + 24)e^{-tau^2/2}
         already has a strictly positive cut +(pi/2) x^2 e^{-x/2} with M_1 = -2/pi != 0, and yields
         g_4^{int}(z) = g_2(z) + 2 + 8/z; adding the singular Huygens null-cone term (4/pi) delta(tau^2)
         cancels the +8/z IR pole while preserving that positive cut.
  B. 1+1D Propagator-First Causal Path Sum (Johnston 2009) & Sorkin-Johnston (SJ) Vacuum:
       - Real random Poisson sprinklings on 1+1D diamond [-L, 0]^2 (zero grid).
       - Exact path-sum K_R = (1/2) C (I + (m^2/(2 rho)) C)^{-1} (cross-checked against exact
         nilpotent matrix power series), bitwise Lorentz-boost invariance (beta = 0.6),
         20-realization ensemble match to continuum (1/2) J_0(m tau) through tau=1.6, and exact
         SJ vacuum W_SJ = Pos(i(K_R - K_R^T)) using the full positive spectrum (evals > 0).
  C. 3+1D Propagator-First Causal Link Sum (Johnston 2009) & 4D SJ Vacuum:
       - Real random Poisson sprinklings inside 4D diamond |t| + r <= T/2 (zero grid).
       - Exact link matrix L_4 (cross-checked against brute-force interval emptiness), bitwise
         3+1D Lorentz-boost invariance (beta = 0.6), exact 4D SJ vacuum positivity & CCR for
         both m = 0 and m > 0 on finite diamonds, and massless (m = 0) finite-range apex slab
         response matching the exact finite-rho expectation across rho in [100, 200, 400, 800]
         with bounded/decreasing empirical std over the tested range.
  D. Exact 4D Massive Johnston Link-Propagator Runaway Instability (Analytic + Volterra):
       - For any non-negative radial 4D link kernel f(tau) >= 0 with 4 pi M_1 = 1 and finite
         third moment 0 < M_3 = int_0^inf tau^3 f(tau) dtau < inf,
           lim_{x->0^+} Im K_0(x + i0^+) = -pi^2 M_3 < 0.
       - Specifically for Johnston L_4 in rho = 1 units (M_3 = sqrt(6)/(2 pi^2)), this gives
         lim_{x->0^+} Im K_0(x + i0^+) = -sqrt(6)/2 and pushes massive poles of 1 + m^2 K_0(z) = 0
         into the upper half omega-plane at
           Im omega_{k=0}(m) = +(sqrt(6)/4) m^3 - (9/(8 pi)) m^5 ln(m^2) + O(m^5) > 0.
       - Verified via coarse/fine quadrature pole solves (m^2 in {0.01, 0.1, 0.5, 1.0}),
         heuristic keyhole winding (+2.000000), and independent time-domain 4D Volterra
         evolution using the exact boundary-layer change of variable y = t^2 - r^2 (checked
         for both radial nodes 48->96 and time steps 400->800 on t in [0, 20], vs. bounded 2D control).

Output JSON: research/substructure_gates/results/probe3_causal_propagator_sj_results.json
"""

import json
import math
import os
import time
import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.special import digamma, exp1, gamma, j0, j1, kv

RESULTS_PATH = os.path.join(
    os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
    "results",
    "probe3_causal_propagator_sj_results.json",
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
    tag = "PASS" if passed else "FAIL"
    print(f"  [{tag}] {name}: {detail}")


def adaptive_winding_segment(fn, param_fn, t0, t1, f0, f1, depth=0, max_depth=14):
    """Heuristic adaptive midpoint-refinement argument increment (fails closed at max_depth)."""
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


def keyhole_winding(fn_vec, R, delta0=0.04, eps=1e-4):
    """Positively-oriented keyhole around [0, R] with exact corner closure."""
    th_out = math.asin(eps / R)
    th_in = math.asin(eps / delta0)
    x_out = math.sqrt(R * R - eps * eps)
    x_in = math.sqrt(delta0 * delta0 - eps * eps)
    pieces = [
        ("outer_ccw", lambda t: R * np.exp(1j * (th_out + t * (2.0 * math.pi - 2.0 * th_out))), 20),
        ("bot_ray", lambda t: math.exp(math.log(x_out) * (1.0 - t) + math.log(x_in) * t) - 1j * eps, 28),
        ("inner_cw", lambda t: delta0 * np.exp(1j * ((2.0 * math.pi - th_in) - t * (2.0 * math.pi - 2.0 * th_in))), 16),
        ("top_ray", lambda t: math.exp(math.log(x_in) * (1.0 - t) + math.log(x_out) * t) + 1j * eps, 28),
    ]
    total_darg = 0.0
    all_conv = True
    max_step = 0.0
    total_segs = 0
    piece_w = {}
    for name, pfn, n_init in pieces:
        ts = np.linspace(0.0, 1.0, n_init + 1)
        zs = np.array([pfn(float(t)) for t in ts], dtype=np.complex128)
        fs = fn_vec(zs)
        pw = 0.0
        for i in range(n_init):
            w_i, ok_i, ms_i, ns_i = adaptive_winding_segment(
                lambda zs_1: fn_vec(np.array([zs_1], dtype=np.complex128))[0],
                pfn,
                float(ts[i]),
                float(ts[i + 1]),
                complex(fs[i]),
                complex(fs[i + 1]),
            )
            pw += w_i
            all_conv = all_conv and ok_i
            max_step = max(max_step, ms_i)
            total_segs += ns_i
        piece_w[name] = float(pw / (2.0 * math.pi))
        total_darg += pw
    return {
        "R": float(R),
        "delta0": float(delta0),
        "eps": float(eps),
        "winding": float(total_darg / (2.0 * math.pi)),
        "converged_heuristic": bool(all_conv),
        "segments": int(total_segs),
        "max_darg": float(max_step),
        "piece_windings": piece_w,
    }


def make_composite_gl(a, b, n_panels, n_pts):
    edges = np.linspace(a, b, n_panels + 1)
    tr, wr = leggauss(n_pts)
    pts = np.concatenate([0.5 * (e1 - e0) * tr + 0.5 * (e1 + e0) for e0, e1 in zip(edges[:-1], edges[1:])])
    wts = np.concatenate([0.5 * (e1 - e0) * wr for e0, e1 in zip(edges[:-1], edges[1:])])
    return pts, wts


# ==============================================================================
# Section A: Exact 4D Smooth-Kernel No-Go (M_1 = 0) & tau^2-Gaussian Check
# ==============================================================================
def run_section_a_smooth_4d_nogo(checks):
    print("\n=== Section A: Exact 4D Smooth-Kernel Spectral-Positivity No-Go (M_1 = 0) & tau^2 Check ===")
    # Minimal 4D proper-time Gaussian kernel: f_4(tau) = sum_{n=0}^3 c_n (w^n / n!) exp(-w), w = tau^2/2.
    # Exact solution of M1=M3=M5=0, (pi/4) L5 = -1, a = -2 pi L3:
    #   a = -1, c = (3/pi) * [1, -3, 3, -1].
    c_exact = (3.0 / math.pi) * np.array([1.0, -3.0, 3.0, -1.0], dtype=np.float64)
    a_exact = -1.0

    # Verify all 5 IR moment conditions numerically against analytic formulas
    ns = np.arange(4, dtype=np.float64)
    M1 = float(np.sum(c_exact))
    M3 = float(2.0 * np.sum((ns + 1.0) * c_exact))
    M5 = float(4.0 * np.sum((ns + 2.0) * (ns + 1.0) * c_exact))
    L3 = float(np.sum(c_exact * (ns + 1.0) * digamma(ns + 2.0)))
    L5 = float(2.0 * np.sum(c_exact * (ns + 2.0) * (ns + 1.0) * digamma(ns + 3.0)))
    const_err = float(a_exact + 2.0 * math.pi * L3)
    q2_coeff = float((math.pi / 4.0) * L5)
    mom_err = max(abs(M1), abs(M3), abs(M5), abs(const_err), abs(q2_coeff + 1.0))

    tau_c, wt_c = make_composite_gl(0.0, 12.0, 16, 32)
    tau_f, wt_f = make_composite_gl(0.0, 12.0, 32, 32)

    def make_tau2_eval(t_q, w_q):
        w_v = 0.5 * (t_q**2)
        ew = np.exp(-w_v)
        f_q = sum(cn * (w_v**n / gamma(n + 1.0)) * ew for n, cn in enumerate(c_exact))
        wf_q = w_q * (t_q**2) * f_q

        def fn(z_arr):
            z = np.asarray(z_arr, dtype=np.complex128)
            q = np.sqrt(-z)
            out = np.empty_like(z)
            for i in range(0, len(z), 128):
                qi = q[i : i + 128]
                out[i : i + 128] = a_exact + (4.0 * math.pi / qi) * (kv(1, qi[:, None] * t_q[None, :]) @ wf_q)
            return out

        return fn, wf_q

    g4_c, _ = make_tau2_eval(tau_c, wt_c)
    g4_f, wf_f = make_tau2_eval(tau_f, wt_f)

    z_conv = np.concatenate([np.geomspace(1e-2, 100.0, 80) + 1j * 1e-6, np.array([-10.0, 5.0 + 3.0j])])
    qconv = float(np.max(np.abs(g4_c(z_conv) - g4_f(z_conv))))
    ir_ratio = float(g4_f(np.array([-1e-4]))[0].real / (-1e-4))

    kh_120 = keyhole_winding(g4_c, R=120.0, delta0=0.04, eps=1e-4)
    kh_400 = keyhole_winding(g4_c, R=400.0, delta0=0.04, eps=1e-4)

    # Exact closed-form cut check: Im g4(x + i0^+) = (pi/8) x^2 (6 - x) exp(-x/2)
    xs = np.geomspace(1e-2, 40.0, 400)
    ks = np.sqrt(xs)
    im_hankel = -(2.0 * math.pi**2 / ks) * (j1(ks[:, None] * tau_f[None, :]) @ wf_f)
    im_closed = (math.pi / 8.0) * (xs**2) * (6.0 - xs) * np.exp(-0.5 * xs)
    im_closed_err = float(np.max(np.abs(im_hankel - im_closed)))

    # Verify M1=0 universal integral sum rule int_0^inf Im g4(x+i0^+) dx == -4 pi^2 M1 == 0
    # AND nonzero I5 = (1/4pi^2) int k^5 Im g4 dk == +nabla^2 f_4(0) == -48 / pi
    kq, wk = make_composite_gl(0.0, 14.0, 28, 32)
    im_k = -(2.0 * math.pi**2 / kq) * (j1(kq[:, None] * tau_f[None, :]) @ wf_f)
    I_dx = float(2.0 * np.sum(wk * kq * im_k))
    I5 = float(np.sum(wk * (kq**5) * im_k) / (4.0 * math.pi**2))
    I5_exact = -48.0 / math.pi  # f_4(tau) = (3/pi)(1 - 3w + 3w^2/2 - w^3/6)e^{-w} = (3/pi)(1 - 4w + ...) -> nabla^2 f_4(0) = 8*(-12/pi)/2 = -48/pi!
    # Check: f_4(tau) = (3/pi)(1 - 2 tau^2 + O(tau^4)); in 4D, nabla^2(r^2) = 8 -> nabla^2 f_4(0) = (3/pi)*(-2)*8 = -48/pi!
    I5_err = abs(I5 - I5_exact)

    record_check(
        checks,
        "A1_4D_tau2_gaussian_heuristic_keyhole_zero_and_ghost_cut",
        (
            mom_err < 1e-13
            and qconv < 1e-11
            and abs(ir_ratio - 1.0) < 2e-3
            and kh_120["converged_heuristic"]
            and kh_400["converged_heuristic"]
            and abs(kh_120["winding"]) < 1e-10
            and abs(kh_400["winding"]) < 1e-10
            and im_closed_err < 1e-11
            and abs(I_dx) < 1e-11
            and I5_err < 1e-10
        ),
        (
            f"tau^2-Gaussian (a=-1): moments err={mom_err:.2e}; heuristic keyhole(R=120,400)="
            f"({kh_120['winding']:+.2e}, {kh_400['winding']:+.2e}); escapes I5=0 (I5={I5:.6f} vs -48/pi={I5_exact:.6f}); "
            f"M1=0 gives int Im g4 dx={I_dx:+.2e}; Gaussian transform exact cut (pi/8)x^2(6-x)e^(-x/2) "
            f"(err={im_closed_err:.2e}, negative for x>6)"
        ),
        metric={"winding_400": kh_400["winding"], "I_dx": I_dx, "I5": I5, "im_closed_err": im_closed_err},
    )

    # Verify exact 4D null-cone Huygens identity:
    # f_null(tau) = -(1/(4pi)) (tau^4 - 12 tau^2 + 24) exp(-tau^2/2) has M1 = -2/pi != 0, M3=M5=0,
    # strictly positive cut +(pi/2) x^2 e^{-x/2}, and g_4^{int}(z) = g_2(z) + 2 + 8/z!
    f_null = -(1.0 / (4.0 * math.pi)) * (tau_f**4 - 12.0 * tau_f**2 + 24.0) * np.exp(-0.5 * tau_f**2)
    M1_null = float(np.sum(wt_f * tau_f * f_null))
    wf_null = wt_f * (tau_f**2) * f_null

    def g4_null_int(z_arr):
        z = np.asarray(z_arr, dtype=np.complex128)
        q = np.sqrt(-z)
        return (4.0 * math.pi / q) * (kv(1, q[:, None] * tau_f[None, :]) @ wf_null)

    def g2_closed(z_arr):
        z = np.asarray(z_arr, dtype=np.complex128)
        y = -0.5 * z
        return z + 0.5 * (z * z) * np.exp(y) * exp1(y)

    z_id = np.array([-0.02, -0.5, -3.0, 1.5 + 1e-6j, 8.0 + 1e-6j, 4.0 + 2.0j], dtype=np.complex128)
    id_diff = float(np.max(np.abs(g4_null_int(z_id) - (g2_closed(z_id) + 2.0 + 8.0 / z_id))))

    record_check(
        checks,
        "A2_4D_cancelling_IR_pole_while_preserving_positive_cut",
        (abs(M1_null + 2.0 / math.pi) < 1e-12) and (id_diff < 1e-11),
        (
            f"Smooth positive-cut kernel M1={M1_null:.8f} (-2/pi={-2.0/math.pi:.8f}); "
            f"max|g4_int(z) - (g2(z) + 2 + 8/z)|={id_diff:.2e} -> singular null-cone Huygens term "
            f"(4/pi) delta(tau^2) cancels the +8/z IR pole while preserving the positive cut"
        ),
        metric={"M1_null": M1_null, "identity_diff": id_diff},
    )

    return {
        "tau2_gaussian_4D": {
            "a": a_exact,
            "c": [float(x) for x in c_exact],
            "moment_max_err": mom_err,
            "quad_convergence_max_diff": qconv,
            "ir_ratio_z_minus_1e_neg4": ir_ratio,
            "keyhole_R120": kh_120,
            "keyhole_R400": kh_400,
            "im_g4_closed_form_max_err": im_closed_err,
            "integral_Im_g4_dx": I_dx,
            "sum_rule_I5": I5,
            "sum_rule_I5_exact": I5_exact,
            "sign_flip_exact_x": 6.0,
        },
        "null_cone_huygens_identity": {
            "M1_positive_cut_kernel": M1_null,
            "expected_M1": -2.0 / math.pi,
            "max_diff_g4int_vs_g2_plus_2_plus_8_over_z": id_diff,
        },
    }


# ==============================================================================
# Section B: 1+1D Propagator-First Path Sum (Johnston 2009) & SJ Vacuum
# ==============================================================================
def build_sj_vacuum(K_R):
    """Build Sorkin-Johnston Wightman matrix W_SJ = Pos(i * (K_R - K_R^T)) using full positive part (evals > 0)."""
    Delta = K_R - K_R.T
    iDelta = 1j * Delta
    evals, evecs = np.linalg.eigh(iDelta)
    pos = evals > 0.0
    W_SJ = (evecs[:, pos] * evals[pos]) @ evecs[:, pos].conj().T
    w_eigs = np.linalg.eigvalsh(0.5 * (W_SJ + W_SJ.conj().T))
    herm_err = float(np.max(np.abs(W_SJ - W_SJ.conj().T)))
    ccr_err = float(np.max(np.abs((W_SJ - W_SJ.T) - iDelta)))
    pair_err = float(np.max(np.abs(evals + evals[::-1])))
    return W_SJ, {
        "dim": int(K_R.shape[0]),
        "n_pos_modes": int(np.sum(pos)),
        "min_eig_W": float(w_eigs.min()),
        "max_eig_W": float(w_eigs.max()),
        "herm_err": herm_err,
        "ccr_err": ccr_err,
        "pm_lambda_pair_err": pair_err,
    }


def run_section_b_2d_johnston_sj(checks):
    print("\n=== Section B: 1+1D Propagator-First Path Sum (Johnston 2009) & SJ Vacuum ===")
    rng = np.random.default_rng(20261208)
    rho = 80.0
    L_d = 2.0
    m = 2.0

    # 1. Single realization: verify exact nilpotent path-sum series, bitwise boost invariance, and SJ axioms
    N = int(rng.poisson(rho * L_d * L_d))
    u = rng.uniform(-L_d, 0.0, size=N)
    v = rng.uniform(-L_d, 0.0, size=N)
    t = (u + v) / math.sqrt(2.0)
    order = np.argsort(t)
    u, v = u[order], v[order]

    C = ((u[:, None] > u[None, :]) & (v[:, None] > v[None, :])).astype(np.float64)
    alpha = m * m / (2.0 * rho)
    K_R = 0.5 * C @ np.linalg.inv(np.eye(N) + alpha * C)

    # Cross-check against explicit nilpotent path-sum series 0.5 * sum_{k=0}^{k_max} (-alpha)^k C^{k+1}
    K_ser = np.zeros_like(K_R)
    C_pow = C.copy()
    k_nil = 0
    for k in range(N):
        term = 0.5 * ((-alpha) ** k) * C_pow
        K_ser += term
        if np.max(np.abs(C_pow)) == 0.0:
            k_nil = k
            break
        C_pow = C_pow @ C
    series_err = float(np.max(np.abs(K_R - K_ser)))

    # Bitwise Lorentz-boost invariance (exact rational boost beta = 0.6 -> u' = 2 u, v' = v / 2)
    u_b = 2.0 * u
    v_b = 0.5 * v
    C_b = ((u_b[:, None] > u_b[None, :]) & (v_b[:, None] > v_b[None, :])).astype(np.float64)
    boost_C_diff = float(np.max(np.abs(C - C_b)))

    W_SJ, sj_stats = build_sj_vacuum(K_R)
    record_check(
        checks,
        "B1_2D_path_sum_boost_invariance_and_SJ_axioms",
        (
            series_err < 1e-13
            and boost_C_diff == 0.0
            and sj_stats["min_eig_W"] > -1e-12
            and sj_stats["herm_err"] < 1e-13
            and sj_stats["ccr_err"] < 1e-12
            and sj_stats["pm_lambda_pair_err"] < 1e-12
        ),
        (
            f"N={N}, nilpotent chain depth={k_nil}; exact series diff={series_err:.2e}; "
            f"beta=0.6 combinatorial C diff={boost_C_diff:.1e}; "
            f"SJ W>=0 (min_eig={sj_stats['min_eig_W']:+.2e}, CCR err={sj_stats['ccr_err']:.2e}, "
            f"+-lam pair err={sj_stats['pm_lambda_pair_err']:.2e})"
        ),
        metric={"series_err": series_err, "min_eig_W": sj_stats["min_eig_W"], "ccr_err": sj_stats["ccr_err"]},
    )

    # 2. 20-realization ensemble check of K_R against exact continuum (1/2) J_0(m tau) across proper-time bins
    bins = [(0.1, 0.4), (0.4, 0.8), (0.8, 1.2), (1.2, 1.6)]
    bin_kr = [[] for _ in bins]
    bin_ex = [[] for _ in bins]
    for _ in range(20):
        Ni = int(rng.poisson(rho * L_d * L_d))
        ui = rng.uniform(-L_d, 0.0, size=Ni)
        vi = rng.uniform(-L_d, 0.0, size=Ni)
        oi = np.argsort(ui + vi)
        ui, vi = ui[oi], vi[oi]
        Ci = ((ui[:, None] > ui[None, :]) & (vi[:, None] > vi[None, :])).astype(np.float64)
        KRi = 0.5 * Ci @ np.linalg.inv(np.eye(Ni) + alpha * Ci)
        mask = Ci > 0.5
        tau_i = np.sqrt(np.maximum(0.0, 2.0 * (ui[:, None] - ui[None, :]) * (vi[:, None] - vi[None, :])))
        G_ex = 0.5 * j0(m * tau_i)
        for bi, (t0, t1) in enumerate(bins):
            mb = mask & (tau_i >= t0) & (tau_i < t1)
            if np.any(mb):
                bin_kr[bi].append(float(np.mean(KRi[mb])))
                bin_ex[bi].append(float(np.mean(G_ex[mb])))

    bin_summary = []
    max_bin_err = 0.0
    for bi, (t0, t1) in enumerate(bins):
        mk = float(np.mean(bin_kr[bi]))
        se = float(np.std(bin_kr[bi], ddof=1) / math.sqrt(len(bin_kr[bi])))
        me = float(np.mean(bin_ex[bi]))
        err = abs(mk - me)
        max_bin_err = max(max_bin_err, err)
        bin_summary.append({"tau_bin": [t0, t1], "mean_KR": mk, "se_KR": se, "mean_exact_0p5_J0": me, "abs_diff": err})

    record_check(
        checks,
        "B2_2D_ensemble_path_sum_matches_continuum_J0",
        max_bin_err < 0.015,
        (
            f"20-realization binned K_R vs (1/2)J_0(2*tau) across [0.1, 1.6]: "
            f"max|mean_KR - exact|={max_bin_err:.4f}; "
            f"bin0={bin_summary[0]['mean_KR']:+.4f} vs {bin_summary[0]['mean_exact_0p5_J0']:+.4f}, "
            f"bin3={bin_summary[3]['mean_KR']:+.4f} vs {bin_summary[3]['mean_exact_0p5_J0']:+.4f}"
        ),
        metric={"max_bin_err": max_bin_err},
    )
    return {
        "rho": rho,
        "L": L_d,
        "m": m,
        "single_realization_N": N,
        "nilpotent_depth": k_nil,
        "series_vs_inv_max_err": series_err,
        "boost_beta_0p6_C_diff": boost_C_diff,
        "sj_vacuum": sj_stats,
        "ensemble_20_bins": bin_summary,
    }


# ==============================================================================
# Section C: 3+1D Propagator-First Link Sum (Johnston 2009) & 4D SJ Vacuum
# ==============================================================================
def sprinkle_4d_diamond(rho4, T4, rng):
    """Uniform Poisson sprinkling inside 4D causal diamond |t| + r <= T4/2 (V4 = (pi/24) T4^4)."""
    V4 = (math.pi / 24.0) * (T4**4)
    N_target = int(rng.poisson(rho4 * V4))
    if N_target == 0:
        return np.zeros((0, 4), dtype=np.float64)
    chunks = []
    got = 0
    while got < N_target:
        batch = max(2048, (N_target - got) * 12)
        cand = rng.uniform(-0.5 * T4, 0.5 * T4, size=(batch, 4))
        ok = (np.abs(cand[:, 0]) + np.linalg.norm(cand[:, 1:], axis=1)) <= 0.5 * T4
        good = cand[ok]
        chunks.append(good)
        got += len(good)
    X = np.vstack(chunks)[:N_target]
    return X[np.argsort(X[:, 0])]


def build_4d_causal_and_links(X):
    """Exact 4D causal matrix C and nearest-neighbor link matrix L = (C == 1) & ((C @ C) == 0)."""
    dt = X[:, 0:1] - X[None, :, 0]
    dr2 = np.sum((X[:, None, 1:] - X[None, :, 1:]) ** 2, axis=2)
    C = ((dt > 0.0) & ((dt * dt) > dr2)).astype(np.int32)
    L = ((C == 1) & ((C @ C) == 0)).astype(np.float64)
    return C, L


def exact_4d_link_slab_expectation(rho4, T_half=1.0):
    """Exact continuum average of (K_0 * 1)(x_top) / rho over t in [0, T_half] at apex (+T_half, 0, 0, 0)."""
    c4 = math.pi / 24.0
    a4 = math.sqrt(rho4) / (2.0 * math.pi * math.sqrt(6.0))
    tr, wr = leggauss(64)
    u = 0.5 * (tr + 1.0)
    wu = 0.5 * wr
    s = T_half * u
    ws = T_half * wu
    I_s = np.array(
        [
            a4 * 4.0 * math.pi * (sv**3) * np.sum(wu * (u**2) * np.exp(-rho4 * c4 * (sv**4) * (1.0 - u**2) ** 2))
            for sv in s
        ]
    )
    return float(np.sum(ws * I_s))


def run_section_c_4d_johnston_sj(checks):
    print("\n=== Section C: 3+1D Propagator-First Link Sum (Johnston 2009) & 4D SJ Vacuum ===")
    rng = np.random.default_rng(20261209)

    # 1. Cross-check L = (C==1) & (C@C==0) against brute-force interval emptiness on N~120 4D diamond
    X_chk = sprinkle_4d_diamond(60.0, 2.0, rng)
    C_chk, L_chk = build_4d_causal_and_links(X_chk)
    N_chk = len(X_chk)
    L_bf = np.zeros_like(L_chk)
    for i in range(N_chk):
        for j in range(i):
            if C_chk[i, j] == 1:
                has_mid = False
                for k in range(j + 1, i):
                    if C_chk[i, k] == 1 and C_chk[k, j] == 1:
                        has_mid = True
                        break
                if not has_mid:
                    L_bf[i, j] = 1.0
    link_bf_diff = float(np.max(np.abs(L_chk - L_bf)))

    # 2. 4D SJ Vacuum (m=0 and m=2.0) + exact 3+1D Lorentz-boost invariance (beta = 0.6 along x)
    rho4_sj = 350.0
    T4 = 2.0
    X4 = sprinkle_4d_diamond(rho4_sj, T4, rng)
    C4, L4 = build_4d_causal_and_links(X4)
    N4 = len(X4)

    # Active 3+1D Lorentz boost along x with beta = 0.6 (gamma = 1.25): check bitwise invariance of C4 and L4!
    beta_b = 0.6
    gamma_b = 1.25
    X4_b = X4.copy()
    X4_b[:, 0] = gamma_b * (X4[:, 0] - beta_b * X4[:, 1])
    X4_b[:, 1] = gamma_b * (X4[:, 1] - beta_b * X4[:, 0])
    # Evaluate causal matrix using exact boosted coordinates (keeping same element indices!)
    dt_b = X4_b[:, 0:1] - X4_b[None, :, 0]
    dr2_b = np.sum((X4_b[:, None, 1:] - X4_b[None, :, 1:]) ** 2, axis=2)
    C4_b = ((dt_b > 0.0) & ((dt_b * dt_b) > dr2_b)).astype(np.int32)
    L4_b = ((C4_b == 1) & ((C4_b @ C4_b) == 0)).astype(np.float64)
    boost_4d_diff = float(max(np.max(np.abs(C4 - C4_b)), np.max(np.abs(L4 - L4_b))))

    a4_sj = math.sqrt(rho4_sj) / (2.0 * math.pi * math.sqrt(6.0))
    K0_4 = a4_sj * L4
    m4_sj = 2.0
    KR_4 = K0_4 @ np.linalg.inv(np.eye(N4) + (m4_sj**2 / rho4_sj) * K0_4)
    _, sj4_m0 = build_sj_vacuum(K0_4)
    _, sj4_m2 = build_sj_vacuum(KR_4)

    record_check(
        checks,
        "C1_4D_link_matrix_boost_invariance_and_SJ_positivity",
        (
            link_bf_diff == 0.0
            and boost_4d_diff == 0.0
            and sj4_m0["min_eig_W"] > -1e-11
            and sj4_m0["ccr_err"] < 1e-11
            and sj4_m2["min_eig_W"] > -1e-11
            and sj4_m2["ccr_err"] < 1e-11
        ),
        (
            f"Link brute-force diff={link_bf_diff:.0f}; 3+1D boost(beta=0.6) C,L diff={boost_4d_diff:.1e}; "
            f"4D diamond N={N4}, links={int(L4.sum())}: "
            f"SJ(m=0) min_eig={sj4_m0['min_eig_W']:+.2e}, CCR={sj4_m0['ccr_err']:.2e}; "
            f"SJ(m=2) min_eig={sj4_m2['min_eig_W']:+.2e}, CCR={sj4_m2['ccr_err']:.2e}"
        ),
        metric={"N4": N4, "sj4_m0_min_eig": sj4_m0["min_eig_W"], "sj4_m2_min_eig": sj4_m2["min_eig_W"]},
    )

    # 3. Finite-range massless 4D link response (K0 J)/rho at apex (+1,0,0,0) across rho=[100,200,400,800]
    # Source J(y) = 1 on upper half of diamond t in [0, 1] (past cone completely contained in diamond!).
    rhos_4d = [100.0, 200.0, 400.0, 800.0]
    apex_rows = []
    for r4 in rhos_4d:
        a4_r = math.sqrt(r4) / (2.0 * math.pi * math.sqrt(6.0))
        exact_finite_rho = exact_4d_link_slab_expectation(r4, T_half=1.0)
        n_tr = 50
        vals = np.empty(n_tr, dtype=np.float64)
        for tr_i in range(n_tr):
            # Sample ONLY upper half of diamond t in [0, 1], r <= 1 - t (exact volume V_upper = int_0^1 (4*pi/3)*(1-t)^3 dt = pi/3,
            # exactly half of the full T=2 diamond volume V4 = (pi/24)*2^4 = 2*pi/3!).
            # Points at t < 0 have J = 0 and cannot block links between t >= 0 and apex (+1,0,0,0),
            # because any intermediate z with y < z < apex has t_z > t_y >= 0.
            V_up = math.pi / 3.0
            N_u = int(rng.poisson(r4 * V_up))
            if N_u == 0:
                vals[tr_i] = 0.0
                continue
            chunks = []
            got = 0
            while got < N_u:
                batch = max(1024, (N_u - got) * 16)
                t_c = rng.uniform(0.0, 1.0, size=batch)
                xyz_c = rng.uniform(-1.0, 1.0, size=(batch, 3))
                ok = np.linalg.norm(xyz_c, axis=1) <= (1.0 - t_c)
                chunks.append(np.column_stack([t_c[ok], xyz_c[ok]]))
                got += int(np.sum(ok))
            Xu = np.vstack(chunks)[:N_u]
            # Every point y in Xu precedes apex (+1, 0, 0, 0); y is linked to apex iff NO z in Xu has y < z!
            dt_u = Xu[:, 0:1] - Xu[None, :, 0]
            dr2_u = np.sum((Xu[:, None, 1:] - Xu[None, :, 1:]) ** 2, axis=2)
            # has_future[j] = exists i with Xu[j] < Xu[i]
            C_u = (dt_u > 0.0) & ((dt_u * dt_u) > dr2_u)
            n_links_to_apex = int(np.sum(~np.any(C_u, axis=0)))
            vals[tr_i] = (a4_r / r4) * n_links_to_apex
        mean_v = float(np.mean(vals))
        std_v = float(np.std(vals, ddof=1))
        se_v = std_v / math.sqrt(n_tr)
        z_sc = abs(mean_v - exact_finite_rho) / se_v
        apex_rows.append(
            {
                "rho": r4,
                "n_trials": n_tr,
                "mean_response": mean_v,
                "std_response": std_v,
                "se_response": se_v,
                "exact_finite_rho_expectation": exact_finite_rho,
                "continuum_limit_exact": 0.5,
                "z_score_vs_finite_rho": z_sc,
            }
        )

    stds_4d = [row["std_response"] for row in apex_rows]
    max_z_4d = max(row["z_score_vs_finite_rho"] for row in apex_rows)
    std_slope_4d = float(np.polyfit(np.log(rhos_4d), np.log(stds_4d), 1)[0])
    record_check(
        checks,
        "C2_4D_massless_link_response_finite_range_behavior",
        (max_z_4d < 3.0) and (std_slope_4d < 0.0) and (max(stds_4d) < 0.12) and (apex_rows[-1]["exact_finite_rho_expectation"] > apex_rows[0]["exact_finite_rho_expectation"]),
        (
            f"4D apex m=0 link response across rho={rhos_4d}: "
            f"means={[round(r['mean_response'], 4) for r in apex_rows]} vs exact finite-rho "
            f"{[round(r['exact_finite_rho_expectation'], 4) for r in apex_rows]} (continuum=0.5000, max z={max_z_4d:.2f}); "
            f"finite-range empirical stds={[round(s, 4) for s in stds_4d]} (4-pt log-slope={std_slope_4d:+.3f}; "
            f"bounded with negative fitted slope over tested range, does not prove asymptotic limit)"
        ),
        metric={"stds_4d": stds_4d, "std_slope_4d": std_slope_4d, "max_z_4d": max_z_4d},
    )

    return {
        "link_bruteforce_diff": link_bf_diff,
        "boost_beta_0p6_CL_diff": boost_4d_diff,
        "sj_diamond_N": N4,
        "sj_diamond_links": int(L4.sum()),
        "sj_vacuum_m0": sj4_m0,
        "sj_vacuum_m2": sj4_m2,
        "massless_apex_scaling": apex_rows,
    }


# ==============================================================================
# Section D: Exact 4D Massive Johnston Link-Propagator Runaway Instability
# ==============================================================================
def run_section_d_4d_massive_runaway(checks):
    print("\n=== Section D: Exact 4D Massive Johnston Link-Propagator Runaway Instability ===")
    # Work in dimensionless rho = 1 units (z in units of rho^{1/2}, m^2 in units of rho^{1/2}).
    c4 = math.pi / 24.0
    a4 = 1.0 / (2.0 * math.pi * math.sqrt(6.0))
    tau_c, wt_c = make_composite_gl(0.0, 10.5, 16, 32)
    tau_f, wt_f = make_composite_gl(0.0, 10.5, 32, 32)
    wf_c = wt_c * (tau_c**2) * a4 * np.exp(-c4 * (tau_c**4))
    wf_f = wt_f * (tau_f**2) * a4 * np.exp(-c4 * (tau_f**4))

    def make_K0_eval(t_q, wf_q):
        def fn(z_arr):
            z = np.asarray(z_arr, dtype=np.complex128)
            q = np.sqrt(-z)
            out = np.empty_like(z)
            for i in range(0, len(z), 128):
                qi = q[i : i + 128]
                out[i : i + 128] = (4.0 * math.pi / qi) * (kv(1, qi[:, None] * t_q[None, :]) @ wf_q)
            return out

        return fn

    K0_c = make_K0_eval(tau_c, wf_c)
    K0_f = make_K0_eval(tau_f, wf_f)

    # 1. Verify exact IR normalization z * K0(z) -> -1 AND small-x Im K0(0^+) = -sqrt(6)/2 < 0
    ir_zK0 = float(((-1e-4) * K0_f(np.array([-1e-4]))[0]).real)
    # Exact Hankel small-k limit for f(tau) = a4 e^{-c4 tau^4}: Im K0(k^2+i0^+) -> -pi^2 M_3 = -sqrt(6)/2 (M_3 = int tau^3 f dtau)
    k_small = 1e-4
    im_k0_small = float(-(2.0 * math.pi**2 / k_small) * np.dot(j1(k_small * tau_f), wf_f))
    im_k0_exact = -math.sqrt(6.0) / 2.0
    im_k0_err = abs(im_k0_small - im_k0_exact)

    # 2. Locate exact complex UHP runaway poles of D(z) = 1 + m^2 K0(z) on coarse & fine quadrature
    def solve_pole(K0_fn, m2):
        def D_fn(z_s):
            return 1.0 + m2 * complex(K0_fn(np.array([z_s], dtype=np.complex128))[0])

        z0 = m2 + (0.01 * m2 + 1e-4) * 1j
        z1 = 1.05 * m2 + (0.02 * m2 + 2e-4) * 1j
        f0, f1 = D_fn(z0), D_fn(z1)
        for _ in range(35):
            if abs(f1 - f0) < 1e-18:
                break
            z2 = z1 - f1 * (z1 - z0) / (f1 - f0)
            z0, f0 = z1, f1
            z1, f1 = z2, D_fn(z2)
            if abs(f1) < 1e-14:
                break
        w = complex(np.sqrt(z1))
        if w.imag < 0.0:
            w = -w
        return z1, w, abs(f1)

    m2_list = [0.01, 0.10, 0.50, 1.00]
    poles = []
    for m2 in m2_list:
        zf, wf_p, res_f = solve_pole(K0_f, m2)
        zc, _, _ = solve_pole(K0_c, m2)
        dz_cf = abs(zf - zc)
        lead_im_w = (math.sqrt(6.0) / 4.0) * (m2**1.5)
        # Include exact subleading logarithmic term: Im w = (sqrt(6)/4) m^3 - (9/(8 pi)) m^5 ln(m^2) + O(m^5)
        two_term_im_w = lead_im_w - (9.0 / (8.0 * math.pi)) * (m2**2.5) * math.log(m2)
        poles.append(
            {
                "m2": m2,
                "z_star_real": float(zf.real),
                "z_star_imag": float(zf.imag),
                "quad_residual": float(res_f),
                "coarse_vs_fine_dz": float(dz_cf),
                "omega_k0_real": float(abs(wf_p.real)),
                "omega_k0_imag": float(wf_p.imag),
                "leading_im_omega_sqrt6_over_4_m3": float(lead_im_w),
                "two_term_with_m5_log_m2": float(two_term_im_w),
            }
        )

    # Keyhole winding of D(z) = 1 + m^2 K0(z) at m^2 = 0.5 (R=120, delta0=0.02, eps=1e-4)
    kh_m05 = keyhole_winding(lambda z_a: 1.0 + 0.5 * K0_c(z_a), R=120.0, delta0=0.02, eps=1e-4)
    rel_err_lead_001 = abs(poles[0]["omega_k0_imag"] - poles[0]["leading_im_omega_sqrt6_over_4_m3"]) / poles[0]["leading_im_omega_sqrt6_over_4_m3"]
    rel_err_2term_001 = abs(poles[0]["omega_k0_imag"] - poles[0]["two_term_with_m5_log_m2"]) / poles[0]["two_term_with_m5_log_m2"]
    max_dz_cf = max(p["coarse_vs_fine_dz"] for p in poles)
    max_pole_res = max(p["quad_residual"] for p in poles)

    record_check(
        checks,
        "D1_4D_massive_johnston_UHP_runaway_poles",
        (
            abs(ir_zK0 + 1.0) < 1e-3
            and im_k0_err < 1e-6
            and kh_m05["converged_heuristic"]
            and abs(kh_m05["winding"] - 2.0) < 1e-8
            and max_pole_res < 1e-13
            and max_dz_cf < 1e-10
            and rel_err_lead_001 < 0.03
            and rel_err_2term_001 < 0.006
            and all(p["omega_k0_imag"] > 0.0 for p in poles)
        ),
        (
            f"IR z*K0(-1e-4)={ir_zK0:.6f}; Im K0(0^+)={im_k0_small:.6f} (-sqrt(6)/2={im_k0_exact:.6f}); "
            f"heuristic keyhole winding(m^2=0.5)={kh_m05['winding']:+.6f}; "
            f"m^2=0.01 Im(w)={poles[0]['omega_k0_imag']:.4e} vs 2-term (sqrt(6)/4 m^3 - 9/(8pi) m^5 ln m^2)="
            f"{poles[0]['two_term_with_m5_log_m2']:.4e} (rel_err={rel_err_2term_001:.4f}); "
            f"m^2=1.0 w=+-{poles[-1]['omega_k0_real']:.6f}+{poles[-1]['omega_k0_imag']:.6f}i (max |dz*|={max_dz_cf:.2e})"
        ),
        metric={"im_k0_small": im_k0_small, "winding_m05": kh_m05["winding"], "m2_1_im_w": poles[-1]["omega_k0_imag"]},
    )

    # 3. Independent time-domain Volterra impulse response G_R(t, k=0) on t in [0, 20]:
    #    Use exact boundary-layer change of variable y = t^2 - r^2 so I_link(t) = 2 pi a4 int_0^{t^2} sqrt(t^2 - y) e^{-c4 y^2} dy
    #    (strictly < t for all t > 0; check radial nodes 48->96 AND time steps 400->800 on t in [0, 20]).
    def eval_I_link_exact(sg, n_rad):
        tr_r, wr_r = leggauss(n_rad)
        u_r = 0.5 * (tr_r + 1.0)
        w_r = 0.5 * wr_r
        y_cut = 26.0  # exp(-c4 * 26^2) < 1e-38
        out = np.zeros_like(sg)
        for idx, sv in enumerate(sg):
            if sv == 0.0:
                out[idx] = 0.0
            elif sv * sv <= y_cut:
                # Smooth substitution y = sv^2 * (1 - s^2), s in [0, 1] -> no sqrt singularity!
                out[idx] = 4.0 * math.pi * a4 * (sv**3) * float(np.sum(w_r * (u_r**2) * np.exp(-c4 * (sv**4) * (1.0 - u_r**2) ** 2)))
            else:
                # Smooth integral over y in [0, y_cut]: sqrt(sv^2 - y) > 0 strictly!
                ys = y_cut * u_r
                wy = y_cut * w_r
                out[idx] = 2.0 * math.pi * a4 * float(np.sum(wy * np.sqrt(sv * sv - ys) * np.exp(-c4 * ys * ys)))
        return out

    def run_volterra_4d(m2, Ns, n_rad=64, Tmax=20.0):
        # 2nd-order trapezoidal rule on exact nodes t_i = i * ds (i = 0..Ns); I_g(0) = 0 so diagonal term vanishes!
        ds = Tmax / Ns
        sg = np.arange(Ns + 1, dtype=np.float64) * ds
        I_g = eval_I_link_exact(sg, n_rad=n_rad)
        g_imp = np.zeros(Ns + 1, dtype=np.float64)
        for i in range(1, Ns + 1):
            conv = float(np.dot(I_g[1 : i + 1][::-1], g_imp[:i])) * ds
            g_imp[i] = I_g[i] - m2 * conv
        return sg, g_imp, I_g

    def run_volterra_2d(m2, Ns, Tmax=20.0):
        # Exact 1+1D Johnston massless kernel at k=0: I_2D(s) = int_{-s}^s (1/2) dx = s -> G_R(s) = sin(m s) / m!
        ds = Tmax / Ns
        sg = np.arange(Ns + 1, dtype=np.float64) * ds
        I_2 = sg.copy()
        g_imp = np.zeros(Ns + 1, dtype=np.float64)
        for i in range(1, Ns + 1):
            conv = float(np.dot(I_2[1 : i + 1][::-1], g_imp[:i])) * ds
            g_imp[i] = I_2[i] - m2 * conv
        return sg, g_imp

    sg4_400, g4_m1_400, _ = run_volterra_4d(1.0, 400, n_rad=96)
    sg4_800_r48, g4_m1_800_r48, Ig_r48 = run_volterra_4d(1.0, 800, n_rad=48)
    sg4_800, g4_m1_800, Ig_r96 = run_volterra_4d(1.0, 800, n_rad=96)
    radial_Ig_diff = float(np.max(np.abs(Ig_r96 - Ig_r48)))
    I_link_t20 = float(Ig_r96[-1])
    early_4d = float(np.max(np.abs(g4_m1_800[sg4_800 <= 5.0])))
    late_4d_400 = float(np.max(np.abs(g4_m1_400[sg4_400 >= 15.0])))
    late_4d_800 = float(np.max(np.abs(g4_m1_800[sg4_800 >= 15.0])))
    late_4d_r48 = float(np.max(np.abs(g4_m1_800_r48[sg4_800_r48 >= 15.0])))
    volterra_time_conv_rel = abs(late_4d_800 - late_4d_400) / late_4d_800
    volterra_rad_conv_rel = abs(late_4d_800 - late_4d_r48) / late_4d_800

    # Compare fitted envelope growth rate on [8, 20] against pole Im(w) = 0.332095!
    mask_env = sg4_800 >= 8.0
    abs_g = np.abs(g4_m1_800)
    pk_idx = [i for i in range(1, len(abs_g) - 1) if mask_env[i] and abs_g[i] > abs_g[i - 1] and abs_g[i] > abs_g[i + 1]]
    t_pks = sg4_800[pk_idx]
    g_pks = abs_g[pk_idx]
    fitted_growth_rate = float(np.polyfit(t_pks, np.log(g_pks), 1)[0])
    pole_growth_rate = poles[-1]["omega_k0_imag"]
    growth_rel_err = abs(fitted_growth_rate - pole_growth_rate) / pole_growth_rate

    # 1+1D bounded control at m^2 = 1.0: sin(t) / 1 -> max = 1.0 forever!
    sg2_800, g2_m1_800 = run_volterra_2d(1.0, 800)
    g2_exact = np.sin(sg2_800)
    g2_err = float(np.max(np.abs(g2_m1_800 - g2_exact)))
    late_2d = float(np.max(np.abs(g2_m1_800[sg2_800 >= 15.0])))

    record_check(
        checks,
        "D2_volterra_time_domain_4D_explosion_vs_2D_bounded_control",
        (
            I_link_t20 < 20.0
            and radial_Ig_diff < 1e-11
            and volterra_rad_conv_rel < 1e-10
            and late_4d_800 > 100.0 * early_4d
            and volterra_time_conv_rel < 0.01
            and growth_rel_err < 0.01
            and late_2d < 1.05
            and g2_err < 1e-2
        ),
        (
            f"I_link(20)={I_link_t20:.6f} (<20, rad 48->96 diff={radial_Ig_diff:.2e}); "
            f"4D m^2=1 Volterra G_R(t,k=0): early(t<=5)={early_4d:.3f} -> late(15<=t<=20)={late_4d_800:.2f} "
            f"(time rel_diff={volterra_time_conv_rel:.2e}, rad rel_diff={volterra_rad_conv_rel:.2e}, "
            f"peak log-slope={fitted_growth_rate:.5f} vs pole Im w={pole_growth_rate:.5f}); "
            f"2D control bounded: late={late_2d:.4f} (vs sin(t) max err={g2_err:.3e})"
        ),
        metric={
            "I_link_t20": I_link_t20,
            "late_4d_800": late_4d_800,
            "fitted_growth_rate": fitted_growth_rate,
            "pole_growth_rate": pole_growth_rate,
        },
    )

    return {
        "units": "rho = 1 (z and m^2 in units of rho^{1/2})",
        "ir_z_times_K0": ir_zK0,
        "im_K0_zero_plus": im_k0_small,
        "im_K0_zero_plus_exact": im_k0_exact,
        "keyhole_m2_0p5": kh_m05,
        "uhp_runaway_poles": poles,
        "volterra_m2_1": {
            "I_link_at_t20": I_link_t20,
            "radial_Ig_48_vs_96_max_diff": radial_Ig_diff,
            "4D_early_max_t_le_5": early_4d,
            "4D_late_max_Ns400": late_4d_400,
            "4D_late_max_Ns800": late_4d_800,
            "4D_time_400_vs_800_rel_diff": volterra_time_conv_rel,
            "4D_radial_48_vs_96_rel_diff": volterra_rad_conv_rel,
            "4D_peak_fitted_growth_rate": fitted_growth_rate,
            "4D_pole_im_omega": pole_growth_rate,
            "2D_control_late_max": late_2d,
            "2D_control_vs_sin_t_max_err": g2_err,
        },
    }


def main():
    t0 = time.time()
    print("Probe Step 3 (Track 1 / Path 1): Propagator-First Causal Path Sums & Sorkin-Johnston Vacuum")
    checks = []

    sec_a = run_section_a_smooth_4d_nogo(checks)
    sec_b = run_section_b_2d_johnston_sj(checks)
    sec_c = run_section_c_4d_johnston_sj(checks)
    sec_d = run_section_d_4d_massive_runaway(checks)

    n_pass = sum(1 for c in checks if c["passed"])
    n_total = len(checks)
    elapsed = time.time() - t0

    verdicts = {
        "4D_smooth_interior_wave_operator_B4": {
            "exact_lorentz_invariance": "pass",
            "tau2_classical_stability_scanned_keyhole_heuristic": "pass",
            "tau2_global_classical_stability_unbounded_plane": "undetermined",
            "quantum_spectral_positivity": "fail",
        },
        "1p1D_johnston_path_sum_and_SJ": {
            "exact_lorentz_invariance": "pass",
            "continuum_averaged_massive_stability": "pass",
            "single_realization_long_time_massive_stability": "undetermined",
            "finite_diamond_SJ_positivity_and_CCR": "pass",
            "interacting_QFT": "undetermined",
        },
        "3p1D_johnston_link_sum_and_SJ": {
            "exact_lorentz_invariance": "pass",
            "massless_m0_finite_range_std_bounded_tested_rhos": "pass",
            "massless_m0_asymptotic_single_realization_convergence": "undetermined",
            "finite_diamond_SJ_positivity_and_CCR": "pass",
            "massive_m_gt_0_continuum_averaged_stability": "fail",
            "interacting_QFT": "undetermined",
        },
    }

    summary = {
        "probe": "probe3_causal_propagator_sj",
        "run_valid": (n_pass == n_total),
        "checks_passed": n_pass,
        "checks_total": n_total,
        "elapsed_seconds": round(elapsed, 3),
        "verdicts": verdicts,
        "checks": checks,
        "section_A_4D_smooth_nogo": sec_a,
        "section_B_2D_johnston_sj": sec_b,
        "section_C_4D_johnston_sj": sec_c,
        "section_D_4D_massive_runaway": sec_d,
    }

    os.makedirs(os.path.dirname(RESULTS_PATH), exist_ok=True)
    with open(RESULTS_PATH, "w", encoding="utf-8") as fh:
        json.dump(summary, fh, indent=2)

    print(f"\n=== SUMMARY: {n_pass}/{n_total} checks PASS | run_valid={summary['run_valid']} | {elapsed:.2f}s ===")
    print(f"Results written to: {RESULTS_PATH}")
    return 0 if summary["run_valid"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
