#!/usr/bin/env python3
"""
Probe Step 5 (Track 1 / Path 1 in True 3+1D & 4+1D): Can IR-Massless (m = 0)
Causal Links Dynamically Generate Stable Rest Mass?

Strictly non-Standard-Model, grid-free relativistic substrate probe. Zero classical PDEs
and zero SM/GR field axioms imported. Pure numpy/scipy, 0 AST asserts, deterministic RNG.

Scope note on terminology:
  - In finite-density Poisson sprinklings, individual causal links are almost surely timelike;
    "massless" throughout refers to the free link propagator's IR behavior (K_0 ~ -1/z as z -> 0).
  - Each section tests an imposed coupling/preparation (Weyl chirality-flip rate m, prescribed
    real transverse momentum k_z, planar wall coupling lambda, or 5D bulk link kernel); no
    calculation here derives a microscopic rest mass from first principles.

Dimensionless units throughout: sprinkling density rho = 1, so spacetime coordinates
(t, r, tau) are in units of rho^{-1/d}, frequencies/momenta/masses (omega, k, m) are in
units of rho^{1/d}, Lorentz invariant z = omega^2 - |k|^2 and m^2 are in units of rho^{2/d},
and the planar wall coupling lambda in V(x) = lambda * delta(x) has units of rho^{1/4}.

Sections:
  A. 3+1D Chiral Zig-Zag Dirac Mass Coupling (D_zig(z) = 1 - m^2 z K_0(z)^2):
       - Couples two IR-massless 3+1D Weyl link propagators S_0^{L/R}(p) = -(sigma_bar/sigma . p) K_0(z)
         via imposed chirality-flip rate m.
       - Proves and verifies numerically that the upper-half omega-plane (UHP) runaway pole is
         EXACTLY 2x worse at leading order than Probe 3's bare massive scalar:
           Im omega_zig(m) = +(sqrt(6)/2) m^3 - (6/pi) m^5 ln(m^2) + O(m^5) > 0.
       - Time-domain Fourier phase relation: I_prime(t) = d/dt I_link(t) has Fourier transform
         I_prime_hat(omega) = -i omega K_0(omega^2), so S_0^L(omega, k=0) = -omega K_0(omega^2)
         corresponds to -i I_prime(t). Rephasing psi_R_tilde = i psi_R yields the real coupled
         Volterra system with exact denominator 1 + m^2 (I_prime_hat)^2 = 1 - m^2 omega^2 K_0^2.
       - Verified via coarse/fine Gauss-Legendre pole solves (m^2 in {0.001, 0.01, 0.10, 0.50}),
         heuristic keyhole winding (+2.000000 on scanned domain), and independent 4D coupled
         chiral time-domain Volterra evolution (radial 48->96 and time-step 400->800 convergence,
         vs. bounded continuum cos(m t) control).
  B. 3+1D IR-Massless (m = 0) Trapping: Prescribed Spatial Momentum vs. Dynamical Planar Wall:
       - B1 (Prescribed Real Spatial Momentum, zero Dyson potential): K_0^{(4D)}(z) is provably
         analytic (pole-free) everywhere on C \\ [0, inf) via absolute convergence on Re(sqrt(-z)) > 0.
         Near z = 0, K_0(z) = -1/z + (sqrt(6)/(2 pi)) ln(-z) + O(1) has a massless -1/z pole term
         sitting at the z = 0 logarithmic branch point. Prescribing a real spatial momentum
         k_z = 2 pi / L_z = pi / 2 (first nonzero periodic mode at period L_z = 4) shifts that
         singularity purely along the real axis to omega = +-sqrt(k_perp^2 + k_z^2) with no free
         UHP poles. Heuristic keyhole winding of z * K_0(z) on 0.02 <= |z| <= 120 equals +2.000000,
         corroborating a conjugate pair of complex ZEROS of K_0(z) at z_0 = +25.384041 +- 3.795225 i
         (finite-domain heuristic; does not certify global zero count outside R = 120).
       - B2 (Dynamical Planar Mirror/Wall V(x) = lambda * delta(x) on K_0^{(4D)} at k_parallel = 0):
         Derives and verifies the exact closed-form planar kernel K_wall(t) = (1/2) erf(sqrt(c_4) t^2).
         Because K_wall(t) ~ O(t^2) as t -> 0^+, its UV transform decays as -2i sqrt(c_4/pi) / omega^3,
         forcing a UHP cube-root runaway pole on the tracked branch above lambda_c = 3.443140 that
         escapes to infinity as lambda -> +inf (showing instability at arbitrarily large finite wall
         coupling; does not determine the spectrum of an independently imposed Dirichlet boundary
         condition). Adds alias-free finite-domain UHP semicircle heuristic winding checks at
         lambda in {1.5, 3.4, 3.5, 10.0} alongside Volterra decay vs. explosion at lambda = 10.0.
  C. 4+1D (d = 5 = 4D Space + Time) Bulk Link Propagator K_0^{(5D)} Moment-Decay Obstruction:
       - Tests whether a rapidly decaying / finite-moment (finite M_1, M_3, M_4) 5D bulk radial link
         kernel f_5(tau) can yield a bulk -1/z_5D pole (needed for single-k_w bulk KK propagation).
       - Proves and verifies (using independent exact Gamma-function analytic moments for the
         Laplace tail!) that for any radial 5D kernel with finite M_1, M_3, M_4:
           K_0^{(5D)}(q) = (4 pi^2 / q^3) int_0^inf tau f_5(tau) e^{-q tau} (1 + q tau) dtau
                         = 4 pi^2 M_1 / q^3 - 2 pi^2 M_3 / q + (4/3) pi^2 M_4 + o(1)   (q = sqrt(-z)).
       - Positive finite-moment kernels (e.g. f_5 = exp(-c_5 tau^5)) give 1/(-z)^{3/2}; smooth
         finite-moment M_1 = 0 kernels with M_3 != 0 give 1/(-z)^{1/2} (zero 1/q^2 term).
       - Explicitly demonstrates that removing moment control can change the leading IR power,
         via the slow 1/tau^3 power-law counterexample f_pow(tau) = (2 - tau^2)/(4 pi^2 (1 + tau^2)^{5/2})
         (L^1, M_1 = 0, divergent M_3), verifying with boundary-layer-resolved log-coordinate s = exp(y)
         quadrature both F(q) = q^2 K_5(q) -> 1 and (1 - F(q))/q -> 2 as q -> 0+.
       - Explicit scope caveat: restricting both endpoints to a 3+1D brane integrates over k_w
         (int dk_w / (2 pi) (Q^2 + k_w^2)^{-3/2} = 1 / (pi Q^2)), giving a brane Q^{-2} response;
         this bulk exponent result rules out bulk -1/z_5D single-k_w modes for finite-moment kernels
         and does not decide brane trapping under a separately specified transverse operator.
  D. Real Discrete 3+1D Finite-Diamond Responses & 1+1D Single-Realization Maxima Control:
       - Tests finite 3+1D Poisson diamonds at rho = 1, T in {6, 8, 10, 12} (4 trials at T = 12):
         massless m = 0 single-point impulse entries stay identically 0 or a_4 = 0.06497, while
         massive K_R single-point impulse maxima grow strongly with T, exceeding BOTH the exact
         global smooth timelike 4D Klein-Gordon bound m^2 / (8 pi) (for all targets t > 0) AND the
         proper-time-filtered tau >= 2.5 KG envelope (strictly enforcing tau >= 2.5 on discrete
         targets). Scoped strictly to finite-diamond realization maxima (does not by itself prove
         an ensemble pole or infinite-volume instability).
       - Contrasts 1+1D medians of realization maxima at sub-UV m^2/rho = 0.25 vs. super-UV
         m^2/rho = 4.0 (explicitly distinguishing realization maxima from the bounded fixed-endpoint
         ensemble mean (1/2) J_0(m tau)).

Output JSON: research/substructure_gates/results/probe5_3d_massless_causal_mass_results.json
"""

import json
import math
import os
import time
import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.linalg import solve_triangular
from scipy.special import erf, erfc, gamma, j1, kv

RESULTS_PATH = os.path.join(
    os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
    "results",
    "probe5_3d_massless_causal_mass_results.json",
)

C4 = math.pi / 24.0
A4 = 1.0 / (2.0 * math.pi * math.sqrt(6.0))
C5 = (math.pi**2) / 160.0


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


def make_composite_gl(a, b, n_panels, n_pts):
    edges = np.linspace(a, b, n_panels + 1)
    tr, wr = leggauss(n_pts)
    pts = np.concatenate([0.5 * (e1 - e0) * tr + 0.5 * (e1 + e0) for e0, e1 in zip(edges[:-1], edges[1:])])
    wts = np.concatenate([0.5 * (e1 - e0) * wr for e0, e1 in zip(edges[:-1], edges[1:])])
    return pts, wts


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


def keyhole_winding(fn_vec, R, delta0=0.02, eps=1e-4):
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


def uhp_semicircle_winding(fn_scalar, R, y_min=1e-3):
    """
    Positively-oriented closed contour in the upper half omega-plane:
      horizontal line [-x_R + i y_min, +x_R + i y_min] + upper circular arc |w| = R, Im(w) >= y_min.
    Heuristic finite-domain argument-principle check (does not certify outside |w| <= R or Im(w) < y_min).
    """
    th0 = math.asin(y_min / R)
    x_R = math.sqrt(R * R - y_min * y_min)
    pieces = [
        ("bot_left", lambda t: (-x_R * (1.0 - t) - 0.5 * t) + 1j * y_min, 24),
        ("bot_mid", lambda t: (-0.5 * (1.0 - t) + 0.5 * t) + 1j * y_min, 24),
        ("bot_right", lambda t: (0.5 * (1.0 - t) + x_R * t) + 1j * y_min, 24),
        ("top_arc", lambda t: R * np.exp(1j * (th0 + t * (math.pi - 2.0 * th0))), 32),
    ]
    total_darg = 0.0
    all_conv = True
    max_step = 0.0
    total_segs = 0
    for _, pfn, n_init in pieces:
        ts = np.linspace(0.0, 1.0, n_init + 1)
        fs = [fn_scalar(complex(pfn(float(t)))) for t in ts]
        for i in range(n_init):
            w_i, ok_i, ms_i, ns_i = adaptive_winding_segment(
                fn_scalar,
                pfn,
                float(ts[i]),
                float(ts[i + 1]),
                complex(fs[i]),
                complex(fs[i + 1]),
            )
            total_darg += w_i
            all_conv = all_conv and ok_i
            max_step = max(max_step, ms_i)
            total_segs += ns_i
    return {
        "R": float(R),
        "y_min": float(y_min),
        "winding": float(total_darg / (2.0 * math.pi)),
        "converged_heuristic": bool(all_conv),
        "segments": int(total_segs),
        "max_darg": float(max_step),
    }


def make_K0_4d_evaluators():
    tau_c, wt_c = make_composite_gl(0.0, 10.5, 24, 32)
    tau_f, wt_f = make_composite_gl(0.0, 10.5, 48, 32)
    wf_c = wt_c * (tau_c**2) * A4 * np.exp(-C4 * (tau_c**4))
    wf_f = wt_f * (tau_f**2) * A4 * np.exp(-C4 * (tau_f**4))

    def make_eval(t_q, wf_q):
        def fn(z_arr):
            z = np.asarray(z_arr, dtype=np.complex128)
            q = np.sqrt(-z)
            out = np.empty_like(z)
            for i in range(0, len(z), 128):
                qi = q[i : i + 128]
                out[i : i + 128] = (4.0 * math.pi / qi) * (kv(1, qi[:, None] * t_q[None, :]) @ wf_q)
            return out

        return fn

    return make_eval(tau_c, wf_c), make_eval(tau_f, wf_f)


def secant_solve(fn, z0, z1, max_iter=50, tol=1e-14):
    f0 = fn(z0)
    f1 = fn(z1)
    for _ in range(max_iter):
        if abs(f1 - f0) < 1e-18:
            break
        z2 = z1 - f1 * (z1 - z0) / (f1 - f0)
        z0, f0 = z1, f1
        z1, f1 = z2, fn(z2)
        if abs(f1) < tol:
            break
    return z1, abs(f1)


# ==============================================================================
# Section A: 3+1D Chiral Zig-Zag Dirac Mass (D_zig(z) = 1 - m^2 z K_0(z)^2)
# ==============================================================================
def run_section_a_chiral_zigzag(checks, K0_c, K0_f):
    print("\n=== Section A: 3+1D Chiral Zig-Zag Dirac Mass Coupling (1 - m^2 z K_0^2 = 0) ===")

    def solve_mode(K0_fn, m2, mode):
        if mode == "zigzag":
            D_fn = lambda zs: 1.0 - m2 * zs * (complex(K0_fn(np.array([zs], dtype=np.complex128))[0]) ** 2)
        else:
            D_fn = lambda zs: 1.0 + m2 * complex(K0_fn(np.array([zs], dtype=np.complex128))[0])
        z0 = m2 * (1.0 + 0.02j)
        z1 = m2 * (1.05 + 0.04j)
        zf, res = secant_solve(D_fn, z0, z1)
        w = complex(np.sqrt(zf))
        if w.imag < 0.0:
            w = -w
        return zf, w, res

    m2_list = [0.001, 0.01, 0.10, 0.50]
    rows = []
    for m2 in m2_list:
        zf, wf_p, res_f = solve_mode(K0_f, m2, "zigzag")
        zc, _, _ = solve_mode(K0_c, m2, "zigzag")
        _, w_sc, res_sc = solve_mode(K0_f, m2, "scalar")
        dz_cf = abs(zf - zc)
        lead_zig = (math.sqrt(6.0) / 2.0) * (m2**1.5)
        two_term_zig = lead_zig - (6.0 / math.pi) * (m2**2.5) * math.log(m2)
        ratio_vs_scalar = float(wf_p.imag / w_sc.imag)
        rows.append(
            {
                "m2": m2,
                "z_star_real": float(zf.real),
                "z_star_imag": float(zf.imag),
                "residual": float(res_f),
                "scalar_residual": float(res_sc),
                "coarse_vs_fine_dz": float(dz_cf),
                "omega_zig_real": float(abs(wf_p.real)),
                "omega_zig_imag": float(wf_p.imag),
                "omega_scalar_imag": float(w_sc.imag),
                "im_omega_ratio_zig_over_scalar": ratio_vs_scalar,
                "leading_sqrt6_over_2_m3": float(lead_zig),
                "two_term_with_m5_log_m2": float(two_term_zig),
                "rel_err_two_term": float(abs(wf_p.imag - two_term_zig) / wf_p.imag),
            }
        )

    kh_zig_05 = keyhole_winding(lambda z_a: 1.0 - 0.5 * z_a * (K0_c(z_a) ** 2), R=120.0, delta0=0.02, eps=1e-4)
    max_dz_cf = max(r["coarse_vs_fine_dz"] for r in rows)
    max_res = max(max(r["residual"], r["scalar_residual"]) for r in rows)
    ratio_small = rows[0]["im_omega_ratio_zig_over_scalar"]
    rel_2term_0001 = rows[0]["rel_err_two_term"]
    rel_2term_001 = rows[1]["rel_err_two_term"]

    record_check(
        checks,
        "A1_3p1D_chiral_zigzag_UHP_runaway_is_2x_worse_than_scalar",
        (
            max_res < 1e-13
            and max_dz_cf < 1e-10
            and abs(ratio_small - 2.0) < 0.02
            and rel_2term_0001 < 5e-4
            and rel_2term_001 < 5e-4
            and kh_zig_05["converged_heuristic"]
            and abs(kh_zig_05["winding"] - 2.0) < 1e-8
            and all(r["omega_zig_imag"] > 1.5 * r["omega_scalar_imag"] for r in rows)
        ),
        (
            f"m^2=0.001 Im(w_zig)/Im(w_sc)={ratio_small:.5f} (exact IR limit=2.0, 2-term rel={rel_2term_0001:.2e}); "
            f"m^2=0.01 Im(w_zig)={rows[1]['omega_zig_imag']:.6e} vs 2-term (sqrt(6)/2 m^3 - 6/pi m^5 ln m^2)="
            f"{rows[1]['two_term_with_m5_log_m2']:.6e} (rel={rel_2term_001:.2e}); "
            f"m^2=0.50 w=+-{rows[-1]['omega_zig_real']:.5f}+{rows[-1]['omega_zig_imag']:.5f}i, "
            f"heuristic keyhole winding={kh_zig_05['winding']:+.6f} (max |dz*|={max_dz_cf:.2e})"
        ),
        metric={"ratio_small": ratio_small, "rel_2term_0001": rel_2term_0001, "rel_2term_001": rel_2term_001},
    )

    # Independent time-domain coupled chiral Volterra evolution at k = 0, m^2 = 0.50:
    # Fourier phase relation: int_0^inf I_prime(t) e^{i w t} dt = -i w K_0(w^2), so
    # S_0^L(w, k=0) = -w K_0(w^2) corresponds to -i I_prime(t). Rephasing psi_R_tilde = i psi_R gives:
    #   psi_L(t)       = I_prime(t) - m * int_0^t I_prime(t - s) psi_R_tilde(s) ds
    #   psi_R_tilde(t) =            + m * int_0^t I_prime(t - s) psi_L(s) ds
    # Eliminating psi_R_tilde yields exact Fourier denominator 1 + m^2 (I_prime_hat(w))^2 = 1 - m^2 w^2 K_0(w^2)^2!
    def eval_I_prime_exact(sg, n_rad):
        tr_r, wr_r = leggauss(n_rad)
        u_r = 0.5 * (tr_r + 1.0)
        w_r = 0.5 * wr_r
        y_cut = 26.0
        out = np.zeros_like(sg)
        for idx, sv in enumerate(sg):
            if sv == 0.0:
                out[idx] = 0.0
            elif sv * sv <= y_cut:
                out[idx] = 4.0 * math.pi * A4 * (sv * sv) * float(np.sum(w_r * np.exp(-C4 * (sv**4) * (1.0 - u_r**2) ** 2)))
            else:
                ys = y_cut * u_r
                wy = y_cut * w_r
                out[idx] = 2.0 * math.pi * A4 * sv * float(np.sum(wy / np.sqrt(sv * sv - ys) * np.exp(-C4 * ys * ys)))
        return out

    def run_chiral_volterra(m2, Ns, n_rad=64, Tmax=18.0, continuum_ctrl=False):
        ds = Tmax / Ns
        sg = np.arange(Ns + 1, dtype=np.float64) * ds
        m = math.sqrt(m2)
        if continuum_ctrl:
            pL = np.zeros(Ns + 1, dtype=np.float64)
            pR = np.zeros(Ns + 1, dtype=np.float64)
            pL[0] = 1.0
            pR[0] = 0.0
            c = 0.5 * m * ds
            det = 1.0 + c * c
            sumL = 0.5 * pL[0]
            sumR = 0.5 * pR[0]
            for i in range(1, Ns + 1):
                rhsL = 1.0 - m * ds * sumR
                rhsR = m * ds * sumL
                pL[i] = (rhsL - c * rhsR) / det
                pR[i] = (c * rhsL + rhsR) / det
                sumL += pL[i]
                sumR += pR[i]
            return sg, pL, np.ones_like(sg)
        Ip = eval_I_prime_exact(sg, n_rad=n_rad)
        pL = np.zeros(Ns + 1, dtype=np.float64)
        pR = np.zeros(Ns + 1, dtype=np.float64)
        for i in range(1, Ns + 1):
            cR = float(np.dot(Ip[1:i][::-1], pR[1:i])) * ds
            cL = float(np.dot(Ip[1:i][::-1], pL[1:i])) * ds
            pL[i] = Ip[i] - m * cR
            pR[i] = m * cL
        return sg, pL, Ip

    sg_400, pL_400, _ = run_chiral_volterra(0.50, 400, n_rad=96)
    sg_800_r48, pL_800_r48, Ip_r48 = run_chiral_volterra(0.50, 800, n_rad=48)
    sg_800, pL_800, Ip_r96 = run_chiral_volterra(0.50, 800, n_rad=96)
    rad_Ip_diff = float(np.max(np.abs(Ip_r96 - Ip_r48)))
    early_ch = float(np.max(np.abs(pL_800[sg_800 <= 4.0])))
    late_400 = float(np.max(np.abs(pL_400[sg_400 >= 14.0])))
    late_800 = float(np.max(np.abs(pL_800[sg_800 >= 14.0])))
    late_r48 = float(np.max(np.abs(pL_800_r48[sg_800_r48 >= 14.0])))
    time_rel = abs(late_800 - late_400) / late_800
    rad_rel = abs(late_800 - late_r48) / late_800

    mask = sg_800 >= 6.0
    ab = np.abs(pL_800)
    pks = [i for i in range(1, len(ab) - 1) if mask[i] and ab[i] > ab[i - 1] and ab[i] > ab[i + 1]]
    fit_slope = float(np.polyfit(sg_800[pks], np.log(ab[pks]), 1)[0])
    pole_im_05 = rows[-1]["omega_zig_imag"]
    slope_rel = abs(fit_slope - pole_im_05) / pole_im_05

    sg_ct, pL_ct, _ = run_chiral_volterra(0.50, 800, continuum_ctrl=True)
    cos_err = float(np.max(np.abs(pL_ct - np.cos(math.sqrt(0.50) * sg_ct))))
    late_ct = float(np.max(np.abs(pL_ct[sg_ct >= 14.0])))

    record_check(
        checks,
        "A2_chiral_zigzag_volterra_explosion_vs_continuum_cos_control",
        (
            rad_Ip_diff < 1e-11
            and rad_rel < 1e-10
            and time_rel < 0.01
            and late_800 > 40.0 * early_ch
            and slope_rel < 0.01
            and late_ct < 1.01
            and cos_err < 1e-3
        ),
        (
            f"4D chiral Volterra m^2=0.50: early(t<=4)={early_ch:.3f} -> late(14<=t<=18)={late_800:.2f} "
            f"(rad diff={rad_Ip_diff:.2e}, time rel={time_rel:.2e}, peak log-slope={fit_slope:.5f} vs "
            f"pole Im w={pole_im_05:.5f}, rel={slope_rel:.4f}); continuum cos(mt) control late={late_ct:.4f} "
            f"(max err={cos_err:.2e})"
        ),
        metric={"late_800": late_800, "fit_slope": fit_slope, "pole_im_05": pole_im_05},
    )

    return {
        "poles": rows,
        "keyhole_m2_0p5": kh_zig_05,
        "volterra_m2_0p5": {
            "I_prime_rad_48_vs_96_max_diff": rad_Ip_diff,
            "I_prime_at_t18": float(Ip_r96[-1]),
            "early_max_t_le_4": early_ch,
            "late_max_Ns400": late_400,
            "late_max_Ns800": late_800,
            "time_400_vs_800_rel_diff": time_rel,
            "rad_48_vs_96_rel_diff": rad_rel,
            "fitted_peak_log_slope": fit_slope,
            "pole_im_omega": pole_im_05,
            "continuum_cos_control_late_max": late_ct,
            "continuum_cos_control_max_err": cos_err,
        },
    }


# ==============================================================================
# Section B: 3+1D Massless Trapping (Prescribed Momentum vs. Planar Wall)
# ==============================================================================
def run_section_b_massless_trapping(checks, K0_c, K0_f):
    print("\n=== Section B: 3+1D IR-Massless (m=0) Trapping: Prescribed Momentum vs. Dynamical Mirror Wall ===")

    # B1: Prescribed real spatial momentum on free K_0^{(4D)} (zero Dyson mass/potential).
    # Analytically: K_0(z) = -1/z + (sqrt(6)/(2 pi)) ln(-z) + O(1) as z -> 0, so z = 0 is a massless
    # -1/z pole term sitting at a logarithmic branch point, while K_0(z) is analytic (pole-free)
    # everywhere on C \ [0, inf) because Re(sqrt(-z)) > 0 and f_4 decays as exp(-c_4 tau^4).
    # Verify both the leading -1/z term AND the subleading (sqrt(6)/(2 pi)) ln(-z) branch-point term!
    kh_zK0 = keyhole_winding(lambda z_a: z_a * K0_c(z_a), R=120.0, delta0=0.02, eps=1e-4)
    z0_f, z0_res = secant_solve(lambda z: complex(z * K0_f(np.array([z], dtype=np.complex128))[0]), 25.0 + 3.8j, 25.5 + 3.9j)
    z0_c, _ = secant_solve(lambda z: complex(z * K0_c(np.array([z], dtype=np.complex128))[0]), 25.0 + 3.8j, 25.5 + 3.9j)
    z0_cf_diff = abs(z0_f - z0_c)

    # Verify leading -1/z and subleading (sqrt(6)/(2 pi)) ln(-z) difference on spacelike z < 0:
    # (K0(-x1) - 1/x1) - (K0(-x2) - 1/x2) -> (sqrt(6)/(2 pi)) ln(x1 / x2) as x1, x2 -> 0+!
    x1, x2 = 1e-4, 1e-3
    k_x1 = complex(K0_f(np.array([-x1], dtype=np.complex128))[0]).real
    k_x2 = complex(K0_f(np.array([-x2], dtype=np.complex128))[0]).real
    ir_zK0 = float((-x1) * k_x1)
    log_slope_num = ((k_x1 - 1.0 / x1) - (k_x2 - 1.0 / x2)) / math.log(x1 / x2)
    log_slope_exact = math.sqrt(6.0) / (2.0 * math.pi)
    log_slope_rel = abs(log_slope_num - log_slope_exact) / log_slope_exact

    # Periodic waveguide example: period L_z = 4.0 -> first nonzero periodic mode k_z = 2 pi / L_z = pi / 2!
    # At k_perp = 1.0, z = omega^2 - k_perp^2 - k_z^2 vanishes on the real axis at omega = +-sqrt(1 + (pi/2)^2).
    # Verify on the genuine TIMELIKE upper lip z = x + i eta with 0 < eta << x:
    # choose omega = (w_real + 1e-4) + 1e-7j so Re(z) > 0 and 0 < Im(z) << Re(z)!
    L_z = 4.0
    k_z = 2.0 * math.pi / L_z
    k_perp_test = 1.0
    w_real = math.sqrt(k_perp_test**2 + k_z**2)
    w_upper = (w_real + 1e-4) + 1e-7j
    z_upper = w_upper * w_upper - k_perp_test**2 - k_z**2
    res_upper_lip = complex(z_upper * K0_f(np.array([z_upper], dtype=np.complex128))[0])

    record_check(
        checks,
        "B1_3p1D_massless_prescribed_kz_branch_pole_and_K0_zeros",
        (
            kh_zK0["converged_heuristic"]
            and abs(kh_zK0["winding"] - 2.0) < 1e-8
            and z0_res < 1e-13
            and z0_cf_diff < 1e-10
            and abs(ir_zK0 + 1.0) < 1e-3
            and log_slope_rel < 2e-3
            and z_upper.real > 0.0
            and 0.0 < z_upper.imag < 1e-2 * z_upper.real
            and abs(res_upper_lip + 1.0) < 5e-3
        ),
        (
            f"Free m=0 K0(z) is pole-free on C\\[0,inf) with -1/z + (sqrt(6)/(2pi))ln(-z) branch-point pole "
            f"(z*K0(-1e-4)={ir_zK0:.6f}, log coeff={log_slope_num:.6f} vs exact {log_slope_exact:.6f}); "
            f"periodic L_z=4 first nonzero mode k_z=pi/2 puts singularity at real w=+-{w_real:.5f} "
            f"(timelike upper-lip z={z_upper.real:+.3e}{z_upper.imag:+.3e}i: z*K0={res_upper_lip.real:+.5f}{res_upper_lip.imag:+.5f}i); "
            f"heuristic keyhole(R=120) winding={kh_zK0['winding']:+.6f} corroborates complex ZEROS of K0 at "
            f"z_0={z0_f.real:+.6f}+-{abs(z0_f.imag):.6f}i (|z0*K0|={z0_res:.2e}, cf diff={z0_cf_diff:.2e})"
        ),
        metric={"log_slope_rel": log_slope_rel, "z0_real": float(z0_f.real), "z0_imag": float(abs(z0_f.imag))},
    )

    # B2: Dynamical planar mirror wall V(x) = lambda * delta(x) coupled to 3+1D K_0^{(4D)} at k_parallel = 0.
    sc4 = math.sqrt(C4)
    tr64, wr64 = leggauss(64)
    u64 = 0.5 * (tr64 + 1.0)
    w64 = 0.5 * wr64
    t_test = np.array([0.2, 0.7, 1.5, 3.0, 6.0])
    kw_closed = 0.5 * erf(sc4 * t_test * t_test)
    kw_quad = np.array(
        [
            2.0 * math.pi * A4 * (tv * tv) * float(np.sum(w64 * u64 * np.exp(-C4 * (tv**4) * (1.0 - u64**2) ** 2)))
            for tv in t_test
        ]
    )
    kw_identity_err = float(np.max(np.abs(kw_closed - kw_quad)))

    t_wc, w_wc = make_composite_gl(0.0, 8.0, 8, 24)
    t_wf, w_wf = make_composite_gl(0.0, 8.0, 16, 24)
    erfc_c = 0.5 * erfc(sc4 * t_wc * t_wc)
    erfc_f = 0.5 * erfc(sc4 * t_wf * t_wf)

    def make_Kwall(tq, wq, eq):
        def fn(w_s):
            return 1j / (2.0 * w_s) - complex(np.sum(wq * eq * np.exp(1j * w_s * tq)))

        return fn

    Kw_c = make_Kwall(t_wc, w_wc, erfc_c)
    Kw_f = make_Kwall(t_wf, w_wf, erfc_f)

    def solve_wall_pole(Kw_fn, lam, w_guess):
        D_w = lambda ww: 1.0 + lam * Kw_fn(ww)
        return secant_solve(D_w, w_guess, w_guess * 1.03)

    def asym_wall_pole(lam):
        return ((2.0 * lam * sc4 / math.sqrt(math.pi)) ** (1.0 / 3.0)) * np.exp(1j * math.pi / 6.0)

    lam_grid = [1.0, 1.5, 2.0, 3.0, 4.0, 5.0, 10.0, 20.0, 100.0, 1000.0]
    wall_poles = []
    w_prev = 0.72 - 0.54j
    for lam in lam_grid:
        g0 = w_prev if lam <= 5.0 else asym_wall_pole(lam)
        wf_w, res_f = solve_wall_pole(Kw_f, lam, g0)
        wc_w, _ = solve_wall_pole(Kw_c, lam, g0)
        w_prev = wf_w
        w_as = asym_wall_pole(lam)
        wall_poles.append(
            {
                "lambda": float(lam),
                "omega_real": float(wf_w.real),
                "omega_imag": float(wf_w.imag),
                "residual": float(res_f),
                "coarse_vs_fine_dw": float(abs(wf_w - wc_w)),
                "asym_cube_root_imag": float(w_as.imag),
                "rel_err_vs_asym_im": float(abs(wf_w.imag - w_as.imag) / max(abs(wf_w.imag), 1e-12)),
            }
        )

    # Bisect exact crossing lambda_c of the tracked branch (Im(omega(lambda_c)) = 0)
    lo_l, hi_l = 3.0, 4.0
    w_mid_guess = 1.35 + 0.0j
    for _ in range(50):
        mid_l = 0.5 * (lo_l + hi_l)
        wm, _ = solve_wall_pole(Kw_f, mid_l, w_mid_guess)
        w_mid_guess = wm
        if wm.imag < 0.0:
            lo_l = mid_l
        else:
            hi_l = mid_l
    lam_crit = 0.5 * (lo_l + hi_l)
    w_crit, res_crit = solve_wall_pole(Kw_f, lam_crit, w_mid_guess)

    # Heuristic finite-domain UHP semicircle winding checks on |w| <= 30, Im(w) >= 1e-3 using fine Kw_f
    # (verify Kw_c vs Kw_f agreement on the contour |w| = 30 to rule out oscillatory quadrature aliasing!)
    w_arc_test = 30.0 * np.exp(1j * np.linspace(0.01, math.pi - 0.01, 25))
    kw_arc_cf_err = float(max(abs(Kw_f(complex(ww)) - Kw_c(complex(ww))) for ww in w_arc_test))
    uhp_w_1p5 = uhp_semicircle_winding(lambda ww: 1.0 + 1.5 * Kw_f(ww), R=30.0, y_min=1e-3)
    uhp_w_3p4 = uhp_semicircle_winding(lambda ww: 1.0 + 3.4 * Kw_f(ww), R=30.0, y_min=1e-3)
    uhp_w_3p5 = uhp_semicircle_winding(lambda ww: 1.0 + 3.5 * Kw_f(ww), R=30.0, y_min=1e-3)
    uhp_w_10 = uhp_semicircle_winding(lambda ww: 1.0 + 10.0 * Kw_f(ww), R=30.0, y_min=1e-3)

    # Independent 1D planar Volterra check: G_wall(t) = K_wall(t) - lam * int_0^t K_wall(t-s) G_wall(s) ds
    def run_wall_volterra(lam, Ns, Tmax=18.0):
        ds = Tmax / Ns
        sg = np.arange(Ns + 1, dtype=np.float64) * ds
        Kv = 0.5 * erf(sc4 * sg * sg)
        gw = np.zeros(Ns + 1, dtype=np.float64)
        for i in range(1, Ns + 1):
            gw[i] = Kv[i] - lam * float(np.dot(Kv[1:i][::-1], gw[1:i])) * ds
        return sg, gw

    sg_w800, gw_1p5 = run_wall_volterra(1.5, 800)
    sg_w400, gw_10_400 = run_wall_volterra(10.0, 400)
    _, gw_10_800 = run_wall_volterra(10.0, 800)

    early_1p5 = float(np.max(np.abs(gw_1p5[sg_w800 <= 4.0])))
    late_1p5 = float(np.max(np.abs(gw_1p5[sg_w800 >= 14.0])))
    early_10 = float(np.max(np.abs(gw_10_800[sg_w800 <= 4.0])))
    late_10_400 = float(np.max(np.abs(gw_10_400[sg_w400 >= 14.0])))
    late_10_800 = float(np.max(np.abs(gw_10_800[sg_w800 >= 14.0])))
    wall_v_rel = abs(late_10_800 - late_10_400) / late_10_800

    mask_w = sg_w800 >= 6.0
    ab_w = np.abs(gw_10_800)
    pks_w = [i for i in range(1, len(ab_w) - 1) if mask_w[i] and ab_w[i] > ab_w[i - 1] and ab_w[i] > ab_w[i + 1]]
    fit_wall_slope = float(np.polyfit(sg_w800[pks_w], np.log(ab_w[pks_w]), 1)[0])
    pole_im_10 = [r for r in wall_poles if r["lambda"] == 10.0][0]["omega_imag"]
    wall_slope_rel = abs(fit_wall_slope - pole_im_10) / pole_im_10

    max_wall_res = max(r["residual"] for r in wall_poles)
    max_wall_dw = max(r["coarse_vs_fine_dw"] for r in wall_poles)
    asym_err_1000 = wall_poles[-1]["rel_err_vs_asym_im"]

    record_check(
        checks,
        "B2_3p1D_planar_mirror_wall_UHP_runaway_above_lambda_c",
        (
            kw_identity_err < 1e-13
            and max_wall_res < 1e-13
            and max_wall_dw < 1e-12
            and res_crit < 1e-13
            and abs(w_crit.imag) < 1e-10
            and 3.0 < lam_crit < 4.0
            and kw_arc_cf_err < 1e-11
            and uhp_w_1p5["converged_heuristic"]
            and abs(uhp_w_1p5["winding"]) < 1e-8
            and uhp_w_3p4["converged_heuristic"]
            and abs(uhp_w_3p4["winding"]) < 1e-8
            and uhp_w_3p5["converged_heuristic"]
            and abs(uhp_w_3p5["winding"] - 2.0) < 1e-8
            and uhp_w_10["converged_heuristic"]
            and abs(uhp_w_10["winding"] - 2.0) < 1e-8
            and asym_err_1000 < 0.02
            and late_1p5 < 0.02 * early_1p5
            and late_10_800 > 500.0 * early_10
            and wall_v_rel < 0.01
            and wall_slope_rel < 0.01
        ),
        (
            f"K_wall(t)=(1/2)erf(sqrt(c4)t^2) err={kw_identity_err:.2e}; tracked branch crosses UHP at "
            f"lam_c={lam_crit:.6f} (w_c={w_crit.real:.5f}); heuristic UHP semicircle(R=30,y>=1e-3, arc cf={kw_arc_cf_err:.1e}) "
            f"winding: lam=(1.5,3.4)->({uhp_w_1p5['winding']:+.1e},{uhp_w_3p4['winding']:+.1e}), "
            f"lam=(3.5,10.0)->({uhp_w_3p5['winding']:+.6f},{uhp_w_10['winding']:+.6f}); "
            f"Volterra lam=1.5 decays {early_1p5:.3f}->{late_1p5:.2e}, lam=10.0 explodes {early_10:.3f}->{late_10_800:.1f} "
            f"(peak slope={fit_wall_slope:.5f} vs pole Im w={pole_im_10:.5f}, time rel={wall_v_rel:.2e}); "
            f"lam=1000 cube-root asym err={asym_err_1000:.4f}"
        ),
        metric={"lambda_c": lam_crit, "uhp_w_3p4": uhp_w_3p4["winding"], "uhp_w_3p5": uhp_w_3p5["winding"], "pole_im_10": pole_im_10},
    )

    return {
        "B1_prescribed_spatial_momentum": {
            "keyhole_zK0": kh_zK0,
            "K0_complex_zero_real": float(z0_f.real),
            "K0_complex_zero_imag": float(abs(z0_f.imag)),
            "K0_complex_zero_residual": float(z0_res),
            "K0_complex_zero_coarse_fine_diff": float(z0_cf_diff),
            "ir_zK0_at_neg_1e4": ir_zK0,
            "branch_log_coeff_num": log_slope_num,
            "branch_log_coeff_exact": log_slope_exact,
            "periodic_Lz": L_z,
            "periodic_first_nonzero_kz": k_z,
            "example_omega_real": w_real,
            "timelike_z_upper_real": float(z_upper.real),
            "timelike_z_upper_imag": float(z_upper.imag),
            "upper_lip_zK0_real": float(res_upper_lip.real),
            "upper_lip_zK0_imag": float(res_upper_lip.imag),
        },
        "B2_planar_mirror_wall": {
            "closed_form_erf_quad_err": kw_identity_err,
            "lambda_crossing_tracked_branch": lam_crit,
            "omega_crossing_real": float(w_crit.real),
            "kw_arc_R30_coarse_fine_err": kw_arc_cf_err,
            "uhp_semicircle_lam_1p5_heuristic": uhp_w_1p5,
            "uhp_semicircle_lam_3p4_heuristic": uhp_w_3p4,
            "uhp_semicircle_lam_3p5_heuristic": uhp_w_3p5,
            "uhp_semicircle_lam_10_heuristic": uhp_w_10,
            "poles": wall_poles,
            "volterra_lam_1p5": {"early_max": early_1p5, "late_max": late_1p5},
            "volterra_lam_10": {
                "early_max": early_10,
                "late_max_Ns400": late_10_400,
                "late_max_Ns800": late_10_800,
                "time_rel_diff": wall_v_rel,
                "fitted_peak_log_slope": fit_wall_slope,
                "pole_im_omega": pole_im_10,
            },
        },
    }


# ==============================================================================
# Section C: 4+1D (d=5) Bulk Link Propagator K_0^{(5D)} Moment-Decay Obstruction
# ==============================================================================
def run_section_c_5d_link_obstruction(checks, rng):
    print("\n=== Section C: 4+1D (d=5 = 4D Space + Time) Bulk Link Propagator Moment-Decay Obstruction ===")

    # 1. Verify exact 5D Alexandrov diamond volume V_5(T) = (pi^2 / 160) T^5 via Monte Carlo at T = 2
    n_mc = 200000
    t_mc = rng.uniform(-1.0, 1.0, size=n_mc)
    x_mc = rng.uniform(-1.0, 1.0, size=(n_mc, 4))
    r_mc = np.linalg.norm(x_mc, axis=1)
    inside = (np.abs(t_mc) + r_mc) <= 1.0
    box_vol = 2.0**5
    v5_mc = box_vol * float(np.mean(inside))
    v5_se = box_vol * math.sqrt(float(np.mean(inside)) * (1.0 - float(np.mean(inside))) / n_mc)
    v5_exact = (math.pi**2) / 5.0
    v5_z = abs(v5_mc - v5_exact) / v5_se

    # 2. Independent analytic Gamma-function moments for f5_pos(tau) = exp(-C5 tau^5) and
    #    f5_sub(tau) = (1 - (5/2) C5 tau^5) exp(-C5 tau^5):
    #    int_0^inf tau^k exp(-C5 tau^5) dtau = (1/5) C5^{-(k+1)/5} Gamma((k+1)/5).
    #    Thus alpha_exact = M_1 / M_6 = Gamma(2/5) / (C5^{-1} Gamma(7/5)) = (5/2) C5,
    #    M_1_sub == 0 identically, and M_3_sub = (1 - (5/2)*(4/5)) M_3_pos = -M_3_pos!
    M1_pos_exact = 0.2 * (C5 ** (-0.4)) * float(gamma(0.4))
    M3_pos_exact = 0.2 * (C5 ** (-0.8)) * float(gamma(0.8))
    M4_pos_exact = 0.2 * (C5 ** (-1.0)) * float(gamma(1.0))
    alpha_exact = 2.5 * C5
    M1_sub_exact = 0.0
    M3_sub_exact = -M3_pos_exact

    tau5, wt5 = make_composite_gl(0.0, 8.0, 32, 32)
    f5_pos = lambda t: np.exp(-C5 * (t**5))
    f5_sub = lambda t: (1.0 - alpha_exact * (t**5)) * np.exp(-C5 * (t**5))

    M1_pos_quad = float(np.sum(wt5 * tau5 * f5_pos(tau5)))
    M3_pos_quad = float(np.sum(wt5 * (tau5**3) * f5_pos(tau5)))
    M1_sub_quad = float(np.sum(wt5 * tau5 * f5_sub(tau5)))
    M3_sub_quad = float(np.sum(wt5 * (tau5**3) * f5_sub(tau5)))
    gamma_mom_err = max(
        abs(M1_pos_quad - M1_pos_exact),
        abs(M3_pos_quad - M3_pos_exact),
        abs(M1_sub_quad - M1_sub_exact),
        abs(M3_sub_quad - M3_sub_exact),
    )

    def eval_K5_spacelike(q_arr, f5_fn, subtract_M1=False):
        fv = f5_fn(tau5)
        out = np.empty(len(q_arr), dtype=np.float64)
        for idx, q in enumerate(q_arr):
            u = q * tau5
            if subtract_M1:
                ker = np.where(
                    u < 1e-3,
                    -(u * u) * (0.5 - u / 3.0 + (u * u) / 8.0 - (u**3) / 30.0 + (u**4) / 144.0),
                    np.expm1(-u) + u * np.exp(-u),
                )
            else:
                ker = np.exp(-u) * (1.0 + u)
            out[idx] = (4.0 * (math.pi**2) / (q**3)) * float(np.sum(wt5 * tau5 * fv * ker))
        return out

    def eval_K5_laplace_from_I5D(q_arr, f5_fn, M1_analytic, M3_analytic):
        # Independent analytic Gamma moments used for the [8.0, inf) tail (zero shared quadrature inputs!)
        T_cut = 8.0
        t_low, w_low = make_composite_gl(0.0, T_cut, 24, 24)
        tr_s, wr_s = leggauss(64)
        u_s = 0.5 * (tr_s + 1.0)
        w_s = 0.5 * wr_s
        I_low = np.empty_like(t_low)
        for j, tv in enumerate(t_low):
            sv = tv * u_s
            I_low[j] = 2.0 * (math.pi**2) * tv * float(np.sum(w_s * (tv * tv - sv * sv) * sv * f5_fn(sv)))
        out = np.empty(len(q_arr), dtype=np.float64)
        for idx, q in enumerate(q_arr):
            part_low = float(np.sum(w_low * I_low * np.exp(-q * t_low)))
            part_tail = 2.0 * (math.pi**2) * math.exp(-q * T_cut) * (
                M1_analytic * ((T_cut * T_cut) / q + (2.0 * T_cut) / (q * q) + 2.0 / (q**3))
                - M3_analytic / q
            )
            out[idx] = part_low + part_tail
        return out

    q_check = np.array([0.2, 0.5, 1.0, 2.0])
    k5_pos_sp = eval_K5_spacelike(q_check, f5_pos)
    k5_pos_lp = eval_K5_laplace_from_I5D(q_check, f5_pos, M1_pos_exact, M3_pos_exact)
    rel_lorentz_pos = float(np.max(np.abs(k5_pos_sp - k5_pos_lp) / np.abs(k5_pos_sp)))

    k5_sub_sp = eval_K5_spacelike(q_check, f5_sub, subtract_M1=True)
    k5_sub_lp = eval_K5_laplace_from_I5D(q_check, f5_sub, M1_sub_exact, M3_sub_exact)
    rel_lorentz_sub = float(np.max(np.abs(k5_sub_sp - k5_sub_lp) / np.abs(k5_sub_sp)))

    q_ir = np.geomspace(1e-6, 1e-5, 12)
    k5_pos_ir = eval_K5_spacelike(q_ir, f5_pos)
    k5_sub_ir = eval_K5_spacelike(q_ir, f5_sub, subtract_M1=True)
    slope_pos = float(np.polyfit(np.log(q_ir), np.log(np.abs(k5_pos_ir)), 1)[0])
    slope_sub = float(np.polyfit(np.log(q_ir), np.log(np.abs(k5_sub_ir)), 1)[0])
    coeff_pos_err = abs((q_ir[0] ** 3) * k5_pos_ir[0] - 4.0 * (math.pi**2) * M1_pos_exact) / (4.0 * (math.pi**2) * M1_pos_exact)
    coeff_sub_err = abs(q_ir[0] * k5_sub_ir[0] - (-2.0 * (math.pi**2) * M3_sub_exact)) / abs(2.0 * (math.pi**2) * M3_sub_exact)

    # 3. Counterexample showing removing moment control can change the leading IR power:
    #    For the slow 1/tau^3 power-law L^1 kernel f_pow(tau) = (2 - tau^2)/(4 pi^2 (1 + tau^2)^{5/2})
    #    (M_1 = 0, DIVERGENT M_3!), exact integration by parts gives:
    #      F(q) = q^2 K_5^{pow}(q) = int_0^inf [u^3 / (u^2 + q^2)^{3/2}] e^{-u} du.
    #    Resolve BOTH s ~ 1 and s ~ 1/q boundary layers uniformly via the logarithmic coordinate s = exp(y):
    #      (1 - F(q)) / q = int_{-inf}^{inf} [1 - s^3 / (s^2 + 1)^{3/2}] exp(y - q exp(y)) dy -> 2 as q -> 0+!
    #    For y >= 0 (eps = exp(-2y) <= 1), rewrite 1 - (1 + eps)^{-3/2} = eps(3 + 3 eps + eps^2) / ((1+eps)^{3/2}((1+eps)^{3/2}+1))
    #    to eliminate floating-point cancellation at large y completely.
    def eval_pow_deficit_over_q(qv, n_panels):
        y_hi = max(35.0, math.log(45.0 / qv))
        y, wy = make_composite_gl(-38.0, y_hi, n_panels, 24)
        s = np.exp(y)
        eps = np.exp(-2.0 * np.maximum(y, 0.0))
        one_m = np.where(
            y >= 0.0,
            (eps * (3.0 + 3.0 * eps + eps * eps)) / (((1.0 + eps) ** 1.5) * (((1.0 + eps) ** 1.5) + 1.0)),
            1.0 - (s**3) / ((1.0 + s * s) ** 1.5),
        )
        arg = np.minimum(qv * s, 700.0)
        return float(np.sum(wy * one_m * np.exp(y - arg)))

    q_pow_list = [1e-1, 1e-2, 1e-3, 1e-4, 1e-5]
    q2_K5_pow = []
    deficit_over_q = []
    pow_cf_diffs = []
    for qv in q_pow_list:
        df_c = eval_pow_deficit_over_q(qv, 16)
        df_f = eval_pow_deficit_over_q(qv, 32)
        pow_cf_diffs.append(abs(df_f - df_c))
        deficit_over_q.append(df_f)
        q2_K5_pow.append(1.0 - qv * df_f)
    max_pow_cf_diff = max(pow_cf_diffs)

    # 4. Brane-restriction k_w integral observation:
    #    int_{-inf}^{inf} (dk_w / (2 pi)) (Q^2 + k_w^2)^{-3/2} = 1 / (pi Q^2) (exact for Q = 1 -> 1/pi)!
    th_b, wth_b = make_composite_gl(-0.5 * math.pi, 0.5 * math.pi, 8, 24)
    brane_kw_int = float(np.sum(wth_b * np.cos(th_b))) / (2.0 * math.pi)
    brane_kw_err = abs(brane_kw_int - (1.0 / math.pi))

    record_check(
        checks,
        "C1_4p1D_bulk_link_moment_obstruction_and_powerlaw_sharpness",
        (
            v5_z < 3.0
            and gamma_mom_err < 1e-13
            and rel_lorentz_pos < 1e-12
            and rel_lorentz_sub < 1e-12
            and abs(slope_pos + 3.0) < 1e-5
            and abs(slope_sub + 1.0) < 1e-4
            and coeff_pos_err < 1e-6
            and coeff_sub_err < 1e-4
            and max_pow_cf_diff < 1e-11
            and abs(deficit_over_q[-1] - 2.0) < 5e-4
            and abs(q2_K5_pow[-1] - 1.0) < 3e-5
            and brane_kw_err < 1e-14
        ),
        (
            f"5D V5(2) MC={v5_mc:.5f} vs exact pi^2/5={v5_exact:.5f} (z={v5_z:.2f}); Gamma-moment err={gamma_mom_err:.2e}; "
            f"spacelike vs analytic-tail Laplace rel err=({rel_lorentz_pos:.2e}, {rel_lorentz_sub:.2e}); "
            f"finite-moment bulk IR slopes: positive f5={slope_pos:.6f} (-3: 1/(-z)^{{3/2}}), M1=0/M3!=0 f5={slope_sub:.6f} (-1: 1/(-z)^{{1/2}}); "
            f"counterexample (divergent-M3 1/tau^3): resolved F(1e-5)={q2_K5_pow[-1]:.8f}, (1-F)/q={deficit_over_q[-1]:.6f} "
            f"(exact ->2.0, cf diff={max_pow_cf_diff:.2e}); brane k_w-integral gives Q^(-2)/pi (err={brane_kw_err:.1e})"
        ),
        metric={"slope_pos": slope_pos, "slope_sub": slope_sub, "pow_deficit_over_q_1e_minus_5": deficit_over_q[-1]},
    )

    return {
        "V5_T2_exact": v5_exact,
        "V5_T2_mc": v5_mc,
        "V5_T2_mc_zscore": v5_z,
        "analytic_gamma_moments": {
            "M1_pos": M1_pos_exact,
            "M3_pos": M3_pos_exact,
            "M4_pos": M4_pos_exact,
            "alpha_exact_5_over_2_c5": alpha_exact,
            "M3_sub": M3_sub_exact,
            "max_quad_vs_gamma_err": gamma_mom_err,
        },
        "spacelike_vs_laplace_rel_err_pos": rel_lorentz_pos,
        "spacelike_vs_laplace_rel_err_M1zero": rel_lorentz_sub,
        "positive_kernel_IR_log_slope": slope_pos,
        "M1zero_kernel_IR_log_slope": slope_sub,
        "positive_coeff_4pi2_M1_rel_err": coeff_pos_err,
        "M1zero_coeff_neg2pi2_M3_rel_err": coeff_sub_err,
        "divergent_M3_powerlaw_counterexample_q2_K5": dict(zip([f"q={q:g}" for q in q_pow_list], q2_K5_pow)),
        "divergent_M3_powerlaw_deficit_over_q": dict(zip([f"q={q:g}" for q in q_pow_list], deficit_over_q)),
        "divergent_M3_powerlaw_cf_diff": max_pow_cf_diff,
        "brane_kw_integral_Q1_err": brane_kw_err,
    }


# ==============================================================================
# Section D: Real Discrete 3+1D Finite-Diamond Responses & 1+1D Maxima Control
# ==============================================================================
def sample_4d_diamond(rng, T, rho=1.0):
    V4 = C4 * (T**4)
    N = int(rng.poisson(rho * V4))
    if N == 0:
        return np.empty((0, 4), dtype=np.float64)
    chunks = []
    got = 0
    while got < N:
        b = max(1024, (N - got) * 16)
        tc = rng.uniform(-0.5 * T, 0.5 * T, size=b)
        xc = rng.uniform(-0.5 * T, 0.5 * T, size=(b, 3))
        ok = np.linalg.norm(xc, axis=1) <= (0.5 * T - np.abs(tc))
        chunks.append(np.column_stack([tc[ok], xc[ok]]))
        got += int(np.sum(ok))
    X = np.vstack(chunks)[:N]
    X = X[np.argsort(X[:, 0])]
    return X


def run_section_d_discrete_diamonds(checks, rng):
    print("\n=== Section D: Real Discrete 3+1D Finite-Diamond Impulses & 1+1D Maxima Control ===")

    # 1. Real 3+1D finite diamonds at rho = 1, T in [6, 8, 10, 12] (4 trials at T = 12!)
    #    Compare against BOTH:
    #      (a) Exact GLOBAL smooth timelike 4D Klein-Gordon bound: sup_{tau > 0} |(m/(4 pi tau)) J_1(m tau)| = m^2 / (8 pi),
    #          applied to ALL targets t > 0 (no proper-time cut required!).
    #      (b) Proper-time-filtered comparison strictly enforcing tau(0 -> i) >= 2.5 on BOTH discrete targets
    #          and the continuum 4D KG envelope!
    tau_cut = 2.5
    diamond_rows = []
    T_specs = [(6.0, 6), (8.0, 5), (10.0, 4), (12.0, 4)]
    for T, n_tr in T_specs:
        Ns_tr = []
        m0_vals, m4_vals, m9_vals, m9_taucut_vals = [], [], [], []
        for _ in range(n_tr):
            X = sample_4d_diamond(rng, T, rho=1.0)
            N = len(X)
            Ns_tr.append(N)
            if N < 2:
                m0_vals.append(0.0)
                m4_vals.append(0.0)
                m9_vals.append(0.0)
                m9_taucut_vals.append(0.0)
                continue
            dt = X[:, 0:1] - X[None, :, 0]
            dr2 = np.sum((X[:, None, 1:] - X[None, :, 1:]) ** 2, axis=2)
            C = (dt > 0.0) & ((dt * dt) > dr2)
            C_f = C.astype(np.float64)
            L = (C & ((C_f @ C_f) < 0.5)).astype(np.float64)
            K0 = A4 * L
            top = X[:, 0] > 0.0
            # Proper time from source event 0 to each event i in its causal future
            dt0 = X[:, 0] - X[0, 0]
            dr2_0 = np.sum((X[:, 1:] - X[0, 1:]) ** 2, axis=1)
            tau2_0 = dt0 * dt0 - dr2_0
            top_taucut = top & (dt0 > 0.0) & (tau2_0 >= tau_cut * tau_cut)

            col_m0 = K0[:, 0]
            col_m4 = solve_triangular(np.eye(N) + 4.0 * K0, col_m0, lower=True, unit_diagonal=True)
            col_m9 = solve_triangular(np.eye(N) + 9.0 * K0, col_m0, lower=True, unit_diagonal=True)
            m0_vals.append(float(np.max(np.abs(col_m0[top]))) if np.any(top) else 0.0)
            m4_vals.append(float(np.max(np.abs(col_m4[top]))) if np.any(top) else 0.0)
            m9_vals.append(float(np.max(np.abs(col_m9[top]))) if np.any(top) else 0.0)
            m9_taucut_vals.append(float(np.max(np.abs(col_m9[top_taucut]))) if np.any(top_taucut) else 0.0)
        diamond_rows.append(
            {
                "T": T,
                "n_trials": n_tr,
                "mean_N": float(np.mean(Ns_tr)),
                "m0_median_top_max": float(np.median(m0_vals)),
                "m4_median_top_max": float(np.median(m4_vals)),
                "m9_median_top_max": float(np.median(m9_vals)),
                "m9_median_tau_ge_2p5_max": float(np.median(m9_taucut_vals)),
                "m9_min_top_max": float(np.min(m9_vals)),
                "m9_max_top_max": float(np.max(m9_vals)),
            }
        )

    kg4_m9_global_bound = 9.0 / (8.0 * math.pi)
    tau_env = np.linspace(tau_cut, 12.0, 2000)
    kg4_m9_taucut_env = float(np.max(np.abs((3.0 / (4.0 * math.pi * tau_env)) * j1(3.0 * tau_env))))
    m0_const_err = max(abs(r["m0_median_top_max"] - A4) for r in diamond_rows)
    m9_T6 = diamond_rows[0]["m9_median_top_max"]
    m9_T12 = diamond_rows[-1]["m9_median_top_max"]
    m9_T12_taucut = diamond_rows[-1]["m9_median_tau_ge_2p5_max"]
    m4_T6 = diamond_rows[0]["m4_median_top_max"]
    m4_T12 = diamond_rows[-1]["m4_median_top_max"]

    record_check(
        checks,
        "D1_discrete_3p1D_diamond_massless_bounded_vs_large_massive_response",
        (
            m0_const_err < 1e-12
            and m4_T12 > 15.0 * m4_T6
            and m9_T12 > 100.0 * m9_T6
            and m9_T12 > 100.0 * kg4_m9_global_bound
            and m9_T12_taucut > 500.0 * kg4_m9_taucut_env
        ),
        (
            f"Real 3+1D diamonds T=[6,8,10,12] (n_tr=[6,5,4,4], mean N={[round(r['mean_N']) for r in diamond_rows]}): "
            f"m=0 impulse entries identically 0 or a4={A4:.5f} (err={m0_const_err:.1e}); "
            f"m^2=4 medians={[round(r['m4_median_top_max'], 3) for r in diamond_rows]}; "
            f"m^2=9 all-top medians={[round(r['m9_median_top_max'], 2) for r in diamond_rows]} "
            f"(T=12 exceeds global KG bound 9/(8pi)={kg4_m9_global_bound:.4f} by {m9_T12 / kg4_m9_global_bound:.1f}x); "
            f"enforced tau>=2.5 T=12 median={m9_T12_taucut:.2f} vs 2000-pt grid KG(tau>=2.5)={kg4_m9_taucut_env:.4f} "
            f"({m9_T12_taucut / kg4_m9_taucut_env:.0f}x; finite-sample realization maxima, not an infinite-volume proof)"
        ),
        metric={
            "m4_T12": m4_T12,
            "m9_T12": m9_T12,
            "m9_T12_taucut": m9_T12_taucut,
            "kg4_m9_global_bound": kg4_m9_global_bound,
            "kg4_m9_taucut_env": kg4_m9_taucut_env,
        },
    )

    # 2. Honest 1+1D single-realization maxima control (rho = 1, T in [10, 20, 30]):
    #    Distinguishes single-realization maxima over the whole diamond from the bounded fixed-endpoint
    #    ensemble mean E[K_R(x,y)] = (1/2) J_0(m tau).
    ctrl_2d = []
    for T in (10.0, 20.0, 30.0):
        sub_vals, sup_vals, m0_2d = [], [], []
        for _ in range(8):
            N2 = int(rng.poisson(0.5 * T * T))
            if N2 < 2:
                m0_2d.append(0.0)
                sub_vals.append(0.0)
                sup_vals.append(0.0)
                continue
            u = rng.uniform(0.0, T / math.sqrt(2.0), size=N2)
            v = rng.uniform(0.0, T / math.sqrt(2.0), size=N2)
            ord_i = np.argsort(u + v)
            u, v = u[ord_i], v[ord_i]
            C2 = ((u[:, None] > u[None, :]) & (v[:, None] > v[None, :])).astype(np.float64)
            K0_2 = 0.5 * C2
            c0 = K0_2[:, 0]
            c_sub = solve_triangular(np.eye(N2) + 0.25 * K0_2, c0, lower=True, unit_diagonal=True)
            c_sup = solve_triangular(np.eye(N2) + 4.0 * K0_2, c0, lower=True, unit_diagonal=True)
            m0_2d.append(float(np.max(np.abs(c0))))
            sub_vals.append(float(np.max(np.abs(c_sub))))
            sup_vals.append(float(np.max(np.abs(c_sup))))
        ctrl_2d.append(
            {
                "T": T,
                "m0_median_max": float(np.median(m0_2d)),
                "m2_0p25_median_max": float(np.median(sub_vals)),
                "m2_4p0_median_max": float(np.median(sup_vals)),
            }
        )

    sub_t30 = ctrl_2d[-1]["m2_0p25_median_max"]
    sup_t30 = ctrl_2d[-1]["m2_4p0_median_max"]
    record_check(
        checks,
        "D2_1p1D_realization_maxima_subUV_vs_superUV_sign_problem",
        (
            abs(ctrl_2d[-1]["m0_median_max"] - 0.5) < 1e-12
            and sub_t30 < 5.0
            and sup_t30 > 1e5
        ),
        (
            f"1+1D medians of single-realization maxima (rho=1, T=[10,20,30]): "
            f"m=0 entries 0 or 0.5; sub-UV m^2=0.25 medians={[round(r['m2_0p25_median_max'], 3) for r in ctrl_2d]}; "
            f"super-UV m^2=4.0 medians={[f'{r['m2_4p0_median_max']:.2e}' for r in ctrl_2d]} "
            f"(realization maxima grow sharply at large m^2/rho even though the fixed-endpoint 1+1D ensemble mean (1/2)J_0(m tau) is bounded)"
        ),
        metric={"sub_t30": sub_t30, "sup_t30": sup_t30},
    )

    return {
        "discrete_4d_diamonds": diamond_rows,
        "continuum_4d_kg_m9_global_bound": kg4_m9_global_bound,
        "continuum_4d_kg_m9_tau_ge_2p5_envelope": kg4_m9_taucut_env,
        "control_1p1D_realization_maxima": ctrl_2d,
    }


def main():
    t0 = time.time()
    print("Probe Step 5 (Track 1 / Path 1 in True 3+1D & 4+1D): IR-Massless Causal Links & Emergent Mass Tests")
    rng = np.random.default_rng(202612085)
    checks = []

    K0_c, K0_f = make_K0_4d_evaluators()
    sec_a = run_section_a_chiral_zigzag(checks, K0_c, K0_f)
    sec_b = run_section_b_massless_trapping(checks, K0_c, K0_f)
    sec_c = run_section_c_5d_link_obstruction(checks, rng)
    sec_d = run_section_d_discrete_diamonds(checks, rng)

    n_pass = sum(1 for c in checks if c["passed"])
    n_total = len(checks)
    elapsed = time.time() - t0
    cmap = {c["name"]: bool(c["passed"]) for c in checks}

    def status_if(ok, pass_val, fail_val="undetermined"):
        return pass_val if ok else fail_val

    ok_a = (
        cmap["A1_3p1D_chiral_zigzag_UHP_runaway_is_2x_worse_than_scalar"]
        and cmap["A2_chiral_zigzag_volterra_explosion_vs_continuum_cos_control"]
    )
    ok_b1 = cmap["B1_3p1D_massless_prescribed_kz_branch_pole_and_K0_zeros"]
    ok_b2 = cmap["B2_3p1D_planar_mirror_wall_UHP_runaway_above_lambda_c"]
    ok_c1 = cmap["C1_4p1D_bulk_link_moment_obstruction_and_powerlaw_sharpness"]
    ok_d1 = cmap["D1_discrete_3p1D_diamond_massless_bounded_vs_large_massive_response"]

    verdicts = {
        "3p1D_chiral_zigzag_dirac_on_K0": {
            "exact_lorentz_invariance_of_continuum_dispersion": status_if(ok_a, "by_construction"),
            "massive_continuum_averaged_stability": status_if(ok_a, "fail"),
            "finding": status_if(
                ok_a,
                "UHP runaway pole Im(w) = +(sqrt(6)/2) m^3 - (6/pi) m^5 ln(m^2) + O(m^5), 2x worse than scalar at leading order",
            ),
        },
        "3p1D_prescribed_spatial_momentum_on_free_K0": {
            "free_K0_pole_free_off_real_cut": status_if(ok_b1, "pass"),
            "branch_point_pole_remains_real_for_prescribed_kz": status_if(ok_b1, "pass"),
            "K0_complex_zeros_found_near_25p38_pm_3p80i": status_if(ok_b1, "pass"),
            "global_zero_count_outside_R120": "undetermined",
            "microscopic_confinement_mechanism": "undetermined",
        },
        "3p1D_planar_delta_wall_on_K0": {
            "wall_stability_above_lambda_c": status_if(ok_b2, "fail"),
            "tracked_branch_UHP_crossing_above_lambda_c": status_if(ok_b2, "observed"),
            "weak_wall_lam_1p5_3p4_scanned_uhp_semicircle_heuristic": status_if(ok_b2, "pass"),
            "global_stability_for_all_lambda_lt_lambda_c": "undetermined",
            "imposed_dirichlet_boundary_spectrum": "undetermined",
        },
        "4p1D_d5_bulk_link_propagator_K0": {
            "finite_moment_bulk_single_kw_1_over_z_pole": status_if(ok_c1, "fail"),
            "slow_powerlaw_divergent_M3_recovers_1_over_z": status_if(ok_c1, "observed"),
            "brane_trapping_under_specified_transverse_operator": "undetermined",
        },
        "3p1D_discrete_finite_diamond_realizations": {
            "massless_m0_impulse_entries_bounded_by_a4": status_if(ok_d1, "pass"),
            "m9_T12_median_exceeds_global_KG_bound": status_if(ok_d1, "observed"),
            "infinite_volume_single_realization_asymptotics": "undetermined",
        },
    }

    summary = {
        "probe": "probe5_3d_massless_causal_mass",
        "run_valid": (n_pass == n_total),
        "checks_passed": n_pass,
        "checks_total": n_total,
        "elapsed_seconds": round(elapsed, 3),
        "verdicts": verdicts,
        "checks": checks,
        "section_A_chiral_zigzag": sec_a,
        "section_B_massless_trapping": sec_b,
        "section_C_5d_obstruction": sec_c,
        "section_D_discrete_diamonds": sec_d,
    }

    os.makedirs(os.path.dirname(RESULTS_PATH), exist_ok=True)
    with open(RESULTS_PATH, "w", encoding="utf-8") as fh:
        json.dump(summary, fh, indent=2)

    print(f"\n=== SUMMARY: {n_pass}/{n_total} checks PASS | run_valid={summary['run_valid']} | {elapsed:.2f}s ===")
    print(f"Results written to: {RESULTS_PATH}")
    return 0 if summary["run_valid"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
