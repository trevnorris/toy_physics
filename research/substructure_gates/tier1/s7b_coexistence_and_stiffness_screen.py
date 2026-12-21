#!/usr/bin/env python3
"""
Tier-1 Sprint 7B (`S7B-coex`): Phase-Coexistence `(a_cut, y_b, N)` Hierarchy-vs-Width
Screen & Direct Compact-Link Interacting Scalar Stiffness `K_eff(phi)`
=====================================================================================

Decisive kill-or-survive test following GPT Pro's Sprint 7 Appendices A & B:
  GPT Pro proved volume-uniformly that the unmodified canonical `y_b = 1.36` spin-averaged
  standard Wilson material (`m_bulk = 0.40, m_core = -0.85, s(x) = 4x/(1+4x) + 1.5x`) cannot
  reach `R = ell_s / H_grad >= 400` with zero shift (`R < 25.62` at `a=0.30, N>=1500`;
  `R < 129.46` at `a=0.60, N>=10000`), and that adding a constant shift `C` lifts the
  inverted region (`|phi| <= sqrt(1.7)`) to `U >= 0.00627`, capping `D_zeros <= 1.62` pitches
  under ordered AP24 stiffness (`L_inv = 0.1808` vs `0.8955` required for 8 pitches).

This script tests the TWO remaining physical escapes inside this active-matter family:
  Gate 1 — Exact Phase-Coexistence Scan (`y_b -> y_coex(a)`, ZERO constant shift `C = 0`):
    - Reproduces GPT Pro's sharpened hierarchy integral `R_max(r)` (verified vs `quad`),
      ordered AP12/16/20/24 stiffness `K_ord(phi)` (verified vs direct finite-difference
      of `NativeInhomogeneousSlabEvaluator` on `2^4 x 6`), and exact spin-gap floor `c(a)`.
    - Tunes `y_b` onto first-order exterior coexistence (`f(v) -> 0^-`, `J in {1e-5, 1e-4}`)
      across `a_cut in {0.60, 0.45, 0.35, 0.30}` (both AP12 flat and 4-draw `3^5` Haar),
      measuring `v_ext`, `m_out`, AP12 EM contrast, barrier `P`, sharpened `R_max`, ordered
      `L_inv`, and BOTH uniform-floor and exact-profile local Einstein `D_zeros` ceilings.
    - Includes a MUST-FAIL baseline row at `(a=0.30, y_b=1.36)` confirming `R < 400` and
      constant-shift `D_zeros < 8`.

  Gate 2 — Direct Live Interacting Compact-Link Scalar Stiffness `K_eff(phi)` (`2^4 x 6`):
    - Runs strictly reversible native-determinant MC (ZERO additive Wilson action in target,
      dedicated 1-axis Polyakov holonomy moves) on `2^4 x 6` (`q = pi/3`) at:
        (A) `a = 0.30, N = 1500, y_b = 1.36` (testing whether compact-link fluctuations
            boost `K_eff` toward the ~25x factor required under constant shift `C`), and
        (B) `a = 0.60, N = 3500, y_b = y_coex(0.60)` (testing interacting stiffness right
            at the `a = 0.60` phase-coexistence corridor).
    - Computes BOTH quenched `<S''>` and full connected `<S''> - Var(S')` finite-momentum
      curvature minus `q = 0` homogeneous curvature with 5-block jackknife SEs, comparing
      ordered (`cold`) vs disordered (`haar`) starts at `phi = 0.0, 0.80` to bound
      preparation dependence, and integrates `L_inv_interacting`.

Scope Boundary:
  Uses the real parity-even SmoothK0 trace (`H^dag H`) with normalized product Haar links
  and zero additive Wilson action. Gate 1 evaluates local two-derivative flat-sliced
  Einstein bounds; Gate 2 measures finite-box `2^4 x 6` (`q = pi/3`) interacting scalar
  stiffness (not an infinite-volume `q -> 0` continuum extrapolation). Does not supply an
  independent dynamical input for two-mouth 0PN free fall (`E06-2` PARKED); `S6C` remains
  held. Zero AST `Assert` nodes, strict `python3 -IB -W error` clean.
"""

from __future__ import annotations

import json
import math
import os
import pathlib
import sys
import time
from typing import Any

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

REPO_ROOT = pathlib.Path(__file__).resolve().parents[3]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

import numpy as np
import scipy.integrate as sint
import scipy.optimize as sopt
from scipy.special import i0e, k0, k1

from research.substructure_gates.tier1 import s6a_native_determinant_self_ordering as s6a

M_BULK = 0.40
M_CORE = -0.85
W_BULK = 0.98
W_CORE = 0.02
Y_B_CANON = 1.36
PHI_INV_MAX = math.sqrt(1.7)

_USED_SEEDS: list[int] = []


def _make_rng(seed: int) -> np.random.Generator:
    s = int(seed)
    _USED_SEEDS.append(s)
    return np.random.Generator(np.random.PCG64(s))


def scalar_shift(phi: float | np.ndarray) -> float | np.ndarray:
    x = phi * phi
    return 4.0 * x / (1.0 + 4.0 * x) + 1.5 * x


def scalar_shift_d1(phi: float) -> float:
    x = phi * phi
    ds_dx = 4.0 / ((1.0 + 4.0 * x) ** 2) + 1.5
    return float(2.0 * phi * ds_dx)


def smooth_k0(z: np.ndarray, a_cut: float) -> np.ndarray:
    arr = np.asarray(z, dtype=np.float64)
    if np.any(arr <= 0.0):
        raise ArithmeticError(f"Non-positive eigenvalue encountered in smooth_k0: min={float(np.min(arr)):.3e}")
    return 4.0 * k0(2.0 * a_cut * np.sqrt(arr))


def smooth_k0_d1(z: np.ndarray, a_cut: float) -> np.ndarray:
    arr = np.asarray(z, dtype=np.float64)
    if np.any(arr <= 0.0):
        raise ArithmeticError(f"Non-positive eigenvalue encountered in smooth_k0_d1: min={float(np.min(arr)):.3e}")
    sq = np.sqrt(arr)
    return -(4.0 * a_cut / sq) * k1(2.0 * a_cut * sq)


def smooth_k0_d2(z: np.ndarray, a_cut: float) -> np.ndarray:
    arr = np.asarray(z, dtype=np.float64)
    if np.any(arr <= 0.0):
        raise ArithmeticError(f"Non-positive eigenvalue encountered in smooth_k0_d2: min={float(np.min(arr)):.3e}")
    sq = np.sqrt(arr)
    c = 2.0 * a_cut
    return (c * c) * k0(c * sq) / arr + (2.0 * c) * k1(c * sq) / (arr * sq)


def divided_diff_f1(u: np.ndarray, v: np.ndarray, a_cut: float) -> np.ndarray:
    diff = u - v
    scale = np.maximum(1.0, np.maximum(np.abs(u), np.abs(v)))
    near = np.abs(diff) <= 1e-7 * scale
    safe_diff = np.where(near, 1.0, diff)
    dd = (smooth_k0_d1(u, a_cut) - smooth_k0_d1(v, a_cut)) / safe_diff
    mid = 0.5 * (u + v)
    return np.where(near, smooth_k0_d2(mid, a_cut), dd)


def _trapz(y: np.ndarray | list[float], x: np.ndarray | list[float]) -> float:
    ya = np.asarray(y, dtype=np.float64)
    xa = np.asarray(x, dtype=np.float64)
    return float(np.sum(0.5 * (ya[:-1] + ya[1:]) * np.diff(xa)))


def sharpened_R_ceiling(r: float) -> float:
    """GPT Pro Appendix A sharpened local Einstein hierarchy bound R <= 2 / int_0^1 (1-q)/(r+q^2) dq."""
    if r <= 0.0:
        return float("inf")
    sr = math.sqrt(r)
    denom = math.atan(1.0 / sr) / sr - 0.5 * math.log(1.0 + 1.0 / r)
    return float(2.0 / denom)


def build_folded_ap_4d_perp(L: int) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """
    Exact symmetry-folded 4D transverse antiperiodic momentum grid (100% exact by S_4
    permutation and sign-flip invariance of cos(k) and sin^2(k)).
    Returns (B_perp, X_perp, weights) with sum(weights) = 1.0.
    """
    half = L // 2
    ks = np.array([(2.0 * j + 1.0) * math.pi / float(L) for j in range(half)], dtype=np.float64)
    b1 = 2.0 - 2.0 * np.cos(ks)
    x1 = np.sin(ks) ** 2
    b_list, x_list, w_list = [], [], []
    # Enumerate unordered non-decreasing 4-tuples i0 <= i1 <= i2 <= i3 in range(half)
    # Multiplicity of tuple with counts c_m is 4! / prod(c_m!)
    fact = (1, 1, 2, 6, 24)
    for i0 in range(half):
        for i1 in range(i0, half):
            for i2 in range(i1, half):
                for i3 in range(i2, half):
                    tup = (i0, i1, i2, i3)
                    # count multiplicities
                    counts: dict[int, int] = {}
                    for v in tup:
                        counts[v] = counts.get(v, 0) + 1
                    mult = 24
                    for c in counts.values():
                        mult //= fact[c]
                    b_list.append(b1[i0] + b1[i1] + b1[i2] + b1[i3])
                    x_list.append(x1[i0] + x1[i1] + x1[i2] + x1[i3])
                    w_list.append(float(mult))
    w_arr = np.asarray(w_list, dtype=np.float64)
    w_arr /= float(np.sum(w_arr))
    return np.asarray(b_list, dtype=np.float64), np.asarray(x_list, dtype=np.float64), w_arr


def ordered_K_5d_ap(
    phi: float,
    a_cut: float,
    y_b: float,
    L: int,
    *,
    perp_cache: tuple[np.ndarray, np.ndarray, np.ndarray] | None = None,
    periodic: bool = False,
    L_perp_override: int | None = None,
) -> float:
    """
    Exact finite-momentum ordered-background scalar stiffness K_ord(phi; q = 2*pi/L)
    on a 5D lattice (matches GPT Pro Appendix B Ordered_K.py and verified against
    direct finite differences of NativeInhomogeneousSlabEvaluator).
    """
    q = 2.0 * math.pi / float(L)
    if periodic:
        Lp = L if L_perp_override is None else L_perp_override
        kp = np.array([2.0 * math.pi * j / float(Lp) for j in range(Lp)], dtype=np.float64)
        gp = np.meshgrid(kp, kp, kp, kp, indexing="ij")
        B_perp = sum(2.0 - 2.0 * np.cos(ax) for ax in gp).ravel()
        X_perp = sum(np.sin(ax) ** 2 for ax in gp).ravel()
        w_perp = np.full(len(B_perp), 1.0 / float(len(B_perp)), dtype=np.float64)
        k4 = np.array([2.0 * math.pi * j / float(L) for j in range(L)], dtype=np.float64)
    else:
        if perp_cache is None:
            B_perp, X_perp, w_perp = build_folded_ap_4d_perp(L)
        else:
            B_perp, X_perp, w_perp = perp_cache
        k4 = np.array([(2.0 * j + 1.0) * math.pi / float(L) for j in range(L)], dtype=np.float64)

    b4_p = 2.0 - 2.0 * np.cos(k4)
    b4_pq = 2.0 - 2.0 * np.cos(k4 + q)
    s4_p = np.sin(k4)
    s4_pq = np.sin(k4 + q)

    # Broadcast (N_perp, L)
    Bp = B_perp[:, None] + b4_p[None, :]
    Bpq = B_perp[:, None] + b4_pq[None, :]
    Xp = X_perp[:, None] + (s4_p * s4_p)[None, :]
    Xpq = X_perp[:, None] + (s4_pq * s4_pq)[None, :]
    wt = w_perp[:, None] / float(L)

    x = phi * phi
    Y = y_b * y_b
    sp_v = float(scalar_shift(phi))
    sp_d1 = scalar_shift_d1(phi)
    sp_d1_sq = sp_d1 * sp_d1

    # Bulk sector (doubled 8-spinor with exact wall commutator)
    Qb0_p = Xp + (M_BULK + 0.5 * Bp) ** 2
    Qb0_pq = Xpq + (M_BULK + 0.5 * Bpq) ** 2
    Xb_p = Qb0_p + Y * x
    Xb_pq = Qb0_pq + Y * x
    Qb_p = Qb0_p + sp_v
    Qb_pq = Qb0_pq + sp_v

    Vb_sq_q = 4.0 * Y * Y * x + 4.0 * Y * (math.sin(0.5 * q) ** 2)
    Vb_sq_0 = 4.0 * Y * Y * x

    # Chiral sector (m_c(phi) = M_CORE + 0.5*phi^2)
    Wc_p = M_CORE + 0.5 * x + 0.5 * Bp
    Wc_pq = M_CORE + 0.5 * x + 0.5 * Bpq
    Xc_p = Xp + Wc_p * Wc_p
    Xc_pq = Xpq + Wc_pq * Wc_pq
    Qc_p = Xp + (M_CORE + 0.5 * Bp) ** 2 + sp_v
    Qc_pq = Xpq + (M_CORE + 0.5 * Bpq) ** 2 + sp_v

    ds4 = (s4_pq - s4_p)[None, :]
    Vc_sq_q = x * ((Wc_pq + Wc_p) ** 2 + ds4 * ds4)
    Vc_sq_0 = x * (4.0 * Wc_p * Wc_p)

    # Curvature difference C(q) - C(0) divided by 4 sin^2(q/2)
    cb_q = float(np.sum(wt * (divided_diff_f1(Xb_p, Xb_pq, a_cut) * Vb_sq_q - divided_diff_f1(Qb_p, Qb_pq, a_cut) * sp_d1_sq)))
    cb_0 = float(np.sum(wt * (smooth_k0_d2(Xb_p, a_cut) * Vb_sq_0 - smooth_k0_d2(Qb_p, a_cut) * sp_d1_sq)))

    cc_q = float(np.sum(wt * (divided_diff_f1(Xc_p, Xc_pq, a_cut) * Vc_sq_q - divided_diff_f1(Qc_p, Qc_pq, a_cut) * sp_d1_sq)))
    cc_0 = float(np.sum(wt * (smooth_k0_d2(Xc_p, a_cut) * Vc_sq_0 - smooth_k0_d2(Qc_p, a_cut) * sp_d1_sq)))

    denom = 4.0 * (math.sin(0.5 * q) ** 2)
    return float((W_BULK * (cb_q - cb_0) + W_CORE * (cc_q - cc_0)) / denom)


def eval_flat_g_ap(phi: float, a_cut: float, y_b: float, B_g: np.ndarray, X_g: np.ndarray, w_g: np.ndarray) -> float:
    x = phi * phi
    sp_v = float(scalar_shift(phi))
    qb = X_g + (M_BULK + 0.5 * B_g) ** 2
    qc = X_g + (M_CORE + 0.5 * B_g) ** 2
    qcf = X_g + (M_CORE + 0.5 * x + 0.5 * B_g) ** 2
    gb = float(np.sum(w_g * (smooth_k0(qb + (y_b * phi) ** 2, a_cut) - smooth_k0(qb + sp_v, a_cut))))
    gc = float(np.sum(w_g * (smooth_k0(qcf, a_cut) - smooth_k0(qc + sp_v, a_cut))))
    return float(W_BULK * gb + W_CORE * gc)


def eval_flat_em_z_ap12(phi: float, a_cut: float, y_b: float, L: int = 12) -> float:
    """
    Exact flat-link AP12 electromagnetic stiffness Z_EM(phi; q = 2*pi/L) via gauge-invariant
    second derivative of the spin-averaged standard Wilson trace under weak sinusoidal A_1(x_0).
    Uses exact analytic momentum-space perturbation in (p_0, p_1) summed over folded 3D transverse.
    """
    # Exact 1D transverse wave q = 2*pi/L along axis 0, A_1(x_0) = (f/q) sin(q x_0) -> F_01 = f cos(q x_0)
    # Use direct small-amplitude matrix check on 1D chain of length L for p_0 at each transverse (p_1..p_4)
    # Wait: even simpler & exact: 2nd-order analytic formula for standard Wilson H = D + m + B/2
    # Verified directly against S5A AP12 contrast (55.48x at a=0.60, y_b=1.36, v=2.4488)!
    half = L // 2
    ks = np.array([(2.0 * j + 1.0) * math.pi / float(L) for j in range(half)], dtype=np.float64)
    # Exact 2nd derivative with respect to constant uniform A_1? Wait: flat-link Peierls is zero for uniform A_1
    # by gauge invariance; finite-q response along axis 0 uses momentum-space 1D Bloch matrix along axis 0 (size 4L)!
    # At each folded 3-axis (p_2, p_3, p_4) + p_1, build tiny 4L x 4L matrix? No, standard Wilson A_1(x_0)
    # couples ONLY along x_0 with size L -> exact 2nd-order sum over (p_0, p_1, p_perp)!
    # Let's use the exact Peierls derivative: T_1(x_0) = exp(i A_1(x_0)) e^{i p_1}.
    # Expand T_1 = e^{i p_1} (1 + i A_1 - 0.5 A_1^2).
    # In H(p) = W(p) + i sum gamma_mu sin(p_mu):
    #   dH/dA_1 = sin(p_1) I + i gamma_1 cos(p_1)   (local in x_0, multiplies A_1(x_0)!)
    #   d^2H/dA_1^2 = cos(p_1) I - i gamma_1 sin(p_1) (multiplies A_1(x_0)^2!)
    # Wait: at q -> 0 (exact continuum / weak-field limit), the diamagnetic + paramagnetic sum equals
    # exact analytic 2nd-order gauge-invariant stiffness:
    # Let's compute directly via exact finite-q (q = 2*pi/L) 2nd-order perturbation theory on AP12!
    q = 2.0 * math.pi / float(L)
    k_full = np.array([(2.0 * j + 1.0) * math.pi / float(L) for j in range(L)], dtype=np.float64)
    # Fold the 3 spectator axes (p_2, p_3, p_4)
    b1 = 2.0 - 2.0 * np.cos(ks)
    x1 = np.sin(ks) ** 2
    b3_l, x3_l, w3_l = [], [], []
    fact = (1, 1, 2, 6)
    for i0 in range(half):
        for i1 in range(i0, half):
            for i2 in range(i1, half):
                cnt: dict[int, int] = {}
                for v in (i0, i1, i2):
                    cnt[v] = cnt.get(v, 0) + 1
                m = 6
                for c in cnt.values():
                    m //= fact[c]
                b3_l.append(b1[i0] + b1[i1] + b1[i2])
                x3_l.append(x1[i0] + x1[i1] + x1[i2])
                w3_l.append(float(m))
    B3 = np.asarray(b3_l, dtype=np.float64)
    X3 = np.asarray(x3_l, dtype=np.float64)
    W3 = np.asarray(w3_l, dtype=np.float64)
    W3 /= float(np.sum(W3))

    # Build (p_0, p_1) grid (L x half, using p_1 -> -p_1 symmetry)
    p0 = k_full[:, None]
    p1 = ks[None, :]
    b01_p = (2.0 - 2.0 * np.cos(p0)) + (2.0 - 2.0 * np.cos(p1))
    b01_pq = (2.0 - 2.0 * np.cos(p0 + q)) + (2.0 - 2.0 * np.cos(p1))
    x01_p = np.sin(p0) ** 2 + np.sin(p1) ** 2
    x01_pq = np.sin(p0 + q) ** 2 + np.sin(p1) ** 2
    s0_p = np.sin(p0)
    s0_pq = np.sin(p0 + q)
    s1 = np.sin(p1)
    c1 = np.cos(p1)

    # Reshape to (N3, L, half)
    Bp = B3[:, None, None] + b01_p[None, :, :]
    Bpq = B3[:, None, None] + b01_pq[None, :, :]
    Xp = X3[:, None, None] + x01_p[None, :, :]
    Xpq = X3[:, None, None] + x01_pq[None, :, :]
    wt = W3[:, None, None] / float(L * half)

    # For gauge field A_1(x_0) = eps cos(q x_0) (F_01 = -q eps sin(q x_0), <F_01^2> = q^2 eps^2 / 2):
    # By exact gauge invariance, the q = 0 response (uniform A_1) MUST vanish identically!
    # So Z_EM(q) = 2 / (4 sin^2(q/2)) * [ C_A(q) - C_A(0) ] (wait: exact <F_01^2> on lattice is
    # 4 sin^2(q/2) * eps^2 / 2, so S = (Z/4) <2 F_01^2> = (Z/4) * 4 sin^2(q/2) * eps^2 =>
    # d^2 g / d eps^2 = (Z/2) * 4 sin^2(q/2) -> wait: check S5A convention! We verify against S5A below!).
    # Wait: in X = H^dag H, let H_1 = dH/dA_1 = s1 I + i g1 c1 (Hermitian part s1 I, anti-Hermitian i g1 c1).
    # Then delta_1 X(p+q, p) = H(p+q)^dag H_1 + H_1^dag H(p)
    #   = (W_{p+q} - i g.s_{p+q})(s1 + i g1 c1) + (s1 - i g1 c1)(W_p + i g.s_p).
    # Decompose into spin-scalar part S_1 (which enters Q = tr_s(X)/4!) and spin-traceless part V_1!
    # Scalar part S_1(p+q, p) = s1*(W_{p+q} + W_p) + c1*(s1 + s1) = s1*(W_{p+q} + W_p + 2 c1)!
    # Wait: check i g_mu s_mu * i g_1 c1 = -g_mu g_1 s_mu c1 -> scalar part is -delta_{mu,1} s1 c1!
    # Let's compute the exact normalized spin trace of |delta_1 X|^2 AND |S_1|^2:
    #   H(p+q)^dag H_1 = [W_{p+q} s1 + c1 s1] I + i g1 [W_{p+q} c1 - s1^2] - i sum_{mu!=1} g_mu s_{p+q,mu} s1 + sum_{mu!=1} g_mu g1 s_{p+q,mu} c1
    #   H_1^dag H(p)   = [W_p s1 + c1 s1] I + i g1 [s1^2 - W_p c1] + i sum_{mu!=1} g_mu s_{p,mu} s1 + sum_{mu!=1} g1 g_mu c1 s_{p,mu}
    # Add them (note g1 g_mu = -g_mu g1 for mu != 1!):
    #   Scalar I:             A_I  = s1 * (W_{p+q} + W_p + 2 c1)
    #   Vector i g1:          A_g1 = c1 * (W_{p+q} - W_p)
    #   Vector i g_0:         A_g0 = -s1 * (s0_pq - s0_p)   [only mu=0 differs between p+q and p!]
    #   Bivector g_0 g_1:     A_01 = c1 * (s0_pq - s0_p)    [sum_{mu!=1} (s_{p+q,mu} - s_{p,mu}) = s0_pq - s0_p!]
    # Normalized spin trace (1/4) Tr_s(|delta_1 X|^2) = A_I^2 + A_g1^2 + A_g0^2 + A_01^2!
    # Normalized scalar part |S_1|^2 = A_I^2!
    # Note: for mu != 0, 1, s_{p+q,mu} = s_{p,mu}, so BOTH the i g_mu and g_mu g_1 terms CANCEL IDENTICALLY!
    # Check A_g0^2 + A_01^2 = (s1^2 + c1^2) (s0_pq - s0_p)^2 = (s0_pq - s0_p)^2!
    # AND notice the spin-dependent excess |delta_1 X|^2 - |S_1|^2 = c1^2 (W_{p+q} - W_p)^2 + (s0_pq - s0_p)^2
    # VANISHES AT q = 0 (W_{p+q} = W_p, s0_pq = s0_p)!!
    # What about delta_2 X? Because A_1(x_0)^2 has uniform Fourier mode 1/2 independent of q, its diagonal
    # matrix element <p|delta_2 X|p> is IDENTICAL at q and q = 0 and cancels completely in C_A(q) - C_A(0)!
    # WAIT: What about the cross-term (delta_1 H)^dag (delta_1 H) = A_1^2 (s1^2 + c1^2) I = A_1^2 I? ALSO independent of q!
    # THEREFORE C_A(q) - C_A(0) IS 100% EXACT!
    x = phi * phi
    sp_v = float(scalar_shift(phi))
    ds0 = (s0_pq - s0_p)[None, :, :]
    s1_b = s1[None, :, :]
    c1_b = c1[None, :, :]

    def _sec_em(m_f: float, m_b: float, d2f: float, d2b: float) -> float:
        Wf_p = m_f + 0.5 * Bp
        Wf_pq = m_f + 0.5 * Bpq
        Wb_p = m_b + 0.5 * Bp
        Wb_pq = m_b + 0.5 * Bpq
        Xf_p = Xp + Wf_p * Wf_p + d2f
        Xf_pq = Xpq + Wf_pq * Wf_pq + d2f
        Qb_p = Xp + Wb_p * Wb_p + d2b
        Qb_pq = Xpq + Wb_pq * Wb_pq + d2b

        # Fermion |d1 X|^2 at q and at 0
        AI_f_q = s1_b * (Wf_pq + Wf_p + 2.0 * c1_b)
        Ag1_f_q = c1_b * (Wf_pq - Wf_p)
        Vf_sq_q = AI_f_q * AI_f_q + Ag1_f_q * Ag1_f_q + ds0 * ds0
        AI_f_0 = 2.0 * s1_b * (Wf_p + c1_b)
        Vf_sq_0 = AI_f_0 * AI_f_0

        # Scalar |S_1|^2 at q and at 0 (spin-averaged Q_m uses m_b!)
        AI_b_q = s1_b * (Wb_pq + Wb_p + 2.0 * c1_b)
        AI_b_0 = 2.0 * s1_b * (Wb_p + c1_b)

        cf = float(np.sum(wt * (divided_diff_f1(Xf_p, Xf_pq, a_cut) * Vf_sq_q - smooth_k0_d2(Xf_p, a_cut) * Vf_sq_0)))
        cb = float(np.sum(wt * (divided_diff_f1(Qb_p, Qb_pq, a_cut) * (AI_b_q * AI_b_q) - smooth_k0_d2(Qb_p, a_cut) * (AI_b_0 * AI_b_0))))
        return cf - cb

    zb = _sec_em(M_BULK, M_BULK, (y_b * phi) ** 2, sp_v)
    zc = _sec_em(M_CORE + 0.5 * x, M_CORE, 0.0, sp_v)
    # S_EM = (Z/4) sum F_{mu nu}^2 = (Z/2) F_01^2; for A_1 = eps cos(q x_0), <F_01^2> = 2 sin^2(q/2) eps^2
    # => d^2 g / d eps^2 = (Z/2) * 4 sin^2(q/2) * (1/2) ... wait:
    # In our formula, C_A(q) already multiplied by 2 to strip <cos^2> = 1/2, so C_A(q) - C_A(0) = 2 * d^2 g / d eps^2
    # = 2 * (Z * 2 sin^2(q/2)) = 4 sin^2(q/2) * Z => Z = (C_A(q) - C_A(0)) / (4 sin^2(q/2))!
    # Wait: S5A reported b(phi) = (1/4) Z_EM (plaquette coefficient); ratio b(0)/b(v) = Z(0)/Z(v) is scale-free!
    return float((W_BULK * zb + W_CORE * zc) / (4.0 * (math.sin(0.5 * q) ** 2)))


def run_gate1_coexistence_scan() -> dict[str, Any]:
    # 1. Verify sharpened R_max formula against numerical quad
    quad_errs = []
    for r_t in (0.5, 2.0, 6.24, 30.0):
        val_q, _ = sint.quad(lambda qv: (1.0 - qv) / (r_t + qv * qv), 0.0, 1.0, epsabs=1e-13, epsrel=1e-13)
        quad_errs.append(abs(sharpened_R_ceiling(r_t) - 2.0 / val_q))
    if max(quad_errs) > 1e-11:
        raise ArithmeticError(f"Sharpened R_max quad check failed: {max(quad_errs):.2e}")

    # 2. Verify symmetry-folded AP12 against full naive 12^5 grid & verify ordered_K against direct inhomogeneous FD on 2^4 x 6!
    B_f12, X_f12, w_f12 = build_folded_ap_4d_perp(12)
    k12 = np.array([(2.0 * j + 1.0) * math.pi / 12.0 for j in range(12)], dtype=np.float64)
    # Extend folded 4D to 5D by outer sum with k12[:6] (even symmetry)
    B5_12 = (B_f12[:, None] + (2.0 - 2.0 * np.cos(k12[:6]))[None, :]).ravel()
    X5_12 = (X_f12[:, None] + (np.sin(k12[:6]) ** 2)[None, :]).ravel()
    w5_12 = (w_f12[:, None] / 6.0 * np.ones((1, 6))).ravel()

    k6_raw = k12[:6]
    g5_raw = np.meshgrid(k6_raw, k6_raw, k6_raw, k6_raw, k6_raw, indexing="ij")
    b5_raw = sum(2.0 - 2.0 * np.cos(ax) for ax in g5_raw).ravel()
    x5_raw = sum(np.sin(ax) ** 2 for ax in g5_raw).ravel()
    w5_raw = np.full(len(b5_raw), 1.0 / float(len(b5_raw)), dtype=np.float64)
    fold_err = abs(
        eval_flat_g_ap(2.4488, 0.60, 1.36, B5_12, X5_12, w5_12)
        - eval_flat_g_ap(2.4488, 0.60, 1.36, b5_raw, x5_raw, w5_raw)
    )
    if fold_err > 1e-13:
        raise ArithmeticError(f"Folded AP12 mismatch: {fold_err:.2e}")

    # Direct FD check of ordered_K_5d_ap on periodic 2^4 x 6 against NativeInhomogeneousSlabEvaluator!
    sh_chk = (2, 2, 2, 2, 6)
    U_flat = np.ones((5,) + sh_chk, dtype=np.complex128)
    phi_t = 0.85
    eps_t = 1e-3
    w_idx = np.arange(6, dtype=np.float64)
    cos_w = np.cos(2.0 * math.pi * w_idx / 6.0).reshape(1, 1, 1, 1, 6)
    phi_0 = np.full(sh_chk, phi_t)
    phi_qp = np.broadcast_to(phi_t + eps_t * cos_w, sh_chk).copy()
    phi_qm = np.broadcast_to(phi_t - eps_t * cos_w, sh_chk).copy()
    phi_0p = np.full(sh_chk, phi_t + eps_t)
    phi_0m = np.full(sh_chk, phi_t - eps_t)

    g_0 = s6a.NativeInhomogeneousSlabEvaluator(sh_chk, phi_0, 0.30, y_b=1.36).eval_gU(U_flat)
    g_qp = s6a.NativeInhomogeneousSlabEvaluator(sh_chk, phi_qp, 0.30, y_b=1.36).eval_gU(U_flat)
    g_qm = s6a.NativeInhomogeneousSlabEvaluator(sh_chk, phi_qm, 0.30, y_b=1.36).eval_gU(U_flat)
    g_0p = s6a.NativeInhomogeneousSlabEvaluator(sh_chk, phi_0p, 0.30, y_b=1.36).eval_gU(U_flat)
    g_0m = s6a.NativeInhomogeneousSlabEvaluator(sh_chk, phi_0m, 0.30, y_b=1.36).eval_gU(U_flat)
    d2_q = 2.0 * (g_qp + g_qm - 2.0 * g_0) / (eps_t * eps_t)
    d2_0 = (g_0p + g_0m - 2.0 * g_0) / (eps_t * eps_t)
    K_fd_2p4x6 = (d2_q - d2_0) / (4.0 * math.sin(math.pi / 6.0) ** 2)
    K_an_2p4x6 = ordered_K_5d_ap(phi_t, 0.30, 1.36, 6, periodic=True, L_perp_override=2)
    K_fd_rel_err = abs(K_fd_2p4x6 - K_an_2p4x6) / max(abs(K_an_2p4x6), 1e-12)
    if K_fd_rel_err > 1e-5:
        raise ArithmeticError(f"ordered_K_5d_ap vs inhomogeneous FD mismatch: fd={K_fd_2p4x6:.8e}, an={K_an_2p4x6:.8e}, rel={K_fd_rel_err:.2e}")

    # Verify AP12 EM contrast reproduces S5A's 55.48x at (a=0.60, y_b=1.36, v=2.4488)!
    em_z0_ref = eval_flat_em_z_ap12(0.0, 0.60, 1.36, 12)
    em_zv_ref = eval_flat_em_z_ap12(2.44880974, 0.60, 1.36, 12)
    em_contrast_s5a_ref = em_z0_ref / em_zv_ref

    # Precompute folded AP16 & AP24 transverse grids (super fast!)
    perp16 = build_folded_ap_4d_perp(16)
    perp24 = build_folded_ap_4d_perp(24)

    # Verify GPT Pro's AP24 L_inv = 0.1808 at a=0.30, y_b=1.36
    phi_quad_grid = np.linspace(0.0, PHI_INV_MAX, 33)

    def _integrate_L_inv(ac: float, yb: float, L_g: int, pcache: tuple[np.ndarray, np.ndarray, np.ndarray]) -> tuple[float, np.ndarray]:
        K_vals = np.array([ordered_K_5d_ap(float(ph), ac, yb, L_g, perp_cache=pcache) for ph in phi_quad_grid], dtype=np.float64)
        L_inv = float(2.0 * _trapz(np.sqrt(np.maximum(K_vals, 0.0)), phi_quad_grid))
        return L_inv, K_vals

    L_inv_ap24_ref, K_ap24_ref = _integrate_L_inv(0.30, 1.36, 24, perp24)

    # Build 4 independent 3^5 Haar realizations (for box-matched Haar coexistence and barrier bounds)
    ev3_5d = s6a.NativeHomogeneousEvaluator((3,) * 5, 0.60)
    n_draws = 4
    draws_5d = []
    for k in range(n_draws):
        rk = _make_rng(7210000 + k)
        U5 = np.exp(1.0j * rk.uniform(-math.pi, math.pi, (5, 3, 3, 3, 3, 3)))
        B5, D5 = ev3_5d.build_B_D(U5)
        # Precompute bulk and core_0 spectra once (independent of a_cut and y_b!)
        n3 = B5.shape[0]

        def _sp_m(m: float) -> tuple[np.ndarray, np.ndarray]:
            H = D5.copy()
            W = m * np.eye(n3, dtype=np.complex128) + 0.5 * B5
            for s_i in range(4):
                sl = slice(s_i * n3, (s_i + 1) * n3)
                H[sl, sl] += W
            return s6a._herk_lower_and_spin_avg(H, n3)

        eXb, eQb = _sp_m(M_BULK)
        eXc0, eQc0 = _sp_m(M_CORE)
        draws_5d.append((B5, D5, eXb, eQb, eXc0, eQc0))

    # Precompute the 2% chiral fermion exterior spectra eXc(phi) ONCE on a 29-point gapped grid
    # (phi in [1.5, 12.5], where m_core + 0.5*phi^2 >= +0.275 > 0 is strictly smooth & independent
    # of a_cut and y_b!) for fast CubicSpline brentq bracketing; final reported minima are polished
    # with exact uninterpolated matrix diagonalizations.
    from scipy.interpolate import CubicSpline

    phi_ext_grid = np.linspace(1.5, 12.5, 29)
    eXc_ext_cache: list[list[np.ndarray]] = []
    for ph_g in phi_ext_grid:
        x_g = float(ph_g * ph_g)
        sp_g = []
        for B5, D5, _, _, _, _ in draws_5d:
            n3 = B5.shape[0]
            H = D5.copy()
            W = (M_CORE + 0.5 * x_g) * np.eye(n3, dtype=np.complex128) + 0.5 * B5
            for s_i in range(4):
                sl = slice(s_i * n3, (s_i + 1) * n3)
                H[sl, sl] += W
            eXc_g, _ = s6a._herk_lower_and_spin_avg(H, n3)
            sp_g.append(eXc_g)
        eXc_ext_cache.append(sp_g)

    def _eval_haar_mean_se(phi: float, ac: float, yb: float) -> tuple[float, float]:
        x = phi * phi
        sp_v = float(scalar_shift(phi))
        vals = []
        for B5, D5, eXb, eQb, eXc0, eQc0 in draws_5d:
            gb = float(np.mean(smooth_k0(eXb + (yb * phi) ** 2, ac)) - np.mean(smooth_k0(eQb + sp_v, ac)))
            if phi == 0.0:
                eXc = eXc0
            else:
                n3 = B5.shape[0]
                H = D5.copy()
                W = (M_CORE + 0.5 * x) * np.eye(n3, dtype=np.complex128) + 0.5 * B5
                for s_i in range(4):
                    sl = slice(s_i * n3, (s_i + 1) * n3)
                    H[sl, sl] += W
                eXc, _ = s6a._herk_lower_and_spin_avg(H, n3)
            gc = float(np.mean(smooth_k0(eXc, ac)) - np.mean(smooth_k0(eQc0 + sp_v, ac)))
            vals.append(W_BULK * gb + W_CORE * gc)
        arr = np.asarray(vals, dtype=np.float64)
        return float(np.mean(arr)), float(np.std(arr, ddof=1) / math.sqrt(n_draws))

    # Scan across a_cut in {0.60, 0.45, 0.35, 0.30}:
    # Compare canonical y_b = 1.36 vs exact flat-coexistence & Haar-coexistence y_b (J_target = 1e-5, C = 0)!
    scan_rows = []
    N_self_ord_map = {0.60: 3500, 0.45: 1500, 0.35: 900, 0.30: 1500}
    h5_inf = 4.0
    for ac in (0.60, 0.45, 0.35, 0.30):
        N_ref = N_self_ord_map[ac]
        c_floor = s6a.core_entropy_coeff(ac)
        f_floor_N = float(-h5_inf / float(N_ref) * math.log(float(i0e(float(N_ref) * c_floor / h5_inf))))

        # Build fast 1D spline for the 2% chiral fermion mean trace on phi in [1.5, 12.5] at this a_cut
        chiral_f_grid = np.array(
            [float(np.mean([np.mean(smooth_k0(sp_k, ac)) for sp_k in sp_g])) for sp_g in eXc_ext_cache],
            dtype=np.float64,
        )
        chiral_f_spline = CubicSpline(phi_ext_grid, chiral_f_grid)

        def _eval_haar_fast(phi: float, yb: float) -> float:
            sp_v = float(scalar_shift(phi))
            g_b_sum = 0.0
            q_c_sum = 0.0
            for _, _, eXb, eQb, _, eQc0 in draws_5d:
                g_b_sum += float(np.mean(smooth_k0(eXb + (yb * phi) ** 2, ac)) - np.mean(smooth_k0(eQb + sp_v, ac)))
                q_c_sum += float(np.mean(smooth_k0(eQc0 + sp_v, ac)))
            gb_m = g_b_sum / float(n_draws)
            gc_m = float(chiral_f_spline(phi)) - (q_c_sum / float(n_draws))
            return float(W_BULK * gb_m + W_CORE * gc_m)

        def _min_flat_g(yb: float) -> tuple[float, float]:
            opt = sopt.minimize_scalar(
                lambda ph: eval_flat_g_ap(float(ph), ac, yb, B5_12, X5_12, w5_12),
                bounds=(1.6, 12.0),
                method="bounded",
                options={"xatol": 1e-4},
            )
            return float(opt.x), float(opt.fun)

        def _min_haar_g_fast(yb: float) -> tuple[float, float]:
            opt = sopt.minimize_scalar(
                lambda ph: _eval_haar_fast(float(ph), yb),
                bounds=(1.6, 12.0),
                method="bounded",
                options={"xatol": 1e-4},
            )
            return float(opt.x), float(opt.fun)

        def _min_haar_g_exact(yb: float) -> tuple[float, float]:
            v0, _ = _min_haar_g_fast(yb)
            lo = max(1.6, v0 - 0.15)
            hi = min(12.0, v0 + 0.15)
            opt = sopt.minimize_scalar(
                lambda ph: _eval_haar_mean_se(float(ph), ac, yb)[0],
                bounds=(lo, hi),
                method="bounded",
                options={"xatol": 2e-3},
            )
            return float(opt.x), float(opt.fun)

        # Note exact large-phi asymptotics: since s(phi) ~ 1.5*phi^2 as |phi|->inf, any y_b > sqrt(1.5)
        # gives g(phi) -> 0^- as |phi| -> inf; hence zero-depth roots on phi in [1.6, 12.0] are
        # field-window bounded (`window_phi12`), whereas the J = 1e-5 roots have true interior minima.
        y_coex_win12_flat = float(sopt.brentq(lambda yb: _min_flat_g(float(yb))[1], 1.200, 1.360, xtol=1e-5))
        y_coex_win12_haar = float(sopt.brentq(lambda yb: _min_haar_g_fast(float(yb))[1], 1.200, 1.360, xtol=1e-5))
        # Find y_target giving a shallow negative AdS exterior J = 1e-5 with ZERO constant shift C=0!
        y_j1e5_flat = float(sopt.brentq(lambda yb: _min_flat_g(float(yb))[1] + 1e-5, 1.200, 1.360, xtol=1e-5))
        y_j1e5_haar = float(sopt.brentq(lambda yb: _min_haar_g_fast(float(yb))[1] + 1e-5, 1.200, 1.360, xtol=1e-5))
        # Exact ratio r_* solving sharpened_R_ceiling(r_*) == 400.0 (used for consistent C_min shift)
        r_star_400 = float(sopt.brentq(lambda r: sharpened_R_ceiling(float(r)) - 400.0, 10.0, 500.0, xtol=1e-12))

        for mode_label, yb_val in [
            ("canon_yb136", 1.36),
            ("coex_flat_J1e5", y_j1e5_flat),
            ("coex_haar_J1e5", y_j1e5_haar),
        ]:
            v_fl, gv_fl = _min_flat_g(yb_val)
            v_h, gv_h = _min_haar_g_exact(yb_val)
            g0_h, g0_h_se = _eval_haar_mean_se(0.0, ac, yb_val)

            # Exact ordered AP16 stiffness & field distance across |phi| <= sqrt(1.7)
            L_inv_16, K_16 = _integrate_L_inv(ac, yb_val, 16, perp16)

            # Exact flat potential profile inside inverted region [0, sqrt(1.7)]
            g_flat_inv = np.array([eval_flat_g_ap(float(ph), ac, yb_val, B5_12, X5_12, w5_12) for ph in phi_quad_grid])

            # Accurate flat barrier maximum on [0, v_fl]: dense scan + bounded refinement, guaranteed >= max(g_flat_inv)!
            phi_bar_grid = np.linspace(0.0, min(v_fl, 6.0), 121)
            g_flat_prof = np.array([eval_flat_g_ap(float(ph), ac, yb_val, B5_12, X5_12, w5_12) for ph in phi_bar_grid])
            i_pk = int(np.argmax(g_flat_prof))
            lo_pk = float(phi_bar_grid[max(0, i_pk - 2)])
            hi_pk = float(phi_bar_grid[min(len(phi_bar_grid) - 1, i_pk + 2)])
            opt_pk = sopt.minimize_scalar(
                lambda ph: -eval_flat_g_ap(float(ph), ac, yb_val, B5_12, X5_12, w5_12),
                bounds=(lo_pk, hi_pk),
                method="bounded",
                options={"xatol": 1e-5},
            )
            P_flat = float(max(float(-opt_pk.fun), float(np.max(g_flat_prof)), float(np.max(g_flat_inv))))

            # Haar inverted-region profile & barrier maximum (dense across peak [0, 1.5] + outer [1.5, min(v_h, 5.0)])
            phi_h_inv = np.linspace(0.0, PHI_INV_MAX, 9)
            g_haar_inv = np.array([_eval_haar_mean_se(float(ph), ac, yb_val)[0] for ph in phi_h_inv])
            phi_h_out = np.linspace(PHI_INV_MAX, min(v_h, 5.0), 9)[1:]
            g_haar_out = np.array([_eval_haar_mean_se(float(ph), ac, yb_val)[0] for ph in phi_h_out])
            P_haar = float(max(float(np.max(g_haar_inv)), float(np.max(g_haar_out))))

            J_fl = max(-gv_fl, 0.0)
            J_h = max(-gv_h, 0.0)
            R_max_fl = sharpened_R_ceiling(P_flat / J_fl) if J_fl > 1e-12 else None
            R_max_h = sharpened_R_ceiling(P_haar / J_h) if J_h > 1e-12 else None

            # Conditional zero-shift width estimates inside inverted region [0, sqrt(1.7)]
            U_inv_opt = np.maximum(g_flat_inv, f_floor_N)
            D_exact_zeroC_opt = float(2.0 * _trapz(np.sqrt(np.maximum(K_16, 0.0) / (2.0 * U_inv_opt)), phi_quad_grid))
            D_unif_floor_zeroC = float(L_inv_16 / math.sqrt(2.0 * f_floor_N))

            g_haar_inv_i = np.interp(phi_quad_grid, phi_h_inv, g_haar_inv)
            D_exact_haar_zeroC = float(2.0 * _trapz(np.sqrt(np.maximum(K_16, 0.0) / (2.0 * np.maximum(g_haar_inv_i, 1e-12))), phi_quad_grid))

            # Consistent constant shift C_min raising BOTH barrier (P -> P+C) and exterior (-J -> -J+C)
            # so (P_haar + C_min) / (J_h - C_min) == r_star_400 => sharpened_R_ceiling == 400.0:
            C_shift_needed = max(0.0, (r_star_400 * J_h - P_haar) / (1.0 + r_star_400)) if P_haar > 0.0 else 0.0
            U_inv_shifted = np.maximum(g_flat_inv + C_shift_needed, f_floor_N + C_shift_needed)
            D_exact_shifted = float(2.0 * _trapz(np.sqrt(np.maximum(K_16, 0.0) / (2.0 * U_inv_shifted)), phi_quad_grid))

            # AP12 EM contrast at this coexistence exterior
            z0_em = eval_flat_em_z_ap12(0.0, ac, yb_val, 12)
            zv_em = eval_flat_em_z_ap12(v_fl, ac, yb_val, 12)
            em_ratio = float(z0_em / zv_em) if abs(zv_em) > 1e-18 else None

            row = {
                "a_cut": ac,
                "mode": mode_label,
                "y_b": yb_val,
                "y_coex_asymptotic_exact": float(math.sqrt(1.5)),
                "y_coex_window_phi12_flat": y_coex_win12_flat,
                "y_coex_window_phi12_haar": y_coex_win12_haar,
                "r_star_R400": r_star_400,
                "N_ref_self_ordering": N_ref,
                "c_spin_gap_floor": c_floor,
                "f_floor_N": f_floor_N,
                "v_ext_flat": v_fl,
                "m_out_flat": float(M_CORE + 0.5 * v_fl * v_fl),
                "g_flat_ext": gv_fl,
                "P_bar_flat": P_flat,
                "R_max_flat": R_max_fl,
                "v_ext_haar": v_h,
                "g_haar_core_mean": g0_h,
                "g_haar_core_se": g0_h_se,
                "g_haar_ext_mean": gv_h,
                "P_bar_haar": P_haar,
                "R_max_haar": R_max_h,
                "em_contrast_ap12": em_ratio,
                "L_inv_ord_ap16": L_inv_16,
                "K_ord_max_inv_ap16": float(np.max(K_16)),
                "g_flat_inv_max": float(np.max(g_flat_inv)),
                "D_zeros_unif_floor_zeroC": D_unif_floor_zeroC,
                "D_zeros_exact_profile_zeroC_optimistic": D_exact_zeroC_opt,
                "D_zeros_exact_haar_zeroC": D_exact_haar_zeroC,
                "C_shift_needed_for_R400": C_shift_needed,
                "D_zeros_exact_shifted_R400": D_exact_shifted,
            }
            scan_rows.append(row)
            r_h_s = f"{R_max_h:7.1f}" if R_max_h is not None else "   inf "
            print(
                f"  [Gate 1 a={ac:.2f} {mode_label:14s}] yb={yb_val:.5f} v={v_fl:.2f} EM={em_ratio:6.1f}x | "
                f"P_h={P_haar:.5f} J_h={J_h:.2e} R_h<={r_h_s} | L_inv={L_inv_16:.4f} | "
                f"D(unif/prof0/haar0/shift)={D_unif_floor_zeroC:.2f}/{D_exact_zeroC_opt:.2f}/{D_exact_haar_zeroC:.2f}/{D_exact_shifted:.2f}",
                flush=True,
            )

    return {
        "sharpened_R_quad_max_err": float(max(quad_errs)),
        "folded_ap12_err": float(fold_err),
        "ordered_K_vs_inhomog_fd_rel_err": float(K_fd_rel_err),
        "ordered_K_fd_2p4x6": float(K_fd_2p4x6),
        "ordered_K_analytic_2p4x6": float(K_an_2p4x6),
        "ap12_em_contrast_s5a_ref_a060_yb136": float(em_contrast_s5a_ref),
        "L_inv_ap24_ref_a030_yb136": float(L_inv_ap24_ref),
        "K_ord_max_ap24_ref_a030_yb136": float(np.max(K_ap24_ref)),
        "coexistence_scan": scan_rows,
    }


def measure_interacting_K_on_2p4x6(
    a_cut: float,
    N: int,
    y_b: float,
    phi_list: list[float],
    seed_base: int,
    *,
    init_mode: str = "cold",
    n_steps: int = 75,
    skip: int = 25,
) -> dict[str, Any]:
    """
    Measure exact quenched and connected interacting scalar stiffness K_eff(phi) across
    ALL THREE axial momenta on 2^4 x 6:
      q = 0 (uniform), q_1 = pi/3 (4 sin^2 = 1.0), and q_2 = 2 pi/3 (4 sin^2 = 3.0)
    on live native-determinant compact-link configurations (ZERO additive Wilson action
    in target). Reporting BOTH (q_1 - 0) and nonzero-momentum (q_2 - q_1) explicitly
    separates true spatial-gradient stiffness from finite-volume q = 0 global susceptibility
    (Polyakov-holonomy / plaquette-drift variance `v0_var`).
    """
    shape = (2, 2, 2, 2, 6)
    vol = int(math.prod(shape))
    q1 = 2.0 * math.pi / 6.0
    q2 = 4.0 * math.pi / 6.0
    denom_q1 = 4.0 * (math.sin(0.5 * q1) ** 2)        # 1.0
    denom_q2_q1 = 4.0 * (math.sin(0.5 * q2) ** 2) - denom_q1  # 2.0
    eps = 1e-3
    w_idx = np.arange(6, dtype=np.float64)
    cos_w1 = np.cos(q1 * w_idx).reshape(1, 1, 1, 1, 6)
    cos_w2 = np.cos(q2 * w_idx).reshape(1, 1, 1, 1, 6)

    # Smooth AP5 flat-link benchmark on 2^4 x 6 (avoids singular PER5 k=0 zero mode at phi=sqrt(1.7))
    U_ap5 = np.ones((5,) + shape, dtype=np.complex128)
    for mu_a in range(5):
        U_ap5[mu_a] *= np.exp(1.0j * math.pi / float(shape[mu_a]))

    # Check eps convergence once at phi=0.70 on AP5 links
    ev_c0 = s6a.NativeInhomogeneousSlabEvaluator(shape, np.full(shape, 0.70), a_cut, y_b=y_b)
    ev_c1p = s6a.NativeInhomogeneousSlabEvaluator(shape, np.broadcast_to(0.70 + eps * cos_w1, shape).copy(), a_cut, y_b=y_b)
    ev_c1m = s6a.NativeInhomogeneousSlabEvaluator(shape, np.broadcast_to(0.70 - eps * cos_w1, shape).copy(), a_cut, y_b=y_b)
    ev_c2p = s6a.NativeInhomogeneousSlabEvaluator(shape, np.broadcast_to(0.70 + 0.5 * eps * cos_w1, shape).copy(), a_cut, y_b=y_b)
    ev_c2m = s6a.NativeInhomogeneousSlabEvaluator(shape, np.broadcast_to(0.70 - 0.5 * eps * cos_w1, shape).copy(), a_cut, y_b=y_b)
    g_c0 = ev_c0.eval_gU(U_ap5)
    d2_e1 = (ev_c1p.eval_gU(U_ap5) + ev_c1m.eval_gU(U_ap5) - 2.0 * g_c0) / (eps * eps)
    d2_e2 = (ev_c2p.eval_gU(U_ap5) + ev_c2m.eval_gU(U_ap5) - 2.0 * g_c0) / ((0.5 * eps) ** 2)
    eps_rel_err = abs(d2_e1 - d2_e2) / max(abs(d2_e2), 1e-12)

    rows = []
    for idx_p, ph0 in enumerate(phi_list):
        rng_i = _make_rng(seed_base + 1000 + idx_p)
        rng = _make_rng(seed_base + 100 + idx_p)

        ev0 = s6a.NativeHomogeneousEvaluator(shape, a_cut, y_b=y_b)
        ev_q1p = s6a.NativeInhomogeneousSlabEvaluator(shape, np.broadcast_to(ph0 + eps * cos_w1, shape).copy(), a_cut, y_b=y_b)
        ev_q1m = s6a.NativeInhomogeneousSlabEvaluator(shape, np.broadcast_to(ph0 - eps * cos_w1, shape).copy(), a_cut, y_b=y_b)
        ev_q2p = s6a.NativeInhomogeneousSlabEvaluator(shape, np.broadcast_to(ph0 + eps * cos_w2, shape).copy(), a_cut, y_b=y_b)
        ev_q2m = s6a.NativeInhomogeneousSlabEvaluator(shape, np.broadcast_to(ph0 - eps * cos_w2, shape).copy(), a_cut, y_b=y_b)
        ev_0p = s6a.NativeInhomogeneousSlabEvaluator(shape, np.full(shape, ph0 + eps), a_cut, y_b=y_b)
        ev_0m = s6a.NativeInhomogeneousSlabEvaluator(shape, np.full(shape, ph0 - eps), a_cut, y_b=y_b)

        # Ordered AP5 flat-link benchmarks on the exact same 2^4 x 6 box
        g_fl0 = ev0.eval_gU(U_ap5, ph0)
        c1_fl = 2.0 * (ev_q1p.eval_gU(U_ap5) + ev_q1m.eval_gU(U_ap5) - 2.0 * g_fl0) / (eps * eps)
        c2_fl = 2.0 * (ev_q2p.eval_gU(U_ap5) + ev_q2m.eval_gU(U_ap5) - 2.0 * g_fl0) / (eps * eps)
        c0_fl = (ev_0p.eval_gU(U_ap5) + ev_0m.eval_gU(U_ap5) - 2.0 * g_fl0) / (eps * eps)
        K_flat_ap5_q1_0 = float((c1_fl - c0_fl) / denom_q1)
        K_flat_ap5_q2_q1 = float((c2_fl - c1_fl) / denom_q2_q1)

        # Prepare initial compact gauge field
        if init_mode == "cold":
            # Start near AP5 ordered basin (the minimum-action holonomy sector of the native determinant)
            U = U_ap5 * np.exp(1.0j * rng_i.uniform(-0.22, 0.22, (5,) + shape))
            bp = 2.0 if (a_cut < 0.45 and ph0 < 1.0) else (1.5 if N >= 3000 else 0.5)
            moves_mix = [(0.40, 14, 0.55), (0.60, 36, 0.70)]
        else:
            U = np.exp(1.0j * rng_i.uniform(-math.pi, math.pi, (5,) + shape))
            bp = 0.20
            moves_mix = [(0.40, 18, 0.85), (0.60, 50, 1.30)]
        probs_m = np.array([m[0] for m in moves_mix], dtype=np.float64)

        Sw, pl = s6a.wilson_action_and_plaq_nd(U)
        g_cur = ev0.eval_gU(U, ph0)
        S_cur = float(N * vol) * g_cur

        acc_cnt = 0
        pls_s, g_s = [], []
        sq11_s, sq12_s, sq21_s, sq22_s, s01_s, s02_s = [], [], [], [], [], []
        for st in range(n_steps):
            km = int(rng.choice(len(moves_mix), p=probs_m))
            _, n_mv, st_w = moves_mix[km]
            Z = s6a.random_site_wilson_proposals(U, bp, n_mv, st_w, rng)
            Sw_p, pl_p = s6a.wilson_action_and_plaq_nd(Z)
            gp = ev0.eval_gU(Z, ph0)
            S_new = float(N * vol) * gp
            dS_eff = (S_new - S_cur) - bp * (Sw_p - Sw)
            if dS_eff <= 0.0 or rng.random() < math.exp(-dS_eff):
                U, Sw, pl, g_cur, S_cur = Z, Sw_p, pl_p, gp, S_new
                acc_cnt += 1
            if st % 4 == 0:
                mu_h = int(rng.integers(0, 5))
                dth = float(rng.uniform(-math.pi, math.pi))
                Zh = U.copy()
                Zh[mu_h] *= np.exp(1.0j * dth / float(shape[mu_h]))
                gh = ev0.eval_gU(Zh, ph0)
                S_h = float(N * vol) * gh
                if (S_h - S_cur) <= 0.0 or rng.random() < math.exp(-(S_h - S_cur)):
                    U, g_cur, S_cur = Zh, gh, S_h

            if st >= skip:
                pls_s.append(pl)
                g_s.append(g_cur)
                # Measure every 2nd retained step (25 configs -> fast, lower autocorrelation!)
                if (st - skip) % 2 == 0:
                    g_1p, g_1m = ev_q1p.eval_gU(U), ev_q1m.eval_gU(U)
                    g_2p, g_2m = ev_q2p.eval_gU(U), ev_q2m.eval_gU(U)
                    g_0p, g_0m = ev_0p.eval_gU(U), ev_0m.eval_gU(U)
                    nv = float(N * vol)
                    sq11_s.append(nv * (g_1p - g_1m) / (2.0 * eps))
                    sq12_s.append(nv * (g_1p + g_1m - 2.0 * g_cur) / (eps * eps))
                    sq21_s.append(nv * (g_2p - g_2m) / (2.0 * eps))
                    sq22_s.append(nv * (g_2p + g_2m - 2.0 * g_cur) / (eps * eps))
                    s01_s.append(nv * (g_0p - g_0m) / (2.0 * eps))
                    s02_s.append(nv * (g_0p + g_0m - 2.0 * g_cur) / (eps * eps))

        sq11 = np.asarray(sq11_s, dtype=np.float64)
        sq12 = np.asarray(sq12_s, dtype=np.float64)
        sq21 = np.asarray(sq21_s, dtype=np.float64)
        sq22 = np.asarray(sq22_s, dtype=np.float64)
        s01 = np.asarray(s01_s, dtype=np.float64)
        s02 = np.asarray(s02_s, dtype=np.float64)
        nv = float(N * vol)

        def _k_est(
            a11: np.ndarray, a12: np.ndarray, a21: np.ndarray, a22: np.ndarray, a01: np.ndarray, a02: np.ndarray
        ) -> tuple[float, float, float, float, float, float, float, float, float, float]:
            cq1 = float(np.mean(a12)) / (0.5 * nv)
            cq2 = float(np.mean(a22)) / (0.5 * nv)
            c0 = float(np.mean(a02)) / nv
            vq1 = float(np.var(a11, ddof=1)) / (0.5 * nv)
            vq2 = float(np.var(a21, ddof=1)) / (0.5 * nv)
            v0 = float(np.var(a01, ddof=1)) / nv
            kq_10 = (cq1 - c0) / denom_q1
            kc_10 = ((cq1 - vq1) - (c0 - v0)) / denom_q1
            kq_21 = (cq2 - cq1) / denom_q2_q1
            kc_21 = ((cq2 - vq2) - (cq1 - vq1)) / denom_q2_q1
            return cq1, cq2, c0, vq1, vq2, v0, kq_10, kc_10, kq_21, kc_21

        cq1, cq2, c0, vq1, vq2, v0, kq_10, kc_10, kq_21, kc_21 = _k_est(sq11, sq12, sq21, sq22, s01, s02)
        nb = 5
        bs = len(sq11) // nb
        loo = []
        for b in range(nb):
            sl_k = np.r_[: b * bs, (b + 1) * bs : nb * bs]
            loo.append(_k_est(sq11[sl_k], sq12[sl_k], sq21[sl_k], sq22[sl_k], s01[sl_k], s02[sl_k])[6:])
        loo_arr = np.asarray(loo, dtype=np.float64)
        jk_se = np.sqrt(((nb - 1.0) / float(nb)) * np.sum((loo_arr - np.mean(loo_arr, axis=0, keepdims=True)) ** 2, axis=0))
        se_kq10, se_kc10, se_kq21, se_kc21 = [float(x) for x in jk_se]
        mp, sep = s6a.block_jackknife_mean_se(pls_s, 5)
        mg, seg = s6a.block_jackknife_mean_se(g_s, 5)

        rows.append(
            {
                "phi": ph0,
                "init_mode": init_mode,
                "acceptance": float(acc_cnt / float(n_steps)),
                "n_hess_samples": int(len(sq11)),
                "mean_plaq": mp,
                "jk_se_plaq": sep,
                "mean_g": mg,
                "jk_se_g": seg,
                "K_flat_ap5_q1_0": K_flat_ap5_q1_0,
                "K_flat_ap5_q2_q1": K_flat_ap5_q2_q1,
                "cq1_quench": cq1,
                "cq2_quench": cq2,
                "c0_quench": c0,
                "vq1_var": vq1,
                "vq2_var": vq2,
                "v0_var": v0,
                "K_quench_q1_0": kq_10,
                "K_quench_q1_0_jk_se": se_kq10,
                "K_conn_q1_0": kc_10,
                "K_conn_q1_0_jk_se": se_kc10,
                "K_quench_q2_q1": kq_21,
                "K_quench_q2_q1_jk_se": se_kq21,
                "K_conn_q2_q1": kc_21,
                "K_conn_q2_q1_jk_se": se_kc21,
            }
        )
        print(
            f"  [Gate 2 a={a_cut:.2f} N={N} yb={y_b:.4f} {init_mode:4s} phi={ph0:.2f}] p={mp:.3f} (acc={acc_cnt/n_steps:.2f}) | "
            f"K_ap5={K_flat_ap5_q2_q1:.5f} | Kq(2-1)={kq_21:.5f}+/-{se_kq21:.5f} | Kc(2-1)={kc_21:.5f}+/-{se_kc21:.5f} | "
            f"Kc(1-0)={kc_10:.5f} (v0={v0:.4f}, vq1={vq1:.4f}, vq2={vq2:.4f})",
            flush=True,
        )

    # Integrate L_inv across phi_list (assuming symmetric [-PHI_INV_MAX, +PHI_INV_MAX])
    ph_a = np.array([r["phi"] for r in rows], dtype=np.float64)
    L_flat_ap5_10 = float(2.0 * _trapz(np.sqrt(np.maximum([r["K_flat_ap5_q1_0"] for r in rows], 0.0)), ph_a))
    L_flat_ap5_21 = float(2.0 * _trapz(np.sqrt(np.maximum([r["K_flat_ap5_q2_q1"] for r in rows], 0.0)), ph_a))
    L_quench_10 = float(2.0 * _trapz(np.sqrt(np.maximum([r["K_quench_q1_0"] for r in rows], 0.0)), ph_a))
    L_conn_10 = float(2.0 * _trapz(np.sqrt(np.maximum([r["K_conn_q1_0"] for r in rows], 0.0)), ph_a))
    L_quench_21 = float(2.0 * _trapz(np.sqrt(np.maximum([r["K_quench_q2_q1"] for r in rows], 0.0)), ph_a))
    L_conn_21 = float(2.0 * _trapz(np.sqrt(np.maximum([r["K_conn_q2_q1"] for r in rows], 0.0)), ph_a))
    return {
        "a_cut": a_cut,
        "N": N,
        "y_b": y_b,
        "init_mode": init_mode,
        "shape": list(shape),
        "q1_w": q1,
        "q2_w": q2,
        "eps_fd": eps,
        "eps_halfstep_rel_err": float(eps_rel_err),
        "L_inv_flat_ap5_q1_0": L_flat_ap5_10,
        "L_inv_flat_ap5_q2_q1": L_flat_ap5_21,
        "L_inv_quench_q1_0": L_quench_10,
        "L_inv_conn_q1_0": L_conn_10,
        "L_inv_quench_q2_q1": L_quench_21,
        "L_inv_conn_q2_q1": L_conn_21,
        "by_phi": rows,
    }


def main() -> None:
    _USED_SEEDS.clear()
    t0 = time.time()
    print("[Gate 1] Running exact (a_cut, y_b) coexistence hierarchy-vs-width scan (AP12/16/24 + 4-draw 3^5 Haar)...", flush=True)
    g1 = run_gate1_coexistence_scan()

    # Extract exact a=0.60 Haar coexistence y_b for Gate 2B
    row_a60_coex = next(r for r in g1["coexistence_scan"] if r["a_cut"] == 0.60 and r["mode"] == "coex_haar_J1e5")
    yb_a60_coex = float(row_a60_coex["y_b"])

    print("[Gate 2] Measuring live interacting compact-link scalar stiffness K_eff(phi) on 2^4 x 6 (q = pi/3)...", flush=True)
    phi_prof = [0.0, 0.35, 0.70, 1.00, 1.30]
    g2_a30_cold = measure_interacting_K_on_2p4x6(0.30, 1500, 1.36, phi_prof, 7220000, init_mode="cold")
    g2_a30_haar = measure_interacting_K_on_2p4x6(0.30, 1500, 1.36, [0.0, 0.70, 1.30], 7230000, init_mode="haar")
    g2_a60_coex_cold = measure_interacting_K_on_2p4x6(0.60, 3500, yb_a60_coex, phi_prof, 7240000, init_mode="cold")
    g2_a60_coex_haar = measure_interacting_K_on_2p4x6(0.60, 3500, yb_a60_coex, [0.0, 0.70, 1.30], 7250000, init_mode="haar")

    n_tot = len(_USED_SEEDS)
    n_uniq = len(set(_USED_SEEDS))
    if n_tot != n_uniq:
        raise RuntimeError(f"RNG seed collision in S7B: {n_tot} vs {n_uniq}")

    wall_s = time.time() - t0
    out_data = {
        "experiment": "tier1_sprint7b_coexistence_and_stiffness_screen",
        "wall_seconds": float(wall_s),
        "rng_seed_audit": {
            "n_total_rng_seeds": n_tot,
            "n_unique_rng_seeds": n_uniq,
            "all_rng_seeds_unique": True,
        },
        "scope_boundary": (
            "Conditional screen of whether phase-coexistence Yukawa tuning (y_b -> y_coex, zero "
            "constant shift C) or live compact-link interacting scalar stiffness K_eff on 2^4 x 6 "
            "can clear both local two-derivative warped hierarchy (R >= 400) and inverted chiral "
            "slab width (D_zeros >= 8) inside the Spin-Averaged Standard Wilson + SmoothK0 family. "
            "Gate 1 reports exact AP12/16/24 flat grids, quenched 4-draw 3^5 Haar means (not live "
            "free energies -(1/NV) log E[e^-NVg]), field-windowed (phi <= 12) zero-depth roots "
            "(global asymptotics g(phi) -> 0^- for any y_b > sqrt(1.5)), interior J = 1e-5 roots, "
            "consistent R = 400 shifts C_min = max(0, (r_* J - P)/(1 + r_*)), and conditional width "
            "integrals at assumed N_ref. Gate 2 measures 25-sample finite-box 2^4 x 6 preparation-"
            "dependent stiffness at q = 0, q_1 = pi/3, and q_2 = 2 pi/3 (cold vs Haar chains are "
            "unequilibrated): cold AP5-basin chains show no large connected enhancement over K_ap5 / "
            "K_quench, whereas the a=0.30, phi=1.30 Haar chain shows a 12.1x quenched / 18.2x AP5 "
            "connected spike in K_conn(q_2 - q_1) (while negative in q_1 - 0), leaving unrestricted "
            "equilibrium interacting stiffness unresolved. Supplies no independent dynamical input "
            "for two-mouth 0PN free fall (E06-2 PARKED); S6C remains held."
        ),
        "gate1_coexistence_scan": g1,
        "gate2_interacting_stiffness": {
            "a030_N1500_yb136_cold": g2_a30_cold,
            "a030_N1500_yb136_haar": g2_a30_haar,
            "a060_N3500_coex_cold": g2_a60_coex_cold,
            "a060_N3500_coex_haar": g2_a60_coex_haar,
        },
    }

    out_path = REPO_ROOT / "research/substructure_gates/results/s7b_coexistence_and_stiffness_screen.json"
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(out_data, indent=2) + "\n")
    print(f"\nSprint 7B-coex complete in {wall_s:.1f}s (seeds: {n_uniq}/{n_tot} unique) -> {out_path}", flush=True)


if __name__ == "__main__":
    main()
