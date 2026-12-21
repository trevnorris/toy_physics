#!/usr/bin/env python3
"""
Tier-1 Sprint 8A (`S8A-bind`): Orbital-Bond & Binding Ring-Exchange Gravity-Budget Kill-Screen
==============================================================================================

Directly tests GPT Pro's Sprint 8 Section 1-3 (`8A`) orbital-angle + compact-link candidate
AND tests our key active-partner hypothesis before launching any large-scale MC:

  Hypothesis Tested:
    In GPT Pro's Sprint 8 orbital model (`z_i = cos^2 theta_i`), forcing non-negative
    ring exchange `S_g = sum beta_p [z^m - z^m cos Phi_p] >= 0` + non-negative fermion
    modulus action `-log |det H| >= +1.23` (`c_0 = 4.15`) forbids the ordered core from
    having negative binding energy, guaranteeing `u_core >= 11.03` on the 144-site 5D
    Voronoi mesh (`M >= 47,078`) and `M = 1.15e8` at `P = 8192, j = 16` (`kappa = 20 P`)
    once classical `d theta / (2 pi)` rotor entropy is overcome.

    Dropping the added `+z^m` penalty to form a **binding ring exchange**
      S_g^bind = -sum_p beta_p (prod_{i in p} z_i) cos Phi_p
    retains exact exterior decoupling (`z = 0 => S_g^bind = 0, H = I`), retains strictly
    non-negative Osterwalder-Seiler reflection-positivity expansion coefficients
    (`beta^n / n!`), and lets negative binding enthalpy cancel link entropy + fermion
    core action near phase coexistence (`beta ~ beta_coex`).

    CRITICAL ADVERSARIAL CHECK (Built into Gate 2 & Gate 3):
      Even if `u_core(z = 1) -> 0^+` at coexistence `beta_coex`, because `z^4` (cubic
      plaquettes) or `z^3` (Voronoi triangles) falls faster than the linear fermion cost
      `~ 1.45 z` across the inverted chiral arc `z in [0.83, 1.00]`, does `U(z)` STILL
      stay O(0.3..1.0) across the inverted arc and keep `M_req` large, OR how much does
      binding coexistence (plus an optional steeper/flatter orbital activation `g(z)` or
      `z = 10` reduced Voronoi links) actually lower `M_req` relative to `M_avail`?

Gates & Mandatory Controls:
  Gate 1 — Exact Verification of GPT Pro's Non-Negative Baseline & Must-Fail Controls:
    - Reproduces GPT Pro's exact symmetric continuum Einstein shoot (`P=8192, j=16, kappa=20P`:
      `R=460.04, D=11.7635, M=1.1533e8`) and verifies the exact first-moment identity
      `M = (R/3) int |w| Q dw` (`< 1e-12`) and lower bound `M >= R D^2 u / 6`.
    - Mandatory MUST-FAIL Control 1 (`P = 512, 2048` positive classical angle-integrated
      vacuum `f_lo > 0`) vs `P = 8192` (`f_hi < 0`).
    - Mandatory MUST-FAIL Control 2 (Discrete 1D autonomous width `D = 10.6642` across
      multiple starts vs. pinning control `kappa/P = 12, j/P = 1/1024` retaining 4 widths).
    - 144-site relaxed 5D Voronoi baseline: Hadamard row-norm floor (`c_0 = 4.15` vs
      MUST-FAIL `c_0 = 1.0` destabilization), mod-2 independent triangle partition (`rank = 5145`),
      Hölder non-negative loop bound (`F_g/n >= 9.805` at `z = 0.83`, `u >= 11.034 -> M >= 47,078`),
      and valence 5th-twist Cayley flux-pump verification (`(1,1) -> -1`, `(1,-1) -> +1`,
      `(1,0) -> 0`, `(0,0) -> 0`, positive mass `+0.10 -> 0`).
  Gate 2 — 5D Hypercubic Binding Ring-Exchange Profile `f_{g+c}(z; beta)` via Exact Two-Branch
           Equilibrium TI (`3^5` Compact U(1)), AP5-Holonomy Live Determinant & Einstein Shoot:
    - Computes the exact equilibrium 5D compact U(1) free energy `f_eq(beta) = min(f_dis(beta), f_ord(beta))`
      on `3^5` via two-branch thermodynamic integration with paired independent seeds on each branch:
        (i)  Disordered branch `f_dis(beta)` integrated upward from exact `f_dis(0) = 0` (`beta in [0, 0.755]`),
        (ii) Ordered branch `f_ord(beta)` anchored at `beta_ref = 6.0` via exact spanning-tree Gaussian
             determinant + non-perturbative Gaussian importance sampling (independently cross-checked
             against a second exact anchor at `beta = 4.0` and exact 2-loop weak-coupling theory!)
             and integrated downward across `beta in [0.71, 6.0]`,
      pinning the exact first-order crossing `beta_c(3^5)` where `f_dis(beta_c) = f_ord(beta_c)` with
      correlated block-jackknife SEs, trapezoidal vs. spline TI discretization check, and exact
      analytical bounds `f_holder_lo <= f_eq <= min(-10 log I_0(b), f_tree_jensen_hi)`.
    - Evaluates the LIVE gauge-coupled `3^5` charged fermion determinant `f_det(z; beta_eff, c_0)`
      separately on the disordered and ordered branches (fixing the 5 gauge-invariant global
      Polyakov holonomies to the canonical anti-periodic `AP5` twist on ordered configs while
      preserving every plaquette identically, removing the `O(1/V)` `k = 0` boundary zero-mode
      artifact and achieving high reweighting overlap `ESS` everywhere!), using configuration-level
      clamped cubic splines enforcing exact exterior trace slope `g'(0) = -12.6` and exact Jensen
      ordering `f_PQ(z) <= f_Q(z)` everywhere, with full node-resolved ESS grids and `u`-refinement.
    - Solves the pole-regularized coupled 5D Einstein shoot (`R >= 400, D_zeros >= 8`, exact
      `+2 J` core-exterior bias, zero bare `C`, zero added `S_g >= 0` shift, 4k->8k refinement,
      and correlated jackknife uncertainty propagation through `beta_c`, `beta_coex`, `plaq`, `M_req`, `R`)
      and compares `M_req` against conditional neutral-gravity supply `M_avail(N_neut, r_sub)`.
  Gate 3 — Disordered 5D Voronoi Certified Pure-Gauge & Joint Core Bounds (`FULL` `5,293` Links
           vs. `z = 14` `1,008` Links & `z = 10` `720` Links at Matched Total Coupling `144 B`):
    - Computes certified Hölder lower bounds, positive-character / tree-Jensen pure-gauge upper
      bounds, certified Hadamard joint lower bounds, and deterministic block-Schur + Weyl
      singular-value certified joint core upper bounds over the tree-gauge box `[-delta, +delta]`,
      certifying core free-energy sign crossings without claiming exact Voronoi coexistence
      couplings or Voronoi binding gravity floors.

Scope Boundary:
  Tests Euclidean free-energy budgets, analytical bounds, 1D discrete walls, and finite-box
  `3^5` compact-U(1) thermodynamic integration (using phase-quenched `|det H|` and bare angular
  stiffness `K_n` in the Einstein shoot; dynamic orbital+link joint MC, complex fermion phases,
  and real-time formation remain open unless the gravity budget passes). Explicitly separates
  classical `d theta/(2 pi)` rotor measure entropy from zero-temperature/paired vacuum baselines.
  Supplies no independent dynamical input for two-mouth 0PN free fall (`E06-2` PARKED); `S6C` closed.
  Zero AST `Assert` nodes, strict `python3 -IB -W error` clean.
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
import scipy.interpolate as sint
import scipy.linalg as sla
import scipy.optimize as sopt
import scipy.sparse as sp
import scipy.sparse.linalg as spla
from scipy.special import i0e, logsumexp

from research.substructure_gates.tier1 import s6a_native_determinant_self_ordering as s6a
from research.substructure_gates.tier1 import s7a_reduced_link_disordered_core as s7a
from research.substructure_gates.utils import probe58_optics_engine as eng

C0_CANON = 4.15
Z_INV_MIN = C0_CANON / (C0_CANON + 0.85)  # 4.15 / 5.0 = 0.83
THETA_STAR = math.acos(math.sqrt(Z_INV_MIN))  # 0.42498878...

_USED_SEEDS: list[int] = []


def _make_rng(seed: int) -> np.random.Generator:
    s = int(seed)
    _USED_SEEDS.append(s)
    return np.random.Generator(np.random.PCG64(s))


def _trapz(y: np.ndarray | list[float], x: np.ndarray | list[float]) -> float:
    ya = np.asarray(y, dtype=np.float64)
    xa = np.asarray(x, dtype=np.float64)
    return float(np.sum(0.5 * (ya[:-1] + ya[1:]) * np.diff(xa)))


def _integ_simpson(y: np.ndarray, t: np.ndarray) -> np.ndarray:
    """Cumulative Simpson integration on a uniform odd-length grid `t` (exact 4th-order at all even nodes)."""
    ya = np.asarray(y, dtype=np.float64)
    ta = np.asarray(t, dtype=np.float64)
    n = len(ya)
    if n < 3 or (n % 2) == 0:
        raise ValueError(f"_integ_simpson expects odd grid length >= 3, got {n}")
    h = float(ta[1] - ta[0])
    out = np.zeros(n, dtype=np.float64)
    y0, y1, y2 = ya[0:-2:2], ya[1:-1:2], ya[2::2]
    d_first = (h / 12.0) * (5.0 * y0 + 8.0 * y1 - y2)
    d_pair = (h / 3.0) * (y0 + 4.0 * y1 + y2)
    even_cum = np.cumsum(d_pair)
    out[2::2] = even_cum
    out[1:-1:2] = np.r_[0.0, even_cum[:-1]] + d_first
    return out


# ==============================================================================
# 1. EXACT SYMMETRIC EINSTEIN SHOOT & FIRST-MOMENT GRAVITY IDENTITY
# ==============================================================================


def solve_symmetric_einstein_shoot(
    t: np.ndarray,
    U_plus_J: np.ndarray,
    K: np.ndarray,
    J: float,
    *,
    theta_inv_edge: float = THETA_STAR,
) -> dict[str, Any]:
    """
    Exact symmetric flat-sliced 5D Einstein shoot on angle t in [0, pi/2] (t = 0 core,
    t = pi/2 exterior with U(pi/2) = -J < 0, U_plus_J = U + J >= 0):
      W(t) = U(t) + J q(t)^2 = U_plus_J(t) - J (1 - q(t)^2),
      I(t) = int_0^t sqrt(2 K W) dt,  q(t) = I(t) / I(pi/2),
      T = 2 I(pi/2),  M = T^2 / (6 J),  dw = sqrt(K / (2 W)) dt.
    Also verifies the exact first-moment identity M == (R/3) int |w| Q dw directly!
    """
    if J <= 0.0:
        raise ValueError(f"Exterior AdS depth J must be > 0, got {J}")
    q = np.sin(t).copy()
    err = float("inf")
    W = np.zeros_like(t)
    F = np.zeros_like(t)
    for _ in range(200):
        W = U_plus_J - J * (1.0 - q) * (1.0 + q)
        W[-1] = 0.0
        if float(np.min(W[:-1])) <= 0.0:
            return {"converged": False, "reason": "W_nonpositive_interior", "min_W_interior": float(np.min(W[:-1]))}
        F = _integ_simpson(np.sqrt(2.0 * K * W), t)
        q_new = F / F[-1]
        err = float(np.max(np.abs(q_new - q)))
        q = q_new
        if err < 1e-14:
            break
    if err > 1e-11:
        return {"converged": False, "reason": "fixed_point_not_converged", "residual": err}

    T = float(2.0 * F[-1])
    M = float((T * T) / (6.0 * J))
    # Integrate proper distance w(t) and H_grad = (2/T) int |w| Q dw = 2 int_0^{pi/2} (1 - q(t)) dw.
    # Near t -> pi/2, W(t) = W_2 cos^2(t) + O(cos^4 t), so s(t) = sqrt(K/(2W)) = c_s / cos(t) + O(cos t).
    # Subtract the exact pole c_s / cos(t) everywhere on [0, pi/2] (Richardson-extrapolated from t[-2], t[-3]):
    #   int_0^t dt' / cos(t') = log((1 + sin t) / cos t),
    # leaving a smooth C^infty remainder s_reg(t) with s_reg(pi/2) = 0!
    cos_t = np.cos(t)
    sin_t = np.sin(t)
    s = np.sqrt(0.5 * K[:-1] / W[:-1])
    fq = np.sqrt(2.0 * K * W)
    c_s = (4.0 * float(s[-1] * cos_t[-2]) - float(s[-2] * cos_t[-3])) / 3.0
    s_reg = np.r_[s - c_s / cos_t[:-1], 0.0]
    w_reg = _integ_simpson(s_reg, t)
    w_grid_int = w_reg[:-1] + c_s * np.log((1.0 + sin_t[:-1]) / cos_t[:-1])
    # H_grad integrand (1 - q(t)) * s(t) vanishes smoothly like O(cos t) at t = pi/2
    H_grad = float(2.0 * _integ_simpson(np.r_[s * (1.0 - q[:-1]), 0.0], t)[-1])
    D_zeros = float(2.0 * np.interp(theta_inv_edge, t[:-1], w_grid_int))
    k_ads = float(T / (6.0 * M))
    ell_s = float(1.0 / k_ads)
    R = float(ell_s / H_grad)

    # Direct check of exact first-moment identity M == (R/3) * 2 * int_0^{pi/2} w(t) * sqrt(2 K W) dt:
    # Split w(t)*fq(t) = [w_reg + c_s log(1 + sin t)] fq(t)
    #                  + c_s (-log cos t) [a_1 cos t + (fq(t) - a_1 cos t)]
    # using the exact closed-form integral int_0^{pi/2} (-log cos t) cos t dt = 1 - log(2)!
    a_1 = (4.0 * float(fq[-2] / cos_t[-2]) - float(fq[-3] / cos_t[-3])) / 3.0
    smooth_wQ = (w_reg + c_s * np.log(1.0 + sin_t)) * fq
    rem_wQ = np.r_[-c_s * np.log(cos_t[:-1]) * (fq[:-1] - a_1 * cos_t[:-1]), 0.0]
    int_abs_w_Q = float(
        2.0 * (float(_integ_simpson(smooth_wQ + rem_wQ, t)[-1]) + c_s * a_1 * (1.0 - math.log(2.0)))
    )
    M_first_moment = float((R / 3.0) * int_abs_w_Q)
    first_moment_rel_err = abs(M - M_first_moment) / max(abs(M), 1e-18)

    # Exact lower bound from positive part of U(t) = U_plus_J(t) - J (vanishes outside the barrier so regular at pi/2):
    U_pos = np.maximum(U_plus_J - J, 0.0)
    int_abs_w_Upos = float(2.0 * _integ_simpson(np.r_[w_grid_int * U_pos[:-1] * s, 0.0], t)[-1])
    M_Upos_bound = float((2.0 * R / 3.0) * int_abs_w_Upos)
    u_min_inv = float(np.min((U_plus_J - J)[t <= theta_inv_edge]))
    M_box_floor = float(R * (D_zeros ** 2) * max(u_min_inv, 0.0) / 6.0)

    return {
        "converged": True,
        "fixed_point_residual": err,
        "J": float(J),
        "T": T,
        "M": M,
        "k_ads": k_ads,
        "ell_s": ell_s,
        "H_grad": H_grad,
        "R": R,
        "D_zeros": D_zeros,
        "max_dtheta_dw": float(np.max(1.0 / s)),
        "first_moment_identity_rel_err": float(first_moment_rel_err),
        "M_Upos_integral_floor": M_Upos_bound,
        "u_min_inverted_arc": u_min_inv,
        "M_box_floor_R_D2_u_over_6": M_box_floor,
    }


def solve_discrete_1d_orbital_wall(
    n: int,
    kappa_over_P: float,
    j_over_P: float,
    D0: float,
    shift: float = 0.0,
) -> dict[str, Any]:
    """Exact 1D discrete angular bond wall minimization (reproducing Clock_Wall & pinning control)."""
    def _bond(y: np.ndarray, hes: bool = False) -> Any:
        t = np.r_[-0.5 * math.pi, y, 0.5 * math.pi]
        h = np.diff(t)
        u = np.cos(2.0 * t)
        v = np.sin(2.0 * t)
        val = (
            kappa_over_P * float(np.sum(1.0 - np.cos(h)))
            + 0.2 * float(np.sum(1.0 - u[:-1] * u[1:]))
            + 0.8 * float(np.sum(v * v))
            + j_over_P * float(np.sum(1.0 + u))
        )
        a = 0.4 * (u[:-2] + u[2:]) + 3.2 * u[1:-1] - 2.0 * j_over_P
        g = kappa_over_P * (np.sin(h[:-1]) - np.sin(h[1:])) + v[1:-1] * a
        if not hes:
            return val, g
        diag = kappa_over_P * (np.cos(h[:-1]) + np.cos(h[1:])) + 2.0 * u[1:-1] * a - 6.4 * (v[1:-1] ** 2)
        off = (-kappa_over_P * np.cos(h) - 0.8 * v[:-1] * v[1:])[1:-1]
        return np.diag(diag) + np.diag(off, 1) + np.diag(off, -1)

    w = np.arange(n, dtype=np.float64) - 0.5 * float(n - 1)
    y0 = 0.25 * math.pi * (np.tanh((w + 0.5 * D0 - shift) / 2.0) + np.tanh((w - 0.5 * D0 - shift) / 2.0))
    res = sopt.minimize(_bond, y0, jac=True, method="BFGS", options={"gtol": 1e-10, "maxiter": 2500})
    y = res.x.copy()
    for _ in range(4):
        H_m = _bond(y, hes=True)
        if float(sla.eigvalsh(H_m)[0]) < 1e-6:
            break
        _, g_v = _bond(y, hes=False)
        step = sla.solve(H_m, g_v, assume_a="pos")
        if float(np.max(np.abs(step))) > 1e-3:
            break
        y = y - step
    e_val, g_val = _bond(y, hes=False)
    evals = sla.eigvalsh(_bond(y, hes=True))
    grad_inf = float(np.max(np.abs(g_val)))
    if grad_inf > 2e-6:
        raise ArithmeticError(f"Discrete wall did not converge: grad_inf={grad_inf:.2e}")
    r = np.cos(y)
    D_z = float(np.diff(np.interp([-THETA_STAR, THETA_STAR], np.maximum.accumulate(y), w))[0])
    op = np.eye(n) - (4.0 * np.diag(r * r) + np.diag(r[1:] * r[:-1], 1)) / C0_CANON
    _, sv, _ = sla.svd(op)
    return {
        "n": n,
        "D0_init": D0,
        "shift": shift,
        "D_zeros": D_z,
        "E_over_P": float(e_val),
        "grad_inf": grad_inf,
        "hess_min_eig": float(evals[0]),
        "chiral_s0": float(sv[-1]),
        "chiral_s1": float(sv[-2]),
    }


# ==============================================================================
# 2. GATE 1 & GATE 3 VORONOI TRIANGLE PARTITION, HADAMARD BOUNDS & CAYLEY PUMP
# ==============================================================================


def build_voronoi_triangle_bounds(
    graph: Any,
    edges_subset: np.ndarray | None = None,
    *,
    loop_budget_b: float = 20.0,
    flat_sv_c415: np.ndarray | None = None,
    face_path_hops: np.ndarray | None = None,
) -> dict[str, Any]:
    """
    Extract all zero-lift closed triangles on `graph` (either FULL faces or a reduced
    edge subset `edges_subset`), partition them into mod-2 independent groups by greedy
    GF(2) elimination, compute Hadamard fermion floor, AND evaluate BOTH:
      (1) GPT Pro's non-negative loop bound (S_g >= 0) with local budget `loop_budget_b`,
      (2) Binding ring-exchange (`S_g^bind = -sum beta_p z^3 cos Phi_p`) certified pure-gauge
          bounds (Hölder lower bound; min of character-expansion `-sum log I_0(t_p)/N` and
          tree-gauge Jensen upper bound), certified Hadamard joint lower bound, AND certified
          Weyl singular-value joint core upper bound over the tree-gauge `[-delta, +delta]`
          box using exact edge spectral norm `sc * (1 + |d|) / c_0` and exact transport hops!
    All three meshes (`FULL`, `z=14`, `z=10`) are compared at matched total loop coupling
    `sum beta_p = N * B_per_mesh_site` (with `n_sites_in_triangles` recorded explicitly).
    """
    p = graph.payload
    i_all = np.asarray(p["i"], dtype=np.int64)
    j_all = np.asarray(p["j"], dtype=np.int64)
    w_all = np.asarray(p["n_wrap"], dtype=np.int64)
    c_all = np.asarray(p["cond"], dtype=np.float64)
    V = np.asarray(p["cell_vol"], dtype=np.float64)
    d_all = np.asarray(p["disp"], dtype=np.float64)
    n = int(len(V))

    # Full matter-operator Hadamard row-norm bound (unchanged by gauge reduction!)
    scale = c_all / (2.0 * np.sqrt(V[i_all] * V[j_all]))
    diag = (np.bincount(i_all, c_all, n) + np.bincount(j_all, c_all, n)) / (2.0 * V) - 0.85
    amp = np.zeros((n, n), dtype=np.float64)
    np.add.at(amp, (i_all, j_all), scale * np.sqrt(1.0 + np.sum(d_all * d_all, axis=1)))
    amp = amp + amp.T
    row_bound = np.sqrt(diag * diag + np.sum(amp * amp, axis=1))
    det_floor_c415_core = float(-4.0 * np.mean(np.log(row_bound / C0_CANON)))
    det_floor_c415_inv = float(-4.0 * np.mean(np.log(1.0 - Z_INV_MIN + Z_INV_MIN * row_bound / C0_CANON)))
    det_r2_slope_c415 = float(4.0 * (1.0 - float(np.mean(diag)) / C0_CANON))
    det_r2_slope_c100 = float(4.0 * (1.0 - float(np.mean(diag)) / 1.0))

    # Select active gauge edge set
    if edges_subset is None:
        e_sel = np.arange(len(i_all), dtype=np.int64)
    else:
        e_sel = np.asarray(edges_subset, dtype=np.int64)
    i_s, j_s, w_s = i_all[e_sel], j_all[e_sel], w_all[e_sel]
    m_edges = int(len(e_sel))

    # Find all closed lifted triangles in e_sel
    edge_map: dict[tuple[int, int, int, int, int, int, int], int] = {}
    adj: list[list[tuple[int, tuple[int, int, int, int, int], int]]] = [[] for _ in range(n)]
    for loc_e in range(m_edges):
        a, b = int(i_s[loc_e]), int(j_s[loc_e])
        wt = tuple(int(c) for c in w_s[loc_e])
        if b < a:
            a, b = b, a
            wt = tuple(-c for c in wt)
        key = (a, b, wt[0], wt[1], wt[2], wt[3], wt[4])
        if key in edge_map:
            raise ArithmeticError(f"Duplicate lifted edge key {key}")
        edge_map[key] = loc_e
        adj[a].append((b, wt, loc_e))

    tri_list: list[tuple[int, int, int]] = []
    for a in range(n):
        for b, v1, e1 in adj[a]:
            for h, v2, e2 in adj[b]:
                e3 = edge_map.get((a, h, v1[0] + v2[0], v1[1] + v2[1], v1[2] + v2[2], v1[3] + v2[3], v1[4] + v2[4]))
                if e3 is not None:
                    tri_list.append((e1, e2, e3))
    tri = np.asarray(tri_list, dtype=np.int64)
    n_tri = int(len(tri))

    # Real cycle rank excluding gradients and 5 torus twists
    sgrad = np.zeros((m_edges, n + 5), dtype=np.float64)
    sgrad[np.arange(m_edges), i_s] = -1.0
    sgrad[np.arange(m_edges), j_s] = 1.0
    sgrad[:, n:] = w_s
    rank_transverse = int(m_edges - np.linalg.matrix_rank(sgrad))
    rank_fund = int(m_edges - n + 1)

    # Greedy GF(2) partition of all triangles into mod-2 independent groups
    groups: list[dict[int, int]] = []
    group_ids: list[int] = []
    for e1, e2, e3 in tri_list:
        row = (1 << e1) | (1 << e2) | (1 << e3)
        placed = False
        for k_g, piv in enumerate(groups):
            if len(piv) == rank_transverse:
                continue
            v = row
            while v and v.bit_length() in piv:
                v ^= piv[v.bit_length()]
            if v:
                group_ids.append(k_g)
                piv[v.bit_length()] = v
                placed = True
                break
        if not placed:
            group_ids.append(len(groups))
            groups.append({row.bit_length(): row})
    group_sizes = [len(g_d) for g_d in groups]
    g_ids_arr = np.asarray(group_ids, dtype=np.int64)
    n_groups = len(groups)

    # Vertex-balanced local loop weights summing to loop_budget_b * n_sites (matched total coupling across all meshes!)
    tri_sites = np.sort(np.c_[i_s[tri], j_s[tri]], axis=1)[:, ::2]
    deg_tri = np.bincount(tri_sites.ravel(), minlength=n)
    # Guard against vertices with zero incident triangles in sparse subsets
    inv_deg = np.where(deg_tri > 0, 1.0 / np.maximum(deg_tri, 1), 0.0)
    n_covered = int(np.sum(deg_tri > 0))
    weights_cov_unit = np.sum(inv_deg[tri_sites], axis=1)  # sums to n_covered
    if n_tri > 0 and abs(float(np.sum(weights_cov_unit)) - float(n_covered)) > 1e-8:
        raise ArithmeticError("Triangle weight budget sum mismatch")
    # Rescale so total budget sum(weights_mesh_unit) == n (equal total coupling N * B across FULL, z=14, z=10!)
    weights_mesh_unit = weights_cov_unit * (float(n) / float(max(n_covered, 1)))
    w_b20 = loop_budget_b * weights_mesh_unit

    # 1. GPT Pro's NON-NEGATIVE exchange lower bound (at matched total budget b = 20 * n)
    fg_nonneg_core = 0.0
    fg_nonneg_inv = 0.0
    if n_tri > 0:
        for z_val, is_core in [(1.0, True), (Z_INV_MIN, False)]:
            t_w = w_b20 * (z_val ** 3)
            vals_k = [
                float(-np.sum(np.log(i0e(float(k) * t_w[g_ids_arr < k]))) / (float(k) * float(n)))
                for k in range(1, n_groups + 1)
            ]
            if is_core:
                fg_nonneg_core = max(vals_k)
            else:
                fg_nonneg_inv = max(vals_k)

    # Exact spectral 2-norm per full Voronoi face for Hermitian H_V3A / C0_CANON:
    # Each edge block H_{ij} = sc * (-I_4 +- d.gamma) / c_0 has exact singular values sc*(1 +- |d|)/c_0,
    # so spectral 2-norm ||H_{ij}||_2 = sc * (1 + |d|) / c_0!
    edge_spec_norm = scale * (1.0 + np.sqrt(np.sum(d_all * d_all, axis=1))) / C0_CANON
    hops_arr = np.ones(len(i_all), dtype=np.float64) if face_path_hops is None else np.asarray(face_path_hops, dtype=np.float64)
    sv_flat = np.asarray(flat_sv_c415, dtype=np.float64) if flat_sv_c415 is not None else None
    sv_min_flat = float(np.min(sv_flat)) if sv_flat is not None else 0.0

    def _weyl_delta_H_bound(delta: float) -> float:
        """Exact block-Schur bound ||H(U) - H(1)||_2 <= max_i sum_{f ni i} ||H_f||_2 * 2 sin(min(pi, L_f delta)/2) (symmetric block norms ||H_ij||_2 == ||H_ji||_2)."""
        ph_max = np.minimum(math.pi, hops_arr * delta)
        d_edge = edge_spec_norm * (2.0 * np.sin(0.5 * ph_max))
        rs = np.zeros(n, dtype=np.float64)
        np.add.at(rs, i_all, d_edge)
        np.add.at(rs, j_all, d_edge)
        return float(np.max(rs))

    # Find exact maximum tree-gauge half-width delta_weyl_max where Delta(delta) < sv_min(H_flat)
    delta_weyl_max = 0.0
    if sv_flat is not None and sv_min_flat > 0.0:
        if _weyl_delta_H_bound(math.pi) < sv_min_flat:
            delta_weyl_max = math.pi
        else:
            delta_weyl_max = float(sopt.brentq(lambda dlt: _weyl_delta_H_bound(dlt) - sv_min_flat, 1e-9, math.pi, xtol=1e-10))

    # 2. BINDING ring exchange S_g^bind = -sum beta_p z^3 cos Phi_p
    def _binding_fg_bounds(B_per_site: float, z_val: float) -> tuple[float, float, float | None, float | None]:
        if n_tri == 0 or B_per_site <= 0.0 or z_val <= 0.0:
            return 0.0, 0.0, None, None
        t_all = (B_per_site * weights_mesh_unit) * (z_val ** 3)

        def _log_i0(x: np.ndarray) -> np.ndarray:
            return x + np.log(i0e(x))

        # Certified Hölder lower bound over ALL G GF(2)-independent groups
        cand_lo = []
        a_eq = 1.0 / float(n_groups)
        cand_lo.append(float(-a_eq * np.sum(_log_i0(t_all / a_eq)) / float(n)))
        g_sums = np.array([float(np.sum(t_all[g_ids_arr == j])) for j in range(n_groups)], dtype=np.float64)
        tot_t = float(np.sum(g_sums))
        if tot_t > 0.0:
            alphas = np.maximum(g_sums / tot_t, 1e-12)
            alphas /= float(np.sum(alphas))
            val_b = 0.0
            for j in range(n_groups):
                tj = t_all[g_ids_arr == j]
                val_b += float(alphas[j]) * float(np.sum(_log_i0(tj / float(alphas[j]))))
            cand_lo.append(float(-val_b / float(n)))
        f_lo = max(cand_lo)

        # Certified pure-gauge upper bound: min of exact positive-character bound (-sum log I_0(t_p)/N)
        # AND tree-gauge [-delta, delta] Jensen bound!
        f_char_hi = float(-np.sum(_log_i0(t_all)) / float(n))

        def _ub_gauge(delta: float) -> float:
            sinc3 = (math.sin(delta) / delta) ** 3
            return (float(rank_fund) / float(n)) * math.log(math.pi / delta) - (tot_t / float(n)) * sinc3

        opt_u = sopt.minimize_scalar(_ub_gauge, bounds=(1e-4, math.pi), method="bounded")
        f_hi = min(f_char_hi, float(opt_u.fun))

        # Certified JOINT core upper bound (z = 1 only): combine tree-gauge Jensen bound with
        # deterministic Weyl singular-value bound -1/N sum log(sv_k - Delta(delta)) over delta in (0, delta_weyl_max)!
        joint_hi_cert: float | None = None
        delta_opt_joint: float | None = None
        if abs(z_val - 1.0) < 1e-12 and sv_flat is not None and delta_weyl_max > 2e-4:
            hi_lim = 0.995 * delta_weyl_max

            def _ub_joint(delta: float) -> float:
                d_err = _weyl_delta_H_bound(delta)
                if d_err >= sv_min_flat:
                    return 1e12
                f_det_ub = float(-np.sum(np.log(sv_flat - d_err)) / float(n))
                return _ub_gauge(delta) + f_det_ub

            opt_j = sopt.minimize_scalar(_ub_joint, bounds=(1e-4, hi_lim), method="bounded")
            if math.isfinite(float(opt_j.fun)) and float(opt_j.fun) < 1e10:
                joint_hi_cert = float(opt_j.fun)
                delta_opt_joint = float(opt_j.x)

        return f_lo, f_hi, joint_hi_cert, delta_opt_joint

    bind_scan = []
    for B_site in (2.0, 5.0, 10.0, 20.0, 40.0, 80.0, 150.0, 250.0):
        lo1, hi1, jhi_cert, dlt_j = _binding_fg_bounds(B_site, 1.0)
        lo_inv, hi_inv, _, _ = _binding_fg_bounds(B_site, Z_INV_MIN)
        bind_scan.append(
            {
                "B_per_mesh_site": B_site,
                "fg_bind_core_lo": lo1,
                "fg_bind_core_hi": hi1,
                "joint_core_lo_certified": lo1 + det_floor_c415_core,
                "joint_core_hi_certified_weyl": jhi_cert,
                "weyl_delta_opt": dlt_j,
                "fg_bind_inv083_lo": lo_inv,
                "fg_bind_inv083_hi": hi_inv,
                "joint_inv083_lo_certified": lo_inv + det_floor_c415_inv,
            }
        )

    return {
        "n_sites": n,
        "n_edges": m_edges,
        "n_triangles": n_tri,
        "n_sites_in_triangles": n_covered,
        "rank_fund": rank_fund,
        "rank_transverse": rank_transverse,
        "n_mod2_groups": n_groups,
        "mod2_group_sizes": group_sizes,
        "max_row_bound_ai": float(np.max(row_bound)),
        "weyl_delta_max_c415": float(delta_weyl_max),
        "det_r2_slope_c415": det_r2_slope_c415,
        "det_r2_slope_c100_must_fail": det_r2_slope_c100,
        "det_floor_c415_core": det_floor_c415_core,
        "det_floor_c415_inv083": det_floor_c415_inv,
        "nonneg_b20_fg_core_lo": fg_nonneg_core,
        "nonneg_b20_fg_inv083_lo": fg_nonneg_inv,
        "nonneg_b20_joint_inv083_lo": fg_nonneg_inv + det_floor_c415_inv,
        "nonneg_b20_M_floor_R400_D8": float((fg_nonneg_inv + det_floor_c415_inv) * 400.0 * 64.0 / 6.0),
        "binding_scan": bind_scan,
    }


def verify_voronoi_cayley_flux_pump(backend: eng.VoronoiFVMOpticalBackend, graph: Any) -> list[dict[str, Any]]:
    """Verify exact 5th-twist Cayley valence winding on the 144-site relaxed Voronoi mesh (with must-fail controls)."""
    p = graph.payload
    y = graph.pts / graph.Ls
    dx = p["disp"] / graph.Ls
    w4 = p["n_wrap"][:, 4]
    n = int(len(graph.pts))

    def _flux_phases(ku: int, kv: int) -> np.ndarray:
        ang = np.zeros(len(p["i"]), dtype=np.float64)
        for a, b, num in ((0, 1, ku), (2, 3, kv)):
            if num != 0:
                ang += float(num) * ((y[p["i"], a] + 0.5 * dx[:, a]) * dx[:, b] - p["n_wrap"][:, a] * y[p["j"], b])
        return 2.0 * math.pi * ang

    out = []
    cases = [(1, 1, -0.85), (1, -1, -0.85), (1, 0, -0.85), (0, 0, -0.85), (1, 1, -0.65), (1, 1, +0.10)]
    for ku, kv, mu in cases:
        th = _flux_phases(ku, kv)
        Hs = []
        lmin_B = 0.0
        for j_t in range(3):
            B_m, H_m = backend._assemble_variant_b_pair(graph, th + w4 * (j_t * 2.0 * math.pi / 3.0), m_val=mu, op_kind="V3A")
            if H_m is None:
                raise ArithmeticError("Unexpected None Dirac operator")
            if j_t == 0:
                lmin_B = float(sla.eigvalsh(B_m, subset_by_index=[0, 0])[0])
            Hs.append(H_m)
        H0, Hp, Hm = np.fft.fft(np.asarray(Hs), axis=0) / 3.0
        mask = (np.abs(Hp) + np.abs(Hm)).max(axis=0) > 1e-12
        H1 = H0 + Hp + Hm
        sol = sla.solve(H1, np.column_stack((Hp[:, mask], Hm[:, mask])))
        A_b, B_b = np.hsplit(sol[mask], 2)
        L_b = int(len(A_b))
        I_b = np.eye(L_b, dtype=np.complex128)
        C_comp = np.block([[np.zeros_like(I_b), I_b], [2.0 * (A_b + B_b) - I_b, 2.0j * (B_b - A_b)]])
        roots = sla.eigvals(C_comp, overwrite_a=True)
        root_gap = float(np.min(np.abs(roots.imag)))
        if not math.isfinite(root_gap) or root_gap < 1e-7:
            raise ArithmeticError(f"Near-singular Cayley root gap {root_gap:.2e}")
        winding = int(np.sum(roots.imag < 0.0) - L_b)
        out.append({"F01": ku, "F23": kv, "m_eff": mu, "lmin_B": lmin_B, "cayley_winding": winding, "root_gap": root_gap})
    return out


# ==============================================================================
# 3. GATE 2: LIVE 5D COMPACT U(1) BINDING THERMODYNAMIC INTEGRATION & SHOOT
# ==============================================================================


def _compute_3p5_exact_gaussian_anchor(
    betas_anchor: tuple[float, ...],
    seed: int,
    n_draw: int = 4000,
) -> dict[str, Any]:
    """
    Exact spanning-tree Gaussian free energy + non-perturbative Gaussian importance-sampling
    anharmonic shift on the `3^5` periodic hypercubic lattice at high `beta` (`4.0, 6.0`):
      f_quad(beta) = -10 beta + (968 / (2 V)) log(2 pi beta) + (log det'(B^T B) - log det G_0) / (2 V)
      f_ord(beta)  = f_quad(beta) - (1 / V) log <exp(beta sum_p (cos Phi_p - 1 + Phi_p^2 / 2))>_quad
    Also verifies the Kirchhoff/Faddeev-Popov identity
      log det'(B^T B) - log det G_0 == 3 sum_{k != 0} log(k_hat^2) - 2 log V
    directly to < 1e-11 and reports exact 2-loop comparison, IS ESS, and jackknife SE!
    """
    L, d = 3, 5
    V = L ** d  # 243

    def _sid(c: list[int]) -> int:
        s = 0
        for x in c:
            s = s * L + (x % L)
        return s

    edges: list[tuple[int, int]] = []
    edge_idx: dict[tuple[int, int], int] = {}
    for mu in range(d):
        for idx in range(V):
            c = []
            tmp = idx
            for _ in range(d):
                c.append(tmp % L)
                tmp //= L
            c = c[::-1]
            c2 = list(c)
            c2[mu] = (c2[mu] + 1) % L
            edge_idx[(mu, idx)] = len(edges)
            edges.append((idx, _sid(c2)))

    adj: list[list[tuple[int, int]]] = [[] for _ in range(V)]
    for e_id, (u, v) in enumerate(edges):
        adj[u].append((v, e_id))
        adj[v].append((u, e_id))

    visited = {0}
    tree_edges: set[int] = set()
    q_bfs = [0]
    while q_bfs:
        u = q_bfs.pop(0)
        for v, e_id in adj[u]:
            if v not in visited:
                visited.add(v)
                tree_edges.add(e_id)
                q_bfs.append(v)

    cotree = [e for e in range(len(edges)) if e not in tree_edges]
    cpos = {e: i for i, e in enumerate(cotree)}
    B = np.zeros((10 * V, len(cotree)), dtype=np.float64)
    p_row = 0
    for idx in range(V):
        c = []
        tmp = idx
        for _ in range(d):
            c.append(tmp % L)
            tmp //= L
        c = c[::-1]
        for mu in range(d):
            cm = list(c)
            cm[mu] = (cm[mu] + 1) % L
            sm = _sid(cm)
            for nu in range(mu + 1, d):
                cn = list(c)
                cn[nu] = (cn[nu] + 1) % L
                sn = _sid(cn)
                for e_id, sgn in [
                    (edge_idx[(mu, idx)], 1.0),
                    (edge_idx[(nu, sm)], 1.0),
                    (edge_idx[(mu, sn)], -1.0),
                    (edge_idx[(nu, idx)], -1.0),
                ]:
                    if e_id in cpos:
                        B[p_row, cpos[e_id]] += sgn
                p_row += 1

    ev, vecs = sla.eigh(B.T @ B)
    mask_nz = ev > 1e-10
    ev_nz = ev[mask_nz]
    vecs_nz = vecs[:, mask_nz]  # (973, 968)
    if len(ev_nz) != 968:
        raise ArithmeticError(f"Expected 968 nonzero Maxwell modes on 3^5, got {len(ev_nz)}")

    # Exact integer null-space basis Z_poly for the 5 Polyakov holonomies
    Z_poly = np.zeros((len(cotree), d), dtype=np.float64)
    for mu in range(d):
        chi = np.zeros(V, dtype=np.float64)
        seen = {0}
        q_b = [0]
        while q_b:
            u = q_b.pop(0)
            for v, e_id in adj[u]:
                if e_id in tree_edges and v not in seen:
                    seen.add(v)
                    is_fwd = edges[e_id][0] == u
                    e_mu = e_id // V
                    chi[v] = chi[u] + (1.0 / float(L) if e_mu == mu else 0.0) * (1.0 if is_fwd else -1.0)
                    q_b.append(v)
        for ci, e_id in enumerate(cotree):
            u, v = edges[e_id]
            e_mu = e_id // V
            Z_poly[ci, mu] = (1.0 / float(L) if e_mu == mu else 0.0) - (chi[v] - chi[u])
    if float(np.max(np.abs(B @ Z_poly))) > 1e-12:
        raise ArithmeticError("Z_poly not in ker(B)")
    logdet_B = float(np.sum(np.log(ev_nz)))
    logdet_G0 = float(np.linalg.slogdet(Z_poly.T @ Z_poly)[1])
    log_det_ratio = logdet_B - logdet_G0

    # Cross-check exact Kirchhoff/Faddeev-Popov momentum identity
    ks = [2.0 * math.pi * j / float(L) for j in range(L)]
    k2_nz = [
        sum(2.0 - 2.0 * math.cos(ks[x]) for x in (a, b, c0, e0, f0))
        for a in range(L)
        for b in range(L)
        for c0 in range(L)
        for e0 in range(L)
        for f0 in range(L)
        if (a or b or c0 or e0 or f0)
    ]
    log_det_mom_pred = 3.0 * float(np.sum(np.log(k2_nz))) - 2.0 * math.log(float(V))
    kirchhoff_err = abs(log_det_ratio - log_det_mom_pred)
    if kirchhoff_err > 1e-10:
        raise ArithmeticError(f"Kirchhoff/Faddeev-Popov identity mismatch: {kirchhoff_err:.2e}")

    M_phi = (B @ vecs_nz) / np.sqrt(ev_nz)[None, :]  # (2430, 968)
    rng = _make_rng(seed)
    Z_std = rng.standard_normal((968, n_draw))
    Phi_unit = M_phi @ Z_std  # (2430, n_draw)
    c_p = 968.0 / float(10 * V)

    anchors: dict[str, Any] = {}
    n_blk = 10
    b_sz = n_draw // n_blk
    for b_ref in betas_anchor:
        Phi = Phi_unit / math.sqrt(b_ref)
        lw = b_ref * np.sum(np.cos(Phi) - 1.0 + 0.5 * Phi * Phi, axis=0)
        lse = float(logsumexp(lw))
        df_anh = -(lse - math.log(float(n_draw))) / float(V)
        w = np.exp(lw - lse)
        ess = float(1.0 / np.sum(w * w))
        # Block-jackknife SE on df_anh
        jk_df = np.zeros(n_blk, dtype=np.float64)
        for j in range(n_blk):
            mask_j = np.ones(n_draw, dtype=bool)
            mask_j[j * b_sz : (j + 1) * b_sz] = False
            lw_j = lw[mask_j]
            jk_df[j] = -(float(logsumexp(lw_j)) - math.log(float(len(lw_j)))) / float(V)
        se_df = float(math.sqrt(float(n_blk - 1) / float(n_blk) * float(np.sum((jk_df - np.mean(jk_df)) ** 2))))
        f_quad = -10.0 * b_ref + (968.0 / (2.0 * float(V))) * math.log(2.0 * math.pi * b_ref) + 0.5 * log_det_ratio / float(V)
        f_2loop = f_quad - (5.0 / 4.0) * (c_p ** 2) / b_ref
        anchors[f"{b_ref:.1f}"] = {
            "beta_ref": float(b_ref),
            "f_quad": float(f_quad),
            "f_2loop": float(f_2loop),
            "df_anharm_is": float(df_anh),
            "se_df_anharm_jk": se_df,
            "f_exact_is": float(f_quad + df_anh),
            "diff_vs_2loop": float((f_quad + df_anh) - f_2loop),
            "ess_is": ess,
            "n_draw": n_draw,
            "max_abs_phi": float(np.max(np.abs(Phi))),
            "frac_phi_gt_pi": float(np.mean(np.abs(Phi) >= math.pi)),
            "jk_f_exact_is": [float(f_quad + x) for x in jk_df],
        }
    return {
        "kirchhoff_fp_identity_err": float(kirchhoff_err),
        "log_det_ratio_tree": float(log_det_ratio),
        "anchors": anchors,
    }


def _project_ap5_polyakov_holonomy(U_cfg: np.ndarray) -> np.ndarray:
    """
    Gauge-invariantly shift the 5 global Polyakov-loop holonomies on `3^5` to the canonical
    anti-periodic twist `phi_mu = pi` (`AP5`), multiplying all links along axis `mu` by
    `exp(i (pi - arg(mean_perp prod_{x_mu} U_mu)) / 3)`. Leaves EVERY plaquette `Phi_p`
    identically invariant to machine precision!
    """
    U_ap = U_cfg.copy()
    for mu in range(5):
        poly = np.prod(U_ap[mu], axis=mu)
        phi_poly = float(np.angle(np.mean(poly)))
        U_ap[mu] *= np.exp(1.0j * (math.pi - phi_poly) / 3.0)
    return U_ap


def run_5d_compact_u1_ti_and_binding_shoot() -> dict[str, Any]:
    """
    Compute the exact equilibrium 5D compact U(1) free energy `f_eq(beta) = min(f_dis(beta), f_ord(beta))`
    on `3^5` via Two-Branch Thermodynamic Integration (disordered branch integrated upward from
    exact `f_dis(0) = 0`; ordered branch anchored at `beta_ref = 6.0` via exact spanning-tree
    Gaussian + IS anchor and independently cross-checked at `beta = 4.0`, integrated downward
    to `beta = 0.70`, with paired independent seeds on EVERY beta of BOTH branches!), evaluate
    the LIVE gauge-coupled `3^5` charged fermion determinant on both branches (with gauge-invariant
    AP5 Polyakov-holonomy projection preserving every plaquette identically, configuration-level
    clamped cubic splines enforcing exact `g'(0) = -12.6` and exact Jensen `f_PQ <= f_Q`, and
    full node-resolved ESS grids), and solve the pole-regularized coupled 5D Einstein shoots
    with full correlated block-jackknife uncertainty propagation!
    """
    shape = (3, 3, 3, 3, 3)
    n_sites = 3 ** 5  # 243

    # Exact 3-coloring for L = 3 periodic 5-torus (exact detailed balance for simultaneous color updates!)
    coords = np.indices(shape)
    colors_by_mu = [sum(coords[nu] for nu in range(5) if nu != mu) % 3 for mu in range(5)]

    def _run_single_branch_chain(
        beta: float,
        init_mode: str,
        seed: int,
        n_sweeps: int = 440,
        skip: int = 120,
        save_every: int | None = None,
    ) -> tuple[np.ndarray, list[np.ndarray]]:
        """Run a pure single-phase 3-color Metropolis chain on `3^5`."""
        rng = _make_rng(seed)
        if init_mode == "cold":
            th = rng.uniform(-0.08, 0.08, (5,) + shape)
        else:
            th = rng.uniform(-math.pi, math.pi, (5,) + shape)
        U = np.exp(1.0j * th)
        sw_w = min(math.pi, 1.35 / math.sqrt(max(float(beta), 0.15)))
        plaqs = np.zeros(n_sweeps - skip, dtype=np.float64)
        saved: list[np.ndarray] = []

        for sw in range(n_sweeps):
            for mu in range(5):
                col_arr = colors_by_mu[mu]
                for col in (0, 1, 2):
                    mask = col_arr == col
                    staple = np.zeros(shape, dtype=np.complex128)
                    for nu in range(5):
                        if nu == mu:
                            continue
                        u_nu_xpmu = np.roll(U[nu], -1, axis=mu)
                        u_mu_xpnu = np.roll(U[mu], -1, axis=nu)
                        staple += u_nu_xpmu * u_mu_xpnu.conj() * U[nu].conj()
                        u_nu_xpmumnu = np.roll(np.roll(U[nu], -1, axis=mu), 1, axis=nu)
                        u_mu_xmnu = np.roll(U[mu], 1, axis=nu)
                        u_nu_xmnu = np.roll(U[nu], 1, axis=nu)
                        staple += u_nu_xpmumnu.conj() * u_mu_xmnu.conj() * u_nu_xmnu
                    u_old = U[mu][mask]
                    st_m = staple[mask]
                    d_ang = rng.uniform(-sw_w, sw_w, size=u_old.shape)
                    u_new = u_old * np.exp(1.0j * d_ang)
                    dS = -beta * np.real((u_new - u_old) * st_m)
                    acc = (dS <= 0.0) | (rng.random(size=u_old.shape) < np.exp(-np.maximum(dS, 0.0)))
                    U[mu][mask] = np.where(acc, u_new, u_old)

            if sw >= skip:
                _, pl = s6a.wilson_action_and_plaq_nd(U)
                plaqs[sw - skip] = float(pl)
                if save_every is not None and ((sw - skip) % save_every == 0) and len(saved) < 12:
                    saved.append(U.copy())
        return plaqs, saved

    # 1. High-beta exact spanning-tree Gaussian + IS anchors at beta = 6.0 (primary) and beta = 4.0 (independent check!)
    anchor_info = _compute_3p5_exact_gaussian_anchor((4.0, 6.0), seed=8220000, n_draw=4000)
    f_anc_6 = float(anchor_info["anchors"]["6.0"]["f_exact_is"])
    f_anc_4 = float(anchor_info["anchors"]["4.0"]["f_exact_is"])
    jk_anc_6 = np.asarray(anchor_info["anchors"]["6.0"]["jk_f_exact_is"], dtype=np.float64)  # length 10

    # 2. Disordered branch grid: beta in [0.00, 0.755], two independent Haar seeds per beta!
    betas_dis = np.array(
        [0.00, 0.06, 0.12, 0.18, 0.24, 0.30, 0.36, 0.42, 0.48, 0.54, 0.60, 0.64, 0.68, 0.70, 0.72, 0.735, 0.745, 0.755],
        dtype=np.float64,
    )
    det_betas_dis = np.array([0.00, 0.24, 0.48, 0.64, 0.72, 0.745], dtype=np.float64)
    det_dis_idx = {int(np.argmin(np.abs(betas_dis - bv))): bv for bv in det_betas_dis}

    # 3. Ordered branch grid: beta in [0.730, 6.00] (safely above ordered spinodal ~0.72), two independent cold seeds per beta!
    betas_ord = np.array(
        [
            0.730, 0.740, 0.750, 0.765, 0.785, 0.815, 0.855, 0.91,
            0.98, 1.06, 1.15, 1.25, 1.40, 1.60, 1.85, 2.15, 2.55, 3.00, 3.50, 4.00, 4.65, 5.30, 6.00,
        ],
        dtype=np.float64,
    )
    det_betas_ord = np.array([0.730, 0.750, 0.785, 0.91, 1.25], dtype=np.float64)
    det_ord_idx = {int(np.argmin(np.abs(betas_ord - bv))): bv for bv in det_betas_ord}

    n_blk = 10  # 10 correlated jackknife blocks across ALL chains & anchor!

    def _run_branch(
        b_grid: np.ndarray,
        init_mode: str,
        seed_base: int,
        det_idx_map: dict[int, float],
        max_phase_jump: tuple[float, float],
    ) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray, dict[int, list[np.ndarray]], float]:
        """Run paired independent chains (seed A & B) on every beta of a single branch; verify zero cross-phase tunneling."""
        n_b = len(b_grid)
        p_A = np.zeros(n_b, dtype=np.float64)
        se_A = np.zeros(n_b, dtype=np.float64)
        p_B = np.zeros(n_b, dtype=np.float64)
        se_B = np.zeros(n_b, dtype=np.float64)
        blk_means = np.zeros((n_blk, n_b), dtype=np.float64)
        saved_map: dict[int, list[np.ndarray]] = {k: [] for k in det_idx_map}

        for i, bv in enumerate(b_grid):
            sv_step = 26 if i in det_idx_map else None
            trA, cfA = _run_single_branch_chain(float(bv), init_mode, seed_base + 2 * i, 440, 120, sv_step)
            trB, cfB = _run_single_branch_chain(float(bv), init_mode, seed_base + 2 * i + 1, 440, 120, sv_step)
            # Check that neither chain tunnelled to the opposite phase inside the branch window
            lo_ok, hi_ok = max_phase_jump
            if float(np.mean(trA)) < lo_ok or float(np.mean(trA)) > hi_ok or float(np.mean(trB)) < lo_ok or float(np.mean(trB)) > hi_ok:
                raise ArithmeticError(
                    f"Single-branch chain ({init_mode}) tunnelled at beta={bv:.3f}: meanA={np.mean(trA):.3f}, meanB={np.mean(trB):.3f}"
                )
            p_A[i], se_A[i] = s6a.block_jackknife_mean_se(trA.tolist(), 5)
            p_B[i], se_B[i] = s6a.block_jackknife_mean_se(trB.tolist(), 5)
            # 5 blocks from A + 5 blocks from B = 10 independent blocks!
            b5_A = np.mean(trA[:320].reshape(5, 64), axis=1)
            b5_B = np.mean(trB[:320].reshape(5, 64), axis=1)
            blk_means[:, i] = np.concatenate([b5_A, b5_B])
            if i in det_idx_map:
                saved_map[i] = cfA + cfB  # 24 independent configs (12 from seed A + 12 from seed B)

        p_full = np.mean(blk_means, axis=0)
        jk_p = np.zeros((n_blk, n_b), dtype=np.float64)
        for j in range(n_blk):
            jk_p[j] = (np.sum(blk_means, axis=0) - blk_means[j]) / float(n_blk - 1)
        se_full = np.sqrt(float(n_blk - 1) / float(n_blk) * np.sum((jk_p - np.mean(jk_p, axis=0)) ** 2, axis=0))
        z_ab = np.abs(p_A - p_B) / np.maximum(np.sqrt(se_A * se_A + se_B * se_B), 1e-12)
        return p_full, se_full, jk_p, p_A, p_B, saved_map, float(np.max(z_ab))

    p_dis, se_pdis, jk_pdis, p_disA, p_disB, cfgs_dis, max_z_dis_ab = _run_branch(
        betas_dis, "haar", 8221000, det_dis_idx, (-0.05, 0.45)
    )
    p_ord, se_pord, jk_pord, p_ordA, p_ordB, cfgs_ord, max_z_ord_ab = _run_branch(
        betas_ord, "cold", 8222000, det_ord_idx, (0.52, 1.00)
    )

    def _int_dis_trap(p_vec: np.ndarray) -> np.ndarray:
        fg = np.zeros(len(betas_dis), dtype=np.float64)
        for k in range(1, len(betas_dis)):
            fg[k] = fg[k - 1] - 10.0 * 0.5 * (p_vec[k - 1] + p_vec[k]) * (betas_dis[k] - betas_dis[k - 1])
        return fg

    def _int_dis_spline(p_vec: np.ndarray) -> np.ndarray:
        ant = sint.PchipInterpolator(betas_dis, p_vec).antiderivative()
        return np.asarray(-10.0 * (ant(betas_dis) - ant(0.0)), dtype=np.float64)

    c_p_1loop = 968.0 / float(10 * n_sites)  # exact 1-loop 3^5 coefficient: p_1loop(b) = 1 - c_p / (2 b)

    def _int_ord_trap(p_vec: np.ndarray, f_top: float) -> np.ndarray:
        """
        Integrate ordered branch downward from `f_top = f_ord(betas_ord[-1])`, subtracting
        the exact 1-loop curve `p_1loop(b) = 1 - c_p / (2 b)` analytically:
          10 * int_{b1}^{b2} p_1loop(b) db = 10*(b2 - b1) - 5*c_p*log(b2/b1)
        so only the tiny smooth O(1/b^2) anharmonic residual `r(b) = p(b) - p_1loop(b)` is
        integrated numerically (eliminating 1/b concavity discretization bias!).
        """
        r_vec = p_vec - (1.0 - 0.5 * c_p_1loop / betas_ord)
        fg = np.zeros(len(betas_ord), dtype=np.float64)
        fg[-1] = f_top
        for k in range(len(betas_ord) - 2, -1, -1):
            b1, b2 = float(betas_ord[k]), float(betas_ord[k + 1])
            i_1loop = 10.0 * (b2 - b1) - 5.0 * c_p_1loop * math.log(b2 / b1)
            i_rem = 10.0 * 0.5 * (float(r_vec[k]) + float(r_vec[k + 1])) * (b2 - b1)
            fg[k] = fg[k + 1] + i_1loop + i_rem
        return fg

    def _int_ord_spline(p_vec: np.ndarray, f_top: float) -> np.ndarray:
        r_vec = p_vec - (1.0 - 0.5 * c_p_1loop / betas_ord)
        ant = sint.PchipInterpolator(betas_ord, r_vec).antiderivative()
        b_top = float(betas_ord[-1])
        i_1loop = 10.0 * (b_top - betas_ord) - 5.0 * c_p_1loop * np.log(b_top / betas_ord)
        i_rem = 10.0 * (float(ant(b_top)) - ant(betas_ord))
        return np.asarray(f_top + i_1loop + i_rem, dtype=np.float64)

    f_dis = _int_dis_trap(p_dis)
    f_dis_sp = _int_dis_spline(p_dis)
    f_ord = _int_ord_trap(p_ord, f_anc_6)
    f_ord_sp = _int_ord_spline(p_ord, f_anc_6)

    # Independent cross-check of ordered branch TI against the SECOND exact Gaussian-IS anchor at beta = 4.0!
    idx_b4 = int(np.argmin(np.abs(betas_ord - 4.0)))
    anchor_4_ti_vs_is_diff = abs(float(f_ord[idx_b4]) - f_anc_4)
    anchor_4_spline_vs_is_diff = abs(float(f_ord_sp[idx_b4]) - f_anc_4)

    # 10-block correlated jackknife curves for f_dis, f_ord, and exact crossing beta_c!
    jk_fdis = np.array([_int_dis_trap(jk_pdis[j]) for j in range(n_blk)], dtype=np.float64)
    jk_ford = np.array([_int_ord_trap(jk_pord[j], float(jk_anc_6[j])) for j in range(n_blk)], dtype=np.float64)
    se_fdis = np.sqrt(float(n_blk - 1) / float(n_blk) * np.sum((jk_fdis - np.mean(jk_fdis, axis=0)) ** 2, axis=0))
    se_ford = np.sqrt(float(n_blk - 1) / float(n_blk) * np.sum((jk_ford - np.mean(jk_ford, axis=0)) ** 2, axis=0))

    fdis_pchip = sint.PchipInterpolator(betas_dis, f_dis)
    ford_pchip = sint.PchipInterpolator(betas_ord, f_ord)
    fdis_sp_pchip = sint.PchipInterpolator(betas_dis, f_dis_sp)
    ford_sp_pchip = sint.PchipInterpolator(betas_ord, f_ord_sp)
    pdis_pchip = sint.PchipInterpolator(betas_dis, p_dis)
    pord_pchip = sint.PchipInterpolator(betas_ord, p_ord)

    beta_c_eq = float(sopt.brentq(lambda b: float(fdis_pchip(b)) - float(ford_pchip(b)), 0.720, 0.755, xtol=1e-7))
    beta_c_spline = float(sopt.brentq(lambda b: float(fdis_sp_pchip(b)) - float(ford_sp_pchip(b)), 0.720, 0.755, xtol=1e-7))
    fdis_jk_pchips = [sint.PchipInterpolator(betas_dis, jk_fdis[j]) for j in range(n_blk)]
    ford_jk_pchips = [sint.PchipInterpolator(betas_ord, jk_ford[j]) for j in range(n_blk)]
    pdis_jk_pchips = [sint.PchipInterpolator(betas_dis, jk_pdis[j]) for j in range(n_blk)]
    pord_jk_pchips = [sint.PchipInterpolator(betas_ord, jk_pord[j]) for j in range(n_blk)]
    jk_bc = np.array(
        [float(sopt.brentq(lambda b: float(fdis_jk_pchips[j](b)) - float(ford_jk_pchips[j](b)), 0.720, 0.755, xtol=1e-7)) for j in range(n_blk)],
        dtype=np.float64,
    )
    se_beta_c_jk = float(math.sqrt(float(n_blk - 1) / float(n_blk) * float(np.sum((jk_bc - np.mean(jk_bc)) ** 2))))

    def _feq_eval(b_arr: np.ndarray | float, f_d_fn: Any, f_o_fn: Any, b_c_val: float) -> np.ndarray | float:
        ba = np.asarray(b_arr, dtype=np.float64)
        sc = ba.ndim == 0
        b1 = np.atleast_1d(ba)
        out = np.where(b1 < b_c_val, f_d_fn(np.minimum(b1, float(betas_dis[-1]))), f_o_fn(np.maximum(b1, float(betas_ord[0]))))
        return float(out[0]) if sc else out

    # Evaluate equilibrium TI summary & exact analytical bounds on a clean 24-point table across [0.00, 1.25]
    betas_tab = np.array(
        [0.00, 0.06, 0.12, 0.18, 0.24, 0.30, 0.36, 0.42, 0.48, 0.54, 0.60, 0.64, 0.68, 0.70, 0.72, 0.735, 0.745, 0.755, 0.79, 0.86, 0.91, 1.06, 1.15, 1.25],
        dtype=np.float64,
    )
    ti_rows = []
    max_bound_z_excess = 0.0
    max_ti_trap_vs_spline_diff = 0.0
    for b_val in betas_tab:
        bf = float(b_val)
        if bf == 0.0:
            lo_b, c_hi, t_hi, hi_b = 0.0, 0.0, 0.0, 0.0
        else:
            a1, a2 = 8.0 / 90.0, 1.0 / 90.0
            lo_h = -(10.0 * a1 * (8.0 / 9.0) * ((bf / a1) + math.log(float(i0e(bf / a1)))) + 10.0 * a2 * (1.0 / 9.0) * ((bf / a2) + math.log(float(i0e(bf / a2)))))
            lo_b = max(-10.0 * bf, lo_h)
            c_hi = -10.0 * (bf + math.log(float(i0e(bf))))
            rf_v = float(5 * n_sites - n_sites + 1) / float(n_sites)
            opt_u = sopt.minimize_scalar(
                lambda dlt: rf_v * math.log(math.pi / dlt) - 10.0 * bf * ((math.sin(dlt) / dlt) ** 4),
                bounds=(1e-4, math.pi),
                method="bounded",
            )
            t_hi = min(0.0, float(opt_u.fun))
            hi_b = min(c_hi, t_hi)

        is_ord = bf >= beta_c_eq
        f_eq_b = float(ford_pchip(bf) if is_ord else fdis_pchip(bf))
        f_sp_b = float(ford_sp_pchip(bf) if is_ord else fdis_sp_pchip(bf))
        p_eq_b = float(pord_pchip(bf) if is_ord else pdis_pchip(bf))
        jk_f_b = np.array([float(ford_jk_pchips[j](bf) if bf >= jk_bc[j] else fdis_jk_pchips[j](bf)) for j in range(n_blk)], dtype=np.float64)
        jk_p_b = np.array([float(pord_jk_pchips[j](bf) if bf >= jk_bc[j] else pdis_jk_pchips[j](bf)) for j in range(n_blk)], dtype=np.float64)
        se_fb = float(math.sqrt(float(n_blk - 1) / float(n_blk) * float(np.sum((jk_f_b - np.mean(jk_f_b)) ** 2))))
        se_pb = float(math.sqrt(float(n_blk - 1) / float(n_blk) * float(np.sum((jk_p_b - np.mean(jk_p_b)) ** 2))))
        max_ti_trap_vs_spline_diff = max(max_ti_trap_vs_spline_diff, abs(f_eq_b - f_sp_b))
        if se_fb > 0.0 and f_eq_b > hi_b:
            max_bound_z_excess = max(max_bound_z_excess, (f_eq_b - hi_b) / se_fb)
        ti_rows.append(
            {
                "beta_eff": bf,
                "eq_phase": "ordered" if is_ord else "disordered",
                "plaq_eq": p_eq_b,
                "se_plaq_eq": se_pb,
                "f_eq": f_eq_b,
                "se_f_eq": se_fb,
                "f_eq_spline": f_sp_b,
                "f_dis": float(fdis_pchip(bf)) if bf <= float(betas_dis[-1]) else None,
                "f_ord": float(ford_pchip(bf)) if bf >= float(betas_ord[0]) else None,
                "f_holder_lo": float(lo_b),
                "f_char_hi": float(c_hi),
                "f_tree_jensen_hi": float(t_hi),
                "f_analytic_hi": float(hi_b),
            }
        )

    # 4. Exact cubic charged fermion determinant on LIVE 3^5 gauge configs (disordered & ordered branches separately!)
    # On ordered-branch configs, apply gauge-invariant AP5 Polyakov-holonomy projection (verified plaquette-invariant
    # to < 1e-15!) removing the O(1/V) k = 0 periodic zero-mode holonomy artifact and matching AP8 thermodynamic BC.
    EXACT_G_PRIME_ZERO = -4.0 * ((5.0 - 0.85) - 1.0)  # -12.6
    row_bound_cubic = math.sqrt((5.0 - 0.85) ** 2 + 10.0 * 0.5)
    ev3 = s6a.NativeHomogeneousEvaluator(shape, 0.60)
    U_ap3 = np.ones((5,) + shape, dtype=np.complex128)
    for mu_a in range(5):
        U_ap3[mu_a] *= np.exp(1.0j * math.pi / 3.0)
    I_4n_sp = sp.eye(4 * n_sites, format="csc", dtype=np.complex128)
    I_n = np.eye(n_sites, dtype=np.complex128)

    def _build_H0_sparse(U_cfg: np.ndarray) -> sp.csc_matrix:
        B_m, D_m = ev3.build_B_D(U_cfg)
        W_m = -0.85 * I_n + 0.5 * B_m
        H0 = D_m.copy()
        for s_i in range(4):
            sl = slice(s_i * n_sites, (s_i + 1) * n_sites)
            H0[sl, sl] += W_m
        return sp.csc_matrix(H0)

    def _fdet_ap_grid(z_val: float, L_g: int, c0_val: float) -> float:
        ks = np.array([(2.0 * j + 1.0) * math.pi / float(L_g) for j in range(L_g)], dtype=np.float64)
        b1 = 2.0 - 2.0 * np.cos(ks)
        s1 = np.sin(ks) ** 2
        B5 = b1[:, None, None, None, None] + b1[None, :, None, None, None] + b1[None, None, :, None, None] + b1[None, None, None, :, None] + b1[None, None, None, None, :]
        S5 = s1[:, None, None, None, None] + s1[None, :, None, None, None] + s1[None, None, :, None, None] + s1[None, None, None, :, None] + s1[None, None, None, None, :]
        re_p = (1.0 - z_val) + (z_val / c0_val) * (-0.85 + 0.5 * B5)
        im2_p = ((z_val / c0_val) ** 2) * S5
        return float(-2.0 * np.mean(np.log(re_p * re_p + im2_p)))

    H0_ap3_sp = _build_H0_sparse(U_ap3)

    def _g_of_u_splu(H0_sp: sp.csc_matrix, u_val: float) -> float:
        if u_val <= 0.0:
            return 0.0
        lu = spla.splu((1.0 - u_val) * I_4n_sp + u_val * H0_sp)
        ld = float(np.sum(np.log(np.abs(lu.U.diagonal()))))
        return float(-ld / float(n_sites))

    fdet_verify_err = 0.0
    for c0v in (4.15, 5.00, 6.45):
        for zv in (0.5, 0.85, 1.0):
            uv = zv / (zv + c0v * (1.0 - zv))
            fd_mat = -4.0 * math.log(1.0 - zv + zv / c0v) + _g_of_u_splu(H0_ap3_sp, uv)
            fd_k = _fdet_ap_grid(zv, 3, c0v)
            fdet_verify_err = max(fdet_verify_err, abs(fd_mat - fd_k))
    if fdet_verify_err > 1e-11:
        raise ArithmeticError(f"Cubic f_det splu vs momentum mismatch: {fdet_verify_err:.2e}")

    u_nodes = np.array([0.0, 0.08, 0.20, 0.38, 0.58, 0.78, 0.92, 1.0], dtype=np.float64)
    n_u = len(u_nodes)
    n_cfg_per_b = 24
    max_poly_proj_plaq_err = 0.0
    u_interp_refinement_errs: list[float] = []

    def _measure_branch_det(
        b_grid_full: np.ndarray,
        det_idx_map: dict[int, float],
        cfgs_map: dict[int, list[np.ndarray]],
        apply_ap5_proj: bool,
    ) -> tuple[np.ndarray, list[list[sint.CubicSpline]], np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
        nonlocal max_poly_proj_plaq_err
        sorted_idxs = sorted(det_idx_map.keys())
        b_arr = np.array([float(b_grid_full[k]) for k in sorted_idxs], dtype=np.float64)
        n_db = len(sorted_idxs)
        splines: list[list[sint.CubicSpline]] = []
        ess_g = np.zeros((n_db, n_u), dtype=np.float64)
        gQ_g = np.zeros((n_db, n_u), dtype=np.float64)
        gQ_se = np.zeros((n_db, n_u), dtype=np.float64)
        gPQ_g = np.zeros((n_db, n_u), dtype=np.float64)

        for bi, k_idx in enumerate(sorted_idxs):
            cfgs = cfgs_map[k_idx]
            if len(cfgs) != n_cfg_per_b:
                raise ArithmeticError(f"Expected {n_cfg_per_b} configs at idx {k_idx}, got {len(cfgs)}")
            g_vals = np.zeros((n_cfg_per_b, n_u), dtype=np.float64)
            spl_list: list[sint.CubicSpline] = []
            for ci, U_raw in enumerate(cfgs):
                if apply_ap5_proj:
                    U_use = _project_ap5_polyakov_holonomy(U_raw)
                    _, pl0 = s6a.wilson_action_and_plaq_nd(U_raw)
                    _, pl1 = s6a.wilson_action_and_plaq_nd(U_use)
                    max_poly_proj_plaq_err = max(max_poly_proj_plaq_err, abs(float(pl1) - float(pl0)))
                else:
                    U_use = U_raw
                H0_c = _build_H0_sparse(U_use)
                for ui in range(1, n_u):
                    g_vals[ci, ui] = _g_of_u_splu(H0_c, float(u_nodes[ui]))
                cs_c = sint.CubicSpline(u_nodes, g_vals[ci], bc_type=((1, EXACT_G_PRIME_ZERO), "not-a-knot"))
                spl_list.append(cs_c)
                if bi in (0, n_db - 1) and ci < 2:
                    for u_chk in (0.25 / (0.25 + 6.45 * 0.75), 0.25 / (0.25 + 5.00 * 0.75), 0.50):
                        u_interp_refinement_errs.append(abs(float(cs_c(u_chk)) - _g_of_u_splu(H0_c, u_chk)))
            splines.append(spl_list)
            gQ_g[bi] = np.mean(g_vals, axis=0)
            gQ_se[bi] = np.std(g_vals, axis=0, ddof=1) / math.sqrt(float(n_cfg_per_b))
            for ui in range(n_u):
                lw = -float(n_sites) * g_vals[:, ui]
                lse = float(logsumexp(lw))
                gPQ_g[bi, ui] = -(lse - math.log(float(n_cfg_per_b))) / float(n_sites)
                w_norm = np.exp(lw - lse)
                ess_g[bi, ui] = float(1.0 / np.sum(w_norm * w_norm))
        return b_arr, splines, ess_g, gQ_g, gQ_se, gPQ_g

    b_det_dis, spl_dis, ess_dis, gQ_dis, gQ_se_dis, gPQ_dis = _measure_branch_det(betas_dis, det_dis_idx, cfgs_dis, apply_ap5_proj=False)
    b_det_ord, spl_ord, ess_ord, gQ_ord, gQ_se_ord, gPQ_ord = _measure_branch_det(betas_ord, det_ord_idx, cfgs_ord, apply_ap5_proj=True)
    if max_poly_proj_plaq_err > 1e-13:
        raise ArithmeticError(f"AP5 Polyakov projection altered plaquette by {max_poly_proj_plaq_err:.2e}")

    min_dis_idx = np.unravel_index(int(np.argmin(ess_dis)), ess_dis.shape)
    min_ord_idx = np.unravel_index(int(np.argmin(ess_ord)), ess_ord.shape)
    ess_diagnostic = {
        "n_configs_per_beta": n_cfg_per_b,
        "u_nodes": [float(x) for x in u_nodes],
        "ap5_polyakov_proj_max_plaq_err": float(max_poly_proj_plaq_err),
        "disordered_branch": {
            "det_betas": [float(x) for x in b_det_dis],
            "ess_grid": [[float(x) for x in row] for row in ess_dis],
            "min_ess": float(ess_dis[min_dis_idx]),
            "min_ess_beta": float(b_det_dis[min_dis_idx[0]]),
            "min_ess_u": float(u_nodes[min_dis_idx[1]]),
        },
        "ordered_branch_ap5_holonomy": {
            "det_betas": [float(x) for x in b_det_ord],
            "ess_grid": [[float(x) for x in row] for row in ess_ord],
            "min_ess": float(ess_ord[min_ord_idx]),
            "min_ess_beta": float(b_det_ord[min_ord_idx[0]]),
            "min_ess_u": float(u_nodes[min_ord_idx[1]]),
        },
        "global_min_ess": float(min(float(np.min(ess_dis)), float(np.min(ess_ord)))),
        "max_u_spline_offnode_err": float(max(u_interp_refinement_errs)),
    }

    def _eval_branch_fdet(
        z_1d: np.ndarray,
        b_1d: np.ndarray,
        c0_val: float,
        b_nodes: np.ndarray,
        spl_list_by_b: list[list[sint.CubicSpline]],
    ) -> tuple[np.ndarray, np.ndarray]:
        u_1d = z_1d / (z_1d + c0_val * (1.0 - z_1d))
        n_db = len(b_nodes)
        b_cl = np.clip(b_1d, float(b_nodes[0]), float(b_nodes[-1]))
        gQ_by_b = np.zeros((n_db, len(u_1d)), dtype=np.float64)
        gPQ_by_b = np.zeros((n_db, len(u_1d)), dtype=np.float64)
        for bi in range(n_db):
            mat = np.array([cs(u_1d) for cs in spl_list_by_b[bi]], dtype=np.float64)
            gQ_by_b[bi] = np.mean(mat, axis=0)
            lw = -float(n_sites) * mat
            gPQ_by_b[bi] = -(logsumexp(lw, axis=0) - math.log(float(n_cfg_per_b))) / float(n_sites)
        idx_hi = np.clip(np.searchsorted(b_nodes, b_cl, side="right"), 1, n_db - 1)
        idx_lo = idx_hi - 1
        frac = (b_cl - b_nodes[idx_lo]) / (b_nodes[idx_hi] - b_nodes[idx_lo])
        pts_idx = np.arange(len(u_1d))
        gQ_int = (1.0 - frac) * gQ_by_b[idx_lo, pts_idx] + frac * gQ_by_b[idx_hi, pts_idx]
        gPQ_int = (1.0 - frac) * gPQ_by_b[idx_lo, pts_idx] + frac * gPQ_by_b[idx_hi, pts_idx]
        pref = -4.0 * np.log(1.0 - z_1d + z_1d / c0_val)
        return pref + gQ_int, pref + gPQ_int

    def _eval_live_fdet_both(z_arr: np.ndarray, b_arr: np.ndarray, c0_val: float, b_c_cut: float = beta_c_eq) -> tuple[np.ndarray, np.ndarray]:
        """Evaluate exact branch-selected `(f_det_Q, f_det_PQ)` guaranteeing `f_PQ <= f_Q` identically everywhere!"""
        z_a = np.asarray(z_arr, dtype=np.float64)
        scalar_in = z_a.ndim == 0
        z_1d = np.atleast_1d(z_a)
        b_1d = np.atleast_1d(np.asarray(b_arr, dtype=np.float64))
        fQ_d, fPQ_d = _eval_branch_fdet(z_1d, b_1d, c0_val, b_det_dis, spl_dis)
        fQ_o, fPQ_o = _eval_branch_fdet(z_1d, b_1d, c0_val, b_det_ord, spl_ord)
        use_ord = b_1d >= b_c_cut
        fQ = np.where(use_ord, fQ_o, fQ_d)
        fPQ = np.where(use_ord, fPQ_o, fPQ_d)
        if scalar_in:
            return np.asarray(fQ[0], dtype=np.float64), np.asarray(fPQ[0], dtype=np.float64)
        return fQ, fPQ

    # Audit f_det(z) across c0 = 4.15, 5.00, 6.45 + verify exact Jensen ordering f_PQ <= f_Q & exact exterior slope!
    fdet_c0_audit = {}
    max_jensen_violation = 0.0
    for c0v in (4.15, 5.00, 6.45):
        rows_c = []
        z_chk = np.array([0.0, 0.25, 0.50, 0.70, 0.85, 0.92, 1.0], dtype=np.float64)
        fQ_ord, fPQ_ord = _eval_live_fdet_both(z_chk, np.full_like(z_chk, 0.91), c0v)
        fQ_haar, fPQ_haar = _eval_live_fdet_both(z_chk, np.zeros_like(z_chk), c0v)
        max_jensen_violation = max(
            max_jensen_violation,
            float(np.max(fPQ_ord - fQ_ord)),
            float(np.max(fPQ_haar - fQ_haar)),
        )
        fQ_dz, fPQ_dz = _eval_live_fdet_both(np.asarray(1e-6), np.asarray(0.0), c0v)
        slope_exact = 4.0 * (1.0 - 1.0 / c0v) + EXACT_G_PRIME_ZERO / c0v
        for i_z, zv in enumerate(z_chk):
            rows_c.append(
                {
                    "z": float(zv),
                    "fdet_ap8_flat": _fdet_ap_grid(float(zv), 8, c0v),
                    "fdet_3p5_Q_ord_b091_ap5": float(fQ_ord[i_z]),
                    "fdet_3p5_PQ_ord_b091_ap5": float(fPQ_ord[i_z]),
                    "fdet_3p5_Q_haar_b000": float(fQ_haar[i_z]),
                    "fdet_3p5_PQ_haar_b000": float(fPQ_haar[i_z]),
                }
            )
        fdet_c0_audit[f"c0_{c0v:.2f}"] = {
            "c0": c0v,
            "z_inv_min": float(c0v / (c0v + 0.85)),
            "theta_star": float(math.acos(math.sqrt(c0v / (c0v + 0.85)))),
            "hadamard_lo_core": float(-4.0 * math.log(row_bound_cubic / c0v)),
            "exact_ext_slope": float(slope_exact),
            "num_ext_slope_Q": float(fQ_dz) / 1e-6,
            "num_ext_slope_PQ": float(fPQ_dz) / 1e-6,
            "fdet_core_ap8": float(rows_c[-1]["fdet_ap8_flat"]),
            "fdet_core_3p5_PQ_ord_b091_ap5": float(rows_c[-1]["fdet_3p5_PQ_ord_b091_ap5"]),
            "fdet_core_3p5_Q_ord_b091_ap5": float(rows_c[-1]["fdet_3p5_Q_ord_b091_ap5"]),
            "profile": rows_c,
        }
    if max_jensen_violation > 1e-14:
        raise ArithmeticError(f"Jensen inequality violated in interpolated f_det: max(f_PQ - f_Q) = {max_jensen_violation:.3e}")

    # 5. Coexistence roots & pole-regularized coupled 5D Einstein shoots with full correlated jackknife uncertainty!
    t_grid = np.linspace(0.0, 0.5 * math.pi, 4001)
    z_samp = np.linspace(0.0, 1.0, 41)
    m_eh_1 = 1.0 / (64.0 * (math.pi ** 2))

    coex_by_c0: dict[str, Any] = {}
    binding_shoots = []
    binding_refinement_check: dict[str, Any] = {}

    for c0_lbl, c0v in [("c0_5.00_hadamard_safe", 5.00), ("c0_6.45_voronoi_matched", 6.45)]:
        z_star_c = float(c0v / (c0v + 0.85))
        th_star_c = float(math.acos(math.sqrt(z_star_c)))
        fdet_ap8_samp = np.array([_fdet_ap_grid(float(zv), 8, c0v) for zv in z_samp], dtype=np.float64)
        fdet_ap8_pchip = sint.PchipInterpolator(z_samp, fdet_ap8_samp)

        def _fjoint_core(b_val: float, f_d_fn: Any, f_o_fn: Any, b_c_v: float, det_mode: str) -> float:
            fg_v = float(_feq_eval(b_val, f_d_fn, f_o_fn, b_c_v))
            if det_mode == "flat_8p5":
                fd_v = float(fdet_ap8_samp[-1])
            else:
                fQ_v, fPQ_v = _eval_live_fdet_both(np.asarray(1.0), np.asarray(b_val), c0v, b_c_v)
                fd_v = float(fPQ_v if det_mode == "PQ" else fQ_v)
            return fg_v + fd_v

        b_coex_PQ = float(sopt.brentq(lambda b: _fjoint_core(b, fdis_pchip, ford_pchip, beta_c_eq, "PQ"), 0.05, 1.25, xtol=1e-7))
        b_coex_Q = float(sopt.brentq(lambda b: _fjoint_core(b, fdis_pchip, ford_pchip, beta_c_eq, "Q"), 0.05, 1.25, xtol=1e-7))
        b_coex_flat = float(sopt.brentq(lambda b: _fjoint_core(b, fdis_pchip, ford_pchip, beta_c_eq, "flat_8p5"), 0.05, 1.25, xtol=1e-7))
        b_coex_spline = float(sopt.brentq(lambda b: _fjoint_core(b, fdis_sp_pchip, ford_sp_pchip, beta_c_spline, "PQ"), 0.05, 1.25, xtol=1e-7))

        # Exact 10-block correlated jackknife propagation for beta_coex & plaq_eq(beta_coex)
        jk_b_coex = np.zeros(n_blk, dtype=np.float64)
        jk_plaq_coex = np.zeros(n_blk, dtype=np.float64)
        for j in range(n_blk):
            bj = float(sopt.brentq(lambda b: _fjoint_core(b, fdis_jk_pchips[j], ford_jk_pchips[j], float(jk_bc[j]), "PQ"), 0.05, 1.25, xtol=1e-7))
            jk_b_coex[j] = bj
            jk_plaq_coex[j] = float(pord_jk_pchips[j](bj) if bj >= float(jk_bc[j]) else pdis_jk_pchips[j](bj))
        se_b_coex_jk = float(math.sqrt(float(n_blk - 1) / float(n_blk) * float(np.sum((jk_b_coex - np.mean(jk_b_coex)) ** 2))))
        se_plaq_coex_jk = float(math.sqrt(float(n_blk - 1) / float(n_blk) * float(np.sum((jk_plaq_coex - np.mean(jk_plaq_coex)) ** 2))))

        fQ_cx, fPQ_cx = _eval_live_fdet_both(np.asarray(1.0), np.asarray(b_coex_PQ), c0v, beta_c_eq)
        plaq_cx = float(pord_pchip(b_coex_PQ) if b_coex_PQ >= beta_c_eq else pdis_pchip(b_coex_PQ))
        coex_by_c0[c0_lbl] = {
            "c0": c0v,
            "z_star": z_star_c,
            "theta_star": th_star_c,
            "core_eq_phase_at_coex": "ordered" if b_coex_PQ >= beta_c_eq else "disordered",
            "fdet_core_ap8": float(fdet_ap8_samp[-1]),
            "fdet_core_3p5_PQ_at_coex": float(fPQ_cx),
            "fdet_core_3p5_Q_at_coex": float(fQ_cx),
            "beta_coex_zero_J_PQ_3p5": b_coex_PQ,
            "se_beta_coex_PQ_jk": se_b_coex_jk,
            "ti_disc_diff_beta_coex": float(abs(b_coex_PQ - b_coex_spline)),
            "beta_coex_zero_J_Q_3p5": b_coex_Q,
            "beta_coex_zero_J_flat_8p5": b_coex_flat,
            "plaq_eq_at_coex_PQ": plaq_cx,
            "se_plaq_at_coex_PQ_correlated_jk": se_plaq_coex_jk,
        }

        inv_mask = t_grid <= th_star_c
        for act_name, g_fn in [
            ("literal_z4", lambda z: z ** 4),
            ("quad_z2_diag", lambda z: z ** 2),
            ("flat_top_z_diag", lambda z: (np.tanh(4.0 * z) / math.tanh(4.0)) ** 2),
        ]:
            det_modes = ["PQ", "Q", "flat_8p5"] if act_name == "literal_z4" else ["PQ"]
            for d_mode in det_modes:
                if d_mode == "PQ":
                    configs_uj = [(0.05, 0.0046), (0.05, 0.002), (0.02, 0.001)] if c0v > 6.0 else [(0.05, 0.002), (0.02, 0.001)]
                else:
                    configs_uj = [(0.05, 0.0046)] if c0v > 6.0 else [(0.05, 0.002)]
                for u_core_above_ext, j_ext in configs_uj:
                    def _solve_shoot_for_branch(
                        f_d_fn: Any, f_o_fn: Any, b_c_v: float, t_g: np.ndarray
                    ) -> tuple[float, np.ndarray, dict[str, Any], float]:
                        b_r = float(
                            sopt.brentq(
                                lambda b: _fjoint_core(b, f_d_fn, f_o_fn, b_c_v, d_mode) + 2.0 * j_ext - u_core_above_ext,
                                0.05,
                                1.25,
                                xtol=1e-7,
                            )
                        )
                        zg = np.cos(t_g) ** 2
                        bg = b_r * g_fn(zg)
                        fg_v = np.asarray(_feq_eval(bg, f_d_fn, f_o_fn, b_c_v), dtype=np.float64)
                        if d_mode == "flat_8p5":
                            fd_v = np.asarray(fdet_ap8_pchip(zg), dtype=np.float64)
                        else:
                            fQv, fPQv = _eval_live_fdet_both(zg, bg, c0v, b_c_v)
                            fd_v = fPQv if d_mode == "PQ" else fQv
                        U_v = fg_v + fd_v + j_ext * (2.0 * zg - 1.0)
                        UpJ_v = U_v + j_ext
                        K_u = np.ones_like(t_g)
                        sh_a = solve_symmetric_einstein_shoot(t_g, UpJ_v, 100.0 * K_u, j_ext, theta_inv_edge=th_star_c)
                        if sh_a["converged"] and sh_a["D_zeros"] > 0.0:
                            k_opt = 100.0 * ((8.5 / sh_a["D_zeros"]) ** 2)
                            sh_b = solve_symmetric_einstein_shoot(t_g, UpJ_v, k_opt * K_u, j_ext, theta_inv_edge=th_star_c)
                        else:
                            k_opt = float("nan")
                            sh_b = sh_a
                        return b_r, U_v, sh_b, k_opt

                    b_run, U_t, sh_opt, kappa_for_D8p5 = _solve_shoot_for_branch(fdis_pchip, ford_pchip, beta_c_eq, t_grid)
                    P_bar = float(np.max(U_t))
                    u_inv_min = float(np.min(U_t[inv_mask]))
                    u_inv_max = float(np.max(U_t[inv_mask]))
                    u_inv_mean = float(np.mean(U_t[inv_mask]))

                    # Correlated 10-block jackknife + TI spline discretization uncertainty on primary PQ shoots
                    jk_uncert: dict[str, float] | None = None
                    is_primary = (
                        act_name == "literal_z4"
                        and d_mode == "PQ"
                        and sh_opt.get("converged", False)
                        and ((c0v > 6.0 and abs(j_ext - 0.0046) < 1e-9) or (c0v < 6.0 and abs(j_ext - 0.002) < 1e-9))
                    )
                    if is_primary:
                        jk_M = np.zeros(n_blk, dtype=np.float64)
                        jk_R = np.zeros(n_blk, dtype=np.float64)
                        jk_b = np.zeros(n_blk, dtype=np.float64)
                        t_jk = np.linspace(0.0, 0.5 * math.pi, 1001)
                        for j in range(n_blk):
                            bj, _, shj, _ = _solve_shoot_for_branch(fdis_jk_pchips[j], ford_jk_pchips[j], float(jk_bc[j]), t_jk)
                            jk_M[j] = float(shj["M"])
                            jk_R[j] = float(shj["R"])
                            jk_b[j] = bj
                        _, _, sh_sp, _ = _solve_shoot_for_branch(fdis_sp_pchip, ford_sp_pchip, beta_c_spline, t_grid)
                        jk_uncert = {
                            "se_M_jk": float(math.sqrt(float(n_blk - 1) / float(n_blk) * float(np.sum((jk_M - np.mean(jk_M)) ** 2)))),
                            "se_R_jk": float(math.sqrt(float(n_blk - 1) / float(n_blk) * float(np.sum((jk_R - np.mean(jk_R)) ** 2)))),
                            "se_beta_run_jk": float(math.sqrt(float(n_blk - 1) / float(n_blk) * float(np.sum((jk_b - np.mean(jk_b)) ** 2)))),
                            "M_ti_spline_disc_diff": float(abs(float(sh_sp["M"]) - float(sh_opt["M"]))),
                        }

                    # Explicit 4k -> 8k grid refinement check on primary c0=6.45 PQ literal_z4 J=0.0046 shoot
                    if c0v > 6.0 and is_primary:
                        t_8k = np.linspace(0.0, 0.5 * math.pi, 8001)
                        _, _, sh_8k, _ = _solve_shoot_for_branch(fdis_pchip, ford_pchip, beta_c_eq, t_8k)
                        binding_refinement_check = {
                            "n_4k_M": float(sh_opt["M"]),
                            "n_8k_M": float(sh_8k["M"]),
                            "M_rel_diff_4k_8k": float(abs(sh_8k["M"] - sh_opt["M"]) / sh_8k["M"]),
                            "R_rel_diff_4k_8k": float(abs(sh_8k["R"] - sh_opt["R"]) / sh_8k["R"]),
                            "D_rel_diff_4k_8k": float(abs(sh_8k["D_zeros"] - sh_opt["D_zeros"]) / sh_8k["D_zeros"]),
                            "first_mom_err_4k": float(sh_opt["first_moment_identity_rel_err"]),
                            "first_mom_err_8k": float(sh_8k["first_moment_identity_rel_err"]),
                        }

                    m_req = float(sh_opt["M"]) if sh_opt.get("converged") else float("nan")
                    binding_shoots.append(
                        {
                            "c0_case": c0_lbl,
                            "c0": c0v,
                            "det_ensemble": d_mode,
                            "activation": act_name,
                            "u_core_above_ext_target": u_core_above_ext,
                            "U_core_zero_value": float(U_t[0]),
                            "U_core_minus_U_ext": float(U_t[0] - U_t[-1]),
                            "j_ext": j_ext,
                            "beta_run": b_run,
                            "P_barrier": P_bar,
                            "u_inv_min": u_inv_min,
                            "u_inv_mean": u_inv_mean,
                            "u_inv_max": u_inv_max,
                            "kappa_for_D8p5": float(kappa_for_D8p5),
                            "shoot": sh_opt,
                            "correlated_uncertainty": jk_uncert,
                            "N_neut_needed_at_a1": float(m_req / m_eh_1) if math.isfinite(m_req) else None,
                            "N_neut_needed_at_Gear2_r20": float(m_req / (m_eh_1 * (20.0 ** 3))) if math.isfinite(m_req) else None,
                            "r_sub_needed_for_N31": float((m_req / (31.0 * m_eh_1)) ** (1.0 / 3.0)) if (math.isfinite(m_req) and m_req > 0) else None,
                        }
                    )

    return {
        "row_bound_cubic": float(row_bound_cubic),
        "exact_g_prime_zero": float(EXACT_G_PRIME_ZERO),
        "fdet_3p5_matrix_vs_k_err": float(fdet_verify_err),
        "max_jensen_violation_fPQ_minus_fQ": float(max_jensen_violation),
        "two_branch_equilibrium_ti": {
            "exact_gaussian_anchors": {
                "kirchhoff_fp_identity_err": anchor_info["kirchhoff_fp_identity_err"],
                "beta_6_anchor": {k: v for k, v in anchor_info["anchors"]["6.0"].items() if k != "jk_f_exact_is"},
                "beta_4_independent_check": {k: v for k, v in anchor_info["anchors"]["4.0"].items() if k != "jk_f_exact_is"},
                "beta_4_ti_down_from_6_vs_is_diff": float(anchor_4_ti_vs_is_diff),
                "beta_4_spline_down_from_6_vs_is_diff": float(anchor_4_spline_vs_is_diff),
            },
            "disordered_branch_max_seed_A_vs_B_z": float(max_z_dis_ab),
            "ordered_branch_max_seed_A_vs_B_z": float(max_z_ord_ab),
            "beta_c_3p5_eq": float(beta_c_eq),
            "se_beta_c_3p5_jk": float(se_beta_c_jk),
            "beta_c_3p5_spline": float(beta_c_spline),
            "plaq_dis_at_beta_c": float(pdis_pchip(beta_c_eq)),
            "plaq_ord_at_beta_c": float(pord_pchip(beta_c_eq)),
            "latent_plaq_jump_at_beta_c": float(pord_pchip(beta_c_eq) - pdis_pchip(beta_c_eq)),
            "max_ti_trap_vs_spline_diff": float(max_ti_trap_vs_spline_diff),
            "max_bound_z_excess_sigma": float(max_bound_z_excess),
        },
        "live_det_ess_diagnostic": ess_diagnostic,
        "live_det_max_PQ_minus_Q_abs": float(max(float(np.max(np.abs(gPQ_dis - gQ_dis))), float(np.max(np.abs(gPQ_ord - gQ_ord))))),
        "live_det_max_Q_se": float(max(float(np.max(gQ_se_dis)), float(np.max(gQ_se_ord)))),
        "ti_curve_3p5": ti_rows,
        "fdet_c0_normalization_audit": fdet_c0_audit,
        "coexistence_by_c0": coex_by_c0,
        "binding_shoot_refinement_4k_8k": binding_refinement_check,
        "binding_einstein_shoots": binding_shoots,
    }


def main() -> None:
    _USED_SEEDS.clear()
    t0 = time.time()

    print("[Gate 1] Verifying GPT Pro non-negative baseline (Clock_Wall, vacuum controls, pinning control, Voronoi bounds & pump)...", flush=True)
    # 1A. Exact continuum shoot & pole-regularized first-moment identity at P=8192, j=16, kappa=20P (with 20k -> 40k refinement check!)
    P_ref, j_ref, b_ref = 8192.0, 16.0, 20.0

    def _run_clock_wall(n_pts: int) -> dict[str, Any]:
        t_g = np.linspace(0.0, 0.5 * math.pi, n_pts)
        x_g, r_g = np.sin(t_g), np.cos(t_g) ** 2
        K_g = (b_ref + 0.8 * (np.sin(2.0 * t_g) ** 2)) * P_ref
        UpJ_g = 4.0 * P_ref * x_g * x_g * r_g + 2.0 * j_ref * r_g
        return solve_symmetric_einstein_shoot(t_g, UpJ_g, K_g, j_ref)

    g1_shoot_20k = _run_clock_wall(20001)
    g1_shoot = _run_clock_wall(40001)
    g1_shoot["grid_refinement_20k_40k"] = {
        "M_rel_diff": float(abs(g1_shoot["M"] - g1_shoot_20k["M"]) / g1_shoot["M"]),
        "R_rel_diff": float(abs(g1_shoot["R"] - g1_shoot_20k["R"]) / g1_shoot["R"]),
        "D_rel_diff": float(abs(g1_shoot["D_zeros"] - g1_shoot_20k["D_zeros"]) / g1_shoot["D_zeros"]),
        "first_mom_err_20k": float(g1_shoot_20k["first_moment_identity_rel_err"]),
        "first_mom_err_40k": float(g1_shoot["first_moment_identity_rel_err"]),
    }
    if not g1_shoot["converged"] or g1_shoot["first_moment_identity_rel_err"] > 1e-12:
        raise ArithmeticError(f"Baseline Einstein shoot or first-moment identity failed: {g1_shoot}")

    # 1B. Classical angle-integrated vacuum bounds (P=512, 2048 MUST-FAIL vs P=8192)
    vac_rows = []
    n_cub = 4 ** 5
    for Pv in (512.0, 2048.0, 8192.0):
        jv = Pv / 512.0
        kv = 20.0 * Pv
        dlt = 1.0 / math.sqrt(2.0 * (10.0 * kv + 4.0 * Pv + 2.0 * jv))
        f_lo = -max(jv, 10.0 / (C0_CANON ** 2) - jv) - (1.0 - 1.0 / float(n_cub)) * math.log(float(i0e(kv)))
        f_hi = -jv + math.log(math.pi / dlt) + (10.0 * kv + 4.0 * Pv + 2.0 * jv) * (dlt ** 2) + 40.0 * (dlt ** 8) - 4.0 * math.log(1.0 - 5.0 * dlt * dlt / C0_CANON)
        vac_rows.append({"P": Pv, "j": jv, "kappa": kv, "f_lo": float(f_lo), "f_hi": float(f_hi), "classical_entropy_shift": float(-math.log(float(i0e(kv))))})

    # 1C. Discrete 1D wall autonomous width vs pinning control
    disc_auto = [solve_discrete_1d_orbital_wall(81, 20.0, 1.0 / 512.0, D0, sh) for D0, sh in ((3.0, 0.0), (25.0, 0.0), (3.0, -0.38))]
    disc_pin = [solve_discrete_1d_orbital_wall(80, 12.0, 1.0 / 1024.0, D0, 0.0) for D0 in (3.0, 12.0, 20.0, 28.0)]

    # 1D. 144-site relaxed 5D Voronoi mesh (FULL & reduced z=14, z=10 backbones!)
    archive_path = REPO_ROOT / "research/substructure_gates/results/probe58h2b_resolution_screen_results.json"
    by_N = json.loads(archive_path.read_text())["payload"]["by_N"]
    L144 = float(144.0 ** 0.2)
    pts144 = np.asarray(by_N["144"]["p58_vision_s0"]["fresh_box_32_rows"]["+0.000"]["pts_frac"]) * L144
    backend = eng.VoronoiFVMOpticalBackend(r_W=1.0, ell_wilson=1.0, allow_provisional_ops=True)
    graph144 = backend.prepare_graph(pts144, np.full(5, L144), wave_plane="F01_F23", harmonic_h=1)
    m_vor = len(graph144.payload["i"])
    _, H_flat_vor = backend._assemble_variant_b_pair(graph144, np.zeros(m_vor, dtype=np.float64), m_val=-0.85, op_kind="V3A")
    H_flat_vor_norm = H_flat_vor / C0_CANON
    # Verify exact single-edge spectral block norm ||dH_{ij}||_2 == ||dH_{ji}||_2 == 2 sin(alpha/2) sc*(1 + |d|)/c_0
    # (for non-Hermitian block matrices with symmetric block norms ||M_{ij}||_2 == ||M_{ji}||_2, Schur's test gives
    # ||M||_2 = sup |u^dag M v| <= max_i sum_j ||M_{ij}||_2, and Weyl's singular value inequality holds unconditionally!)
    th_e0 = np.zeros(m_vor, dtype=np.float64)
    th_e0[0] = 0.05
    _, H_e0 = backend._assemble_variant_b_pair(graph144, th_e0, m_val=-0.85, op_kind="V3A")
    dH_e0 = (H_e0 - H_flat_vor) / C0_CANON
    pl_v = graph144.payload
    ii0, jj0 = int(pl_v["i"][0]), int(pl_v["j"][0])
    act_ij = float(sla.svdvals(dH_e0[4 * ii0 : 4 * ii0 + 4, 4 * jj0 : 4 * jj0 + 4])[0])
    act_ji = float(sla.svdvals(dH_e0[4 * jj0 : 4 * jj0 + 4, 4 * ii0 : 4 * ii0 + 4])[0])
    act_e0 = float(sla.svdvals(dH_e0)[0])
    sc_0 = float(pl_v["cond"][0] / (2.0 * math.sqrt(pl_v["cell_vol"][ii0] * pl_v["cell_vol"][jj0])))
    pred_e0 = float(2.0 * math.sin(0.025) * sc_0 * (1.0 + math.sqrt(float(np.sum(pl_v["disp"][0] ** 2)))) / C0_CANON)
    weyl_edge_rel_err = max(abs(act_e0 - pred_e0), abs(act_ij - pred_e0), abs(act_ji - pred_e0)) / max(pred_e0, 1e-18)
    if weyl_edge_rel_err > 1e-12:
        raise ArithmeticError(f"Single-edge Weyl spectral norm mismatch: {weyl_edge_rel_err:.2e}")
    herm_err = float(abs(act_ij - act_ji) / max(pred_e0, 1e-18))
    sv_flat_vor = sla.svdvals(H_flat_vor_norm)
    det_vor_flat_core = float(-np.sum(np.log(sv_flat_vor)) / float(len(pts144)))
    vor_full = build_voronoi_triangle_bounds(
        graph144, edges_subset=None, loop_budget_b=20.0, flat_sv_c415=sv_flat_vor, face_path_hops=None
    )
    cayley_pump = verify_voronoi_cayley_flux_pump(backend, graph144)

    print(
        f"  [Gate 1 Shoot] P=8192 R={g1_shoot['R']:.2f} D={g1_shoot['D_zeros']:.4f} M={g1_shoot['M']:.5e} "
        f"(1st_mom_err={g1_shoot['first_moment_identity_rel_err']:.2e}, dM_20k40k={g1_shoot['grid_refinement_20k_40k']['M_rel_diff']:.2e})",
        flush=True,
    )
    print(
        f"  [Gate 1 Vac] P=512 f_lo={vac_rows[0]['f_lo']:+.3f} | P=2048 f_lo={vac_rows[1]['f_lo']:+.3f} | P=8192 f_hi={vac_rows[2]['f_hi']:+.3f}",
        flush=True,
    )
    print(
        f"  [Gate 1 1D Wall] auto D={[round(r['D_zeros'], 4) for r in disc_auto]} | pin(MUST-FAIL) D={[round(r['D_zeros'], 2) for r in disc_pin]}",
        flush=True,
    )
    print(
        f"  [Gate 1 Voronoi FULL] rank={vor_full['rank_transverse']} max_ai={vor_full['max_row_bound_ai']:.4f} "
        f"det_flat={det_vor_flat_core:.4f} det_inv={vor_full['det_floor_c415_inv083']:.4f} nonneg_b20_inv={vor_full['nonneg_b20_fg_inv083_lo']:.4f} "
        f"-> M_floor={vor_full['nonneg_b20_M_floor_R400_D8']:.1f} | weyl_err={weyl_edge_rel_err:.2e} | pump={[r['cayley_winding'] for r in cayley_pump]}",
        flush=True,
    )

    print("[Gate 2] Running exact Two-Branch 3^5 compact U(1) equilibrium TI + AP5-holonomy live f_det(z; b) + exact Einstein shoots...", flush=True)
    g2 = run_5d_compact_u1_ti_and_binding_shoot()
    tb = g2["two_branch_equilibrium_ti"]
    anc = tb["exact_gaussian_anchors"]
    ess_d = g2["live_det_ess_diagnostic"]
    print(
        f"  [Gate 2 Two-Branch TI] kirchhoff_err={anc['kirchhoff_fp_identity_err']:.2e} "
        f"b6_IS_ESS={anc['beta_6_anchor']['ess_is']:.0f}/{anc['beta_6_anchor']['n_draw']} "
        f"b4_check_diff={anc['beta_4_ti_down_from_6_vs_is_diff']:.5f} (spl={anc['beta_4_spline_down_from_6_vs_is_diff']:.5f}) | "
        f"beta_c={tb['beta_c_3p5_eq']:.4f}+-{tb['se_beta_c_3p5_jk']:.4f} (spl={tb['beta_c_3p5_spline']:.4f}, "
        f"plaq jump {tb['plaq_dis_at_beta_c']:.3f}->{tb['plaq_ord_at_beta_c']:.3f}) | "
        f"seed_z(dis/ord)={tb['disordered_branch_max_seed_A_vs_B_z']:.2f}/{tb['ordered_branch_max_seed_A_vs_B_z']:.2f} "
        f"ti_disc={tb['max_ti_trap_vs_spline_diff']:.4f} bound_exc={tb['max_bound_z_excess_sigma']:.2f}sig",
        flush=True,
    )
    print(
        f"  [Gate 2 Live Det] global_min_ESS={ess_d['global_min_ess']:.2f}/{ess_d['n_configs_per_beta']} "
        f"(dis_min={ess_d['disordered_branch']['min_ess']:.2f}@{ess_d['disordered_branch']['min_ess_beta']:.3f}, "
        f"ord_AP5_min={ess_d['ordered_branch_ap5_holonomy']['min_ess']:.2f}@{ess_d['ordered_branch_ap5_holonomy']['min_ess_beta']:.3f}) | "
        f"ap5_plaq_err={ess_d['ap5_polyakov_proj_max_plaq_err']:.2e} max(PQ-Q)_jensen={g2['max_jensen_violation_fPQ_minus_fQ']:+.2e} "
        f"u_spline_err={ess_d['max_u_spline_offnode_err']:.2e} | c0=4.15 fdet_core={g2['fdet_c0_normalization_audit']['c0_4.15']['fdet_core_ap8']:+.4f}",
        flush=True,
    )
    for cl, cc in g2["coexistence_by_c0"].items():
        print(
            f"  [Gate 2 Coex {cl}] phase={cc['core_eq_phase_at_coex']} fdet(PQ/Q/ap8)={cc['fdet_core_3p5_PQ_at_coex']:+.4f}/{cc['fdet_core_3p5_Q_at_coex']:+.4f}/{cc['fdet_core_ap8']:+.4f} "
            f"z*={cc['z_star']:.4f} | beta_coex_PQ={cc['beta_coex_zero_J_PQ_3p5']:.4f}+-{cc['se_beta_coex_PQ_jk']:.4f} (disc={cc['ti_disc_diff_beta_coex']:.4f}, "
            f"plaq_eq={cc['plaq_eq_at_coex_PQ']:.3f}+-{cc['se_plaq_at_coex_PQ_correlated_jk']:.3f})",
            flush=True,
        )
    ref_chk = g2["binding_shoot_refinement_4k_8k"]
    if ref_chk:
        print(
            f"  [Gate 2 Shoot Refine 4k->8k] dM={ref_chk['M_rel_diff_4k_8k']:.2e} dR={ref_chk['R_rel_diff_4k_8k']:.2e} "
            f"1st_mom_4k={ref_chk['first_mom_err_4k']:.2e} 1st_mom_8k={ref_chk['first_mom_err_8k']:.2e}",
            flush=True,
        )
    for r in g2["binding_einstein_shoots"]:
        sh = r["shoot"]
        if sh.get("converged"):
            u_str = ""
            if r["correlated_uncertainty"] is not None:
                cu = r["correlated_uncertainty"]
                u_str = f" +- {cu['se_M_jk']:.1f} (disc={cu['M_ti_spline_disc_diff']:.1f})"
            print(
                f"  [Gate 2 Shoot {r['c0_case']:23s} {r['det_ensemble']:8s} {r['activation']:15s} du={r['u_core_above_ext_target']:.2f} J={r['j_ext']:.4f}] "
                f"b={r['beta_run']:.4f} P_bar={r['P_barrier']:.3f} u_inv(min/mean/max)={r['u_inv_min']:.3f}/{r['u_inv_mean']:.3f}/{r['u_inv_max']:.3f} | "
                f"k={r['kappa_for_D8p5']:.1f} R={sh['R']:.1f} D={sh['D_zeros']:.2f} M={sh['M']:.1f}{u_str} (1m={sh['first_moment_identity_rel_err']:.1e}) "
                f"(N_a1={r['N_neut_needed_at_a1']:.2e}, N_r20={r['N_neut_needed_at_Gear2_r20']:.1f}, r_sub(N31)={r['r_sub_needed_for_N31']:.1f})",
                flush=True,
            )
        else:
            print(f"  [Gate 2 Shoot {r['c0_case']} {r['det_ensemble']} {r['activation']} du={r['u_core_above_ext_target']:.2f}] FAILED: {sh}", flush=True)

    print("[Gate 3] Comparing FULL (5,293 links) vs reduced z=14 (1,008 links) & z=10 (720 links) Voronoi binding-exchange certified bounds...", flush=True)
    rmap_z14 = s7a.build_reduced_gauge_transport_map(graph144, 14)
    rmap_z10 = s7a.build_reduced_gauge_transport_map(graph144, 10)
    hops_z14 = np.asarray(np.abs(rmap_z14["P_mat"]).sum(axis=1)).ravel()
    hops_z10 = np.asarray(np.abs(rmap_z10["P_mat"]).sum(axis=1)).ravel()
    vor_z14 = build_voronoi_triangle_bounds(
        graph144, edges_subset=rmap_z14["basis_edges"], loop_budget_b=20.0, flat_sv_c415=sv_flat_vor, face_path_hops=hops_z14
    )
    vor_z10 = build_voronoi_triangle_bounds(
        graph144, edges_subset=rmap_z10["basis_edges"], loop_budget_b=20.0, flat_sv_c415=sv_flat_vor, face_path_hops=hops_z10
    )
    for lbl, vb in [("Voronoi_FULL", vor_full), ("Voronoi_z14", vor_z14), ("Voronoi_z10", vor_z10)]:
        print(
            f"  [Gate 3 {lbl:12s}] edges={vb['n_edges']:4d} tri={vb['n_triangles']:5d} rank={vb['rank_fund']:4d} "
            f"cov={vb['n_sites_in_triangles']}/144 weyl_dmax={vb['weyl_delta_max_c415']:.4f} | nonneg_b20_inv={vb['nonneg_b20_fg_inv083_lo']:.3f}",
            flush=True,
        )
        for bs in vb["binding_scan"]:
            if bs["B_per_mesh_site"] in (5.0, 20.0, 80.0, 150.0, 250.0):
                jhi_s = f"{bs['joint_core_hi_certified_weyl']:+.2f}" if bs["joint_core_hi_certified_weyl"] is not None else "None"
                print(
                    f"    B={bs['B_per_mesh_site']:5.1f}: fg=[{bs['fg_bind_core_lo']:+.2f}, {bs['fg_bind_core_hi']:+.2f}] | "
                    f"joint_core_cert=[{bs['joint_core_lo_certified']:+.2f}, {jhi_s}] | inv083_joint_lo={bs['joint_inv083_lo_certified']:+.2f}",
                    flush=True,
                )

    n_tot = len(_USED_SEEDS)
    n_uniq = len(set(_USED_SEEDS))
    if n_tot != n_uniq:
        raise RuntimeError(f"RNG seed collision in S8A: {n_tot} vs {n_uniq}")

    wall_s = time.time() - t0
    out_data = {
        "experiment": "tier1_sprint8a_orbital_binding_gravity_budget",
        "wall_seconds": float(wall_s),
        "rng_seed_audit": {
            "n_total_rng_seeds": n_tot,
            "n_unique_rng_seeds": n_uniq,
            "all_rng_seeds_unique": True,
        },
        "scope_boundary": (
            "Tests the gravity-budget bottleneck of GPT Pro's Sprint 8 orbital-bond + compact-link "
            "model: reproduces the non-negative S_g >= 0 baseline (M >= 47,078 Voronoi; M = 1.153e8 "
            "cubic shoot), then evaluates binding ring exchange S_g^bind = -sum beta_p g(z) cos Phi_p "
            "via exact Two-Branch 3^5 compact U(1) equilibrium TI (disordered branch integrated upward "
            "from f_dis(0) = 0; ordered branch anchored at beta = 6.0 via exact spanning-tree Gaussian "
            "+ IS anchor, independently verified at beta = 4.0, integrated downward across paired "
            "independent seeds, with 10-block correlated jackknife SEs and exact character/Hölder/"
            "tree-Jensen bounds), live gauge-coupled 3^5 charged fermion determinant f_det(z; beta_eff, c_0) "
            "using gauge-invariant AP5 Polyakov-holonomy projection on ordered configs (preserving all "
            "plaquettes identically and isolating local gauge fluctuations from O(1/V) k = 0 boundary "
            "zero modes; free-holonomy finite-size shift is O(1/V)), configuration-level clamped cubic "
            "splines enforcing g'(0) = -12.6 and exact Jensen f_PQ <= f_Q, pole-regularized coupled 5D "
            "Einstein shoots (+2 J bias, zero bare C, zero S_g >= 0 shift, bare K = kappa, 4k->8k "
            "refinement, correlated jackknife SEs), and certified pure-gauge + Hadamard/Weyl joint "
            "bounds on FULL vs reduced-link (z=14, z=10) 144-site 5D Voronoi meshes at matched total "
            "loop coupling. Gate 3 certifies Voronoi core free-energy sign crossings without claiming "
            "exact Voronoi coexistence couplings or Voronoi binding gravity floors. Uses phase-quenched "
            "|det H| and treats classical d theta/(2 pi) rotor entropy separately; joint dynamical "
            "orbital+link MC, complex fermion phases, and real-time formation remain open. Supplies no "
            "independent dynamical input for two-mouth 0PN free fall (E06-2 PARKED); S6C closed."
        ),
        "gate1_gpt_baseline_and_controls": {
            "continuum_shoot_P8192_j16_k20P": g1_shoot,
            "classical_angle_integrated_vacuum": vac_rows,
            "discrete_1d_autonomous_wall": disc_auto,
            "discrete_1d_pinning_must_fail": disc_pin,
            "voronoi_144_block_norm_sym_rel_err": herm_err,
            "voronoi_144_weyl_single_edge_rel_err": weyl_edge_rel_err,
            "voronoi_144_flat_core_fdet_c415": det_vor_flat_core,
            "voronoi_144_full_bounds": vor_full,
            "voronoi_144_cayley_flux_pump": cayley_pump,
        },
        "gate2_5d_cubic_binding_ti_and_shoots": g2,
        "gate3_voronoi_full_vs_reduced_binding": {
            "FULL": vor_full,
            "z14": vor_z14,
            "z10": vor_z10,
        },
    }

    out_path = REPO_ROOT / "research/substructure_gates/results/s8a_orbital_binding_gravity_budget.json"
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(out_data, indent=2) + "\n")
    print(f"\nSprint 8A-bind complete in {wall_s:.1f}s (seeds: {n_uniq}/{n_tot} unique) -> {out_path}", flush=True)


if __name__ == "__main__":
    main()
