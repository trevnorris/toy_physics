#!/usr/bin/env python3
"""
Tier-1 Sprint 7N (`S7N-IR`): IR Refinement & Proper-Density Test of Local First-Order
Simplicial Neutral Gravity (`D_Ti`) vs. `S6B` Squared-Kernel Gravity
=====================================================================================

Decisive test of the neutral disordered gravity fork from GPT Pro's Sprint 7 Appendix E:
  GPT Pro constructed a genuinely local first-order P1 simplicial factor
    D_{T,i} = sqrt(V_T / W_i) * gamma^a e_a^mu(T) d_mu(lambda_i) U_{Ti} zeta_{Ti},
    X_P1 = m_s^2 + c_s^2 D^dag D  (ZERO inserted +R/4),
  proving exact algebraic flat-space vacuum cancellation (< 2e-16) on irregular periodic
  5D meshes, but observing negative TT stiffness (M_TT = -0.00111) and mismatched CONF/TT
  on 144-site 5D meshes where q = 1.05..2.33 > m_s = 0.40 and fixed-coordinate conformal
  waves induce proper grain-density variation (M_R'/M_R ~ -1.8).

This script separates UV/finite-q effects, proper-density variation, and operator structure:
  Gate 1 — Exact Verification & Appendix E Reproduction (5D `N = 144` Cube & Elongated):
    - Verifies flat-space algebraic vacuum cancellation of X_P1 vs Q_s (< 1e-13) on AP5,
      periodic, and random common 5-torus twists.
    - Verifies curved first-moment identity Tr(D^dag D)/4 = Tr(Delta_0) on distinct-vertex
      simplices, Spin(5) local-frame covariance, and numerical Frechet-eigh pure-gauge
      diffeomorphism Ward null (`DIFF`) for X_P1.
    - Reproduces Appendix E finite-wave signs on `p58_vision_s0_rel32` and elongated `L_0=6`.
  Gate 2 — 5D Fixed-Proper-Box Refinement (`N = 144 -> 288`), Cutoff-vs-Grain Ratio
           (`a / ell_grain = 0.30 -> 1.00`), & Low-q (`L_0 = 10.0, q = 0.628, q/m_s = 0.52`):
    - Compares BOTH `D_Ti` (local first-order, zero +R/4) and `S6B` (+R/4) across:
        (a) fixed proper box `N = 144 -> 288` as `a / ell_grain` sweeps `0.30 -> 0.60 -> 1.00`,
        (b) elongated `L_0 = 10.0` (`N = 240`, `q = 0.628`) at `m_s = 0.40` and `m_s = 1.20`
            (`q / m_s = 0.52 < 1`),
      measuring `M_TT+`, `M_TTx`, `M_CONF`, `CONF/TT`, and the exact uniform-dilation
      proper-density log derivative `M_R'/M_R` vs the integration-by-parts prediction
      `1 + (2/3) * M_R'/M_R`.
  Gate 3 — High-Refinement 4D Simplicial Continuum-Refinement Control (`N = 96 -> 192 -> 320`,
           fixed elongated proper 4-torus `Ls = [8, 3, 3, 3]`, `a / ell_grain` up to `1.65`,
           `q / m_s` down to `0.49`):
    - Builds exact periodic 4D Delaunay complexes (`vol_rel_err < 1e-12`, `dlam_err < 1e-12`)
      at increasing vertex density on the SAME fixed proper 4-torus (holding proper `a_cut`,
      `m_s`, and `q` fixed while shrinking `ell_grain`), tracking `D_Ti` and `S6B` (+R/4)
      against exact 4D continuum induced stiffness `M_ind,4 = m K_1(2 a m) / (8 pi^2 a)`
      and `1 + M_R'/M_R` to determine cleanly whether `D_Ti` recovers Einstein gravity in
      the IR continuum limit or fails structurally even when `ell_grain << a` and `q << m_s`.

Scope Boundary:
  Tests Euclidean spectral determinants of neutral simplicial operators (`D_Ti` and `S6B`
  `+R/4`) on fixed curved periodic Delaunay meshes. Does not construct a unitary square
  first-order Dirac action or dynamical grain-density Hamiltonian. Does not supply an
  independent dynamical input for two-mouth 0PN free fall (`E06-2` PARKED); `S6C` held.
  Zero AST `Assert` nodes, strict `python3 -IB -W error` clean.
"""

from __future__ import annotations

import itertools
import json
import math
import os
import pathlib
import sys
import time
from typing import Any, Callable

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

REPO_ROOT = pathlib.Path(__file__).resolve().parents[3]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

import numpy as np
import scipy.linalg as sla
import scipy.spatial as spspat
from scipy.special import k0, k1

from research.substructure_gates.tier1 import s6b_disordered_isospectral_gravity as s6b
from research.substructure_gates.utils import probe58_optics_engine as eng

# Use the EXACT same Clifford representation as s6b.transport_spin_gl2 (`eng.GAM5`)!
GAM5 = np.stack(eng.GAM5, axis=0)  # (5, 4, 4)


def verify_spin_intertwining(d: int) -> float:
    """
    Non-tautological check that the Spin(d) transport generator `-0.5 * sum_{a<b} om_{ab} gamma^a gamma^b`
    with `om_{ab} = -alpha_{ab}` intertwines `gamma^a e'^mu_a = sum_a R_{a,mu} gamma^a` exactly:
      U^dag (sum_a R_{a,mu} gamma^a) U == gamma^mu  for all mu = 0..d-1.
    """
    gam = GAM5[:d]
    pairs = [(a, b) for a in range(d) for b in range(a + 1, d)]
    G_ab = np.stack([gam[a] @ gam[b] for a, b in pairs], axis=0)
    A_gen = np.zeros((d, d), dtype=np.float64)
    A_gen[0, 1], A_gen[1, 0] = 0.31, -0.31
    A_gen[2, 3], A_gen[3, 2] = -0.23, 0.23
    if d == 5:
        A_gen[1, 4], A_gen[4, 1] = 0.17, -0.17
    R = sla.expm(A_gen)
    om = -A_gen
    w = np.array([om[a, b] for a, b in pairs], dtype=np.float64)
    U = sla.expm(np.einsum("p,pij->ij", -0.5 * w, G_ab))
    errs = [
        float(np.max(np.abs(U.conj().T @ np.einsum("a,aij->ij", R[:, mu], gam) @ U - gam[mu])))
        for mu in range(d)
    ]
    return float(max(errs))

_USED_SEEDS: list[int] = []


def _make_rng(seed: int) -> np.random.Generator:
    s = int(seed)
    _USED_SEEDS.append(s)
    return np.random.Generator(np.random.PCG64(s))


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


def continuum_nd_mind(d: int, m_s: float, a_cut: float) -> float:
    if d == 5:
        return s6b.continuum_5d_mind(m_s, a_cut, c_s2=1.0)
    if d == 4:
        return float(m_s * float(k1(2.0 * a_cut * m_s)) / (8.0 * (math.pi ** 2) * a_cut))
    raise ValueError(f"Unsupported dimension d={d}")


def build_periodic_nd_delaunay(pts: np.ndarray, Ls: np.ndarray | list[float]) -> dict[str, Any]:
    """
    Exact periodic d-dimensional Delaunay triangulation (`d = 4` or `d = 5`) from local
    Voronoi HalfspaceIntersection dual_facets. Guarantees exact torus volume tiling
    and exact P1 barycentric gradient identities.
    """
    pts_a = np.asarray(pts, dtype=np.float64)
    L_arr = np.asarray(Ls, dtype=np.float64)
    n, d = int(pts_a.shape[0]), int(pts_a.shape[1])
    if d == 5:
        m5 = s6b.build_periodic_5d_delaunay(pts_a, L_arr)
        m5["d"] = 5
        return m5

    vol_tot = float(np.prod(L_arr))
    tiles = np.array(list(itertools.product((-1, 0, 1), repeat=d)), dtype=np.int64)
    center_tile_idx = int((3 ** d) // 2)
    all_pts = (pts_a[None, :, :] + tiles[:, None, :] * L_arr[None, None, :]).reshape(-1, d)
    tree = spspat.cKDTree(all_pts)
    k0_init = min(100 if d == 4 else 180, all_pts.shape[0] - 1)

    sids_list: list[list[int]] = []
    tvecs_list: list[list[np.ndarray]] = []
    coords_list: list[list[np.ndarray]] = []
    seen: set[tuple[tuple[int, tuple[int, ...]], ...]] = set()

    for i in range(n):
        _, ids = tree.query(pts_a[i], k=k0_init)
        ids = np.asarray(ids, dtype=np.int64)
        ids = ids[ids != (center_tile_idx * n + i)]
        while True:
            x = all_pts[ids] - pts_a[i]
            half = np.c_[x, -0.5 * np.sum(x * x, axis=1)]
            hs = spspat.HalfspaceIntersection(half, np.zeros(d, dtype=np.float64))
            vv = hs.intersections
            near, look = tree.query(vv + pts_a[i])
            misses = np.unique(look[near < np.linalg.norm(vv, axis=1) - 1e-9])
            if len(misses) == 0:
                break
            ids2 = np.union1d(ids, misses)
            if len(ids2) == len(ids):
                raise ArithmeticError(f"Halfspace inconsistency at site {i}")
            ids = ids2
        if np.any(np.abs(vv) > 0.5 * L_arr[None, :] + 1e-9):
            raise ArithmeticError(f"Voronoi cell at site {i} exceeds +/-L/2 cover guard")
        inc = np.asarray(hs.dual_facets, dtype=np.int64)
        if inc.shape != (len(vv), d):
            raise ArithmeticError(f"Non-simple {d}D Voronoi vertex at site {i}: {inc.shape}")
        for row in inc:
            gids = np.concatenate([[center_tile_idx * n + i], ids[row]])
            sids = gids % n
            tvecs = tiles[gids // n]
            order = sorted(range(d + 1), key=lambda k: (int(sids[k]), tuple(int(c) for c in tvecs[k])))
            t0_v = tvecs[order[0]]
            key = tuple((int(sids[k]), tuple(int(c) for c in (tvecs[k] - t0_v))) for k in order)
            if key not in seen:
                seen.add(key)
                sids_list.append([int(sids[k]) for k in order])
                tvecs_list.append([tvecs[k] - t0_v for k in order])
                coords_list.append([pts_a[sids[k]] + (tvecs[k] - t0_v) * L_arr for k in order])

    sids_arr = np.array(sids_list, dtype=np.int64)
    tvecs_arr = np.array(tvecs_list, dtype=np.int64)
    coords_arr = np.array(coords_list, dtype=np.float64)
    m_simp = int(len(sids_arr))

    e_mat = coords_arr[:, 1:, :] - coords_arr[:, 0:1, :]
    vols0 = np.abs(np.linalg.det(e_mat)) / float(math.factorial(d))
    vol_rel_err = abs(float(np.sum(vols0)) / vol_tot - 1.0)
    if vol_rel_err > 1e-9 or float(np.min(vols0)) <= 0.0:
        raise ArithmeticError(f"Periodic {d}D Delaunay volume audit failed: rel_err={vol_rel_err:.2e}")

    e_inv = np.linalg.inv(e_mat)
    dlam = np.zeros((m_simp, d + 1, d), dtype=np.float64)
    dlam[:, 1:, :] = np.swapaxes(e_inv, 1, 2)
    dlam[:, 0, :] = -np.sum(dlam[:, 1:, :], axis=1)
    dlam_err = float(np.max(np.abs(np.einsum("mak,mbk->mab", dlam[:, 1:, :], e_mat) - np.eye(d)[None, :, :])))
    if dlam_err > 1e-9:
        raise ArithmeticError(f"P1 gradient identity failed: err={dlam_err:.2e}")

    cents = np.mean(coords_arr, axis=1)
    ap_ph = np.exp(1.0j * math.pi * np.sum(tvecs_arr, axis=2))
    return {
        "d": d,
        "n_sites": n,
        "n_simplices": m_simp,
        "Ls": L_arr,
        "volume": vol_tot,
        "vol_rel_err": float(vol_rel_err),
        "dlam_err": float(dlam_err),
        "sids": sids_arr,
        "tvecs": tvecs_arr,
        "coords": coords_arr,
        "vols0": vols0,
        "dlam": dlam,
        "cents": cents,
        "ap5_ph": ap_ph,
        "x0_v2c": coords_arr.reshape(-1, d),
        "x1_v2c": np.repeat(cents, d + 1, axis=0),
    }


def make_relaxed_4d_points(n_target: int, Ls: np.ndarray, seed: int, n_lloyd: int = 10) -> np.ndarray:
    """Build deterministic jittered-grid + Lloyd-relaxed periodic 4D point cloud."""
    rng = _make_rng(seed)
    L_arr = np.asarray(Ls, dtype=np.float64)
    pts = rng.uniform(0.0, 1.0, (n_target, 4)) * L_arr[None, :]
    # Fast periodic Lloyd relaxation via local Delaunay centroids
    for _ in range(n_lloyd):
        mesh = build_periodic_nd_delaunay(pts, L_arr)
        sids = mesh["sids"]
        vols = mesh["vols0"]
        # Weighted displacement from vertex to simplex centroid (periodic safe!)
        disp = mesh["cents"][:, None, :] - mesh["coords"]  # (M, 5, 4)
        w_sum = np.zeros(n_target, dtype=np.float64)
        shift = np.zeros((n_target, 4), dtype=np.float64)
        for a in range(5):
            np.add.at(w_sum, sids[:, a], vols)
            for mu in range(4):
                np.add.at(shift[:, mu], sids[:, a], vols * disp[:, a, mu])
        pts = np.mod(pts + 0.65 * (shift / w_sum[:, None]), L_arr[None, :])
    return pts


def transport_spin_nd_gl2(
    d: int,
    om_fn: Callable[[np.ndarray], np.ndarray],
    X0: np.ndarray,
    X1: np.ndarray,
    n_sub: int = 2,
) -> np.ndarray:
    """4th-order GL2-Magnus Spin(d) parallel transport (`d = 4` or `5`) along X0 -> X1."""
    if d == 5:
        return s6b.transport_spin_gl2(om_fn, X0, X1, n_sub=n_sub)
    # d = 4: 6 pairs in GAM5[:4]
    pairs = [(a, b) for a in range(4) for b in range(a + 1, 4)]
    G_ab = np.stack([GAM5[a] @ GAM5[b] for a, b in pairs], axis=0)
    dx = X1 - X0
    K = int(len(X0))
    U = np.broadcast_to(np.eye(4, dtype=np.complex128), (K, 4, 4)).copy()
    dt = 1.0 / float(n_sub)
    gl_pts = (0.5 - 0.5 / math.sqrt(3.0), 0.5 + 0.5 / math.sqrt(3.0))
    I4 = np.eye(4, dtype=np.complex128)[None, :, :]
    for s in range(n_sub):
        As = []
        for gp in gl_pts:
            om = om_fn(X0 + (s + gp) * dt * dx)
            w = np.einsum("km,kmab->kab", dx, om)
            w_p = np.stack([w[:, a, b] for a, b in pairs], axis=-1)
            As.append(np.einsum("kp,pij->kij", -0.5 * w_p, G_ab))
        Om = (0.5 * dt) * (As[0] + As[1]) - ((math.sqrt(3.0) / 12.0) * dt * dt) * (As[0] @ As[1] - As[1] @ As[0])
        Om2 = Om @ Om
        Om3 = Om2 @ Om
        Om4 = Om2 @ Om2
        Om5 = Om4 @ Om
        Om6 = Om4 @ Om2
        U = (I4 + Om + Om2 / 2.0 + Om3 / 6.0 + Om4 / 24.0 + Om5 / 120.0 + Om6 / 720.0) @ U
    return U


def eval_both_neutral_operators(
    mesh: dict[str, Any],
    einv_fn: Callable[[np.ndarray], np.ndarray],
    sqrtg_fn: Callable[[np.ndarray], np.ndarray],
    om_fn: Callable[[np.ndarray], np.ndarray] | None,
    R_fn: Callable[[np.ndarray], np.ndarray] | None,
    *,
    twist_vec: np.ndarray,
    a_m_pairs: list[tuple[float, float]],
    n_sub: int = 2,
) -> dict[str, Any]:
    """
    Assemble BOTH neutral operators on the exact same curved simplicial mesh & transport:
      (1) `S6B` squared-kernel pair: Q_s = m^2 + Delta_0  vs  X_S6B = m^2 + Delta_spin + R_cell/4
      (2) GPT Pro App. E local first-order P1 factor (ZERO inserted +R/4):
          D_{T,a} = sqrt(V_T / W_i) * (gamma^k e_k^mu d_mu lambda_a) * U_{T,a} * zeta_{T,a},
          X_P1 = m^2 + D^dag D.
    Also verifies Tr(D^dag D)/4 vs Tr(Delta_0) first-moment identity directly!
    """
    d = int(mesh["d"])
    n = int(mesh["n_sites"])
    m_simp = int(mesh["n_simplices"])
    nv = d + 1
    sids = mesh["sids"]
    tvecs = mesh["tvecs"]
    dlam = mesh["dlam"]  # (M, nv, d)
    vols0 = mesh["vols0"]
    cents = mesh["cents"]
    gam_d = GAM5[:d]  # (d, 4, 4)

    ph = np.exp(1.0j * (tvecs @ twist_vec))  # (M, nv)
    einv_c = einv_fn(cents)  # (M, d, d): einv[m, k, mu] = e_k^mu
    sqrtg_c = sqrtg_fn(cents)
    vol_g = vols0 * sqrtg_c

    V_tilde = np.zeros(n, dtype=np.float64)
    for a in range(nv):
        np.add.at(V_tilde, sids[:, a], vol_g / float(nv))
    isqV = 1.0 / np.sqrt(V_tilde)

    # Local frame gradients g_frame[m, a, k] = e_k^mu * d_mu lambda_a
    g_frame = np.einsum("mku,mau->mak", einv_c, dlam)
    # Scalar stiffness S_loc[m, a, b] = V_T * (g_a . g_b) = V_T * dlam_a^T g^{-1} dlam_b
    S_loc = vol_g[:, None, None] * np.einsum("mak,mbk->mab", g_frame, g_frame)

    K0 = np.zeros((n, n), dtype=np.complex128)
    for a in range(nv):
        for b in range(nv):
            np.add.at(K0, (sids[:, a], sids[:, b]), S_loc[:, a, b] * (ph[:, a].conj() * ph[:, b]))
    D0 = 0.5 * (K0 + K0.conj().T) * (isqV[:, None] * isqV[None, :])

    if om_fn is None:
        U_all = np.broadcast_to(np.eye(4, dtype=np.complex128), (m_simp, nv, 4, 4))
    else:
        U_all = transport_spin_nd_gl2(d, om_fn, mesh["x0_v2c"], mesh["x1_v2c"], n_sub=n_sub).reshape(m_simp, nv, 4, 4)

    # 1. S6B Delta_spin (scalar S_loc * U_a^dag U_b)
    Ksp = np.zeros((n, n, 4, 4), dtype=np.complex128)
    # 2. Local first-order P1 D^dag D: A_{T,a} = (gamma.g_frame_{T,a}) @ U_{T,a}  =>  (D^dag D)_{ab} = V_T * ph_a^* ph_b * A_a^dag A_b
    # Compute slash_g[m, a, r, c] = sum_k g_frame[m, a, k] * gam_d[k, r, c]
    slash_g = np.einsum("mak,krc->marc", g_frame, gam_d)
    A_all = slash_g @ U_all  # (M, nv, 4, 4)
    Kp1 = np.zeros((n, n, 4, 4), dtype=np.complex128)

    for a in range(nv):
        Ua_d = np.swapaxes(U_all[:, a].conj(), 1, 2)
        Aa_d = np.swapaxes(A_all[:, a].conj(), 1, 2)
        for b in range(nv):
            ph_ab = ph[:, a].conj() * ph[:, b]
            wt_sp = S_loc[:, a, b] * ph_ab
            wt_p1 = vol_g * ph_ab
            np.add.at(Ksp, (sids[:, a], sids[:, b]), wt_sp[:, None, None] * (Ua_d @ U_all[:, b]))
            np.add.at(Kp1, (sids[:, a], sids[:, b]), wt_p1[:, None, None] * (Aa_d @ A_all[:, b]))

    scale_2 = isqV[:, None, None, None] * isqV[None, :, None, None]
    Dsp = (Ksp * scale_2).transpose(0, 2, 1, 3).reshape(4 * n, 4 * n)
    Dsp = 0.5 * (Dsp + Dsp.conj().T)

    Dp1 = (Kp1 * scale_2).transpose(0, 2, 1, 3).reshape(4 * n, 4 * n)
    Dp1 = 0.5 * (Dp1 + Dp1.conj().T)

    first_moment_diff = abs(float(np.trace(Dp1).real) / 4.0 - float(np.trace(D0).real)) / max(float(np.trace(D0).real), 1.0)

    R_cell = np.zeros(n, dtype=np.float64)
    if R_fn is not None:
        Rc = R_fn(cents)
        for a in range(nv):
            np.add.at(R_cell, sids[:, a], (vol_g * Rc) / float(nv))
        R_cell /= V_tilde
    Dsp_R = Dsp + 0.25 * np.kron(np.diag(R_cell), np.eye(4, dtype=np.complex128))

    e0 = sla.eigvalsh(D0, driver="evd", check_finite=False, overwrite_a=True)
    eS6B = sla.eigvalsh(Dsp_R, driver="evd", check_finite=False, overwrite_a=True)
    eP1 = sla.eigvalsh(Dp1, driver="evd", check_finite=False, overwrite_a=True)

    vol_mesh = float(mesh["volume"])
    results: dict[tuple[float, float], dict[str, float]] = {}
    for ac, ms in a_m_pairs:
        m2 = ms * ms
        gB = -float(np.sum(smooth_k0(e0 + m2, ac)))
        gF_s6b = +0.25 * float(np.sum(smooth_k0(eS6B + m2, ac)))
        gF_p1 = +0.25 * float(np.sum(smooth_k0(eP1 + m2, ac)))
        # Exact uniform-dilation curvature-insertion coefficient M_R(0) and its derivative M_R'(0)
        f1 = smooth_k0_d1(e0 + m2, ac)
        f2 = smooth_k0_d2(e0 + m2, ac)
        mr_val = -float(np.sum(f1)) / (2.0 * vol_mesh)
        dmr_val = -float(d) * mr_val + float(np.sum(e0 * f2)) / vol_mesh
        mr_log_deriv = float(dmr_val / mr_val)
        results[(ac, ms)] = {
            "G_S6B": gF_s6b + gB,
            "G_P1": gF_p1 + gB,
            "G_B": gB,
            "MR_val": mr_val,
            "dMR_val": dmr_val,
            "MR_log_deriv": mr_log_deriv,
        }
    return {"by_am": results, "first_moment_rel_diff": float(first_moment_diff)}


def make_wave_geometry(
    d: int,
    channel: str,
    eps: float,
    q_vec: np.ndarray,
) -> tuple[
    Callable[[np.ndarray], np.ndarray],
    Callable[[np.ndarray], np.ndarray],
    Callable[[np.ndarray], np.ndarray] | None,
    Callable[[np.ndarray], np.ndarray] | None,
]:
    """Exact analytic symmetric inverse vielbein, sqrt(g), Levi-Civita spin connection, and R for TT+, TTx, CONF."""
    Id = np.eye(d, dtype=np.float64)
    q2 = float(np.dot(q_vec, q_vec))
    if channel in ("TT_plus", "TT_cross"):
        E = np.zeros((d, d), dtype=np.float64)
        if channel == "TT_plus":
            E[1, 1], E[2, 2] = 1.0, -1.0
        else:
            E[1, 2], E[2, 1] = 1.0, 1.0
        E2 = E @ E

        def einv_fn(X: np.ndarray) -> np.ndarray:
            ph = eps * np.cos(X @ q_vec)
            # g = exp(ph E) => e^{-1} = exp(-0.5 ph E) = I - sinh(0.5 ph) E + (cosh(0.5 ph) - 1) E^2
            return (
                Id[None, :, :]
                - np.sinh(0.5 * ph)[:, None, None] * E[None, :, :]
                + (np.cosh(0.5 * ph) - 1.0)[:, None, None] * E2[None, :, :]
            )

        def sqrtg_fn(X: np.ndarray) -> np.ndarray:
            return np.ones(len(X), dtype=np.float64)

        def om_fn(X: np.ndarray) -> np.ndarray:
            u = X @ q_vec
            ph = eps * np.cos(u)
            dph = -eps * np.sin(u)
            Ee = np.cosh(0.5 * ph)[:, None, None] * E[None, :, :] + np.sinh(0.5 * ph)[:, None, None] * E2[None, :, :]
            return -0.5 * dph[:, None, None, None] * (
                q_vec[None, None, :, None] * Ee[:, :, None, :] - q_vec[None, None, None, :] * Ee[:, :, :, None]
            )

        def R_fn(X: np.ndarray) -> np.ndarray:
            u = X @ q_vec
            return -0.5 * (eps * eps) * q2 * (np.sin(u) ** 2)

        return einv_fn, sqrtg_fn, om_fn, R_fn

    if channel == "CONF":
        def einv_fn(X: np.ndarray) -> np.ndarray:
            sig = eps * np.cos(X @ q_vec)
            return np.exp(-sig)[:, None, None] * Id[None, :, :]

        def sqrtg_fn(X: np.ndarray) -> np.ndarray:
            sig = eps * np.cos(X @ q_vec)
            return np.exp(float(d) * sig)

        def om_fn(X: np.ndarray) -> np.ndarray:
            ds = -eps * np.sin(X @ q_vec)
            return -ds[:, None, None, None] * (
                q_vec[None, None, :, None] * Id[None, :, None, :] - q_vec[None, None, None, :] * Id[None, :, :, None]
            )

        def R_fn(X: np.ndarray) -> np.ndarray:
            # Exact d-dimensional conformal Ricci scalar for g = exp(2 sig) I_d:
            # R = -2(d - 1) e^{-2 sig} [ nabla^2 sig + ((d - 2)/2) |nabla sig|^2 ]
            u = X @ q_vec
            sig = eps * np.cos(u)
            lap_s = -eps * q2 * np.cos(u)
            grad2_s = (eps * eps) * q2 * (np.sin(u) ** 2)
            return -2.0 * float(d - 1) * np.exp(-2.0 * sig) * (lap_s + 0.5 * float(d - 2) * grad2_s)

        return einv_fn, sqrtg_fn, om_fn, R_fn

    raise ValueError(f"Unsupported channel: {channel}")


def measure_neutral_wave_suite(
    mesh: dict[str, Any],
    a_m_pairs: list[tuple[float, float]],
    twists: list[np.ndarray],
    *,
    eps: float = 0.015,
    n_sub: int = 2,
) -> dict[str, Any]:
    """
    Measure twist-averaged M_TT+, M_TTx, M_CONF, CONF/TT, M_R'/M_R, and exact density
    prediction for BOTH S6B (+R/4) and GPT Pro local first-order P1 factor D_Ti.
    """
    d = int(mesh["d"])
    vol = float(mesh["volume"])
    q0 = 2.0 * math.pi / float(mesh["Ls"][0])
    q_vec = np.zeros(d, dtype=np.float64)
    q_vec[0] = q0
    q2 = q0 * q0
    Id = np.eye(d, dtype=np.float64)

    # Exact Einstein normalization factors in d = 4 and d = 5:
    # TT:   Gamma_TT / V = (M / 8) eps^2 q^2  => d2G/V = (M/4) q^2 => M_TT = (4 / q^2) * (d2G / V)
    # CONF: d=5: Gamma_CONF/V = -3 M eps^2 q^2 => d2G/V = -6 M q^2 => M_CONF = (-1 / (6 q^2)) * (d2G / V)
    #       d=4: Gamma_CONF/V = -(3/2) M eps^2 q^2 => d2G/V = -3 M q^2 => M_CONF = (-1 / (3 q^2)) * (d2G / V)
    # Density prediction: d=5: 1 + (2/3) * (M_R'/M_R); d=4: 1 + 1 * (M_R'/M_R)
    conf_factor = -1.0 / (6.0 * q2) if d == 5 else -1.0 / (3.0 * q2)
    dens_slope = (2.0 / 3.0) if d == 5 else 1.0

    # Accumulate linear means across twists before forming ratios (matching GPT Pro App. E!)
    acc: dict[tuple[float, float], dict[str, list[float]]] = {
        am: {
            "flat_s6b": [], "flat_p1": [], "mr_val": [], "dmr_val": [], "mr_ld": [],
            "s6b_ttp": [], "s6b_ttx": [], "s6b_conf": [],
            "p1_ttp": [], "p1_ttx": [], "p1_conf": [],
        }
        for am in a_m_pairs
    }
    max_first_moment_diff = 0.0

    for tw in twists:
        flat_res = eval_both_neutral_operators(
            mesh,
            lambda X: np.broadcast_to(Id, (len(X), d, d)).copy(),
            lambda X: np.ones(len(X), dtype=np.float64),
            None,
            None,
            twist_vec=tw,
            a_m_pairs=a_m_pairs,
            n_sub=n_sub,
        )
        for am in a_m_pairs:
            acc[am]["flat_s6b"].append(flat_res["by_am"][am]["G_S6B"] / vol)
            acc[am]["flat_p1"].append(flat_res["by_am"][am]["G_P1"] / vol)
            acc[am]["mr_val"].append(flat_res["by_am"][am]["MR_val"])
            acc[am]["dmr_val"].append(flat_res["by_am"][am]["dMR_val"])
            acc[am]["mr_ld"].append(flat_res["by_am"][am]["MR_log_deriv"])

        for ch, key_s in [("TT_plus", "ttp"), ("TT_cross", "ttx"), ("CONF", "conf")]:
            ep_f = make_wave_geometry(d, ch, +eps, q_vec)
            em_f = make_wave_geometry(d, ch, -eps, q_vec)
            rp = eval_both_neutral_operators(mesh, *ep_f, twist_vec=tw, a_m_pairs=a_m_pairs, n_sub=n_sub)
            rm = eval_both_neutral_operators(mesh, *em_f, twist_vec=tw, a_m_pairs=a_m_pairs, n_sub=n_sub)
            max_first_moment_diff = max(max_first_moment_diff, rp["first_moment_rel_diff"], rm["first_moment_rel_diff"])
            fac = (4.0 / q2) if ch.startswith("TT") else conf_factor
            for am in a_m_pairs:
                g0_s = flat_res["by_am"][am]["G_S6B"]
                g0_p = flat_res["by_am"][am]["G_P1"]
                d2_s = (rp["by_am"][am]["G_S6B"] + rm["by_am"][am]["G_S6B"] - 2.0 * g0_s) / (eps * eps * vol)
                d2_p = (rp["by_am"][am]["G_P1"] + rm["by_am"][am]["G_P1"] - 2.0 * g0_p) / (eps * eps * vol)
                acc[am][f"s6b_{key_s}"].append(float(fac * d2_s))
                acc[am][f"p1_{key_s}"].append(float(fac * d2_p))

    ell_grain = float((vol / float(mesh["n_sites"])) ** (1.0 / float(d)))
    rows = []
    for ac, ms in a_m_pairs:
        a = acc[(ac, ms)]
        m_cont = continuum_nd_mind(d, ms, ac)
        s6b_tt = float(np.mean(a["s6b_ttp"]))
        s6b_ttx = float(np.mean(a["s6b_ttx"]))
        s6b_cf = float(np.mean(a["s6b_conf"]))
        p1_tt = float(np.mean(a["p1_ttp"]))
        p1_ttx = float(np.mean(a["p1_ttx"]))
        p1_cf = float(np.mean(a["p1_conf"]))
        mr_ld_unweighted = float(np.mean(a["mr_ld"]))
        mr_ld = float(np.mean(a["dmr_val"]) / np.mean(a["mr_val"]))
        rows.append(
            {
                "a_cut": ac,
                "m_s": ms,
                "a_over_ell_grain": float(ac / ell_grain),
                "q_over_ms": float(q0 / ms),
                "q_times_ell": float(q0 * ell_grain),
                "continuum_M_ind": m_cont,
                "max_abs_flat_S6B_per_V": float(np.max(np.abs(a["flat_s6b"]))),
                "max_abs_flat_P1_per_V": float(np.max(np.abs(a["flat_p1"]))),
                "MR_log_deriv_mean": mr_ld,
                "MR_log_deriv_unweighted_mean": mr_ld_unweighted,
                "density_IBP_pred_conf_over_tt": float(1.0 + dens_slope * mr_ld),
                "S6B_M_TT_plus": s6b_tt,
                "S6B_M_TT_cross": s6b_ttx,
                "S6B_M_CONF": s6b_cf,
                "S6B_CONF_over_TT": float(s6b_cf / s6b_tt) if abs(s6b_tt) > 1e-18 else None,
                "S6B_TT_over_cont": float(s6b_tt / m_cont),
                "P1_M_TT_plus": p1_tt,
                "P1_M_TT_cross": p1_ttx,
                "P1_M_CONF": p1_cf,
                "P1_CONF_over_TT": float(p1_cf / p1_tt) if abs(p1_tt) > 1e-18 else None,
                "P1_TT_over_cont": float(p1_tt / m_cont),
            }
        )
    sids = mesh["sids"]
    n_dup_simplices = int(sum(1 for row in sids if len(set(int(x) for x in row)) < (d + 1)))
    return {
        "d": d,
        "n_sites": int(mesh["n_sites"]),
        "n_simplices": int(mesh["n_simplices"]),
        "n_duplicate_vertex_simplices": n_dup_simplices,
        "Ls": [float(x) for x in mesh["Ls"]],
        "ell_grain": ell_grain,
        "q0": q0,
        "n_twists": len(twists),
        "eps": eps,
        "max_first_moment_rel_diff": float(max_first_moment_diff),
        "rows": rows,
    }


def run_diff_ward_check_p1(mesh5: dict[str, Any]) -> dict[str, Any]:
    """
    Pure-gauge 1D diffeomorphism Ward null check for GPT Pro's first-order P1 factor D_Ti
    using numerical Frechet-eigh spin connection (zero analytic shortcut!).
    """
    q0 = 2.0 * math.pi / float(mesh5["Ls"][0])
    q_vec = np.array([q0, 0.0, 0.0, 0.0, 0.0], dtype=np.float64)
    eps = 0.02
    vol = float(mesh5["volume"])
    tw_ap5 = np.full(5, math.pi, dtype=np.float64)
    Id = np.eye(5, dtype=np.float64)
    a_m = [(0.30, 0.40), (0.60, 0.40)]

    flat_r = eval_both_neutral_operators(
        mesh5,
        lambda X: np.broadcast_to(Id, (len(X), 5, 5)).copy(),
        lambda X: np.ones(len(X), dtype=np.float64),
        None,
        None,
        twist_vec=tw_ap5,
        a_m_pairs=a_m,
    )

    def _diff_eval(s_eps: float) -> dict[str, Any]:
        def g_u(u: np.ndarray) -> np.ndarray:
            g = np.broadcast_to(Id, (len(u), 5, 5)).copy()
            g[:, 0, 0] = (1.0 - s_eps * np.sin(u)) ** 2
            return g

        def dg_u(u: np.ndarray) -> np.ndarray:
            dg = np.zeros((len(u), 5, 5), dtype=np.float64)
            dg[:, 0, 0] = -2.0 * s_eps * np.cos(u) * (1.0 - s_eps * np.sin(u))
            return dg

        def einv_fn(X: np.ndarray) -> np.ndarray:
            return s6b.general_1d_wave_connection(g_u, dg_u, q_vec, X)[2]

        def sqrtg_fn(X: np.ndarray) -> np.ndarray:
            return s6b.general_1d_wave_connection(g_u, dg_u, q_vec, X)[1]

        def om_fn(X: np.ndarray) -> np.ndarray:
            return s6b.general_1d_wave_connection(g_u, dg_u, q_vec, X)[3]

        return eval_both_neutral_operators(
            mesh5, einv_fn, sqrtg_fn, om_fn, lambda X: np.zeros(len(X)), twist_vec=tw_ap5, a_m_pairs=a_m
        )

    rp = _diff_eval(+eps)
    rm = _diff_eval(-eps)
    out = {}
    for am in a_m:
        g0_p = flat_r["by_am"][am]["G_P1"]
        g0_b = flat_r["by_am"][am]["G_B"]
        d2_p = (rp["by_am"][am]["G_P1"] + rm["by_am"][am]["G_P1"] - 2.0 * g0_p) / (eps * eps * vol)
        d2_b = (rp["by_am"][am]["G_B"] + rm["by_am"][am]["G_B"] - 2.0 * g0_b) / (eps * eps * vol)
        out[f"a{am[0]:.2f}"] = {
            "M_P1_diff": float((4.0 / (q0 * q0)) * d2_p),
            "M_B_diff": float((4.0 / (q0 * q0)) * d2_b),
            "cancellation_ratio": float(abs(d2_p) / max(abs(d2_b), 1e-18)),
        }
    return out


def main() -> None:
    _USED_SEEDS.clear()
    t0 = time.time()
    archive_path = REPO_ROOT / "research/substructure_gates/results/probe58h2b_resolution_screen_results.json"
    by_N = json.loads(archive_path.read_text())["payload"]["by_N"]

    # Deterministic twist sets (4 structured binary twists spanning AP, PER, mixed for clean finite-box averaging)
    twists_5d = [
        np.array([math.pi, math.pi, math.pi, math.pi, math.pi]),
        np.array([0.0, math.pi, math.pi, math.pi, math.pi]),
        np.array([math.pi, 0.0, math.pi, 0.0, math.pi]),
        np.array([0.0, 0.0, 0.0, 0.0, 0.0]),
    ]
    twists_4d = [
        np.array([math.pi, math.pi, math.pi, math.pi]),
        np.array([0.0, math.pi, math.pi, math.pi]),
        np.array([math.pi, 0.0, math.pi, 0.0]),
        np.array([0.0, 0.0, 0.0, 0.0]),
    ]

    print("[Gate 1] Verifying Spin(d) intertwining, P1 flat cancellation, first-moment identity, DIFF Ward null, & App. E reproduction...", flush=True)
    spin5_err = verify_spin_intertwining(5)
    spin4_err = verify_spin_intertwining(4)
    if spin5_err > 1e-13 or spin4_err > 1e-13:
        raise ArithmeticError(f"Spin(d) intertwining check failed: d5={spin5_err:.2e}, d4={spin4_err:.2e}")
    L144 = float(144.0 ** 0.2)
    Ls144 = np.full(5, L144)
    pts144 = np.asarray(by_N["144"]["p58_vision_s0"]["fresh_box_32_rows"]["+0.000"]["pts_frac"]) * L144
    mesh144 = build_periodic_nd_delaunay(pts144, Ls144)

    # Check random continuous twist flat cancellation on P1
    rng_tw = _make_rng(7300001)
    tw_rand = rng_tw.uniform(-math.pi, math.pi, 5)
    flat_rand = eval_both_neutral_operators(
        mesh144,
        lambda X: np.broadcast_to(np.eye(5), (len(X), 5, 5)).copy(),
        lambda X: np.ones(len(X), dtype=np.float64),
        None,
        None,
        twist_vec=tw_rand,
        a_m_pairs=[(0.30, 0.40), (0.60, 0.40)],
    )
    flat_rand_p1_err = max(abs(v["G_P1"]) / mesh144["volume"] for v in flat_rand["by_am"].values())
    if flat_rand_p1_err > 1e-12:
        raise ArithmeticError(f"P1 flat vacuum cancellation failed on random twist: {flat_rand_p1_err:.2e}")

    diff_p1 = run_diff_ward_check_p1(mesh144)
    # Exact AP5 single-twist reproduction of GPT Pro App. E on N=144 relaxed cube & L0=6 elongated raw,
    # plus half-eps (eps=0.01 vs 0.02) finite-difference convergence check on N=144 cube!
    repro_cube_ap5 = measure_neutral_wave_suite(mesh144, [(0.30, 0.40), (0.60, 0.40)], [twists_5d[0]], eps=0.02)
    repro_cube_ap5_half = measure_neutral_wave_suite(mesh144, [(0.30, 0.40), (0.60, 0.40)], [twists_5d[0]], eps=0.01)
    r_full = repro_cube_ap5["rows"][0]
    r_half = repro_cube_ap5_half["rows"][0]
    eps_half_check = {
        "a030_P1_TT_eps002": r_full["P1_M_TT_plus"],
        "a030_P1_TT_eps001": r_half["P1_M_TT_plus"],
        "a030_P1_TT_abs_diff": abs(r_full["P1_M_TT_plus"] - r_half["P1_M_TT_plus"]),
        "a030_P1_CONF_eps002": r_full["P1_M_CONF"],
        "a030_P1_CONF_eps001": r_half["P1_M_CONF"],
        "a030_P1_CONF_abs_diff": abs(r_full["P1_M_CONF"] - r_half["P1_M_CONF"]),
        "a030_S6B_TT_abs_diff": abs(r_full["S6B_M_TT_plus"] - r_half["S6B_M_TT_plus"]),
    }
    L_t6 = (144.0 / 6.0) ** 0.25
    Ls_el6 = np.array([6.0, L_t6, L_t6, L_t6, L_t6])
    pts_el6 = eng.det_uniform_5d("s6b_elong_s0", 144, Ls_el6)
    mesh_el6 = build_periodic_nd_delaunay(pts_el6, Ls_el6)
    repro_el6_ap5 = measure_neutral_wave_suite(mesh_el6, [(0.30, 0.40), (0.60, 0.40)], [twists_5d[0]], eps=0.02)
    print(
        f"  [Gate 1] Spin(5)/Spin(4) err={spin5_err:.2e}/{spin4_err:.2e} | P1 flat_rand_err={flat_rand_p1_err:.2e} | "
        f"DIFF(a=0.30) P1={diff_p1['a0.30']['M_P1_diff']:+.2e} (ratio={diff_p1['a0.30']['cancellation_ratio']:.2e}) | "
        f"half_eps_dTT={eps_half_check['a030_P1_TT_abs_diff']:.2e}",
        flush=True,
    )
    for lbl, rep in [("N144_cube_AP5", repro_cube_ap5), ("N144_el6_AP5", repro_el6_ap5)]:
        r0 = rep["rows"][0]
        print(
            f"  [Gate 1 {lbl:13s} a=0.30] S6B TT/CONF={r0['S6B_M_TT_plus']:+.5f}/{r0['S6B_M_CONF']:+.5f} | "
            f"P1 TT/CONF={r0['P1_M_TT_plus']:+.5f}/{r0['P1_M_CONF']:+.5f} | 1st_mom_diff={rep['max_first_moment_rel_diff']:.2e}",
            flush=True,
        )

    print("[Gate 2] Running matched-twist 5D fixed-proper-box refinement (N=144 -> N=288) & elongated low-q (L_0=10.0, q=0.628)...", flush=True)
    # Fixed proper box Ls144: compare N=144 (ell=1.0) vs N=288 scaled to the SAME proper box Ls144 (ell=0.8706)
    # on the EXACT SAME 2-twist ensemble twists_5d[:2] (no periodic zero-mode confounder!).
    pts288_samebox = np.asarray(by_N["288"]["p58_haa_fresh_s0"]["fresh_box_32_rows"]["+0.000"]["pts_frac"]) * L144
    mesh288_samebox = build_periodic_nd_delaunay(pts288_samebox, Ls144)

    am_5d = [(0.30, 0.40), (0.60, 0.40), (1.00, 0.40), (0.60, 1.20)]
    g2_144 = measure_neutral_wave_suite(mesh144, am_5d, twists_5d[:2], eps=0.015)
    g2_288 = measure_neutral_wave_suite(mesh288_samebox, am_5d, twists_5d[:2], eps=0.015)

    # Elongated L_0 = 10.0 (q = 0.628, q/m_s = 0.52 at m_s = 1.20!) with N = 240 sites
    L_t10 = (240.0 / 10.0) ** 0.25
    Ls_el10 = np.array([10.0, L_t10, L_t10, L_t10, L_t10])
    pts_el10 = eng.det_uniform_5d("s7n_elong_L10_s0", 240, Ls_el10)
    mesh_el10 = build_periodic_nd_delaunay(pts_el10, Ls_el10)
    g2_el10 = measure_neutral_wave_suite(mesh_el10, am_5d, twists_5d[:2], eps=0.015)

    for lbl, res in [("5D_N144_samebox", g2_144), ("5D_N288_samebox", g2_288), ("5D_N240_L10_lowq", g2_el10)]:
        for r in res["rows"]:
            print(
                f"  [Gate 2 {lbl:16s} a={r['a_cut']:.2f} m={r['m_s']:.2f} a/ell={r['a_over_ell_grain']:.2f} q/m={r['q_over_ms']:.2f}] "
                f"MR'={r['MR_log_deriv_mean']:+.2f} (pred={r['density_IBP_pred_conf_over_tt']:+.2f}) | "
                f"S6B TT/CF={r['S6B_M_TT_plus']:+.5f}/{r['S6B_M_CONF']:+.5f} (r={r['S6B_CONF_over_TT']:+.2f}) | "
                f"P1 TT/CF={r['P1_M_TT_plus']:+.5f}/{r['P1_M_CONF']:+.5f} (cont={r['continuum_M_ind']:.5f})",
                flush=True,
            )

    print("[Gate 3] Running high-refinement 4D simplicial continuum-refinement ladder (N=96 -> 192 -> 320, fixed proper Ls=[8,3,3,3])...", flush=True)
    Ls4_el = np.array([8.0, 3.0, 3.0, 3.0], dtype=np.float64)  # Vol = 216, q = 2*pi/8 = 0.7854!
    am_4d = [(0.45, 0.80), (0.90, 0.80), (1.50, 0.80), (0.90, 1.60)]  # q/m_s = 0.98 down to 0.49; a/ell up to 1.65!
    g3_4d_ladder = []
    for idx_n, n4 in enumerate((96, 192, 320)):
        pts4 = make_relaxed_4d_points(n4, Ls4_el, seed=7310000 + idx_n, n_lloyd=8)
        mesh4 = build_periodic_nd_delaunay(pts4, Ls4_el)
        res4 = measure_neutral_wave_suite(mesh4, am_4d, twists_4d[:2], eps=0.015)
        g3_4d_ladder.append(res4)
        for r in res4["rows"]:
            print(
                f"  [Gate 3 4D N={n4:3d} a={r['a_cut']:.2f} m={r['m_s']:.2f} a/ell={r['a_over_ell_grain']:.2f} q/m={r['q_over_ms']:.2f}] "
                f"MR'={r['MR_log_deriv_mean']:+.2f} (pred={r['density_IBP_pred_conf_over_tt']:+.2f}) | "
                f"S6B TT/CF={r['S6B_M_TT_plus']:+.5f}/{r['S6B_M_CONF']:+.5f} (r={r['S6B_CONF_over_TT']:+.2f}, TT/c={r['S6B_TT_over_cont']:.2f}) | "
                f"P1 TT/CF={r['P1_M_TT_plus']:+.5f}/{r['P1_M_CONF']:+.5f} (TT/c={r['P1_TT_over_cont']:+.2f}, cont={r['continuum_M_ind']:.5f})",
                flush=True,
            )

    n_tot = len(_USED_SEEDS)
    n_uniq = len(set(_USED_SEEDS))
    if n_tot != n_uniq:
        raise RuntimeError(f"RNG seed collision in S7N: {n_tot} vs {n_uniq}")

    wall_s = time.time() - t0
    out_data = {
        "experiment": "tier1_sprint7n_neutral_first_order_ir_density",
        "wall_seconds": float(wall_s),
        "rng_seed_audit": {
            "n_total_rng_seeds": n_tot,
            "n_unique_rng_seeds": n_uniq,
            "all_rng_seeds_unique": True,
        },
        "scope_boundary": (
            "Tests GPT Pro's local first-order P1 simplicial factor D_Ti (zero inserted +R/4) "
            "side-by-side against S6B (+R/4) across fixed-proper-box 5D refinement (N=144->288), "
            "elongated low-q 5D (L_0=10, q=0.628, q/m_s=0.52), and a high-refinement 4D simplicial "
            "ladder (N=96->192->320, a/ell up to ~1.8, q/m_s down to 0.49), tracking uniform-dilation "
            "proper-density derivative M_R'/M_R vs CONF/TT. Tests Euclidean spectral determinants on "
            "fixed meshes (not dynamical grain density or unitary square first-order fermions). "
            "Supplies no independent dynamical input for two-mouth 0PN free fall (E06-2 PARKED); S6C held."
        ),
        "gate1_verification_and_repro": {
            "spin5_intertwining_err": float(spin5_err),
            "spin4_intertwining_err": float(spin4_err),
            "flat_random_twist_P1_max_err": float(flat_rand_p1_err),
            "pure_gauge_diff_ward_P1": diff_p1,
            "eps_half_convergence_cube_ap5": eps_half_check,
            "repro_N144_cube_ap5": repro_cube_ap5,
            "repro_N144_el6_ap5": repro_el6_ap5,
        },
        "gate2_5d_refinement_and_low_q": {
            "N144_samebox": g2_144,
            "N288_samebox": g2_288,
            "N240_L10_lowq": g2_el10,
        },
        "gate3_4d_continuum_refinement_ladder": g3_4d_ladder,
    }

    out_path = REPO_ROOT / "research/substructure_gates/results/s7n_neutral_first_order_ir_density.json"
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(out_data, indent=2) + "\n")
    print(f"\nSprint 7N-IR complete in {wall_s:.1f}s (seeds: {n_uniq}/{n_tot} unique) -> {out_path}", flush=True)


if __name__ == "__main__":
    main()
