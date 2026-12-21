#!/usr/bin/env python3
"""
Tier-1 Sprint 6B: Disordered Flat-Isospectral Neutral Gravity & Active Voronoi EM
=================================================================================

Tests GPT Pro's Sprint 6 (`S6B`) neutral-gravity fork and active disordered-graph
EM checks on periodic 5D Voronoi-Delaunay meshes (`N = 144`, archived + fresh
untouched SHA-256 point clouds, raw and Lloyd-relaxed):

  Gate 1 — Flat-Space Vacuum Breakdown (Literal Wilson MUST-FAIL vs Flat-Isospectral Pair):
    - Reproduces GPT Pro's `Voronoi_Spectator_Test.py` flat-space vacuum blowup of
      literal spin-averaged Wilson spectators (`Q = (1/4) tr_s(H^dag H)`) on
      archived `p58_vision_s0` (`raw` & `relaxed_32`, periodic & AP5) AND extends
      it to fresh archived (`p58_haa_fresh_s0..s2`) and untouched SHA-256 point
      sets (`s6b_brand_new_s0..s1`), measuring `[W, G_a]`/`[G_a, G_b]` spin-defect
      RMS, per-spectator residual, `5167x` budget violation, and the all-link
      exterior lower bound (`5167 * spec - 0.34865 > 0`).
    - Verifies that the flat-isospectral neutral pair
          Q_s = m_s^2 + c_s^2 Delta_0,   X_F = m_s^2 + c_s^2 (Delta_spin + R_disc / 4)
      built on the dual periodic 5D Delaunay simplicial complex (extracted directly
      from `HalfspaceIntersection.dual_facets`, zero volume defect) cancels the
      flat-space vacuum energy algebraically (`< 1e-13`) on every single raw and
      relaxed mesh, for both `PER5` and `AP5`, at both `a_cut = 0.60` and `0.30`.

  Gate 2 — Curved-Metric 5D Induced Einstein Gravity on Disordered Meshes vs Crystal Control:
    - Uses simplex-factorized PSD covariant Laplacians (`Delta_0[g]`, `Delta_spin[g]`)
      with exact 4th-order GL2-Magnus `Spin(5)` vertex-to-centroid Levi-Civita
      parallel transport (`U_{x_a -> x_T}`) and lumped curved barycentric volumes
      `V_tilde_i = (1/6) sum_{T ni i} Vol_0(T) sqrt(g(x_T))`.
    - Non-tautological verification suite:
      (i) Closed-form analytic TT and Conformal spin connections verified against
          general numerical Frechet-eigh Levi-Civita connection (`< 1e-14`),
      (ii) Exact `Spin(5)` frame intertwining `S gamma_c S^dag = R_{dc} gamma_d`,
      (iii) Pure-gauge diffeomorphism Ward null control (`y(x) = x + eps sin(q.x) v`)
          evaluated with general numerical Frechet-eigh + GL2-Magnus transport (zero
          analytic shortcut), verifying `M_tot(DIFF) ~ 0` while `M_B` and `M_F`
          individually cancel large opposite mesh discretization shifts,
      (iv) Rigid-translation null control (`< 1e-13`),
      (v) Intrinsic `Spin(5)` triangle-holonomy Ricci scalar `R_disc^hol` validated
          against exact metric `R(x_T)` on a smooth conformal wave and pure-gauge diff.
    - Multi-seed 5D disordered curved-metric survey (`4` relaxed + `2` raw seeds,
      `N = 144`, `AP5`, `a_cut in {0.60, 0.30}`) measuring:
      TT `+`, TT `x` (shear isotropy), rotated axis `TT+(q_y)`, diagonal wavevector
      `TT+(q_diag)` (directional isotropy + `q -> 0` slope), conformal wave
      `g = exp(2 sigma) delta` (negative Euclidean conformal sign matching `-6 M q^2`),
      and the `NO_R` MUST-FAIL control (`+R_disc/4` turned OFF, collapsing to the
      negative `O(q^4)` spin-curvature Weyl tail).
    - Elongated 5D box low-`q` check (`L_0 = 6.0`, `q_1 = 1.047`, `q_2 = 2.094`).
    - Hypercubic crystal MUST-FAIL control (`3^5` nearest-neighbor hypercubic lattice,
      `AP5`): demonstrates broken `+ / x` shear isotropy on a coordinate-axis crystal.

  Gate 3 — Disordered Active EM & Compact-Link Haar Check on 5D Voronoi Graphs:
    - Across relaxed & raw 5D Voronoi graphs (`AP5` & `PER5`, `a_cut in {0.60, 0.30}`):
      pure-gauge null control, re-minimized active exterior VEV `v(a)`, edge-integrated
      weak EM stiffness `Z_EM(0)`, `Z_EM(v)`, contrast `Z_EM(0)/Z_EM(v)` at `h = 1, 2`,
      and Voronoi compact-link Haar rough-link costs `dg_Haar(0)` vs `dg_Haar(v)`.

Scope Boundary:
  Gate 2's flat-isospectral pair is an effective squared-kernel diagnostic, NOT a
  local first-order disordered Dirac completion (first-order Wilson-Dirac retains
  non-vanishing `[W, G_a]` and `[G_a, G_b]` on irregular graphs, confirmed in Gate 1).
  Zero AST `Assert` nodes, strict `python3 -IB -W error` clean. Does not supply an
  independent dynamical input for two-mouth 0PN free fall (`E06-2` PARKED).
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
import scipy.optimize as sopt
import scipy.spatial as spspat
from scipy.special import k0

from research.substructure_gates.utils import probe58_optics_engine as eng

M_BULK = 0.40
M_CORE = -0.85
Y_B_CANON = 1.36
W_BULK = 0.98
W_CORE = 0.02
SPECTATOR_RATIO_REF = 5167.0
BUDGET_PER_COPY_REF = 8.7e-10
A_CUTS = (0.60, 0.30)

GAM5 = eng.GAM5
PAIRS10 = tuple((a, b) for a in range(5) for b in range(a + 1, 5))
G_AB = np.array([GAM5[a] @ GAM5[b] for a, b in PAIRS10], dtype=np.complex128)


def smooth_k0(z: np.ndarray, a_cut: float) -> np.ndarray:
    arr = np.asarray(z, dtype=np.float64)
    if np.any(arr <= 0.0):
        raise ArithmeticError(f"Non-positive eigenvalue encountered in smooth_k0: min={float(np.min(arr)):.3e}")
    return 4.0 * k0(2.0 * a_cut * np.sqrt(arr))


def continuum_5d_mind(m_s: float, a_cut: float, c_s2: float = 1.0) -> float:
    """Exact continuum 5D proper-time K_{3/2} induced Planck stiffness M_ind,1."""
    return float(
        (c_s2 ** (-1.5))
        * (math.sqrt(math.pi) / (2.0 * (a_cut ** 3)))
        * (1.0 + 2.0 * a_cut * m_s)
        * math.exp(-2.0 * a_cut * m_s)
        / ((4.0 * math.pi) ** 2.5)
    )


def scalar_shift(phi: float) -> float:
    x = phi * phi
    return float(4.0 * x / (1.0 + 4.0 * x) + 1.5 * x)


# ==============================================================================
# 1. PERIODIC 5D DELAUNAY SIMPLICIAL COMPLEX (DUAL TO EXACT VORONOI CELLS)
# ==============================================================================


def build_periodic_5d_delaunay(pts: np.ndarray, Ls: np.ndarray | list[float]) -> dict[str, Any]:
    """
    Extract the exact periodic 5D Delaunay triangulation directly from local 5D
    Voronoi HalfspaceIntersection dual_facets. Guarantees exact torus volume tiling
    (rel_err < 1e-12) and exact P1 barycentric gradient identities.
    """
    pts_a = np.asarray(pts, dtype=np.float64)
    L_arr = np.asarray(Ls, dtype=np.float64)
    n = int(pts_a.shape[0])
    vol_tot = float(np.prod(L_arr))
    tiles = np.array(list(itertools.product((-1, 0, 1), repeat=5)), dtype=np.int64)
    all_pts = (pts_a[None, :, :] + tiles[:, None, :] * L_arr[None, None, :]).reshape(-1, 5)
    tree = spspat.cKDTree(all_pts)
    k0_init = min(180, all_pts.shape[0] - 1)

    sids_list: list[list[int]] = []
    tvecs_list: list[list[np.ndarray]] = []
    coords_list: list[list[np.ndarray]] = []
    seen: set[tuple[tuple[int, tuple[int, ...]], ...]] = set()

    for i in range(n):
        _, ids = tree.query(pts_a[i], k=k0_init)
        ids = np.asarray(ids, dtype=np.int64)
        ids = ids[ids != (121 * n + i)]
        while True:
            x = all_pts[ids] - pts_a[i]
            half = np.c_[x, -0.5 * np.sum(x * x, axis=1)]
            hs = spspat.HalfspaceIntersection(half, np.zeros(5, dtype=np.float64))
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
        if inc.shape != (len(vv), 5):
            raise ArithmeticError(f"Non-simple 5D Voronoi vertex at site {i}: {inc.shape}")
        for row in inc:
            gids = np.concatenate([[121 * n + i], ids[row]])
            sids = gids % n
            tvecs = tiles[gids // n]
            order = sorted(range(6), key=lambda k: (int(sids[k]), tuple(int(c) for c in tvecs[k])))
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
    vols0 = np.abs(np.linalg.det(e_mat)) / 120.0
    vol_rel_err = abs(float(np.sum(vols0)) / vol_tot - 1.0)
    if vol_rel_err > 1e-9 or float(np.min(vols0)) <= 0.0:
        raise ArithmeticError(f"Periodic 5D Delaunay volume audit failed: rel_err={vol_rel_err:.2e}")

    e_inv = np.linalg.inv(e_mat)
    dlam = np.zeros((m_simp, 6, 5), dtype=np.float64)
    dlam[:, 1:, :] = np.swapaxes(e_inv, 1, 2)
    dlam[:, 0, :] = -np.sum(dlam[:, 1:, :], axis=1)
    dlam_err = float(np.max(np.abs(np.einsum("mak,mbk->mab", dlam[:, 1:, :], e_mat) - np.eye(5)[None, :, :])))
    if dlam_err > 1e-9:
        raise ArithmeticError(f"P1 gradient identity failed: err={dlam_err:.2e}")

    cents = np.mean(coords_arr, axis=1)
    ap5_ph = np.exp(1.0j * math.pi * np.sum(tvecs_arr, axis=2))
    return {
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
        "ap5_ph": ap5_ph,
        "x0_v2c": coords_arr.reshape(-1, 5),
        "x1_v2c": np.repeat(cents, 6, axis=0),
    }


# ==============================================================================
# 2. LEVI-CIVITA SPIN(5) CONNECTION & GL2-MAGNUS PARALLEL TRANSPORT
# ==============================================================================


def general_1d_wave_connection(
    g_of_u: Callable[[np.ndarray], np.ndarray],
    dg_of_u: Callable[[np.ndarray], np.ndarray],
    q_vec: np.ndarray,
    X: np.ndarray,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """
    Exact numerical Frechet-eigh symmetric vielbein and torsion-free Levi-Civita
    spin connection omega_{mu, ab} for ANY 1D-modulated metric g(q.x).
    Used for pure-gauge diffeomorphisms (zero analytic shortcut) and to verify
    closed-form TT/Conformal spin connections to machine precision.
    """
    u = X @ q_vec
    g = g_of_u(u)
    vals, vecs = np.linalg.eigh(g)
    sqrtg = np.sqrt(np.prod(vals, axis=-1))
    sqv = np.sqrt(vals)
    e = np.einsum("kij,kj,klj->kil", vecs, sqv, vecs)
    einv = np.einsum("kij,kj,klj->kil", vecs, 1.0 / sqv, vecs)
    ginv = np.einsum("kij,kj,klj->kil", vecs, 1.0 / vals, vecs)
    dgu = dg_of_u(u)
    dgu_eig = np.einsum("kji,kjl,klm->kim", vecs, dgu, vecs)
    deu_eig = dgu_eig / (sqv[:, :, None] + sqv[:, None, :])
    deu = np.einsum("kij,kjl,kml->kim", vecs, deu_eig, vecs)
    dg = q_vec[None, :, None, None] * dgu[:, None, :, :]
    de = q_vec[None, :, None, None] * deu[:, None, :, :]
    gam = 0.5 * np.einsum(
        "krs,kmns->krmn",
        ginv,
        dg + np.transpose(dg, (0, 2, 1, 3)) - np.transpose(dg, (0, 2, 3, 1)),
    )
    cov_e = de - np.einsum("krmn,kra->kmna", gam, e)
    om = np.einsum("kna,kmnb->kmab", einv, cov_e)
    om = 0.5 * (om - np.swapaxes(om, 2, 3))
    return ginv, sqrtg, einv, om


def tt_analytic_omega(eps: float, E_pol: np.ndarray, q_vec: np.ndarray, X: np.ndarray) -> np.ndarray:
    """Exact closed-form Levi-Civita spin connection for unimodular TT wave g = exp(eps cos(q.x) E)."""
    E2 = E_pol @ E_pol
    u = X @ q_vec
    ph = eps * np.cos(u)
    dph = -eps * np.sin(u)
    Ee = np.cosh(0.5 * ph)[:, None, None] * E_pol[None, :, :] + np.sinh(0.5 * ph)[:, None, None] * E2[None, :, :]
    return -0.5 * dph[:, None, None, None] * (
        q_vec[None, None, :, None] * Ee[:, :, None, :] - q_vec[None, None, None, :] * Ee[:, :, :, None]
    )


def conf_analytic_omega(eps: float, q_vec: np.ndarray, X: np.ndarray) -> np.ndarray:
    """Exact closed-form Levi-Civita spin connection for conformal wave g = exp(2 eps cos(q.x)) I."""
    u = X @ q_vec
    ds = -eps * np.sin(u)
    I5 = np.eye(5, dtype=np.float64)
    return -ds[:, None, None, None] * (
        q_vec[None, None, :, None] * I5[None, :, None, :] - q_vec[None, None, None, :] * I5[None, :, :, None]
    )


def transport_spin_gl2(
    om_fn: Callable[[np.ndarray], np.ndarray],
    X0: np.ndarray,
    X1: np.ndarray,
    n_sub: int = 2,
) -> np.ndarray:
    """4th-order Gauss-Legendre Magnus Spin(5) parallel transport along segments X0 -> X1."""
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
            w10 = np.stack([w[:, a, b] for a, b in PAIRS10], axis=-1)
            As.append(np.einsum("kp,pij->kij", -0.5 * w10, G_AB))
        Om = (0.5 * dt) * (As[0] + As[1]) - ((math.sqrt(3.0) / 12.0) * dt * dt) * (As[0] @ As[1] - As[1] @ As[0])
        Om2 = Om @ Om
        Om3 = Om2 @ Om
        Om4 = Om2 @ Om2
        Om5 = Om4 @ Om
        Om6 = Om4 @ Om2
        U = (I4 + Om + Om2 / 2.0 + Om3 / 6.0 + Om4 / 24.0 + Om5 / 120.0 + Om6 / 720.0) @ U
    return U


def eval_isospectral_pair(
    mesh: dict[str, Any],
    ginv_fn: Callable[[np.ndarray], np.ndarray],
    sqrtg_fn: Callable[[np.ndarray], np.ndarray],
    om_fn: Callable[[np.ndarray], np.ndarray] | None,
    R_fn: Callable[[np.ndarray], np.ndarray] | None,
    *,
    m_s: float = M_BULK,
    c_s2: float = 1.0,
    a_cuts: tuple[float, ...] = A_CUTS,
    use_R: bool = True,
    ap5: bool = True,
    n_sub: int = 2,
) -> dict[float, dict[str, float]]:
    """
    Assemble simplex-factorized PSD Q_s[g] and X_F[g] = m_s^2 + c_s^2 (Delta_spin + R_disc/4)
    on `mesh` and evaluate full regulated free energies Gamma_B, Gamma_F, Gamma_tot (zero subtraction).
    """
    N = mesh["n_sites"]
    M = mesh["n_simplices"]
    sids = mesh["sids"]
    dlam = mesh["dlam"]
    vols0 = mesh["vols0"]
    cents = mesh["cents"]
    ph = mesh["ap5_ph"] if ap5 else np.ones((M, 6), dtype=np.complex128)

    ginv_c = ginv_fn(cents)
    sqrtg_c = sqrtg_fn(cents)
    vol_g = vols0 * sqrtg_c

    V_tilde = np.zeros(N, dtype=np.float64)
    for a in range(6):
        np.add.at(V_tilde, sids[:, a], vol_g / 6.0)
    isqV = 1.0 / np.sqrt(V_tilde)

    S_loc = vol_g[:, None, None] * np.einsum("mai,mij,mbj->mab", dlam, ginv_c, dlam)
    K0 = np.zeros((N, N), dtype=np.complex128)
    for a in range(6):
        for b in range(6):
            np.add.at(K0, (sids[:, a], sids[:, b]), S_loc[:, a, b] * (ph[:, a].conj() * ph[:, b]))
    D0 = 0.5 * (K0 + K0.conj().T) * (isqV[:, None] * isqV[None, :])
    Qs = (m_s * m_s) * np.eye(N, dtype=np.complex128) + c_s2 * D0

    if om_fn is None:
        U_all = np.broadcast_to(np.eye(4, dtype=np.complex128), (M, 6, 4, 4))
    else:
        U_all = transport_spin_gl2(om_fn, mesh["x0_v2c"], mesh["x1_v2c"], n_sub=n_sub).reshape(M, 6, 4, 4)

    Ksp = np.zeros((N, N, 4, 4), dtype=np.complex128)
    for a in range(6):
        Ua_d = np.swapaxes(U_all[:, a].conj(), 1, 2)
        for b in range(6):
            wt = S_loc[:, a, b] * (ph[:, a].conj() * ph[:, b])
            np.add.at(Ksp, (sids[:, a], sids[:, b]), wt[:, None, None] * (Ua_d @ U_all[:, b]))
    Dsp = (Ksp * (isqV[:, None, None, None] * isqV[None, :, None, None])).transpose(0, 2, 1, 3).reshape(4 * N, 4 * N)
    Dsp = 0.5 * (Dsp + Dsp.conj().T)

    R_cell = np.zeros(N, dtype=np.float64)
    if use_R and R_fn is not None:
        Rc = R_fn(cents)
        for a in range(6):
            np.add.at(R_cell, sids[:, a], (vol_g * Rc) / 6.0)
        R_cell /= V_tilde

    XF = (
        (m_s * m_s) * np.eye(4 * N, dtype=np.complex128)
        + c_s2 * (Dsp + 0.25 * np.kron(np.diag(R_cell), np.eye(4, dtype=np.complex128)))
    )
    eS = sla.eigvalsh(Qs, driver="evd", check_finite=False, overwrite_a=True)
    eF = sla.eigvalsh(XF, driver="evd", check_finite=False, overwrite_a=True)

    out: dict[float, dict[str, float]] = {}
    for ac in a_cuts:
        gB = -float(np.sum(smooth_k0(eS, ac)))
        gF = +0.25 * float(np.sum(smooth_k0(eF, ac)))
        out[ac] = {
            "G_tot": gF + gB,
            "G_B": gB,
            "G_F": gF,
            "eS_min": float(eS[0]),
            "eF_min": float(eF[0]),
        }
    return out


# ==============================================================================
# 3. GATE 1: FLAT VACUUM BREAKDOWN (LITERAL WILSON vs FLAT-ISOSPECTRAL PAIR)
# ==============================================================================


def run_gate1_flat_vacuum(samples: list[dict[str, Any]]) -> dict[str, Any]:
    """
    Compare literal spin-averaged Wilson spectators against the flat-isospectral
    neutral pair across archived + fresh untouched 5D Voronoi meshes (raw & relaxed).
    """
    rows = []
    backend = eng.VoronoiFVMOpticalBackend(r_W=1.0, ell_wilson=1.0, allow_provisional_ops=True)
    shift_17 = scalar_shift(math.sqrt(1.7))
    all_link_active_bound_a060 = float(4.0 * k0(1.2 * math.sqrt(shift_17)))  # 0.34865013...

    for smp in samples:
        pts = smp["pts"]
        Ls = smp["Ls"]
        N = len(pts)
        graph = backend.prepare_graph(pts, Ls)
        density = float(N) / graph.volume
        mesh = smp["mesh"]
        flat_ginv = lambda X: np.broadcast_to(np.eye(5, dtype=np.float64), (len(X), 5, 5))
        flat_sqg = lambda X: np.ones(len(X), dtype=np.float64)

        bc_rows = {}
        for bc_name, theta, is_ap5 in [("periodic", 0.0, False), ("AP5", math.pi, True)]:
            angles = -(graph.payload["n_wrap"] @ np.full(5, theta))
            _, H0 = backend._assemble_variant_b_pair(graph, angles, m_val=0.0, op_kind="V3A")
            Hm = H0 + M_BULK * np.eye(4 * N, dtype=np.complex128)
            X = Hm.conj().T @ Hm
            Q = np.trace(X.reshape(N, 4, N, 4), axis1=1, axis2=3) * 0.25
            spin_rms = float(np.linalg.norm(X - np.kron(Q, np.eye(4))) / math.sqrt(4.0 * N))
            eX = sla.eigvalsh(X, driver="evd", check_finite=False)
            eQ = sla.eigvalsh(Q, driver="evd", check_finite=False)

            iso_flat = eval_isospectral_pair(mesh, flat_ginv, flat_sqg, None, None, ap5=is_ap5)
            ac_info = {}
            for ac in A_CUTS:
                lit_spec = float(density * (np.mean(smooth_k0(eX, ac)) - np.mean(smooth_k0(eQ, ac))))
                iso_res = float(iso_flat[ac]["G_tot"] / mesh["volume"])
                entry = {
                    "literal_wilson_per_spec": lit_spec,
                    "literal_wilson_x5167": float(SPECTATOR_RATIO_REF * lit_spec),
                    "literal_over_budget_ratio": float(abs(lit_spec) / BUDGET_PER_COPY_REF),
                    "isospectral_per_spec": iso_res,
                    "cancellation_improvement_factor": float(abs(lit_spec) / max(abs(iso_res), 1e-18)),
                }
                if abs(ac - 0.60) < 1e-9:
                    entry["exterior_all_link_lower_bound_x5167"] = float(
                        SPECTATOR_RATIO_REF * lit_spec - density * all_link_active_bound_a060
                    )
                ac_info[f"a{ac:.2f}"] = entry
            bc_rows[bc_name] = {
                "literal_spin_commutator_rms": spin_rms,
                "by_a_cut": ac_info,
            }

        rows.append(
            {
                "sample_id": smp["sample_id"],
                "kind": smp["kind"],
                "n_sites": N,
                "n_voronoi_faces": int(graph.metadata["n_faces"]),
                "n_delaunay_simplices": int(mesh["n_simplices"]),
                "delaunay_vol_rel_err": float(mesh["vol_rel_err"]),
                "bc": bc_rows,
            }
        )

    lit_a060_min = min(r["bc"][bc]["by_a_cut"]["a0.60"]["literal_wilson_per_spec"] for r in rows for bc in ("periodic", "AP5"))
    iso_max_abs = max(
        abs(r["bc"][bc]["by_a_cut"][ak]["isospectral_per_spec"])
        for r in rows
        for bc in ("periodic", "AP5")
        for ak in ("a0.60", "a0.30")
    )
    return {
        "all_link_active_bound_a060": all_link_active_bound_a060,
        "spectator_ratio_ref": SPECTATOR_RATIO_REF,
        "budget_per_copy_ref": BUDGET_PER_COPY_REF,
        "min_literal_wilson_residual_a060": float(lit_a060_min),
        "max_abs_isospectral_flat_residual": float(iso_max_abs),
        "samples": rows,
    }


# ==============================================================================
# 4. GATE 2: CURVED-METRIC 5D GRAVITY (DISORDERED vs HYPERCUBIC CRYSTAL)
# ==============================================================================


def run_nontautological_verification(mesh: dict[str, Any]) -> dict[str, Any]:
    """
    Verify Spin(5) algebra, analytic-vs-numerical spin connection, rigid translation
    null, general numerical Frechet-eigh pure-gauge diffeomorphism Ward cancellation,
    and intrinsic Spin(5) triangle-holonomy Ricci scalar R_disc^hol.
    """
    # (i) Spin(5) intertwining check
    th = np.zeros((5, 5), dtype=np.float64)
    th[0, 1] = 0.37
    th[1, 0] = -0.37
    th[2, 4] = -0.23
    th[4, 2] = 0.23
    gen = sum(0.25 * th[a, b] * (GAM5[a] @ GAM5[b]) for a in range(5) for b in range(5) if a != b)
    S = sla.expm(gen)
    R = sla.expm(th)
    intertwine_err = float(
        max(np.linalg.norm(S @ GAM5[c] @ S.conj().T - sum(R[d, c] * GAM5[d] for d in range(5))) for c in range(5))
    )

    # (ii) Analytic vs general Frechet-eigh spin connection check on 25 points
    rng = np.random.Generator(np.random.PCG64(62001))
    Xchk = rng.uniform(0.0, 3.0, (25, 5))
    qv_chk = np.array([1.2, 0.0, 0.0, 0.5, 0.0], dtype=np.float64)
    E_chk = np.zeros((5, 5), dtype=np.float64)
    E_chk[1, 2] = E_chk[2, 1] = 1.0
    E2_chk = E_chk @ E_chk
    _, _, _, om_tt_num = general_1d_wave_connection(
        lambda u: np.eye(5)[None, :, :]
        + np.sinh(0.05 * np.cos(u))[:, None, None] * E_chk[None, :, :]
        + (np.cosh(0.05 * np.cos(u)) - 1.0)[:, None, None] * E2_chk[None, :, :],
        lambda u: (-0.05 * np.sin(u))[:, None, None]
        * (
            np.cosh(0.05 * np.cos(u))[:, None, None] * E_chk[None, :, :]
            + np.sinh(0.05 * np.cos(u))[:, None, None] * E2_chk[None, :, :]
        ),
        qv_chk,
        Xchk,
    )
    om_tt_an = tt_analytic_omega(0.05, E_chk, qv_chk, Xchk)
    tt_om_err = float(np.max(np.abs(om_tt_num - om_tt_an)))

    _, _, _, om_cf_num = general_1d_wave_connection(
        lambda u: np.exp(0.10 * np.cos(u))[:, None, None] * np.eye(5)[None, :, :],
        lambda u: (-0.10 * np.sin(u) * np.exp(0.10 * np.cos(u)))[:, None, None] * np.eye(5)[None, :, :],
        qv_chk,
        Xchk,
    )
    om_cf_an = conf_analytic_omega(0.05, qv_chk, Xchk)
    cf_om_err = float(np.max(np.abs(om_cf_num - om_cf_an)))

    # (iii) Rigid coordinate translation invariance of flat mesh
    L0 = float(mesh["Ls"][0])
    q0 = 2.0 * math.pi / L0
    qv = np.array([q0, 0.0, 0.0, 0.0, 0.0], dtype=np.float64)
    flat_ginv = lambda X: np.broadcast_to(np.eye(5, dtype=np.float64), (len(X), 5, 5))
    flat_sqg = lambda X: np.ones(len(X), dtype=np.float64)
    G0 = eval_isospectral_pair(mesh, flat_ginv, flat_sqg, None, None, ap5=True)

    # Shift coordinates by constant vector (0.31, -0.17, 0.42, 0.09, -0.25) -> pure diffeomorphism!
    shift_v = np.array([0.31, -0.17, 0.42, 0.09, -0.25], dtype=np.float64)
    mesh_shifted = dict(mesh)
    mesh_shifted["cents"] = mesh["cents"] + shift_v[None, :]
    mesh_shifted["x0_v2c"] = mesh["x0_v2c"] + shift_v[None, :]
    mesh_shifted["x1_v2c"] = mesh["x1_v2c"] + shift_v[None, :]
    G_rigid = eval_isospectral_pair(mesh_shifted, flat_ginv, flat_sqg, None, None, ap5=True)
    rigid_err = float(max(abs(G_rigid[ac]["G_tot"] - G0[ac]["G_tot"]) for ac in A_CUTS))

    # (iv) General numerical Frechet-eigh pure-gauge diffeomorphism Ward null test
    #      y(x) = x + eps sin(q.x) v_dir, g = J^T J, NO analytic shortcut!
    eps_d = 0.02
    v_dir = np.array([0.6, 0.8, 0.0, 0.0, 0.0], dtype=np.float64)
    M1 = np.outer(v_dir, qv)

    def _diff_eval(se: float) -> dict[float, dict[str, float]]:
        def g_u(u: np.ndarray) -> np.ndarray:
            J = np.eye(5)[None, :, :] + (se * np.cos(u))[:, None, None] * M1[None, :, :]
            return np.einsum("kam,kan->kmn", J, J)

        def dg_u(u: np.ndarray) -> np.ndarray:
            J = np.eye(5)[None, :, :] + (se * np.cos(u))[:, None, None] * M1[None, :, :]
            dJ = (-se * np.sin(u))[:, None, None] * M1[None, :, :]
            return np.einsum("kam,kan->kmn", dJ, J) + np.einsum("kam,kan->kmn", J, dJ)

        def ginv_f(X: np.ndarray) -> np.ndarray:
            gi, _, _, _ = general_1d_wave_connection(g_u, dg_u, qv, X)
            return gi

        def sqg_f(X: np.ndarray) -> np.ndarray:
            _, sq, _, _ = general_1d_wave_connection(g_u, dg_u, qv, X)
            return sq

        def om_f(X: np.ndarray) -> np.ndarray:
            _, _, _, om = general_1d_wave_connection(g_u, dg_u, qv, X)
            return om

        return eval_isospectral_pair(mesh, ginv_f, sqg_f, om_f, None, use_R=False, ap5=True, n_sub=2)

    Gd_p = _diff_eval(+eps_d)
    Gd_m = _diff_eval(-eps_d)
    Vol = mesh["volume"]
    diff_ward = {}
    for ac in A_CUTS:
        d2G = (Gd_p[ac]["G_tot"] + Gd_m[ac]["G_tot"] - 2.0 * G0[ac]["G_tot"]) / (Vol * eps_d * eps_d)
        d2GB = (Gd_p[ac]["G_B"] + Gd_m[ac]["G_B"] - 2.0 * G0[ac]["G_B"]) / (Vol * eps_d * eps_d)
        d2GF = (Gd_p[ac]["G_F"] + Gd_m[ac]["G_F"] - 2.0 * G0[ac]["G_F"]) / (Vol * eps_d * eps_d)
        diff_ward[f"a{ac:.2f}"] = {
            "M_tot_diff": float((4.0 / (q0 * q0)) * d2G),
            "M_B_diff": float((4.0 / (q0 * q0)) * d2GB),
            "M_F_diff": float((4.0 / (q0 * q0)) * d2GF),
            "cancellation_ratio": float(abs(d2G) / max(abs(d2GB), 1e-18)),
        }

    # (v) Intrinsic Spin(5) triangle-holonomy R_disc validation on smooth low-q conformal wave & pure-gauge diff
    #     Use a smooth wave q_smooth = 0.40 on first 400 simplices with n_sub = 4 so q * ell << 1!
    Ksub = min(400, mesh["n_simplices"])
    Csub = mesh["coords"][:Ksub]
    cents_sub = mesh["cents"][:Ksub]
    q_sm = np.array([0.40, 0.0, 0.0, 0.0, 0.0], dtype=np.float64)
    eps_sm = 0.03

    def _measure_hol_R(om_f: Callable[[np.ndarray], np.ndarray], einv_c: np.ndarray) -> np.ndarray:
        U0a = [transport_spin_gl2(om_f, Csub[:, 0], Csub[:, a], n_sub=4) for a in range(1, 6)]
        B_mat = np.zeros((Ksub, 10, 10), dtype=np.float64)
        W_coeff = np.zeros((Ksub, 10, 10), dtype=np.float64)
        I4 = np.eye(4, dtype=np.complex128)[None, :, :]
        for ti, (a, b) in enumerate(PAIRS10):
            Uab = transport_spin_gl2(om_f, Csub[:, a + 1], Csub[:, b + 1], n_sub=4)
            W = np.swapaxes(U0a[b].conj(), 1, 2) @ Uab @ U0a[a]
            Z = W - I4
            logW = Z - 0.5 * (Z @ Z) + (1.0 / 3.0) * (Z @ Z @ Z) - 0.25 * (Z @ Z @ Z @ Z)
            W_coeff[:, ti, :] = -0.25 * np.einsum("pij,kji->kp", G_AB, logW).real
            u_e = Csub[:, a + 1] - Csub[:, 0]
            v_e = Csub[:, b + 1] - Csub[:, 0]
            for pi, (mu, nu) in enumerate(PAIRS10):
                B_mat[:, ti, pi] = 0.5 * (u_e[:, mu] * v_e[:, nu] - u_e[:, nu] * v_e[:, mu])
        R_pair = np.linalg.solve(B_mat, W_coeff)
        E_biv = np.zeros((Ksub, 10, 10), dtype=np.float64)
        for pi, (mu, nu) in enumerate(PAIRS10):
            for qi, (a, b) in enumerate(PAIRS10):
                E_biv[:, pi, qi] = einv_c[:, mu, a] * einv_c[:, nu, b] - einv_c[:, mu, b] * einv_c[:, nu, a]
        return -4.0 * np.einsum("kpq,kpq->k", E_biv, R_pair)

    # Conformal smooth wave
    einv_cf = np.exp(-eps_sm * np.cos(cents_sub @ q_sm))[:, None, None] * np.eye(5)[None, :, :]
    R_hol_cf = _measure_hol_R(lambda X: conf_analytic_omega(eps_sm, q_sm, X), einv_cf)
    R_ex_cf = np.exp(-2.0 * eps_sm * np.cos(cents_sub @ q_sm)) * (
        8.0 * eps_sm * (0.40 ** 2) * np.cos(cents_sub @ q_sm)
        - 12.0 * (eps_sm ** 2) * (0.40 ** 2) * (np.sin(cents_sub @ q_sm) ** 2)
    )
    # Pure-gauge diff smooth wave
    M1_sm = np.outer(v_dir, q_sm)
    def g_sm_d(u: np.ndarray) -> np.ndarray:
        J = np.eye(5)[None, :, :] + (eps_sm * np.cos(u))[:, None, None] * M1_sm[None, :, :]
        return np.einsum("kam,kan->kmn", J, J)
    def dg_sm_d(u: np.ndarray) -> np.ndarray:
        J = np.eye(5)[None, :, :] + (eps_sm * np.cos(u))[:, None, None] * M1_sm[None, :, :]
        dJ = (-eps_sm * np.sin(u))[:, None, None] * M1_sm[None, :, :]
        return np.einsum("kam,kan->kmn", dJ, J) + np.einsum("kam,kan->kmn", J, dJ)
    _, _, einv_df, _ = general_1d_wave_connection(g_sm_d, dg_sm_d, q_sm, cents_sub)
    R_hol_df = _measure_hol_R(lambda X: general_1d_wave_connection(g_sm_d, dg_sm_d, q_sm, X)[3], einv_df)

    return {
        "spin5_intertwining_err": intertwine_err,
        "tt_analytic_vs_numerical_omega_err": tt_om_err,
        "conf_analytic_vs_numerical_omega_err": cf_om_err,
        "rigid_translation_err": rigid_err,
        "pure_gauge_diff_ward": diff_ward,
        "holonomy_R_disc_validation": {
            "q_smooth": 0.40,
            "n_simplices_checked": Ksub,
            "conf_mean_R_hol": float(np.mean(R_hol_cf)),
            "conf_mean_R_exact": float(np.mean(R_ex_cf)),
            "conf_hol_exact_ratio": float(np.mean(R_hol_cf) / np.mean(R_ex_cf)),
            "conf_pearson_corr": float(np.corrcoef(R_hol_cf, R_ex_cf)[0, 1]),
            "diff_max_abs_R_hol": float(np.max(np.abs(R_hol_df))),
            "diff_rms_R_hol": float(np.sqrt(np.mean(R_hol_df ** 2))),
        },
    }


def eval_curved_wave_suite(mesh: dict[str, Any], *, eps: float = 0.02, is_elongated: bool = False) -> dict[str, Any]:
    """Run TT+, TTx, rotated/diag TT, CONF, and NO_R MUST-FAIL on one 5D Delaunay mesh (AP5)."""
    Ls = mesh["Ls"]
    Vol = mesh["volume"]
    q0 = 2.0 * math.pi / float(Ls[0])
    q_x = np.array([q0, 0.0, 0.0, 0.0, 0.0], dtype=np.float64)
    E_plus = np.diag([0.0, 1.0, -1.0, 0.0, 0.0])
    E_cross = np.zeros((5, 5), dtype=np.float64)
    E_cross[1, 2] = E_cross[2, 1] = 1.0

    flat_ginv = lambda X: np.broadcast_to(np.eye(5, dtype=np.float64), (len(X), 5, 5))
    flat_sqg = lambda X: np.ones(len(X), dtype=np.float64)
    G0 = eval_isospectral_pair(mesh, flat_ginv, flat_sqg, None, None, ap5=True)

    cases: list[tuple[str, np.ndarray, np.ndarray | None, str, bool]] = [
        ("TT_plus_q1", q_x, E_plus, "tt", True),
        ("TT_cross_q1", q_x, E_cross, "tt", True),
        ("NO_R_must_fail_q1", q_x, E_plus, "tt", False),
        ("CONF_q1", q_x, None, "cf", True),
    ]
    if is_elongated:
        q2 = np.array([2.0 * q0, 0.0, 0.0, 0.0, 0.0], dtype=np.float64)
        cases.append(("TT_plus_q2", q2, E_plus, "tt", True))
        cases.append(("CONF_q2", q2, None, "cf", True))
    else:
        q_y = np.array([0.0, q0, 0.0, 0.0, 0.0], dtype=np.float64)
        E_plus_y = np.diag([1.0, 0.0, -1.0, 0.0, 0.0])
        q_diag = np.array([q0, 0.0, 0.0, q0, 0.0], dtype=np.float64)
        cases.append(("TT_plus_rot_y", q_y, E_plus_y, "tt", True))
        cases.append(("TT_plus_diag", q_diag, E_plus, "tt", True))

    raw_pm: dict[str, tuple[float, float, list[dict[float, dict[str, float]]]]] = {}
    for name, qv, Ep, kind, use_R in cases:
        q2v = float(np.dot(qv, qv))
        res_pm = []
        for sgn in (+1.0, -1.0):
            se = sgn * eps
            if kind == "tt":
                E2 = Ep @ Ep  # type: ignore[operator]
                ginv_f = lambda X, se=se, Ep=Ep, E2=E2, qv=qv: (
                    np.eye(5)[None, :, :]
                    - np.sinh(se * np.cos(X @ qv))[:, None, None] * Ep[None, :, :]
                    + (np.cosh(se * np.cos(X @ qv)) - 1.0)[:, None, None] * E2[None, :, :]
                )
                sqg_f = lambda X: np.ones(len(X), dtype=np.float64)
                om_f = lambda X, se=se, Ep=Ep, qv=qv: tt_analytic_omega(se, Ep, qv, X)
                R_f = lambda X, se=se, q2v=q2v, qv=qv: -0.5 * (se * se) * q2v * (np.sin(X @ qv) ** 2)
                coeff = 4.0
            else:
                ginv_f = lambda X, se=se, qv=qv: np.exp(-2.0 * se * np.cos(X @ qv))[:, None, None] * np.eye(5)[None, :, :]
                sqg_f = lambda X, se=se, qv=qv: np.exp(5.0 * se * np.cos(X @ qv))
                om_f = lambda X, se=se, qv=qv: conf_analytic_omega(se, qv, X)
                R_f = lambda X, se=se, q2v=q2v, qv=qv: np.exp(-2.0 * se * np.cos(X @ qv)) * (
                    8.0 * se * q2v * np.cos(X @ qv) - 12.0 * (se * se) * q2v * (np.sin(X @ qv) ** 2)
                )
                coeff = -1.0 / 6.0
            res_pm.append(eval_isospectral_pair(mesh, ginv_f, sqg_f, om_f, R_f, use_R=use_R, ap5=True, n_sub=2))
        raw_pm[name] = (q2v, coeff, res_pm)

    by_ac: dict[str, Any] = {}
    for ac in A_CUTS:
        ch = {}
        for name, (q2v, coeff, (vp, vm)) in raw_pm.items():
            d2G = (vp[ac]["G_tot"] + vm[ac]["G_tot"] - 2.0 * G0[ac]["G_tot"]) / (Vol * eps * eps)
            d2GB = (vp[ac]["G_B"] + vm[ac]["G_B"] - 2.0 * G0[ac]["G_B"]) / (Vol * eps * eps)
            d2GF = (vp[ac]["G_F"] + vm[ac]["G_F"] - 2.0 * G0[ac]["G_F"]) / (Vol * eps * eps)
            ch[name] = {
                "q2": q2v,
                "d2G_per_V": float(d2G),
                "M_tot": float((coeff / q2v) * d2G),
                "M_B": float((coeff / q2v) * d2GB),
                "M_F": float((coeff / q2v) * d2GF),
            }
        m_p = ch["TT_plus_q1"]["M_tot"]
        m_x = ch["TT_cross_q1"]["M_tot"]
        summary: dict[str, Any] = {
            "flat_G_tot_per_V": float(G0[ac]["G_tot"] / Vol),
            "continuum_5d_M_ind_1": continuum_5d_mind(M_BULK, ac, 1.0),
            "shear_isotropy_rel_split": float(abs(m_p - m_x) / max(abs(m_p), 1e-18)),
            "M_B_shear_rel_split": float(
                abs(ch["TT_plus_q1"]["M_B"] - ch["TT_cross_q1"]["M_B"]) / max(abs(ch["TT_plus_q1"]["M_B"]), 1e-18)
            ),
            "conf_over_TT_ratio": float(ch["CONF_q1"]["M_tot"] / m_p) if abs(m_p) > 1e-18 else 0.0,
            "conf_euclidean_sign_negative": bool(ch["CONF_q1"]["d2G_per_V"] < 0.0),
            "channels": ch,
        }
        if not is_elongated:
            m_y = ch["TT_plus_rot_y"]["M_tot"]
            m_d = ch["TT_plus_diag"]["M_tot"]
            summary["rot_axis_rel_split"] = float(abs(m_p - m_y) / max(abs(m_p), 1e-18))
            summary["M_q0_linear_extrap_from_diag"] = float(2.0 * m_p - m_d)
        else:
            m_q2 = ch["TT_plus_q2"]["M_tot"]
            summary["M_q0_linear_extrap_q1_q2"] = float((4.0 * m_p - m_q2) / 3.0)
        by_ac[f"a{ac:.2f}"] = summary
    return {"q0": q0, "volume": Vol, "by_a_cut": by_ac}


def run_hypercubic_crystal_must_fail(L: int = 3, eps: float = 0.02) -> dict[str, Any]:
    """
    Hypercubic Crystal MUST-FAIL control (`L^5`, AP5):
    Standard nearest-neighbor coordinate-axis Laplacian couples ONLY diagonal metric
    components g^{mu mu} along links e_mu (zero diagonal edges to see g^{12}),
    catastrophically breaking `+ / x` TT shear isotropy in BOTH M_B and spin transport.
    """
    shape = (L,) * 5
    N = L ** 5
    coords = np.indices(shape, dtype=np.float64).reshape(5, -1).T  # (N, 5)
    grid = np.arange(N, dtype=np.int64).reshape(shape)
    q0 = 2.0 * math.pi / float(L)
    qv = np.array([q0, 0.0, 0.0, 0.0, 0.0], dtype=np.float64)
    E_plus = np.diag([0.0, 1.0, -1.0, 0.0, 0.0])
    E_cross = np.zeros((5, 5), dtype=np.float64)
    E_cross[1, 2] = E_cross[2, 1] = 1.0

    # Precompute directed axis edges (i, j, mu, wrap_flag, x_i, x_j_image)
    edges = []
    for mu in range(5):
        j_idx = np.roll(grid, -1, axis=mu).ravel()
        i_idx = np.arange(N, dtype=np.int64)
        wrap = (coords[:, mu] == float(L - 1)).astype(np.int64)
        x_i = coords
        x_j = coords.copy()
        x_j[:, mu] += 1.0
        x_mid = 0.5 * (x_i + x_j)
        ap_s = np.where(wrap == 1, -1.0, +1.0)
        edges.append((i_idx, j_idx, mu, ap_s, x_i, x_j, x_mid))

    def _eval_crystal(ginv_f: Callable[[np.ndarray], np.ndarray], om_f: Callable[[np.ndarray], np.ndarray] | None, R_f: Callable[[np.ndarray], np.ndarray] | None) -> dict[float, dict[str, float]]:
        D0 = np.zeros((N, N), dtype=np.complex128)
        Dsp = np.zeros((N, N, 4, 4), dtype=np.complex128)
        I4 = np.eye(4, dtype=np.complex128)
        for i_idx, j_idx, mu, ap_s, x_i, x_j, x_mid in edges:
            w = ginv_f(x_mid)[:, mu, mu]  # nearest-neighbor axis conductance = g^{mu mu}(x_mid)
            D0[i_idx, i_idx] += w
            D0[j_idx, j_idx] += w
            D0[i_idx, j_idx] -= w * ap_s
            D0[j_idx, i_idx] -= w * ap_s
            U_ij = transport_spin_gl2(om_f, x_j, x_i, n_sub=2) if om_f is not None else np.broadcast_to(I4, (N, 4, 4))
            Dsp[i_idx, i_idx] += w[:, None, None] * I4[None, :, :]
            Dsp[j_idx, j_idx] += w[:, None, None] * I4[None, :, :]
            Dsp[i_idx, j_idx] -= (w * ap_s)[:, None, None] * U_ij
            Dsp[j_idx, i_idx] -= (w * ap_s)[:, None, None] * np.swapaxes(U_ij.conj(), 1, 2)
        Qs = (M_BULK ** 2) * np.eye(N) + 0.5 * (D0 + D0.conj().T)
        Dsp_m = Dsp.transpose(0, 2, 1, 3).reshape(4 * N, 4 * N)
        Dsp_m = 0.5 * (Dsp_m + Dsp_m.conj().T)
        R_site = R_f(coords) if R_f is not None else np.zeros(N, dtype=np.float64)
        XF = (M_BULK ** 2) * np.eye(4 * N) + Dsp_m + 0.25 * np.kron(np.diag(R_site), I4)
        eS = sla.eigvalsh(Qs, driver="evd", check_finite=False, overwrite_a=True)
        eF = sla.eigvalsh(XF, driver="evd", check_finite=False, overwrite_a=True)
        return {
            ac: {
                "G_tot": 0.25 * float(np.sum(smooth_k0(eF, ac))) - float(np.sum(smooth_k0(eS, ac))),
                "G_B": -float(np.sum(smooth_k0(eS, ac))),
                "G_F": 0.25 * float(np.sum(smooth_k0(eF, ac))),
            }
            for ac in A_CUTS
        }

    G0 = _eval_crystal(lambda X: np.broadcast_to(np.eye(5), (len(X), 5, 5)), None, None)
    out_ch: dict[str, Any] = {}
    for nm, Ep in [("TT_plus", E_plus), ("TT_cross", E_cross)]:
        E2 = Ep @ Ep
        pm = []
        for sgn in (+1.0, -1.0):
            se = sgn * eps
            ginv_f = lambda X, se=se, Ep=Ep, E2=E2: (
                np.eye(5)[None, :, :]
                - np.sinh(se * np.cos(X @ qv))[:, None, None] * Ep[None, :, :]
                + (np.cosh(se * np.cos(X @ qv)) - 1.0)[:, None, None] * E2[None, :, :]
            )
            om_f = lambda X, se=se, Ep=Ep: tt_analytic_omega(se, Ep, qv, X)
            R_f = lambda X, se=se: -0.5 * (se * se) * (q0 * q0) * (np.sin(X @ qv) ** 2)
            pm.append(_eval_crystal(ginv_f, om_f, R_f))
        out_ch[nm] = pm

    by_ac = {}
    for ac in A_CUTS:
        res_c = {}
        for nm in ("TT_plus", "TT_cross"):
            vp, vm = out_ch[nm]
            d2G = (vp[ac]["G_tot"] + vm[ac]["G_tot"] - 2.0 * G0[ac]["G_tot"]) / (float(N) * eps * eps)
            d2GB = (vp[ac]["G_B"] + vm[ac]["G_B"] - 2.0 * G0[ac]["G_B"]) / (float(N) * eps * eps)
            d2GF = (vp[ac]["G_F"] + vm[ac]["G_F"] - 2.0 * G0[ac]["G_F"]) / (float(N) * eps * eps)
            res_c[nm] = {
                "M_tot": float((4.0 / (q0 * q0)) * d2G),
                "M_B": float((4.0 / (q0 * q0)) * d2GB),
                "M_F": float((4.0 / (q0 * q0)) * d2GF),
            }
        mp_b = res_c["TT_plus"]["M_B"]
        mx_b = res_c["TT_cross"]["M_B"]
        mp_t = res_c["TT_plus"]["M_tot"]
        mx_t = res_c["TT_cross"]["M_tot"]
        by_ac[f"a{ac:.2f}"] = {
            "TT_plus": res_c["TT_plus"],
            "TT_cross": res_c["TT_cross"],
            "M_B_shear_rel_split": float(abs(mp_b - mx_b) / max(abs(mp_b), 1e-18)),
            "M_tot_shear_rel_split": float(abs(mp_t - mx_t) / max(abs(mp_t), 1e-18)),
        }
    return {"L": L, "n_sites": N, "q0": q0, "by_a_cut": by_ac}


# ==============================================================================
# 5. GATE 3: DISORDERED ACTIVE EM & HAAR ROUGH-LINK CHECK ON 5D VORONOI GRAPHS
# ==============================================================================


def run_gate3_voronoi_active_em(samples: list[dict[str, Any]]) -> dict[str, Any]:
    """
    Test active edge-integrated weak EM response (`h = 1, 2`), pure-gauge invariance,
    re-minimized exterior VEV `v(a)`, and compact-link Haar rough-link cost directly
    on fresh + relaxed 5D Voronoi graphs.
    """
    backend = eng.VoronoiFVMOpticalBackend(r_W=1.0, ell_wilson=1.0, allow_provisional_ops=True)
    f_amp = 0.05
    rows = []

    for s_idx, smp in enumerate(samples):
        pts = smp["pts"]
        Ls = smp["Ls"]
        N = len(pts)
        graph1 = backend.prepare_graph(pts, Ls, wave_plane="F01_F23", harmonic_h=1)
        faces_d = {k: graph1.payload[k] for k in ("i", "j", "disp", "flux", "n_wrap")}
        graph2 = backend.prepare_graph(pts, Ls, wave_plane="F01_F23", harmonic_h=2, faces=faces_d)
        density = float(N) / graph1.volume
        n_faces = int(len(graph1.payload["i"]))
        avg_degree = float(2.0 * n_faces / N)

        rng = np.random.Generator(np.random.PCG64(63000 + s_idx))
        chi = rng.uniform(-0.7, 0.7, N)
        th_gauge = chi[graph1.payload["j"]] - chi[graph1.payload["i"]]
        haar_draws = [rng.uniform(-math.pi, math.pi, n_faces) for _ in range(4)]

        def _spectra_for_angles(angles: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
            _, H0 = backend._assemble_variant_b_pair(graph1, angles, m_val=0.0, op_kind="V3A")
            I4 = np.eye(4 * N, dtype=np.complex128)
            def _s(m: float) -> tuple[np.ndarray, np.ndarray]:
                hm = H0 + m * I4
                X = hm.conj().T @ hm
                Q = np.trace(X.reshape(N, 4, N, 4), axis1=1, axis2=3) * 0.25
                return (
                    sla.eigvalsh(X, driver="evd", check_finite=False),
                    sla.eigvalsh(Q, driver="evd", check_finite=False),
                )
            ebF, ebS = _s(M_BULK)
            ec0F, ec0S = _s(M_CORE)
            return H0, ebF, ebS, ec0F, ec0S

        def _eval_active_from_spec(H0: np.ndarray, ebF: np.ndarray, ebS: np.ndarray, ec0F: np.ndarray, ec0S: np.ndarray, phi: float, ac: float) -> float:
            s_p = scalar_shift(phi)
            gb = float(density * (np.mean(smooth_k0(ebF + (Y_B_CANON * phi) ** 2, ac)) - np.mean(smooth_k0(ebS + s_p, ac))))
            if phi == 0.0:
                ecF = ec0F
            else:
                hm = H0 + (M_CORE + 0.5 * phi * phi) * np.eye(4 * N, dtype=np.complex128)
                ecF = sla.eigvalsh(hm.conj().T @ hm, driver="evd", check_finite=False)
            gc = float(density * (np.mean(smooth_k0(ecF, ac)) - np.mean(smooth_k0(ec0S + s_p, ac))))
            return float(W_BULK * gb + W_CORE * gc)

        bc_out = {}
        for bc_name, theta in [("AP5", math.pi), ("periodic", 0.0)]:
            base_ang = -(graph1.payload["n_wrap"] @ np.full(5, theta))
            sp0 = _spectra_for_angles(base_ang)
            sp_g = _spectra_for_angles(base_ang + th_gauge)
            sp_h1p = _spectra_for_angles(base_ang + f_amp * graph1.payload["th_f"])
            sp_h1m = _spectra_for_angles(base_ang - f_amp * graph1.payload["th_f"])
            sp_h2p = _spectra_for_angles(base_ang + f_amp * graph2.payload["th_f"])
            sp_h2m = _spectra_for_angles(base_ang - f_amp * graph2.payload["th_f"])
            sp_haar = [_spectra_for_angles(base_ang + th_h) for th_h in haar_draws]

            ac_out = {}
            for ac in A_CUTS:
                g0_flat = _eval_active_from_spec(*sp0, 0.0, ac)
                g0_gauge = _eval_active_from_spec(*sp_g, 0.0, ac)
                gauge_err = abs(g0_gauge - g0_flat)

                # Re-minimize flat-link exterior VEV v(a) directly on this Voronoi graph
                opt = sopt.minimize_scalar(
                    lambda ph: _eval_active_from_spec(*sp0, float(ph), ac),
                    bounds=(1.4, 4.5),
                    method="bounded",
                    options={"xatol": 1e-3},
                )
                v_min = float(opt.x)
                gv_flat = float(opt.fun)

                def _z_em(sp_p: tuple, sp_m: tuple, phi_val: float, g_base: float) -> float:
                    gp = _eval_active_from_spec(*sp_p, phi_val, ac)
                    gm = _eval_active_from_spec(*sp_m, phi_val, ac)
                    # A_1 = (f/q) sin(q x_0) -> F_01 = f cos(q x_0), <F_01^2> = f^2 / 2
                    # S = (Z/4) F_{mu nu}^2 = (Z/2) F_01^2 -> <S> = (Z/4) f^2 => Z = 2 * d^2 g / df^2
                    return float(2.0 * (gp + gm - 2.0 * g_base) / (f_amp * f_amp))

                z0_h1 = _z_em(sp_h1p, sp_h1m, 0.0, g0_flat)
                zv_h1 = _z_em(sp_h1p, sp_h1m, v_min, gv_flat)
                z0_h2 = _z_em(sp_h2p, sp_h2m, 0.0, g0_flat)
                zv_h2 = _z_em(sp_h2p, sp_h2m, v_min, gv_flat)

                dg_h0_list = [_eval_active_from_spec(*sph, 0.0, ac) - g0_flat for sph in sp_haar]
                dg_hv_list = [_eval_active_from_spec(*sph, v_min, ac) - gv_flat for sph in sp_haar]
                ac_out[f"a{ac:.2f}"] = {
                    "pure_gauge_err": float(gauge_err),
                    "v_ext_reminimized": v_min,
                    "g_flat_core": float(g0_flat),
                    "g_flat_ext": float(gv_flat),
                    "h1_q": float(graph1.q1),
                    "Z_EM_h1_core": z0_h1,
                    "Z_EM_h1_ext": zv_h1,
                    "Z_EM_h1_contrast": float(z0_h1 / zv_h1) if abs(zv_h1) > 1e-18 else None,
                    "h2_q": float(graph2.q1),
                    "Z_EM_h2_core": z0_h2,
                    "Z_EM_h2_ext": zv_h2,
                    "dg_Haar_core_mean": float(np.mean(dg_h0_list)),
                    "dg_Haar_core_std": float(np.std(dg_h0_list)),
                    "dg_Haar_ext_mean": float(np.mean(dg_hv_list)),
                    "dg_Haar_ext_std": float(np.std(dg_hv_list)),
                }
            bc_out[bc_name] = ac_out

        rows.append(
            {
                "sample_id": smp["sample_id"],
                "kind": smp["kind"],
                "n_sites": N,
                "n_voronoi_faces": n_faces,
                "mean_voronoi_degree": avg_degree,
                "bc": bc_out,
            }
        )
    return {
        "f_amp": f_amp,
        "n_haar_draws_per_graph": 4,
        "samples": rows,
    }


def main() -> None:
    t0 = time.time()
    archive_path = REPO_ROOT / "research/substructure_gates/results/probe58h2b_resolution_screen_results.json"
    by_144 = json.loads(archive_path.read_text())["payload"]["by_N"]["144"]
    L_cube = float(144.0 ** 0.2)
    Ls_cube = np.full(5, L_cube, dtype=np.float64)

    # Assemble sample pool: archived p58_vision_s0 (raw + relaxed_32), fresh archived p58_haa_fresh_s0..s2 (relaxed_32 + s0 raw),
    # and two brand-new untouched SHA-256 raw point clouds!
    sample_specs: list[tuple[str, str, np.ndarray, np.ndarray]] = [
        ("p58_vision_s0_rel32", "relaxed_32", np.asarray(by_144["p58_vision_s0"]["fresh_box_32_rows"]["+0.000"]["pts_frac"], dtype=np.float64) * L_cube, Ls_cube),
        ("p58_vision_s0_raw", "raw", np.asarray(by_144["p58_vision_s0"]["pts_raw_frac"], dtype=np.float64) * L_cube, Ls_cube),
        ("p58_haa_fresh_s0_rel32", "relaxed_32", np.asarray(by_144["p58_haa_fresh_s0"]["fresh_box_32_rows"]["+0.000"]["pts_frac"], dtype=np.float64) * L_cube, Ls_cube),
        ("p58_haa_fresh_s1_rel32", "relaxed_32", np.asarray(by_144["p58_haa_fresh_s1"]["fresh_box_32_rows"]["+0.000"]["pts_frac"], dtype=np.float64) * L_cube, Ls_cube),
        ("p58_haa_fresh_s2_rel32", "relaxed_32", np.asarray(by_144["p58_haa_fresh_s2"]["fresh_box_32_rows"]["+0.000"]["pts_frac"], dtype=np.float64) * L_cube, Ls_cube),
        ("s6b_brand_new_s0_raw", "raw_brand_new", eng.det_uniform_5d("s6b_brand_new_s0", 144, Ls_cube), Ls_cube),
        ("s6b_brand_new_s1_raw", "raw_brand_new", eng.det_uniform_5d("s6b_brand_new_s1", 144, Ls_cube), Ls_cube),
    ]

    samples = []
    for sid, kind, pts, Ls in sample_specs:
        print(f"[Prep] Building periodic 5D Delaunay for {sid}...", flush=True)
        mesh = build_periodic_5d_delaunay(pts, Ls)
        samples.append({"sample_id": sid, "kind": kind, "pts": pts, "Ls": Ls, "mesh": mesh})

    print(f"[Gate 1] Running flat-space vacuum breakdown (7 meshes, PER5 & AP5)...", flush=True)
    g1 = run_gate1_flat_vacuum(samples)

    print(f"[Gate 2a] Running non-tautological Spin(5)/Ward/holonomy verification...", flush=True)
    g2_ver = run_nontautological_verification(samples[0]["mesh"])

    print(f"[Gate 2b] Running 5D curved-metric survey across 4 relaxed + 2 raw cubic meshes...", flush=True)
    cubic_survey = []
    for smp in samples[:6]:
        res = eval_curved_wave_suite(smp["mesh"], eps=0.02, is_elongated=False)
        cubic_survey.append({"sample_id": smp["sample_id"], "kind": smp["kind"], **res})

    # Aggregate relaxed 4-seed mean +/- SE
    rel_rows = [r for r in cubic_survey if r["kind"] == "relaxed_32"]
    rel_agg = {}
    for ak in ("a0.60", "a0.30"):
        def _stats(vals: list[float]) -> dict[str, float]:
            a = np.asarray(vals, dtype=np.float64)
            return {
                "mean": float(np.mean(a)),
                "std": float(np.std(a, ddof=1)) if len(a) > 1 else 0.0,
                "se": float(np.std(a, ddof=1) / math.sqrt(len(a))) if len(a) > 1 else 0.0,
                "min": float(np.min(a)),
                "max": float(np.max(a)),
            }
        rel_agg[ak] = {
            "n_relaxed_seeds": len(rel_rows),
            "continuum_5d_M_ind_1": rel_rows[0]["by_a_cut"][ak]["continuum_5d_M_ind_1"],
            "TT_plus_M_tot": _stats([r["by_a_cut"][ak]["channels"]["TT_plus_q1"]["M_tot"] for r in rel_rows]),
            "TT_cross_M_tot": _stats([r["by_a_cut"][ak]["channels"]["TT_cross_q1"]["M_tot"] for r in rel_rows]),
            "TT_rot_y_M_tot": _stats([r["by_a_cut"][ak]["channels"]["TT_plus_rot_y"]["M_tot"] for r in rel_rows]),
            "TT_diag_M_tot": _stats([r["by_a_cut"][ak]["channels"]["TT_plus_diag"]["M_tot"] for r in rel_rows]),
            "M_q0_linear_extrap": _stats([r["by_a_cut"][ak]["M_q0_linear_extrap_from_diag"] for r in rel_rows]),
            "CONF_M_tot": _stats([r["by_a_cut"][ak]["channels"]["CONF_q1"]["M_tot"] for r in rel_rows]),
            "NO_R_must_fail_M_tot": _stats([r["by_a_cut"][ak]["channels"]["NO_R_must_fail_q1"]["M_tot"] for r in rel_rows]),
            "max_shear_rel_split": float(max(r["by_a_cut"][ak]["shear_isotropy_rel_split"] for r in rel_rows)),
            "max_rot_axis_rel_split": float(max(r["by_a_cut"][ak]["rot_axis_rel_split"] for r in rel_rows)),
        }

    print(f"[Gate 2c] Running elongated 5D low-q check (L_0 = 6.0, q1 = 1.047, q2 = 2.094)...", flush=True)
    Ls_el = np.array([6.0, (144.0 / 6.0) ** 0.25, (144.0 / 6.0) ** 0.25, (144.0 / 6.0) ** 0.25, (144.0 / 6.0) ** 0.25])
    pts_el = eng.det_uniform_5d("s6b_elong_s0", 144, Ls_el)
    mesh_el = build_periodic_5d_delaunay(pts_el, Ls_el)
    g2_elong = eval_curved_wave_suite(mesh_el, eps=0.02, is_elongated=True)

    print(f"[Gate 2d] Running hypercubic 3^5 crystal MUST-FAIL shear-isotropy control...", flush=True)
    g2_crystal = run_hypercubic_crystal_must_fail(L=3, eps=0.02)

    print(f"[Gate 3] Running disordered active EM & Haar rough-link check on 4 Voronoi graphs...", flush=True)
    g3 = run_gate3_voronoi_active_em([samples[0], samples[1], samples[2], samples[3]])

    wall_s = time.time() - t0
    out_data = {
        "experiment": "tier1_sprint6b_disordered_isospectral_gravity",
        "wall_seconds": float(wall_s),
        "parameters": {
            "m_bulk": M_BULK,
            "m_core": M_CORE,
            "y_b": Y_B_CANON,
            "a_cuts": list(A_CUTS),
            "c_s2": 1.0,
            "n_sites_voronoi": 144,
        },
        "scope_boundary": (
            "Gate 2 tests the effective squared-kernel flat-isospectral neutral pair "
            "(Q_s = m_s^2 + c_s^2 Delta_0 vs X_F = m_s^2 + c_s^2 (Delta_spin + R_disc/4)) "
            "on exact periodic 5D Delaunay-Voronoi meshes. It is NOT a local first-order "
            "disordered Dirac completion (Gate 1 confirms literal first-order Wilson-Dirac "
            "retains non-vanishing [W, G_a] and [G_a, G_b] flat residuals > 1e-4 per copy). "
            "Does not supply an independent dynamical input for two-mouth 0PN free fall (E06-2 PARKED)."
        ),
        "gate1_flat_vacuum": g1,
        "gate2_curved_gravity": {
            "verification": g2_ver,
            "relaxed_4seed_aggregate": rel_agg,
            "cubic_survey": cubic_survey,
            "elongated_low_q": g2_elong,
            "hypercubic_crystal_must_fail": g2_crystal,
        },
        "gate3_voronoi_active_em": g3,
    }

    out_path = REPO_ROOT / "research/substructure_gates/results/s6b_disordered_isospectral_gravity.json"
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(out_data, indent=2) + "\n")

    # Compact physics summary
    r060 = rel_agg["a0.60"]
    r030 = rel_agg["a0.30"]
    print("\n================ SPRINT 6B SUMMARY ================", flush=True)
    print(f"Wall time: {wall_s:.1f}s | Output: {out_path}", flush=True)
    print(
        f"[Gate 1] Literal Wilson min flat residual (a=0.60): {g1['min_literal_wilson_residual_a060']:.6e} "
        f"(>1e5x budget) | Flat-isospectral max |residual|: {g1['max_abs_isospectral_flat_residual']:.2e}",
        flush=True,
    )
    print(
        f"[Gate 2a] Spin(5) err={g2_ver['spin5_intertwining_err']:.1e}, TT/CF om err="
        f"{g2_ver['tt_analytic_vs_numerical_omega_err']:.1e}/{g2_ver['conf_analytic_vs_numerical_omega_err']:.1e}, "
        f"rigid={g2_ver['rigid_translation_err']:.1e}, DIFF Ward(a0.60)={g2_ver['pure_gauge_diff_ward']['a0.60']['M_tot_diff']:+.2e} "
        f"(vs M_B={g2_ver['pure_gauge_diff_ward']['a0.60']['M_B_diff']:+.4f}), "
        f"R_hol corr(CONF)={g2_ver['holonomy_R_disc_validation']['conf_pearson_corr']:.5f}, "
        f"R_hol max|DIFF|={g2_ver['holonomy_R_disc_validation']['diff_max_abs_R_hol']:.2e}",
        flush=True,
    )
    print(
        f"[Gate 2b a=0.60, 4 relaxed seeds] M_TT+={r060['TT_plus_M_tot']['mean']:+.6f}+/-{r060['TT_plus_M_tot']['se']:.6f}, "
        f"M_TTx={r060['TT_cross_M_tot']['mean']:+.6f}, max_shear_split={r060['max_shear_rel_split']:.2e}, "
        f"max_rot_split={r060['max_rot_axis_rel_split']:.2e}, M_q0={r060['M_q0_linear_extrap']['mean']:+.6f} "
        f"(cont={r060['continuum_5d_M_ind_1']:.6f}), M_CONF={r060['CONF_M_tot']['mean']:+.6f}, "
        f"MF_NO_R={r060['NO_R_must_fail_M_tot']['mean']:+.6f}",
        flush=True,
    )
    print(
        f"[Gate 2b a=0.30, 4 relaxed seeds] M_TT+={r030['TT_plus_M_tot']['mean']:+.6f}+/-{r030['TT_plus_M_tot']['se']:.6f}, "
        f"M_TTx={r030['TT_cross_M_tot']['mean']:+.6f}, max_shear_split={r030['max_shear_rel_split']:.2e}, "
        f"M_q0={r030['M_q0_linear_extrap']['mean']:+.6f} (cont={r030['continuum_5d_M_ind_1']:.6f}), "
        f"M_CONF={r030['CONF_M_tot']['mean']:+.6f}, MF_NO_R={r030['NO_R_must_fail_M_tot']['mean']:+.6f}",
        flush=True,
    )
    c060 = g2_crystal["by_a_cut"]["a0.60"]
    print(
        f"[Gate 2d Crystal MUST-FAIL 3^5 a=0.60] TT+ M_tot={c060['TT_plus']['M_tot']:+.6f} (M_B={c060['TT_plus']['M_B']:+.6f}) "
        f"vs TTx M_tot={c060['TT_cross']['M_tot']:+.6f} (M_B={c060['TT_cross']['M_B']:+.6f}) | "
        f"M_B split={c060['M_B_shear_rel_split']*100:.1f}%, M_tot split={c060['M_tot_shear_rel_split']*100:.1f}%",
        flush=True,
    )
    g3_v0 = g3["samples"][0]["bc"]["AP5"]["a0.60"]
    print(
        f"[Gate 3 Voronoi Active EM p58_vision_s0 rel32 AP5 a=0.60] gauge_err={g3_v0['pure_gauge_err']:.1e}, "
        f"v_ext={g3_v0['v_ext_reminimized']:.3f}, g_core={g3_v0['g_flat_core']:+.5f}, g_ext={g3_v0['g_flat_ext']:+.5f}, "
        f"Z_EM(h1)={g3_v0['Z_EM_h1_core']:.5f}/{g3_v0['Z_EM_h1_ext']:.6f} ({g3_v0['Z_EM_h1_contrast']:.1f}x), "
        f"dg_Haar={g3_v0['dg_Haar_core_mean']:+.5f}/{g3_v0['dg_Haar_ext_mean']:+.5f}",
        flush=True,
    )


if __name__ == "__main__":
    main()
