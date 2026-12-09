#!/usr/bin/env python3
"""
Probe Step 7 (Track 1 / Path 2 in True 3+1D):
  Zero-Randomness 3D Icosahedral Quasicrystal Approximant —
  Unified Light, Isotropic 3D 1/R Coulomb, and Orientation-Invariant
  Deterministic Symplectic Parametric Pair-Resonance Model.

What this script tests (true 3+1D, zero classical PDEs, zero SM/GR field axioms,
zero RNG in the QC construction, Maxwell evolution, Coulomb solve, and nonlinear
symplectic dynamics):

  Section A — 100% Deterministic 3D Periodic Icosahedral Approximants (QC 2/1 & QC 3/2):
    - Exact 6D -> 3D canonical icosahedral Fibonacci rational approximants
      (p/q = 2/1: N=136, L=5.1426; p/q = 3/2: N=576, L=8.320335), periodic cubic
      unit cells with local icosahedral shell order (cubic-approximant symmetry,
      discrete reciprocal-lattice support on (2*pi/L) Z^3 — NOT claimed to have
      exact fivefold symmetry or be Bragg-free).
    - Deterministic cospherical tie-breaker on triangulation copy ONLY (unwrapped),
      while all metric weights (W_1 = 3 V_e / l_e^2, W_2 = 3 V_f / A_f^2), lengths,
      areas, determinants, dual vertex volumes V_v, and signed incidences are
      evaluated on EXACT unperturbed physical coordinates.
    - Exact canonical periodic tetrahedron set equality (including periodic image
      shifts!) verified between eps_tie = 1e-5 and 1e-6 on BOTH QC 2/1 and QC 3/2.
    - Purely deterministic Lanczos Krylov Maxwell evolution (zero scipy expm_multiply,
      eliminating SciPy's randomized _onenormest branch).
    - A1 (QC 2/1): Periodic T^3 mesh Euler chi=0, 2 opposite-oriented tets
      per face, exact nullity N+2, isolated 12-mode lowest transverse photon
      multiplet (including exact QR-orthonormalized principal-angle cosine), and
      sign-sensitive full-state + complex C(8) certification against dense eigh(H).
    - A2 (QC 3/2): Head-to-head Maxwell comparison at EXACTLY MATCHED
      (N=576, L=8.320335, |k|, t=8) against 2 full-strength Stealthy HU realizations
      (n2_cut=36, individual metrics & optimizer convergence recorded) and 2 Poisson
      realizations, plus matched-|k| continuous-time 3D Cubic Yee dispersion.
      Gram-Schmidt orthonormalized initial polarizations (gated < 1e-14),
      Lanczos m=120 vs 180 checked across ALL tested modes & BOTH polarizations.

  Section B — Unified 3D 1/R Coulomb Law from the EXACT SAME (d_0, W_1) Operator:
    - Uses the EXACT SAME discrete gradient G = sqrt(W_1) d_0 and L_0 = G^T G as
      Section A (the 3x factor cancels in Maxwell curl B = sqrt(W_2) d_1 / sqrt(W_1)
      and fixes electrostatic normalization to eps_eff ~ 1).
    - Verifies generalized 3D periodic Mellin-Ewald G_per^(beta)(r) (exact beta=2
      match, alpha-invariance across beta in {1.7, 2.0, 2.3}, and cutoff convergence
      (n_real=3, n_rec=4) vs (n_real=5, n_rec=6) across BOTH Coulomb and beta in {1.7,2.0,2.3}).
    - Verifies L_0 pseudoinverse nullity == 1, solve residual < 1e-12, and sum(V_v) == L^3
      on all meshes.
    - Uses exact dual-volume uniform neutralization rho_v = delta_{v,s} - V_v / L^3
      matching continuum Ewald uniform-volume background (also compared against
      vertex-uniform neutralization and zero-background neutral dipole pairs).
    - NON-CIRCULAR exponent measurement: minimizes raw squared residual directly
      over continuous power-law exponent family G_per^(beta)(r) ~ 1/r^(3-beta)
      on r in [2.0, 0.48*L] WITHOUT subtracting 1/(4*pi*r), plus genuine pointwise
      relative RMS normalized by 1/(4*pi*r) and IR generalized spectral exponent of
      M_0^(-1/2) L_0 M_0^(-1/2).
    - Radius-controlled directional Coulomb isotropy test gated on the tight matched-radius
      shell r in [2.90, 3.10] (evaluated over 96 sources; on Cubic 8^3 this compares
      (3,0,0) vs (2,2,1) at IDENTICAL radius r=3.0000 with zero radial confounding),
      plus full 4-shell breakdown [1.70, 2.15]..[3.05, 3.55] with mean radii, bin
      counts, and per-source mean +/- std.

  Section C — Edge-Orientation-Invariant Deterministic Symplectic Parametric
              Amplification Toy Model on QC 3/2 (classical toy, NOT quantized QED):
    - Strictly positive-stiffness, globally bounded-below (H >= 0), separable
      Hamiltonian:
        H = 0.5 * sum_e psi_D[e]^2 * (1 + eps_c * tanh(alpha * s[e]^2))
            + 0.5 * ||psi_B||^2 + 0.5 * ||pi_s||^2
            + 0.5 * Omega0^2 * ||s||^2 + 0.5 * kappa_q * ||G^T s||^2
      Zero static/DC tachyonic buckling at any field amplitude!
    - 100% invariant under arbitrary edge reorientation AND vertex relabeling:
      explicitly verified to machine precision (< 1e-13) by flipping ~1/3 of all
      4,032 edge arrows and permuting all 576 vertices!
    - Effective electric field E = dH/d(psi_D), covariant polarization 1-cochain
      P = psi_D - E = -eps_c tanh(alpha s^2) psi_D, bound charge rho_bound = -G^T P:
      satisfies pointwise local Gauss identity ||G^T E - rho_bound||_inf ~ 1e-15
      and exact global neutrality |sum(rho_bound)|, |sum(rho_s)| ~ 1e-16 across ALL
      runs and steps (including transformed, refinement, and reversal-return legs).
    - Finite-time two-sided parametric amplification at FIXED spatial wave preparation k2
      (sweeping Omega0/w2 across [0.20, 0.45, 0.72, 0.85, 1.25], zero spatial confound;
      instantaneous snapshots at T=20 and T=45 plus peak through T=60; does NOT claim
      an analytic Floquet stability boundary) PLUS fixed-gap multi-k scan (k1, k2, k3
      at identical bare EM energy H_EM_0=50), PLUS exact charge-carrying gradient-subspace
      fraction ||P_{im(G)} s||^2 / ||s||^2.
    - All-step independent maxima, dual-momentum full 4-vector time-reversibility
      (psi_D, psi_B, s, pi_s), and 2nd-order dt convergence (energy, full state, AND
      s-sector) on both resonant and detuned preparations.
"""

import json
import math
import platform
import sys
import time
from pathlib import Path

import numpy as np
import scipy
from scipy.optimize import minimize, minimize_scalar
from scipy.sparse import csr_matrix, diags
from scipy.sparse.linalg import spsolve
from scipy.spatial import Delaunay
from scipy.special import erfc, gamma, gammaincc

ROOT = Path(__file__).resolve().parents[1]
RESULTS_DIR = ROOT / "results"
RESULTS_DIR.mkdir(parents=True, exist_ok=True)
OUT_JSON = RESULTS_DIR / "probe7_3d_quasicrystal_light_charge_results.json"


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
# 100% Deterministic 3D Periodic Icosahedral Quasicrystal Approximants (0 RNG)
# ==============================================================================


def build_3d_icosahedral_approximant(p, q):
    """
    Exact 6D -> 3D canonical icosahedral Fibonacci rational approximant (p/q)
    with unit vertex density (N / L^3 = 1). Zero random numbers.

    Physical star: 6 icosahedral 5-fold vertex axes normalized with tau = (1+sqrt(5))/2.
    Internal (perp) projection uses exact rational approximant tau_r = p/q so that
    integer lattice shifts (q, -q, 0, 0, p, p) and cyclic permutations leave the
    internal coordinate invariant and yield an exact cubic periodic cell of side L.
    """
    tau = 0.5 * (1.0 + math.sqrt(5.0))
    tau_r = float(p) / float(q)
    norm_par = 1.0 / math.sqrt(1.0 + tau * tau)
    norm_perp = 1.0 / math.sqrt(1.0 + tau_r * tau_r)

    M_par = norm_par * np.array(
        [
            [1.0, -1.0, 0.0, 0.0, tau, tau],
            [tau, tau, 1.0, -1.0, 0.0, 0.0],
            [0.0, 0.0, tau, tau, 1.0, -1.0],
        ],
        dtype=np.float64,
    )
    M_perp = norm_perp * np.array(
        [
            [tau_r, -tau_r, 0.0, 0.0, -1.0, -1.0],
            [-1.0, -1.0, tau_r, -tau_r, 0.0, 0.0],
            [0.0, 0.0, -1.0, -1.0, tau_r, -tau_r],
        ],
        dtype=np.float64,
    )
    L_raw = 2.0 * (q + p * tau) * norm_par

    # Exact canonical acceptance window = projected 6D unit hypercube shifted off
    # boundary planes by deterministic non-boundary offset vector (zero boundary ambiguity).
    win_shift = np.array([0.0713, 0.1137, 0.1571], dtype=np.float64)
    normals = []
    halfwidths = []
    for i in range(6):
        for j in range(i + 1, 6):
            n = np.cross(M_perp[:, i], M_perp[:, j])
            nn = float(np.linalg.norm(n))
            if nn < 1e-12:
                continue
            n = n / nn
            for prev in normals:
                if abs(float(np.dot(prev, n))) > 1.0 - 1e-10:
                    break
            else:
                hw = 0.5 * float(np.sum(np.abs(n @ M_perp)))
                normals.append(n)
                halfwidths.append(hw)
    normals = np.array(normals, dtype=np.float64)
    halfwidths = np.array(halfwidths, dtype=np.float64)

    # Enumerate Z^6 lattice points covering one periodic cell [0, L_raw)^3
    corners_par = np.array(
        [[x, y, z] for x in (0.0, L_raw) for y in (0.0, L_raw) for z in (0.0, L_raw)],
        dtype=np.float64,
    )
    W_radius = float(np.sum(np.linalg.norm(M_perp, axis=0))) * 0.5 + 0.5
    M_full = np.vstack([M_par, M_perp])
    M_inv = np.linalg.inv(M_full)
    n_lo = np.full(6, 10**9, dtype=np.int64)
    n_hi = np.full(6, -(10**9), dtype=np.int64)
    for cp in corners_par:
        for dx in (-W_radius, W_radius):
            for dy in (-W_radius, W_radius):
                for dz in (-W_radius, W_radius):
                    v6 = M_inv @ np.concatenate([cp, win_shift + np.array([dx, dy, dz])])
                    n_lo = np.minimum(n_lo, np.floor(v6).astype(np.int64) - 1)
                    n_hi = np.maximum(n_hi, np.ceil(v6).astype(np.int64) + 1)

    # Factorize 6D search into (n0,n1,n2) + (n3,n4,n5) for instant exact generation
    g012 = np.stack(
        np.meshgrid(
            np.arange(n_lo[0], n_hi[0] + 1),
            np.arange(n_lo[1], n_hi[1] + 1),
            np.arange(n_lo[2], n_hi[2] + 1),
            indexing="ij",
        ),
        axis=-1,
    ).reshape(-1, 3)
    g345 = np.stack(
        np.meshgrid(
            np.arange(n_lo[3], n_hi[3] + 1),
            np.arange(n_lo[4], n_hi[4] + 1),
            np.arange(n_lo[5], n_hi[5] + 1),
            indexing="ij",
        ),
        axis=-1,
    ).reshape(-1, 3)

    par_a = g012 @ M_par[:, :3].T
    perp_a = g012 @ M_perp[:, :3].T
    par_b = g345 @ M_par[:, 3:].T
    perp_b = g345 @ M_perp[:, 3:].T

    par_b_min = np.min(par_b, axis=0)
    par_b_max = np.max(par_b, axis=0)
    perp_b_min = np.min(perp_b, axis=0)
    perp_b_max = np.max(perp_b, axis=0)

    keep_a = (
        np.all(par_a + par_b_max[None, :] >= -1e-6, axis=1)
        & np.all(par_a + par_b_min[None, :] <= L_raw + 1e-6, axis=1)
        & np.all(perp_a + perp_b_max[None, :] >= win_shift[None, :] - W_radius, axis=1)
        & np.all(perp_a + perp_b_min[None, :] <= win_shift[None, :] + W_radius, axis=1)
    )
    par_a = par_a[keep_a]
    perp_a = perp_a[keep_a]

    pts_raw = []
    for k in range(len(par_a)):
        rp = par_a[k][None, :] + par_b
        m_box = np.all((rp >= -1e-9) & (rp < L_raw - 1e-9), axis=1)
        if not np.any(m_box):
            continue
        r_perp = perp_a[k][None, :] + perp_b[m_box] - win_shift[None, :]
        proj = np.abs(r_perp @ normals.T)
        m_win = np.all(proj < halfwidths[None, :] - 1e-9, axis=1)
        if np.any(m_win):
            pts_raw.append(rp[m_box][m_win])

    pts_raw = np.vstack(pts_raw)
    # Periodic deduplication in [0, L_raw)^3
    pts_mod = np.mod(pts_raw, L_raw)
    uniq = []
    for pt in pts_mod:
        if not uniq:
            uniq.append(pt)
            continue
        arr = np.asarray(uniq)
        d = arr - pt[None, :]
        d -= L_raw * np.round(d / L_raw)
        if np.min(np.linalg.norm(d, axis=1)) > 1e-6:
            uniq.append(pt)
    pts_mod = np.asarray(uniq, dtype=np.float64)
    # Deterministic lexicographic sort
    order = np.lexsort((pts_mod[:, 2], pts_mod[:, 1], pts_mod[:, 0]))
    pts_mod = pts_mod[order]

    # Rescale to exact unit number density N / L^3 = 1
    N = len(pts_mod)
    L_unit = float(N) ** (1.0 / 3.0)
    pts_unit = pts_mod * (L_unit / L_raw)
    return pts_unit, L_unit


# ==============================================================================
# Controls: Matched-(N, L) Stealthy HU & Poisson Generators
# ==============================================================================


def halfspace_3d_ks(L, n2_cut):
    m = int(math.floor(math.sqrt(n2_cut)))
    vecs = []
    for nx in range(-m, m + 1):
        for ny in range(-m, m + 1):
            for nz in range(-m, m + 1):
                n2 = nx * nx + ny * ny + nz * nz
                if n2 == 0 or n2 > n2_cut:
                    continue
                if nx > 0 or (nx == 0 and ny > 0) or (nx == 0 and ny == 0 and nz > 0):
                    vecs.append((nx, ny, nz))
    return (2.0 * math.pi / L) * np.array(vecs, dtype=np.float64)


def structure_factor_3d(pts, ks):
    ph = pts @ ks.T
    c = np.cos(ph).sum(axis=0)
    s = np.sin(ph).sum(axis=0)
    return (c * c + s * s) / len(pts)


def min_pair_distance_3d(pts, L):
    diff = pts[:, None, :] - pts[None, :, :]
    diff -= L * np.round(diff / L)
    d2 = np.sum(diff * diff, axis=2)
    np.fill_diagonal(d2, 1e9)
    return float(np.sqrt(np.min(d2)))


def generate_3d_stealthy_hu_matched(N, L, n2_cut, seed, r_cut=0.60):
    """
    Generate a 3D stealthy hyperuniform point cloud at arbitrary matched (N, L)
    from a uniform random start (L-BFGS-B), returning points, achieved max S(k)
    inside the exclusion ball, optimizer success flag, iteration count, and chi.
    """
    ks = halfspace_3d_ks(L, n2_cut)
    chi = float(len(ks)) / float(3 * N)
    rng = np.random.default_rng(seed)
    X0 = rng.uniform(0.0, L, size=(N, 3))

    def obj_grad(flat):
        P = flat.reshape(N, 3)
        ph = P @ ks.T
        c = np.cos(ph)
        s = np.sin(ph)
        Rc = c.sum(axis=0)
        Rs = s.sum(axis=0)
        E_hu = float(np.sum(Rc * Rc + Rs * Rs)) / N
        G_hu = (2.0 / N) * ((c * Rs[None, :] - s * Rc[None, :]) @ ks)

        diff = P[:, None, :] - P[None, :, :]
        diff -= L * np.round(diff / L)
        d2 = np.sum(diff * diff, axis=2)
        np.fill_diagonal(d2, 999.0)
        mask = d2 < (r_cut * r_cut)
        E_rep = 0.0
        G_rep = np.zeros_like(P)
        if np.any(mask):
            ii, jj = np.where(mask)
            rv = np.sqrt(d2[ii, jj])
            u = r_cut - rv
            E_rep = 2.5 * float(np.sum(u**4))
            fac = (-20.0 * (u**3) / rv)[:, None] * diff[ii, jj]
            np.add.at(G_rep, ii, fac)
        return E_hu + E_rep, (G_hu + G_rep).ravel()

    res = minimize(
        obj_grad,
        X0.ravel(),
        jac=True,
        method="L-BFGS-B",
        options={"maxiter": 1200, "ftol": 1e-15, "gtol": 1e-10},
    )
    P = res.x.reshape(N, 3) % L
    max_S = float(np.max(structure_factor_3d(P, ks)))
    return {
        "pts": P,
        "max_S_excl": max_S,
        "opt_success": bool(res.success),
        "opt_nit": int(res.nit),
        "opt_message": str(res.message),
        "chi": chi,
        "n_excl_modes": int(len(ks)),
        "min_pair_dist": min_pair_distance_3d(P, L),
    }


# ==============================================================================
# 3D Periodic Delaunay Complex (Exact Unperturbed Geometry + Dual Volumes + 3x Weights)
# ==============================================================================


def build_3d_periodic_delaunay_dec(pts_phys, L, eps_tie=0.0):
    """
    Build a 3D periodic simplicial complex on T^3 = [0, L)^3.

    For exact cospherical shells (like icosahedral approximants), eps_tie > 0 adds
    a tiny deterministic periodic offset to `pts_tri` (WITHOUT % L re-wrapping!)
    solely for Qhull tie-breaking. ALL metric quantities (edge lengths, face areas,
    tet volumes, dual vertex volumes, and orientations) are computed on EXACT
    unperturbed `pts_phys`.

    Returns canonical periodic simplex frozenset (including periodic image offsets!)
    for strict tie-breaker identity verification.
    """
    N = len(pts_phys)
    if eps_tie > 0.0:
        idx = np.arange(N, dtype=np.float64)
        delta = np.column_stack(
            [
                np.sin(1.0 + 12.9898 * idx),
                np.sin(2.0 + 78.2330 * idx),
                np.sin(3.0 + 37.7190 * idx),
            ]
        )
        pts_tri = pts_phys + eps_tie * delta
    else:
        pts_tri = pts_phys

    shifts = np.array(
        [(ix, iy, iz) for ix in (-1, 0, 1) for iy in (-1, 0, 1) for iz in (-1, 0, 1)],
        dtype=np.int64,
    )
    tiled_tri = np.vstack([pts_tri + L * s for s in shifts])
    tiled_phys = np.vstack([pts_phys + L * s for s in shifts])
    tiled_vid = np.tile(np.arange(N, dtype=np.int64), len(shifts))
    tiled_sh = np.repeat(shifts, N, axis=0)

    tri = Delaunay(tiled_tri)

    # Deduplicate periodic tetrahedra by canonical periodic key:
    # anchor at vertex with smallest vid shifted to (0, 0, 0).
    tets_dict = {}
    for simp in tri.simplices:
        shs = tiled_sh[simp]
        if not np.any(np.all(shs == 0, axis=1)):
            continue
        vids = tiled_vid[simp]
        if len(set(vids.tolist())) < 4:
            continue
        order = np.argsort(vids)
        v_ord = vids[order]
        sh_ord = shs[order] - shs[order[0]]
        canon_key = tuple(
            (int(v_ord[m]), int(sh_ord[m, 0]), int(sh_ord[m, 1]), int(sh_ord[m, 2]))
            for m in range(4)
        )
        if canon_key in tets_dict:
            continue
        p4 = tiled_phys[simp[order]]
        det = float(np.linalg.det(p4[1:] - p4[0]))
        vol = abs(det) / 6.0
        # Orient positively so det(p1-p0, p2-p0, p3-p0) > 0
        if det < 0.0:
            v_pos = np.array([v_ord[0], v_ord[1], v_ord[3], v_ord[2]], dtype=np.int64)
            sh_pos = np.array([sh_ord[0], sh_ord[1], sh_ord[3], sh_ord[2]], dtype=np.int64)
            p_pos = np.array([p4[0], p4[1], p4[3], p4[2]], dtype=np.float64)
        else:
            v_pos = v_ord
            sh_pos = sh_ord
            p_pos = p4
        tets_dict[canon_key] = (v_pos, sh_pos, p_pos, vol)

    canon_tet_set = frozenset(tets_dict.keys())
    n_tets = len(tets_dict)
    tot_vol = sum(t[3] for t in tets_dict.values())
    min_vol = min(t[3] for t in tets_dict.values())
    vol_err = abs(tot_vol - L**3)

    # Dual vertex volumes V_v = (1/4) sum_{t ni v} V_t (sums identically to L^3)
    vertex_vols = np.zeros(N, dtype=np.float64)

    # Canonical periodic edges (u < v, anchor shift at u = (0,0,0))
    edge_map = {}
    edge_vols = []
    edge_vecs = []
    edge_mids = []
    edge_uv = []

    def get_edge(u, su, v, sv, pu, pv):
        if u < v:
            key = (int(u), int(v), int(sv[0] - su[0]), int(sv[1] - su[1]), int(sv[2] - su[2]))
            sgn = 1.0
            ev = pv - pu
            em = 0.5 * (pu + pv)
            uv = (int(u), int(v))
        else:
            key = (int(v), int(u), int(su[0] - sv[0]), int(su[1] - sv[1]), int(su[2] - sv[2]))
            sgn = -1.0
            ev = pu - pv
            em = 0.5 * (pu + pv)
            uv = (int(v), int(u))
        eid = edge_map.get(key)
        if eid is None:
            eid = len(edge_uv)
            edge_map[key] = eid
            edge_uv.append(uv)
            edge_vecs.append(ev)
            edge_mids.append(np.mod(em, L))
            edge_vols.append(0.0)
        return eid, sgn

    # Canonical periodic faces (a < b < c, anchor shift at a = (0,0,0))
    face_map = {}
    face_vols = []
    face_areas = []
    face_edges_s = []
    face_tet_inc = []

    def get_face_and_orient(va, sa, pa, vb, sb, pb, vc, sc, pc):
        # Induced orientation on triangle (a, b, c)
        triple = [(int(va), sa, pa), (int(vb), sb, pb), (int(vc), sc, pc)]
        ids = [triple[0][0], triple[1][0], triple[2][0]]
        order = np.argsort(ids)
        # Parity of permutation `order`
        inv = 0
        for i in range(3):
            for j in range(i + 1, 3):
                if order[i] > order[j]:
                    inv += 1
        sgn = 1.0 if (inv % 2 == 0) else -1.0
        t0, t1, t2 = triple[order[0]], triple[order[1]], triple[order[2]]
        s0 = t0[1]
        key = (
            t0[0],
            t1[0],
            t2[0],
            int(t1[1][0] - s0[0]),
            int(t1[1][1] - s0[1]),
            int(t1[1][2] - s0[2]),
            int(t2[1][0] - s0[0]),
            int(t2[1][1] - s0[1]),
            int(t2[1][2] - s0[2]),
        )
        fid = face_map.get(key)
        if fid is None:
            fid = len(face_areas)
            face_map[key] = fid
            area = 0.5 * float(np.linalg.norm(np.cross(t1[2] - t0[2], t2[2] - t0[2])))
            face_areas.append(area)
            face_vols.append(0.0)
            e01, s01 = get_edge(t0[0], t0[1], t1[0], t1[1], t0[2], t1[2])
            e12, s12 = get_edge(t1[0], t1[1], t2[0], t2[1], t1[2], t2[2])
            e20, s20 = get_edge(t2[0], t2[1], t0[0], t0[1], t2[2], t0[2])
            face_edges_s.append([(e01, s01), (e12, s12), (e20, s20)])
            face_tet_inc.append([])
        return fid, sgn

    # Outward-oriented boundary faces of positively oriented tet (0,1,2,3):
    # (1,2,3) [outward], (0,3,2) [outward], (0,1,3) [outward], (0,2,1) [outward]
    tet_face_idx = [(1, 2, 3), (0, 3, 2), (0, 1, 3), (0, 2, 1)]
    tet_edge_idx = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]

    for v_pos, sh_pos, p_pos, vol in tets_dict.values():
        for m in range(4):
            vertex_vols[int(v_pos[m])] += 0.25 * vol
        for i, j in tet_edge_idx:
            eid, _ = get_edge(v_pos[i], sh_pos[i], v_pos[j], sh_pos[j], p_pos[i], p_pos[j])
            edge_vols[eid] += vol / 6.0
        for i, j, k in tet_face_idx:
            fid, sgn = get_face_and_orient(
                v_pos[i], sh_pos[i], p_pos[i],
                v_pos[j], sh_pos[j], p_pos[j],
                v_pos[k], sh_pos[k], p_pos[k],
            )
            face_vols[fid] += 0.25 * vol
            face_tet_inc[fid].append(sgn)

    E = len(edge_uv)
    F = len(face_areas)
    euler_chi = N - E + F - n_tets
    all_faces_2_opp = all(
        len(inc) == 2 and abs(sum(inc)) < 1e-12 for inc in face_tet_inc
    )

    # Sparse incidence matrices d0 (E x N) and d1 (F x E)
    r0, c0, d0v = [], [], []
    for eid, (u, v) in enumerate(edge_uv):
        r0.extend([eid, eid])
        c0.extend([u, v])
        d0v.extend([-1.0, 1.0])
    d0 = csr_matrix((d0v, (r0, c0)), shape=(E, N), dtype=np.float64)

    r1, c1, d1v = [], [], []
    for fid, es in enumerate(face_edges_s):
        for eid, sgn in es:
            r1.append(fid)
            c1.append(eid)
            d1v.append(sgn)
    d1 = csr_matrix((d1v, (r1, c1)), shape=(F, E), dtype=np.float64)

    d1d0 = (d1 @ d0).tocoo()
    d1d0_err = float(np.max(np.abs(d1d0.data))) if d1d0.nnz > 0 else 0.0

    evec = np.asarray(edge_vecs, dtype=np.float64)
    emid = np.asarray(edge_mids, dtype=np.float64)
    elen = np.linalg.norm(evec, axis=1)
    evol = np.asarray(edge_vols, dtype=np.float64)
    farea = np.asarray(face_areas, dtype=np.float64)
    fvol = np.asarray(face_vols, dtype=np.float64)

    # Exact 3D spherical-average <cos^2(theta)> = 1/3 normalization:
    # cancels identically in B = sqrt(W2) d1 / sqrt(W1) while fixing electrostatic
    # normalization to eps_eff ~ 1.
    W1 = 3.0 * evol / (elen * elen)
    W2 = 3.0 * fvol / (farea * farea)

    return {
        "N": N,
        "E": E,
        "F": F,
        "n_tets": n_tets,
        "euler_chi": euler_chi,
        "all_faces_have_2_opposite_tets": bool(all_faces_2_opp),
        "min_vol": float(min_vol),
        "vol_err": float(vol_err),
        "d1d0_err": d1d0_err,
        "d0": d0,
        "d1": d1,
        "W1": W1,
        "W2": W2,
        "evec": evec,
        "emid": emid,
        "vertex_vols": vertex_vols,
        "canon_tet_set": canon_tet_set,
    }


# ==============================================================================
# Deterministic Maxwell Cochain Helpers (ZERO expm_multiply / ZERO hidden RNG!)
# ==============================================================================


def build_harmonic_basis_3d(dec, G, L0_pin):
    sW1 = np.sqrt(dec["W1"])
    cols = []
    for axis in range(3):
        raw = sW1 * dec["evec"][:, axis]
        phi = np.zeros(dec["N"], dtype=np.float64)
        phi[1:] = spsolve(L0_pin, (G.T @ raw)[1:])
        h = raw - G @ phi
        cols.append(h)
    H_mat = np.column_stack(cols)
    Q, _ = np.linalg.qr(H_mat)
    return Q


def project_transverse_plane_wave(dec, G, L0_pin, H_harm, kvec, eps):
    sW1 = np.sqrt(dec["W1"])
    amp = dec["evec"] @ eps
    phase = np.exp(1j * (dec["emid"] @ kvec))
    psi_raw = sW1 * amp * phase
    rhs = (G.T @ psi_raw)[1:]
    phi = np.zeros(dec["N"], dtype=np.complex128)
    phi[1:] = spsolve(L0_pin, rhs.real) + 1j * spsolve(L0_pin, rhs.imag)
    psi_E = psi_raw - G @ phi
    psi_E = psi_E - H_harm @ (H_harm.T @ psi_E)
    psi_E /= np.linalg.norm(psi_E)
    return psi_E


def lanczos_maxwell_basis(B, psi_E, m_steps=180):
    """
    100% deterministic complex Lanczos Krylov decomposition of A = B^T B
    starting from normalized transverse vector `psi_E` (double reorthogonalization).
    Zero RNG.
    """
    E = len(psi_E)
    m = min(m_steps, E)
    Q = np.zeros((E, m), dtype=np.complex128)
    alpha = np.zeros(m, dtype=np.float64)
    beta = np.zeros(m - 1, dtype=np.float64)
    q = psi_E / np.linalg.norm(psi_E)
    used = m
    for j in range(m):
        Q[:, j] = q
        z = B.T @ (B @ q)
        if j > 0:
            z = z - beta[j - 1] * Q[:, j - 1]
        a_j = float(np.vdot(q, z).real)
        alpha[j] = a_j
        z = z - a_j * q
        z = z - Q[:, : j + 1] @ (Q[:, : j + 1].T.conj() @ z)
        z = z - Q[:, : j + 1] @ (Q[:, : j + 1].T.conj() @ z)
        if j + 1 < m:
            b_j = float(np.linalg.norm(z))
            if b_j < 1e-13:
                used = j + 1
                break
            beta[j] = b_j
            q = z / b_j
    Q = Q[:, :used]
    T_mat = (
        np.diag(alpha[:used])
        + np.diag(beta[: used - 1], 1)
        + np.diag(beta[: used - 1], -1)
    )
    t_ev, t_vec = np.linalg.eigh(T_mat)
    return Q, t_ev, t_vec


def lanczos_maxwell_pos_state(B, Q, t_ev, t_vec, t_val, ritz_tol=1e-8):
    """
    Exact deterministic positive-energy-branch propagation under
    H = [[0, B^T], [B, 0]] for psi0 = [psi_E, B (B^T B)^(-1/2) psi_E] / sqrt(2):
      exp(-i H t) psi0 = [exp(-i sqrt(B^T B) t) psi_E,
                          B (B^T B)^(-1/2) exp(-i sqrt(B^T B) t) psi_E] / sqrt(2).

    Filters out floating-point roundoff Ritz values <= ritz_tol (whose squared
    projection weight on transverse psi_E is independently certified < 1e-24).
    """
    nz = t_ev > ritz_tol
    w = np.sqrt(t_ev[nz])
    t_vec_nz = t_vec[:, nz]
    c0 = t_vec_nz[0, :].conj()
    ph = np.exp(-1j * w * t_val)
    psi_E_t = Q @ (t_vec_nz @ (ph * c0))
    psi_B_t = B @ (Q @ (t_vec_nz @ ((ph / w) * c0)))
    return np.concatenate([psi_E_t, psi_B_t]) / math.sqrt(2.0)


def eval_3d_maxwell_waves(pts, L, dec, check_all_lan=False):
    d0, d1, W1, W2 = dec["d0"], dec["d1"], dec["W1"], dec["W2"]
    sW1 = np.sqrt(W1)
    G = diags(sW1) @ d0
    B = diags(np.sqrt(W2)) @ d1 @ diags(1.0 / sW1)
    L0_pin = (G.T @ G).tocsc()[1:, 1:]
    H_harm = build_harmonic_basis_3d(dec, G, L0_pin)
    max_harm_B = float(np.max(np.linalg.norm(B @ H_harm, axis=0)))
    E = dec["E"]

    k_specs = [
        ("k1_100", (1, 0, 0)),
        ("k2_200", (2, 0, 0)),
        ("k3a_300", (3, 0, 0)),
        ("k3b_221", (2, 2, 1)),
    ]
    out = {}
    max_wL = 0.0
    max_div0 = 0.0
    max_div_t8 = 0.0
    max_norm_err = 0.0
    max_lan_120_180_psiB_diff = 0.0
    max_lan_120_180_t8_diff = 0.0
    min_pos_lanczos_ritz_eval = 1e9
    max_discarded_zero_ritz_weight = 0.0
    max_raw_pol_overlap = 0.0
    max_ortho_pol_overlap = 0.0
    max_pol_cross_t8 = 0.0
    min_phase_overlap = 1.0
    max_phase_fit_resid = 0.0
    max_cph_dt_refine_diff = 0.0
    all_pos_energy_sign = True

    t_coarse = np.linspace(0.0, 2.0, 9)
    t_fine = np.linspace(0.0, 2.0, 17)

    for label, nvec in k_specs:
        kvec = (2.0 * math.pi / L) * np.array(nvec, dtype=np.float64)
        kmag = float(np.linalg.norm(kvec))
        khat = kvec / kmag

        phi_v = np.exp(1j * (pts @ kvec))
        psi_L = sW1 * (d0 @ phi_v)
        psi_L /= np.linalg.norm(psi_L)
        w_L = float(np.linalg.norm(B @ psi_L))
        max_wL = max(max_wL, w_L)

        ref = np.array([0.0, 0.0, 1.0]) if abs(khat[2]) < 0.9 else np.array([1.0, 0.0, 0.0])
        eps1 = np.cross(khat, ref)
        eps1 /= np.linalg.norm(eps1)
        eps2 = np.cross(khat, eps1)

        psi_E0 = project_transverse_plane_wave(dec, G, L0_pin, H_harm, kvec, eps1)
        psi_E1_raw = project_transverse_plane_wave(dec, G, L0_pin, H_harm, kvec, eps2)
        raw_pol_ov = abs(complex(np.vdot(psi_E0, psi_E1_raw)))
        max_raw_pol_overlap = max(max_raw_pol_overlap, raw_pol_ov)

        # Gram-Schmidt orthonormalize polarization 1 against polarization 0 so
        # dynamical cross-mixing at t=8 starts from an exact orthogonal baseline (gated < 1e-14).
        psi_E1 = psi_E1_raw - complex(np.vdot(psi_E0, psi_E1_raw)) * psi_E0
        psi_E1 /= np.linalg.norm(psi_E1)
        ortho_pol_ov = abs(complex(np.vdot(psi_E0, psi_E1)))
        max_ortho_pol_overlap = max(max_ortho_pol_overlap, ortho_pol_ov)
        psi_Es = [psi_E0, psi_E1]

        psi0s = []
        psi_t8s = []
        pol_rows = []
        for p_idx, psi_E in enumerate(psi_Es):
            div0 = float(np.linalg.norm(G.T @ psi_E))
            max_div0 = max(max_div0, div0)

            Q180, ev180, vec180 = lanczos_maxwell_basis(B, psi_E, m_steps=180)
            nz180 = ev180 > 1e-8
            min_pos_lanczos_ritz_eval = min(min_pos_lanczos_ritz_eval, float(np.min(ev180[nz180])))
            disc_w = float(np.sum(np.abs(vec180[0, ~nz180]) ** 2)) if np.any(~nz180) else 0.0
            max_discarded_zero_ritz_weight = max(max_discarded_zero_ritz_weight, disc_w)
            psi0 = lanczos_maxwell_pos_state(B, Q180, ev180, vec180, 0.0)
            psi_t8 = lanczos_maxwell_pos_state(B, Q180, ev180, vec180, 8.0)

            if check_all_lan or (label in ("k1_100", "k3a_300") and p_idx == 0):
                Q120, ev120, vec120 = lanczos_maxwell_basis(B, psi_E, m_steps=120)
                psi0_120 = lanczos_maxwell_pos_state(B, Q120, ev120, vec120, 0.0)
                psi_t8_120 = lanczos_maxwell_pos_state(B, Q120, ev120, vec120, 8.0)
                max_lan_120_180_psiB_diff = max(
                    max_lan_120_180_psiB_diff,
                    float(np.linalg.norm(psi0[E:] - psi0_120[E:]) * math.sqrt(2.0)),
                )
                max_lan_120_180_t8_diff = max(
                    max_lan_120_180_t8_diff,
                    float(np.linalg.norm(psi_t8 - psi_t8_120)),
                )

            B_psi = B @ psi_E
            psi_B180 = psi0[E:] * math.sqrt(2.0)
            w_mean = float(np.vdot(B_psi, psi_B180).real)
            if w_mean <= 0.0:
                all_pos_energy_sign = False

            psi0s.append(psi0)
            psi_t8s.append(psi_t8)

            norm_err = abs(float(np.linalg.norm(psi_t8)) - 1.0)
            div_t8 = float(np.linalg.norm(G.T @ psi_t8[:E]))
            max_norm_err = max(max_norm_err, norm_err)
            max_div_t8 = max(max_div_t8, div_t8)
            coh8 = abs(complex(np.vdot(psi0, psi_t8)))

            # Full-vector autocorrelation along [0, 2] via exact deterministic Lanczos
            overlaps = np.array(
                [
                    complex(np.vdot(psi0, lanczos_maxwell_pos_state(B, Q180, ev180, vec180, tv)))
                    for tv in t_coarse
                ]
            )
            min_ov = float(np.min(np.abs(overlaps)))
            min_phase_overlap = min(min_phase_overlap, min_ov)
            phases = np.unwrap(np.angle(overlaps))
            slope, intercept = np.polyfit(t_coarse, phases, 1)
            fit_resid = float(np.sqrt(np.mean((phases - (slope * t_coarse + intercept)) ** 2)))
            max_phase_fit_resid = max(max_phase_fit_resid, fit_resid)
            c_ph = -float(slope) / kmag

            if check_all_lan or (p_idx == 0 and label in ("k1_100", "k3a_300")):
                ov_f = np.array(
                    [
                        complex(np.vdot(psi0, lanczos_maxwell_pos_state(B, Q180, ev180, vec180, tv)))
                        for tv in t_fine
                    ]
                )
                ph_f = np.unwrap(np.angle(ov_f))
                c_ph_f = -float(np.polyfit(t_fine, ph_f, 1)[0]) / kmag
                max_cph_dt_refine_diff = max(max_cph_dt_refine_diff, abs(c_ph_f - c_ph))

            pol_rows.append(
                {
                    "w_mean_pos": w_mean,
                    "w_mean_over_k": w_mean / kmag,
                    "c_phase": c_ph,
                    "min_overlap_0_2": min_ov,
                    "phase_fit_rms_resid": fit_resid,
                    "abs_C_t8": float(coh8),
                }
            )

        # Symmetrized dynamical cross-mixing from exact orthogonal initial polarizations
        cross_01 = abs(complex(np.vdot(psi0s[1], psi_t8s[0])))
        cross_10 = abs(complex(np.vdot(psi0s[0], psi_t8s[1])))
        cross_mix_t8 = max(cross_01, cross_10)
        max_pol_cross_t8 = max(max_pol_cross_t8, cross_mix_t8)

        out[label] = {
            "kmag": kmag,
            "w_L": w_L,
            "pol_raw_init_overlap": raw_pol_ov,
            "pol_ortho_init_overlap": ortho_pol_ov,
            "pol_dynamical_cross_mix_t8": cross_mix_t8,
            "mean_w_mean_over_k": 0.5 * (pol_rows[0]["w_mean_over_k"] + pol_rows[1]["w_mean_over_k"]),
            "pol_split_rel": abs(pol_rows[0]["w_mean_pos"] - pol_rows[1]["w_mean_pos"])
            / (0.5 * (pol_rows[0]["w_mean_pos"] + pol_rows[1]["w_mean_pos"])),
            "mean_c_phase": 0.5 * (pol_rows[0]["c_phase"] + pol_rows[1]["c_phase"]),
            "mean_abs_C_t8": 0.5 * (pol_rows[0]["abs_C_t8"] + pol_rows[1]["abs_C_t8"]),
        }

    w3a = out["k3a_300"]["mean_w_mean_over_k"]
    w3b = out["k3b_221"]["mean_w_mean_over_k"]
    c3a = out["k3a_300"]["mean_c_phase"]
    c3b = out["k3b_221"]["mean_c_phase"]
    return out, {
        "max_w_L": max_wL,
        "max_harm_B": max_harm_B,
        "max_div0": max_div0,
        "max_div_t8": max_div_t8,
        "max_unitary_norm_err": max_norm_err,
        "min_pos_lanczos_ritz_eval": min_pos_lanczos_ritz_eval,
        "max_discarded_zero_ritz_weight": max_discarded_zero_ritz_weight,
        "max_lan_120_180_psiB_diff": max_lan_120_180_psiB_diff,
        "max_lan_120_180_t8_diff": max_lan_120_180_t8_diff,
        "lanczos_and_phase_refine_scope": "all_4_modes_both_polarizations" if check_all_lan else "k1_k3a_pol0",
        "all_pos_energy_sign": all_pos_energy_sign,
        "max_raw_pol_overlap": max_raw_pol_overlap,
        "max_ortho_pol_overlap": max_ortho_pol_overlap,
        "max_pol_dynamical_cross_t8": max_pol_cross_t8,
        "min_phase_overlap_0_2": min_phase_overlap,
        "max_phase_fit_resid": max_phase_fit_resid,
        "max_cph_dt_refine_diff": max_cph_dt_refine_diff,
        "dir_split_w_rel": abs(w3a - w3b) / (0.5 * (w3a + w3b)),
        "dir_split_cph_rel": abs(c3a - c3b) / (0.5 * (c3a + c3b)),
    }


# ==============================================================================
# Section A: 100% Deterministic 3D Periodic Icosahedral Approximant Benchmarks
# ==============================================================================


def run_section_a_quasicrystal_maxwell(checks):
    print("\n=== Section A: 100% Deterministic 3D Periodic Icosahedral Approximants (QC 2/1 & QC 3/2) ===")

    # A1: QC 2/1 (N = 136, 0 RNG) — canonical simplex tie-break identity, dense eigh
    # cohomology nullity N+2, 12-mode lowest transverse photon multiplet (incl. QR principal angle),
    # and full-state sign-sensitive Lanczos vs dense eigh(H) certification!
    P_qc21, L_qc21 = build_3d_icosahedral_approximant(2, 1)
    dec_qc21 = build_3d_periodic_delaunay_dec(P_qc21, L_qc21, eps_tie=1e-5)
    dec_qc21_e6 = build_3d_periodic_delaunay_dec(P_qc21, L_qc21, eps_tie=1e-6)
    qc21_tie_canon_eq = dec_qc21["canon_tet_set"] == dec_qc21_e6["canon_tet_set"]

    sW1_21 = np.sqrt(dec_qc21["W1"])
    G21 = diags(sW1_21) @ dec_qc21["d0"]
    B21 = diags(np.sqrt(dec_qc21["W2"])) @ dec_qc21["d1"] @ diags(1.0 / sW1_21)
    K21 = (B21.T @ B21).toarray()
    ev21, vec21 = np.linalg.eigh(K21)

    zero_mask21 = np.abs(ev21) < 1e-10
    nullity21 = int(np.sum(zero_mask21))
    expected_null21 = dec_qc21["N"] + 2
    max_zero21 = float(np.max(np.abs(ev21[zero_mask21])))
    nz21 = ev21[~zero_mask21]
    V12 = vec21[:, ~zero_mask21][:, :12]
    gap21 = float(nz21[12] / nz21[11])
    w2_spread21 = float((nz21[11] - nz21[0]) / np.mean(nz21[:12]))
    w_gap21 = math.sqrt(gap21)

    L0_pin21 = (G21.T @ G21).tocsc()[1:, 1:]
    H_harm21 = build_harmonic_basis_3d(dec_qc21, G21, L0_pin21)
    trial_cols = []
    max_pol_ov21 = 0.0
    for nvec in [(1, 0, 0), (-1, 0, 0), (0, 1, 0), (0, -1, 0), (0, 0, 1), (0, 0, -1)]:
        kvec = (2.0 * math.pi / L_qc21) * np.array(nvec, dtype=np.float64)
        khat = kvec / np.linalg.norm(kvec)
        ref = np.array([0.0, 0.0, 1.0]) if abs(khat[2]) < 0.9 else np.array([1.0, 0.0, 0.0])
        e1 = np.cross(khat, ref)
        e1 /= np.linalg.norm(e1)
        e2 = np.cross(khat, e1)
        p1 = project_transverse_plane_wave(dec_qc21, G21, L0_pin21, H_harm21, kvec, e1)
        p2 = project_transverse_plane_wave(dec_qc21, G21, L0_pin21, H_harm21, kvec, e2)
        max_pol_ov21 = max(max_pol_ov21, abs(complex(np.vdot(p1, p2))))
        trial_cols.extend([p1, p2])
    T12 = np.column_stack(trial_cols)
    Q_trial12, _ = np.linalg.qr(T12)
    projs12 = np.sum(np.abs(V12.T.conj() @ T12) ** 2, axis=0)
    min_proj12 = float(np.min(projs12))
    min_sv_raw12 = float(np.min(np.linalg.svd(V12.T.conj() @ T12, compute_uv=False)))
    min_principal_cos12 = float(np.min(np.linalg.svd(V12.T.conj() @ Q_trial12, compute_uv=False)))

    # Independent dense eigh(H) certification of deterministic Lanczos propagation on QC 2/1!
    psi_E_test = trial_cols[0]
    Q_l21, ev_l21, vec_l21 = lanczos_maxwell_basis(B21, psi_E_test, m_steps=180)
    psi0_lan21 = lanczos_maxwell_pos_state(B21, Q_l21, ev_l21, vec_l21, 0.0)
    psi8_lan21 = lanczos_maxwell_pos_state(B21, Q_l21, ev_l21, vec_l21, 8.0)
    C8_lan21 = complex(np.vdot(psi0_lan21, psi8_lan21))

    # Exact dense eigh on full (E+F) x (E+F) Hermitian block matrix H21 = [[0, B21^T], [B21, 0]]
    E21, F21 = dec_qc21["E"], dec_qc21["F"]
    B21_dense = B21.toarray()
    H21_dense = np.zeros((E21 + F21, E21 + F21), dtype=np.float64)
    H21_dense[:E21, E21:] = B21_dense.T
    H21_dense[E21:, :E21] = B21_dense
    h_ev21, h_vec21 = np.linalg.eigh(H21_dense)

    # Exact positive-branch partner via dense K21 eigenbasis
    coeffs_nz = vec21[:, ~zero_mask21].T.conj() @ psi_E_test
    inv_sqrt_exact = vec21[:, ~zero_mask21] @ (coeffs_nz / np.sqrt(nz21))
    psi_B_exact21 = B21 @ inv_sqrt_exact
    psi0_exact21 = np.concatenate([psi_E_test, psi_B_exact21]) / math.sqrt(2.0)
    # Propagate psi0_exact21 with FULL dense eigh(H21)
    h_coeffs = h_vec21.T.conj() @ psi0_exact21
    psi8_exact21 = h_vec21 @ (np.exp(-1j * h_ev21 * 8.0) * h_coeffs)
    C8_exact21 = complex(np.vdot(psi0_exact21, psi8_exact21))

    psiB_vec_err21 = float(np.linalg.norm(psi0_lan21[E21:] * math.sqrt(2.0) - psi_B_exact21))
    psi8_full_vec_err21 = float(np.linalg.norm(psi8_lan21 - psi8_exact21))
    C8_complex_err21 = abs(C8_lan21 - C8_exact21)

    a1_topo_ok = (
        dec_qc21["N"] == 136
        and dec_qc21["vol_err"] < 1e-11
        and dec_qc21["min_vol"] > 0.10
        and dec_qc21["d1d0_err"] == 0.0
        and dec_qc21["euler_chi"] == 0
        and dec_qc21["all_faces_have_2_opposite_tets"]
        and qc21_tie_canon_eq
    )
    a1_cohom_ok = (
        nullity21 == expected_null21
        and max_zero21 < 1e-12
        and float(nz21[0]) > 1.0
        and gap21 > 1.4
        and min_proj12 > 0.95
        and min_principal_cos12 > 0.95
    )
    a1_lan_ok = (
        psiB_vec_err21 < 1e-10
        and psi8_full_vec_err21 < 1e-10
        and C8_complex_err21 < 1e-10
    )
    a1_pass = a1_topo_ok and a1_cohom_ok and a1_lan_ok

    record_check(
        checks,
        "A1_qc_2_1_zero_rng_topology_12mode_multiplet_and_lanczos_cert",
        a1_pass,
        f"QC 2/1 (N={dec_qc21['N']}, L={L_qc21:.4f}, 0 RNG): chi={dec_qc21['euler_chi']}, "
        f"opp2={dec_qc21['all_faces_have_2_opposite_tets']}, canon_tet_eq(1e-5==1e-6)={qc21_tie_canon_eq}, "
        f"vol_err={dec_qc21['vol_err']:.1e} (min_vol={dec_qc21['min_vol']:.4f}), d1@d0={dec_qc21['d1d0_err']:.1e}; "
        f"nullity={nullity21} vs N+2={expected_null21} (max_zero={max_zero21:.1e}, first_nz={nz21[0]:.4f}); "
        f"12-mode w^2 gap={gap21:.3f} (w gap={w_gap21:.3f}), w^2 spread={w2_spread21*100:.2f}%, "
        f"min proj={min_proj12:.4f}, principal_cos={min_principal_cos12:.4f}; "
        f"Lanczos vs dense eigh(H): ||dpsi_B||={psiB_vec_err21:.2e}, ||dpsi(8)||={psi8_full_vec_err21:.2e}, "
        f"|dC(8)|={C8_complex_err21:.2e}",
        metric={
            "w2_gap21": gap21,
            "w_gap21": w_gap21,
            "w2_spread21": w2_spread21,
            "min_principal_cos_V12": min_principal_cos12,
            "psi8_full_vec_err21": psi8_full_vec_err21,
        },
    )

    # A2: QC 3/2 (N = 576, L = 8.320335, 0 RNG) vs EXACTLY MATCHED (N=576, L=8.320335)
    # 2 full-strength Stealthy HU (n2_cut=36) & 2 Poisson realizations, plus matched-|k| Yee!
    P_qc32, L_qc32 = build_3d_icosahedral_approximant(3, 2)
    N32 = len(P_qc32)
    dec_qc32 = build_3d_periodic_delaunay_dec(P_qc32, L_qc32, eps_tie=1e-5)
    dec_qc32_e6 = build_3d_periodic_delaunay_dec(P_qc32, L_qc32, eps_tie=1e-6)
    qc32_tie_canon_eq = dec_qc32["canon_tet_set"] == dec_qc32_e6["canon_tet_set"]
    qc32_min_r = min_pair_distance_3d(P_qc32, L_qc32)

    # Evaluate structure factor ON the actual box reciprocal lattice (2*pi/L) Z^3
    ks_low_box = halfspace_3d_ks(L_qc32, 9)
    qc32_S_low_max = float(np.max(structure_factor_3d(P_qc32, ks_low_box)))
    ks_shell_n8 = (2.0 * math.pi / L_qc32) * np.array(
        [[8.0, 0.0, 0.0], [0.0, 8.0, 0.0], [0.0, 0.0, 8.0]], dtype=np.float64
    )
    qc32_S_axial_n8 = float(np.max(structure_factor_3d(P_qc32, ks_shell_n8)))

    em_qc32, dg_qc32 = eval_3d_maxwell_waves(P_qc32, L_qc32, dec_qc32, check_all_lan=True)

    # Matched-|k| continuous-time unit-spacing 3D Cubic Yee dispersion comparator
    yee_w3a = 2.0 * math.sin(0.5 * (2.0 * math.pi * 3.0 / L_qc32))
    k3b_yee = (2.0 * math.pi / L_qc32) * np.array([2.0, 2.0, 1.0])
    yee_w3b = 2.0 * math.sqrt(float(np.sum(np.sin(0.5 * k3b_yee) ** 2)))
    yee_split_qc = abs(yee_w3a - yee_w3b) / (0.5 * (yee_w3a + yee_w3b))

    # Matched (N=576, L=8.320335) controls: 2 Stealthy HU (n2_cut=36) + 2 Poisson
    hu_records = []
    poi_records = []
    hu_clouds, hu_decs = [], []
    poi_clouds, poi_decs = [], []

    for i in range(2):
        hseed = 7200 + i
        hu_gen = generate_3d_stealthy_hu_matched(N32, L_qc32, n2_cut=36, seed=hseed, r_cut=0.60)
        Ph = hu_gen["pts"]
        dh = build_3d_periodic_delaunay_dec(Ph, L_qc32)
        eh, dgh = eval_3d_maxwell_waves(Ph, L_qc32, dh, check_all_lan=False)
        hu_clouds.append(Ph)
        hu_decs.append(dh)
        hu_records.append(
            {
                "seed": hseed,
                "N": N32,
                "L": L_qc32,
                "chi": hu_gen["chi"],
                "max_S_excl": hu_gen["max_S_excl"],
                "opt_success": hu_gen["opt_success"],
                "opt_nit": hu_gen["opt_nit"],
                "min_pair_dist": hu_gen["min_pair_dist"],
                "euler_chi": dh["euler_chi"],
                "all_faces_2_opposite_tets": dh["all_faces_have_2_opposite_tets"],
                "k1_abs_C8": eh["k1_100"]["mean_abs_C_t8"],
                "k3a_abs_C8": eh["k3a_300"]["mean_abs_C_t8"],
                "k3b_abs_C8": eh["k3b_221"]["mean_abs_C_t8"],
                "dir_split_w_rel": dgh["dir_split_w_rel"],
                "dir_split_cph_rel": dgh["dir_split_cph_rel"],
                "max_lan_120_180_t8_diff": dgh["max_lan_120_180_t8_diff"],
            }
        )

        pseed = 7300 + i
        rng_p = np.random.default_rng(pseed)
        Pp = rng_p.uniform(0.0, L_qc32, size=(N32, 3))
        dp = build_3d_periodic_delaunay_dec(Pp, L_qc32)
        ep, dgp = eval_3d_maxwell_waves(Pp, L_qc32, dp, check_all_lan=False)
        poi_clouds.append(Pp)
        poi_decs.append(dp)
        poi_records.append(
            {
                "seed": pseed,
                "N": N32,
                "L": L_qc32,
                "euler_chi": dp["euler_chi"],
                "all_faces_2_opposite_tets": dp["all_faces_have_2_opposite_tets"],
                "k1_abs_C8": ep["k1_100"]["mean_abs_C_t8"],
                "k3a_abs_C8": ep["k3a_300"]["mean_abs_C_t8"],
                "k3b_abs_C8": ep["k3b_221"]["mean_abs_C_t8"],
                "dir_split_w_rel": dgp["dir_split_w_rel"],
                "dir_split_cph_rel": dgp["dir_split_cph_rel"],
                "max_lan_120_180_t8_diff": dgp["max_lan_120_180_t8_diff"],
            }
        )

    qc_k1_c8 = em_qc32["k1_100"]["mean_abs_C_t8"]
    qc_k3_c8 = em_qc32["k3a_300"]["mean_abs_C_t8"]
    hu_k1_vals = [r["k1_abs_C8"] for r in hu_records]
    hu_k3_vals = [r["k3a_abs_C8"] for r in hu_records]
    poi_k1_vals = [r["k1_abs_C8"] for r in poi_records]
    poi_k3_vals = [r["k3a_abs_C8"] for r in poi_records]
    hu_k1_c8 = float(np.mean(hu_k1_vals))
    hu_k3_c8 = float(np.mean(hu_k3_vals))
    poi_k1_c8 = float(np.mean(poi_k1_vals))
    poi_k3_c8 = float(np.mean(poi_k3_vals))

    qc_iso_gain_w = yee_split_qc / dg_qc32["dir_split_w_rel"]
    qc_iso_gain_cph = yee_split_qc / dg_qc32["dir_split_cph_rel"]
    max_ctrl_lan_diff = max(
        [r["max_lan_120_180_t8_diff"] for r in hu_records + poi_records]
    )

    a2_qc_topo_ok = (
        dec_qc32["N"] == 576
        and dec_qc32["vol_err"] < 1e-11
        and dec_qc32["min_vol"] > 0.10
        and dec_qc32["d1d0_err"] == 0.0
        and dec_qc32["euler_chi"] == 0
        and dec_qc32["all_faces_have_2_opposite_tets"]
        and qc32_tie_canon_eq
    )
    a2_ctrl_topo_ok = all(
        r["euler_chi"] == 0 and r["all_faces_2_opposite_tets"] for r in hu_records + poi_records
    )
    a2_hu_cert_ok = all(r["opt_success"] and r["max_S_excl"] < 1e-12 for r in hu_records)
    a2_maxwell_ok = (
        dg_qc32["max_w_L"] < 1e-13
        and dg_qc32["max_harm_B"] < 1e-13
        and dg_qc32["max_div_t8"] < 1e-13
        and dg_qc32["max_unitary_norm_err"] < 1e-12
        and dg_qc32["min_pos_lanczos_ritz_eval"] > 0.1
        and dg_qc32["max_discarded_zero_ritz_weight"] < 1e-24
        and dg_qc32["max_lan_120_180_t8_diff"] < 1e-6
        and max_ctrl_lan_diff < 1e-6
        and dg_qc32["all_pos_energy_sign"]
        and dg_qc32["max_ortho_pol_overlap"] < 1e-14
        and dg_qc32["max_pol_dynamical_cross_t8"] < 0.05
        and dg_qc32["min_phase_overlap_0_2"] > 0.90
        and dg_qc32["max_phase_fit_resid"] < 0.05
        and dg_qc32["max_cph_dt_refine_diff"] < 0.005
    )
    a2_iso_coh_ok = (
        dg_qc32["dir_split_w_rel"] < 0.005
        and dg_qc32["dir_split_cph_rel"] < 0.005
        and qc_iso_gain_w > 30.0
        and qc_iso_gain_cph > 30.0
        and qc_k1_c8 > max(hu_k1_vals + poi_k1_vals)
        and qc_k3_c8 > max(hu_k3_vals + poi_k3_vals)
        and min(hu_k3_vals) > max(poi_k3_vals)
    )
    a2_pass = a2_qc_topo_ok and a2_ctrl_topo_ok and a2_hu_cert_ok and a2_maxwell_ok and a2_iso_coh_ok

    record_check(
        checks,
        "A2_qc_3_2_matched_N_L_maxwell_isotropy_and_coherence",
        a2_pass,
        f"QC 3/2 (N={N32}, L={L_qc32:.4f}, E={dec_qc32['E']}, F={dec_qc32['F']}, 0 RNG, "
        f"canon_tet_eq={qc32_tie_canon_eq}): chi={dec_qc32['euler_chi']}, opp2={dec_qc32['all_faces_have_2_opposite_tets']}, "
        f"vol_err={dec_qc32['vol_err']:.1e}; w_L={dg_qc32['max_w_L']:.1e}, div(t=8)={dg_qc32['max_div_t8']:.1e}, "
        f"Lan120v180(all8)={dg_qc32['max_lan_120_180_t8_diff']:.1e}; "
        f"(3,0,0)v(2,2,1) split: w={dg_qc32['dir_split_w_rel']*100:.3f}%, c_ph={dg_qc32['dir_split_cph_rel']*100:.3f}% "
        f"vs Yee={yee_split_qc*100:.2f}% ({qc_iso_gain_w:.1f}x/{qc_iso_gain_cph:.1f}x); "
        f"matched-(N,L,|k|,t) |C(8)| k1={qc_k1_c8:.4f} (HU=[{hu_k1_vals[0]:.4f},{hu_k1_vals[1]:.4f}], "
        f"Poi=[{poi_k1_vals[0]:.4f},{poi_k1_vals[1]:.4f}]), "
        f"k3={qc_k3_c8:.4f} (HU=[{hu_k3_vals[0]:.4f},{hu_k3_vals[1]:.4f}], "
        f"Poi=[{poi_k3_vals[0]:.4f},{poi_k3_vals[1]:.4f}]); HU maxS={max(r['max_S_excl'] for r in hu_records):.1e}",
        metric={
            "qc32_split_w": dg_qc32["dir_split_w_rel"],
            "qc32_split_cph": dg_qc32["dir_split_cph_rel"],
            "qc_iso_gain_w": qc_iso_gain_w,
            "qc_k1_c8": qc_k1_c8,
            "qc_k3_c8": qc_k3_c8,
            "hu_k3_c8_mean": hu_k3_c8,
            "poi_k3_c8_mean": poi_k3_c8,
        },
    )

    return (
        {
            "A1_qc_2_1": {
                "N": dec_qc21["N"],
                "L": L_qc21,
                "E": dec_qc21["E"],
                "F": dec_qc21["F"],
                "n_tets": dec_qc21["n_tets"],
                "euler_chi": dec_qc21["euler_chi"],
                "all_faces_2_opposite_tets": dec_qc21["all_faces_have_2_opposite_tets"],
                "tie_break_canon_tet_set_equal_1e5_vs_1e6": qc21_tie_canon_eq,
                "min_vol": dec_qc21["min_vol"],
                "vol_err": dec_qc21["vol_err"],
                "d1d0_err": dec_qc21["d1d0_err"],
                "nullity": nullity21,
                "expected_nullity_N_plus_2": expected_null21,
                "max_zero_eval": max_zero21,
                "first_nz_eval": float(nz21[0]),
                "w2_gap_13_over_12": gap21,
                "w_gap_13_over_12": w_gap21,
                "first12_w2_spread": w2_spread21,
                "min_proj_in_V12": min_proj12,
                "min_sv_raw_T12_in_V12": min_sv_raw12,
                "min_principal_angle_cos_V12": min_principal_cos12,
                "max_raw_pol_overlap": max_pol_ov21,
                "lanczos_vs_dense_eigh_psiB_vec_err": psiB_vec_err21,
                "lanczos_vs_dense_eigh_psi8_full_vec_err": psi8_full_vec_err21,
                "lanczos_vs_dense_eigh_complex_C8_err": C8_complex_err21,
                "predicates": {
                    "topo_and_tie_ok": a1_topo_ok,
                    "cohom_and_12mode_multiplet_ok": a1_cohom_ok,
                    "lanczos_vs_dense_eigh_cert_ok": a1_lan_ok,
                },
            },
            "A2_qc_3_2_matched_comparison": {
                "N": N32,
                "L": L_qc32,
                "E": dec_qc32["E"],
                "F": dec_qc32["F"],
                "n_tets": dec_qc32["n_tets"],
                "euler_chi": dec_qc32["euler_chi"],
                "all_faces_2_opposite_tets": dec_qc32["all_faces_have_2_opposite_tets"],
                "tie_break_canon_tet_set_equal_1e5_vs_1e6": qc32_tie_canon_eq,
                "min_vol": dec_qc32["min_vol"],
                "vol_err": dec_qc32["vol_err"],
                "min_pair_dist": qc32_min_r,
                "approximant_S_max_box_grid_n2_le_9": qc32_S_low_max,
                "approximant_S_max_box_grid_axial_n8": qc32_S_axial_n8,
                "qc32_maxwell_modes": em_qc32,
                "qc32_maxwell_diag": dg_qc32,
                "yee_matched_k_dir_split": yee_split_qc,
                "qc32_iso_gain_w_vs_yee": qc_iso_gain_w,
                "qc32_iso_gain_cph_vs_yee": qc_iso_gain_cph,
                "hu_realizations_matched_N_L": hu_records,
                "poisson_realizations_matched_N_L": poi_records,
                "hu_control_k1_abs_C8_mean": hu_k1_c8,
                "hu_control_k3_abs_C8_mean": hu_k3_c8,
                "poisson_control_k1_abs_C8_mean": poi_k1_c8,
                "poisson_control_k3_abs_C8_mean": poi_k3_c8,
                "max_control_lan_120_180_t8_diff": max_ctrl_lan_diff,
                "predicates": {
                    "qc_topo_and_tie_ok": a2_qc_topo_ok,
                    "controls_topo_ok": a2_ctrl_topo_ok,
                    "hu_controls_converged_stealthy": a2_hu_cert_ok,
                    "maxwell_numerics_and_lanczos_ok": a2_maxwell_ok,
                    "isotropy_and_coherence_beats_matched_controls": a2_iso_coh_ok,
                },
            },
        },
        P_qc32,
        L_qc32,
        dec_qc32,
        hu_clouds[0],
        hu_decs[0],
        poi_clouds[0],
        poi_decs[0],
    )


# ==============================================================================
# Section B: Unified 3D 1/R Coulomb Law from the EXACT SAME (d_0, W_1) Operator
# ==============================================================================


def ewald_3d_coulomb(r_vecs, L, alpha=None, n_real=4, n_rec=5):
    """Exact 3D periodic Coulomb Green's function (-Delta G = delta - 1/L^3)."""
    if alpha is None:
        alpha = 2.0 / L
    pts_r = np.atleast_2d(np.asarray(r_vecs, dtype=np.float64))
    M = pts_r.shape[0]
    rng_r = np.arange(-n_real, n_real + 1)
    sh_r = np.stack(np.meshgrid(rng_r, rng_r, rng_r, indexing="ij"), axis=-1).reshape(-1, 3) * L
    val = np.zeros(M, dtype=np.float64)
    for sh in sh_r:
        d = np.linalg.norm(pts_r + sh[None, :], axis=1)
        val += erfc(alpha * d) / (4.0 * math.pi * d)
    val -= 1.0 / (4.0 * alpha * alpha * (L**3))
    rng_k = np.arange(-n_rec, n_rec + 1)
    nk = np.stack(np.meshgrid(rng_k, rng_k, rng_k, indexing="ij"), axis=-1).reshape(-1, 3)
    nk = nk[np.any(nk != 0, axis=1)]
    kvecs = (2.0 * math.pi / L) * nk
    k2 = np.sum(kvecs**2, axis=1)
    wk = (1.0 / (L**3)) * np.exp(-k2 / (4.0 * alpha * alpha)) / k2
    val += np.cos(pts_r @ kvecs.T) @ wk
    return val


def ewald_3d_general_beta(r_vecs, L, beta, alpha=None, n_real=3, n_rec=4):
    """
    Exact generalized 3D periodic Green's function for (-Delta)^(beta/2):
      G_per^(beta)(r) = (1 / L^3) sum_{k != 0} e^{i k.r} / |k|^beta
    whose short-distance singularity is C(beta) / r^(3 - beta) (exact 1/r at beta=2).
    Computed via exact Mellin-Ewald split for non-circular exponent inference.
    """
    if alpha is None:
        alpha = 2.0 / L
    pts_r = np.atleast_2d(np.asarray(r_vecs, dtype=np.float64))
    M = pts_r.shape[0]
    a2 = alpha * alpha
    rng_r = np.arange(-n_real, n_real + 1)
    sh_r = np.stack(np.meshgrid(rng_r, rng_r, rng_r, indexing="ij"), axis=-1).reshape(-1, 3) * L
    s_real = 0.5 * (3.0 - beta)
    pref_real = float(gamma(s_real)) / ((math.pi**1.5) * (2.0**beta) * float(gamma(0.5 * beta)))
    val = np.zeros(M, dtype=np.float64)
    for sh in sh_r:
        d = np.linalg.norm(pts_r + sh[None, :], axis=1)
        val += pref_real * (d ** (beta - 3.0)) * gammaincc(s_real, a2 * d * d)
    val -= ((4.0 * a2) ** (-0.5 * beta)) / ((L**3) * float(gamma(0.5 * beta + 1.0)))
    rng_k = np.arange(-n_rec, n_rec + 1)
    nk = np.stack(np.meshgrid(rng_k, rng_k, rng_k, indexing="ij"), axis=-1).reshape(-1, 3)
    nk = nk[np.any(nk != 0, axis=1)]
    kvecs = (2.0 * math.pi / L) * nk
    k2 = np.sum(kvecs**2, axis=1)
    kmag = np.sqrt(k2)
    wk = (1.0 / (L**3)) * (kmag ** (-beta)) * gammaincc(0.5 * beta, k2 / (4.0 * a2))
    val += np.cos(pts_r @ kvecs.T) @ wk
    return val


def eval_unified_coulomb_from_L0(pts, L, L0_dense, vertex_vols, do_beta_opt=True):
    """
    Evaluate 3D periodic Coulomb law on L_0 = G^T G:
      - Verifies L_0 pseudoinverse nullspace (exactly 1 zero mode) & solve residual.
      - Solves with dual-volume-weighted uniform neutralization (rho_v = delta_{v,s} - V_v / L^3)
        matching continuum Ewald uniform-volume background, plus compares vertex-uniform
        neutralization and neutral dipole pairs.
      - Non-circular generalized-Ewald direct exponent optimization beta* (p* = -(3 - beta*))
        on r in [2.0, 0.48*L] without subtracting 1/(4*pi*r).
      - Genuine pointwise relative RMS normalized by 1/(4*pi*r).
      - Matched narrow radial sub-shells [1.70, 2.15], [2.15, 2.60], [2.60, 3.05], [3.05, 3.55]
        with full bin pair counts and per-source mean +/- std across 24 sources.
    """
    N = len(pts)
    evals, evecs = np.linalg.eigh(L0_dense)
    zero_mask = np.abs(evals) < 1e-10
    n_zero = int(np.sum(zero_mask))
    max_zero = float(np.max(np.abs(evals[zero_mask]))) if n_zero > 0 else float("inf")
    first_nz = float(evals[n_zero]) if n_zero < N else 0.0
    L0_pinv = (evecs[:, 1:] * (1.0 / evals[1:])) @ evecs[:, 1:].T

    # Check exact solve residual for dual-volume-weighted neutralized source at vertex 0
    v_vol_sum = float(np.sum(vertex_vols))
    v_vol_sum_err = abs(v_vol_sum - (L**3))
    v_norm = vertex_vols / v_vol_sum
    rhs0 = -v_norm.copy()
    rhs0[0] += 1.0
    phi0 = L0_pinv @ rhs0
    pinv_resid = float(np.linalg.norm(L0_dense @ phi0 - rhs0) / np.linalg.norm(rhs0))

    # Generalized IR spectral exponent of M_0^(-1/2) L_0 M_0^(-1/2) (shells 1->2, 1->3)
    inv_sV = 1.0 / np.sqrt(vertex_vols)
    L0_vol_norm = (inv_sV[:, None] * L0_dense) * inv_sV[None, :]
    ev_vn = np.linalg.eigvalsh(L0_vol_norm)
    k1 = 2.0 * math.pi / L
    s1 = float(np.mean(ev_vn[1:7]))
    s2 = float(np.mean(ev_vn[7:19]))
    ir_eps_shell1 = s1 / (k1 * k1)
    ir_beta_12 = math.log(s2 / s1) / math.log(math.sqrt(2.0))

    srcs = np.linspace(0, N - 1, 24, dtype=int)
    r_max_fit = 0.48 * L

    # Collect pairs across [1.4, r_max_fit] using dual-volume-weighted neutralization
    dr_l, r_l, gd_vol_l, gd_vtx_l, ge_l, sid_l = [], [], [], [], [], []
    for s in srcs:
        rhs_v = -v_norm.copy()
        rhs_v[s] += 1.0
        phi_v = L0_pinv @ rhs_v
        phi_u = L0_pinv[:, s]
        dr = pts - pts[s]
        dr -= L * np.round(dr / L)
        r = np.linalg.norm(dr, axis=1)
        m = (r >= 1.4) & (r <= r_max_fit)
        dr_l.append(dr[m])
        r_l.append(r[m])
        gd_vol_l.append(phi_v[m])
        gd_vtx_l.append(phi_u[m])
        ge_l.append(ewald_3d_coulomb(dr[m], L, n_real=4, n_rec=5))
        sid_l.append(np.full(int(np.sum(m)), int(s), dtype=np.int64))

    dr_all = np.vstack(dr_l)
    r_all = np.concatenate(r_l)
    gd_vol = np.concatenate(gd_vol_l)
    gd_vtx = np.concatenate(gd_vtx_l)
    ge_all = np.concatenate(ge_l)
    sid_all = np.concatenate(sid_l)

    # Fit on far-field window r in [2.0, 0.48*L] (eliminating 1-bond cusp smoothing)
    m_far = r_all >= 2.0
    X_far = np.column_stack([ge_all[m_far], np.ones(int(np.sum(m_far)), dtype=np.float64)])
    a_vol, b_vol = np.linalg.lstsq(X_far, gd_vol[m_far], rcond=None)[0]
    a_vtx, b_vtx = np.linalg.lstsq(X_far, gd_vtx[m_far], rcond=None)[0]
    eps_eff_vol = float(1.0 / a_vol)
    eps_eff_vtx = float(1.0 / a_vtx)

    # Genuine pointwise relative error vs 1/(4*pi*r) on [2.0, 0.48*L]
    coul_scale_far = a_vol / (4.0 * math.pi * r_all[m_far])
    pt_err_far = (gd_vol[m_far] - (a_vol * ge_all[m_far] + b_vol)) / coul_scale_far
    pt_rms_far = float(np.sqrt(np.mean(pt_err_far**2)))
    pt_med_far = float(np.median(np.abs(pt_err_far)))

    # Neutral dipole check (ZERO background charge, ZERO additive constant!)
    dip_d, dip_e = [], []
    for k in range(12):
        s1_i = int(srcs[2 * k])
        s2_i = int(srcs[2 * k + 1])
        dr1 = pts - pts[s1_i]
        dr1 -= L * np.round(dr1 / L)
        r1 = np.linalg.norm(dr1, axis=1)
        dr2 = pts - pts[s2_i]
        dr2 -= L * np.round(dr2 / L)
        r2 = np.linalg.norm(dr2, axis=1)
        md = (r1 >= 2.0) & (r2 >= 2.0)
        if np.any(md):
            dip_d.append(L0_pinv[md, s1_i] - L0_pinv[md, s2_i])
            dip_e.append(
                ewald_3d_coulomb(dr1[md], L, n_real=4, n_rec=5)
                - ewald_3d_coulomb(dr2[md], L, n_real=4, n_rec=5)
            )
    dip_d = np.concatenate(dip_d)
    dip_e = np.concatenate(dip_e)
    a_dip = float(np.dot(dip_d, dip_e) / np.dot(dip_e, dip_e))
    eps_eff_dip = float(1.0 / a_dip)

    # NON-CIRCULAR direct generalized Mellin-Ewald beta* optimization on r in [2.0, 0.48*L]
    beta_star = None
    p_star = None
    if do_beta_opt:
        dr_far = dr_all[m_far]
        gd_far = gd_vol[m_far]

        def ssr_beta(beta):
            ge_b = ewald_3d_general_beta(dr_far, L, beta=beta, n_real=3, n_rec=4)
            Xb = np.column_stack([ge_b, np.ones(len(ge_b), dtype=np.float64)])
            cb = np.linalg.lstsq(Xb, gd_far, rcond=None)[0]
            e = gd_far - Xb @ cb
            return float(np.dot(e, e))

        opt = minimize_scalar(ssr_beta, bounds=(1.5, 2.5), method="bounded", options={"xatol": 5e-4})
        beta_star = float(opt.x)
        p_star = -(3.0 - beta_star)

    # Matched narrow radial sub-shells directional Coulomb isotropy (unmixing r and direction!)
    # Explicitly covers Cubic exact body diagonals (1,1,1) at r=1.732 and (2,2,2) at r=3.464,
    # as well as exact matched radius r=3.0 ((3,0,0) vs (2,2,1))!
    X_all = np.column_stack([ge_all, np.ones(len(ge_all), dtype=np.float64)])
    a_sh, b_sh = np.linalg.lstsq(X_all, gd_vol, rcond=None)[0]
    res_rel_all = (gd_vol - (a_sh * ge_all + b_sh)) / (a_sh / (4.0 * math.pi * r_all))
    cax_all = np.max(np.abs(dr_all), axis=1) / r_all

    shell_edges = [(1.70, 2.15), (2.15, 2.60), (2.60, 3.05), (3.05, 3.55)]
    subshells = []
    populated_abs_diffs = []
    for lo, hi in shell_edges:
        mb = (r_all >= lo) & (r_all < hi)
        m_ax = mb & (cax_all > 0.90)
        m_dg = mb & (cax_all < 0.72)
        n_ax = int(np.sum(m_ax))
        n_dg = int(np.sum(m_dg))
        if n_ax > 0 and n_dg > 0:
            mean_ax = float(np.mean(res_rel_all[m_ax]))
            mean_dg = float(np.mean(res_rel_all[m_dg]))
            mean_r_ax = float(np.mean(r_all[m_ax]))
            mean_r_dg = float(np.mean(r_all[m_dg]))
            diff = mean_ax - mean_dg
            src_diffs = []
            for s in srcs:
                ms_ax = m_ax & (sid_all == s)
                ms_dg = m_dg & (sid_all == s)
                if np.any(ms_ax) and np.any(ms_dg):
                    src_diffs.append(float(np.mean(res_rel_all[ms_ax]) - np.mean(res_rel_all[ms_dg])))
            src_std = float(np.std(src_diffs)) if len(src_diffs) > 1 else 0.0
            populated_abs_diffs.append(abs(diff))
            subshells.append(
                {
                    "r_range": [lo, hi],
                    "n_ax": n_ax,
                    "n_dg": n_dg,
                    "mean_r_ax": mean_r_ax,
                    "mean_r_dg": mean_r_dg,
                    "mean_ax_rel": mean_ax,
                    "mean_dg_rel": mean_dg,
                    "ax_minus_dg": diff,
                    "per_source_std": src_std,
                    "n_sources_with_both": len(src_diffs),
                }
            )
        else:
            subshells.append({"r_range": [lo, hi], "n_ax": n_ax, "n_dg": n_dg, "populated": False})

    # Radius-controlled tight shell r in [2.90, 3.10] across 96 sources!
    # On Cubic 8^3, axial=(3,0,0) and diagonal=(2,2,1) lie at IDENTICAL radius r=3.000000
    # (zero radial confounding!). On QC/HU/Poisson, mean_r_ax and mean_r_dg match within ~0.01!
    srcs96 = np.linspace(0, N - 1, 96, dtype=int)
    ax96_res, dg96_res, ax96_r, dg96_r, src96_diffs = [], [], [], [], []
    for s in srcs96:
        rhs_v = -v_norm.copy()
        rhs_v[s] += 1.0
        phi_v = L0_pinv @ rhs_v
        dr = pts - pts[s]
        dr -= L * np.round(dr / L)
        r = np.linalg.norm(dr, axis=1)
        m3 = (r >= 2.90) & (r <= 3.10)
        if not np.any(m3):
            continue
        dr3 = dr[m3]
        r3 = r[m3]
        c3 = np.max(np.abs(dr3), axis=1) / r3
        ma = c3 > 0.90
        md = c3 < 0.72
        if not (np.any(ma) or np.any(md)):
            continue
        ge3 = ewald_3d_coulomb(dr3, L, n_real=4, n_rec=5)
        res3 = (phi_v[m3] - (a_sh * ge3 + b_sh)) / (a_sh / (4.0 * math.pi * r3))
        if np.any(ma):
            ax96_res.append(res3[ma])
            ax96_r.append(r3[ma])
        if np.any(md):
            dg96_res.append(res3[md])
            dg96_r.append(r3[md])
        if np.any(ma) and np.any(md):
            src96_diffs.append(float(np.mean(res3[ma]) - np.mean(res3[md])))
    ax96_res = np.concatenate(ax96_res)
    dg96_res = np.concatenate(dg96_res)
    ax96_r = np.concatenate(ax96_r)
    dg96_r = np.concatenate(dg96_r)
    r3_shell = {
        "r_range": [2.90, 3.10],
        "n_sources_sampled": 96,
        "n_ax": int(len(ax96_res)),
        "n_dg": int(len(dg96_res)),
        "mean_r_ax": float(np.mean(ax96_r)),
        "mean_r_dg": float(np.mean(dg96_r)),
        "abs_mean_r_diff": abs(float(np.mean(ax96_r)) - float(np.mean(dg96_r))),
        "mean_ax_rel": float(np.mean(ax96_res)),
        "mean_dg_rel": float(np.mean(dg96_res)),
        "ax_minus_dg": float(np.mean(ax96_res) - np.mean(dg96_res)),
        "abs_ax_minus_dg": abs(float(np.mean(ax96_res) - np.mean(dg96_res))),
        "per_source_std": float(np.std(src96_diffs)) if len(src96_diffs) > 1 else 0.0,
        "n_sources_with_both": len(src96_diffs),
    }

    mean_within_shell_bias = float(np.mean(populated_abs_diffs)) if populated_abs_diffs else float("nan")
    max_within_shell_bias = float(np.max(populated_abs_diffs)) if populated_abs_diffs else float("nan")

    return {
        "N": N,
        "L": L,
        "vertex_vol_sum_err": v_vol_sum_err,
        "n_zero_evals": n_zero,
        "max_zero_eval": max_zero,
        "first_nz_eval": first_nz,
        "pinv_solve_rel_resid": pinv_resid,
        "n_pairs_far": int(np.sum(m_far)),
        "eps_eff_vol_neutral": eps_eff_vol,
        "eps_eff_vtx_neutral": eps_eff_vtx,
        "eps_eff_neutral_dipole": eps_eff_dip,
        "bg_neutralization_eps_diff": abs(eps_eff_vol - eps_eff_vtx),
        "pointwise_rel_rms_far": pt_rms_far,
        "pointwise_rel_median_far": pt_med_far,
        "noncircular_generalized_ewald_beta_star": beta_star,
        "noncircular_1_over_R_exponent_p_star": p_star,
        "ir_volume_weighted_eps_shell1": ir_eps_shell1,
        "ir_volume_weighted_beta_12": ir_beta_12,
        "radius_controlled_r3_shell": r3_shell,
        "matched_radial_subshells": subshells,
        "mean_within_shell_dir_bias": mean_within_shell_bias,
        "max_within_shell_dir_bias": max_within_shell_bias,
    }


def run_section_b_unified_coulomb(checks, P_qc32, L_qc32, dec_qc32, P_hu, dec_hu, P_poi, dec_poi):
    print("\n=== Section B: Unified 3D 1/R Coulomb Law from EXACT SAME (d_0, W_1) Operator ===")

    # 1) Independently certify Ewald beta=2, generalized Mellin-Ewald alpha-invariance,
    #    and real/reciprocal cutoff convergence (3,4) vs (5,6) across BOTH Coulomb AND beta in {1.7,2.0,2.3}!
    r_test = np.array([[1.2, 0.4, -0.7], [2.5, 2.5, 2.5], [3.9, 0.1, 0.2], [0.0, 0.0, 3.0]], dtype=np.float64)
    e_34 = ewald_3d_coulomb(r_test, L_qc32, alpha=2.0 / L_qc32, n_real=3, n_rec=4)
    e_56 = ewald_3d_coulomb(r_test, L_qc32, alpha=2.0 / L_qc32, n_real=5, n_rec=6)
    ewald_cutoff_err = float(np.max(np.abs(e_34 - e_56)))

    e_b2_ref = ewald_3d_coulomb(r_test, L_qc32, alpha=2.0 / L_qc32, n_real=4, n_rec=5)
    e_b2_gen = ewald_3d_general_beta(r_test, L_qc32, beta=2.0, alpha=2.0 / L_qc32, n_real=4, n_rec=5)
    gen_beta2_match_err = float(np.max(np.abs(e_b2_ref - e_b2_gen)))

    gen_alpha_err = 0.0
    gen_cutoff_err = 0.0
    for b_t in (1.7, 2.0, 2.3):
        ga = ewald_3d_general_beta(r_test, L_qc32, beta=b_t, alpha=1.7 / L_qc32, n_real=4, n_rec=5)
        gb = ewald_3d_general_beta(r_test, L_qc32, beta=b_t, alpha=2.5 / L_qc32, n_real=4, n_rec=5)
        gen_alpha_err = max(gen_alpha_err, float(np.max(np.abs(ga - gb))))
        g34 = ewald_3d_general_beta(r_test, L_qc32, beta=b_t, alpha=2.0 / L_qc32, n_real=3, n_rec=4)
        g56 = ewald_3d_general_beta(r_test, L_qc32, beta=b_t, alpha=2.0 / L_qc32, n_real=5, n_rec=6)
        gen_cutoff_err = max(gen_cutoff_err, float(np.max(np.abs(g34 - g56))))

    def build_L0(dec):
        G = diags(np.sqrt(dec["W1"])) @ dec["d0"]
        return (G.T @ G).toarray()

    coul_qc = eval_unified_coulomb_from_L0(P_qc32, L_qc32, build_L0(dec_qc32), dec_qc32["vertex_vols"], do_beta_opt=True)
    coul_hu = eval_unified_coulomb_from_L0(P_hu, L_qc32, build_L0(dec_hu), dec_hu["vertex_vols"], do_beta_opt=True)
    coul_poi = eval_unified_coulomb_from_L0(P_poi, L_qc32, build_L0(dec_poi), dec_poi["vertex_vols"], do_beta_opt=True)

    # Nearest-neighbor 3D Cubic lattice comparator at unit density (N=512, L=8.0, a=1.0)
    Lc = 8.0
    g = np.arange(8, dtype=np.float64)
    P_cub = np.stack(np.meshgrid(g, g, g, indexing="ij"), axis=-1).reshape(-1, 3)
    N_c = len(P_cub)
    L0_cub = np.zeros((N_c, N_c), dtype=np.float64)
    for ix in range(8):
        for iy in range(8):
            for iz in range(8):
                u = ix * 64 + iy * 8 + iz
                L0_cub[u, u] = 6.0
                for dx, dy, dz in [(1, 0, 0), (-1, 0, 0), (0, 1, 0), (0, -1, 0), (0, 0, 1), (0, 0, -1)]:
                    v = ((ix + dx) % 8) * 64 + ((iy + dy) % 8) * 8 + ((iz + dz) % 8)
                    L0_cub[u, v] = -1.0
    coul_cub = eval_unified_coulomb_from_L0(P_cub, Lc, L0_cub, np.ones(N_c, dtype=np.float64), do_beta_opt=False)

    b1_ewald_ok = (
        ewald_cutoff_err < 1e-13
        and gen_cutoff_err < 1e-13
        and gen_beta2_match_err < 1e-13
        and gen_alpha_err < 1e-13
    )
    b1_pinv_ok = all(
        c["n_zero_evals"] == 1
        and c["max_zero_eval"] < 1e-12
        and c["pinv_solve_rel_resid"] < 1e-12
        and c["vertex_vol_sum_err"] < 1e-11
        for c in (coul_qc, coul_hu, coul_poi, coul_cub)
    )
    b1_qc_coul_ok = (
        0.92 < coul_qc["eps_eff_vol_neutral"] < 1.05
        and 0.92 < coul_qc["eps_eff_neutral_dipole"] < 1.05
        and abs(coul_qc["noncircular_1_over_R_exponent_p_star"] + 1.0) < 0.08
        and coul_qc["pointwise_rel_rms_far"] < 0.04
    )
    b1_qc_rms_beats_poi = coul_qc["pointwise_rel_rms_far"] < 0.60 * coul_poi["pointwise_rel_rms_far"]
    qc_r3 = coul_qc["radius_controlled_r3_shell"]
    cub_r3 = coul_cub["radius_controlled_r3_shell"]
    hu_r3 = coul_hu["radius_controlled_r3_shell"]
    poi_r3 = coul_poi["radius_controlled_r3_shell"]
    b1_qc_iso_ok = (
        qc_r3["abs_mean_r_diff"] < 0.03
        and cub_r3["abs_mean_r_diff"] < 1e-12
        and qc_r3["abs_ax_minus_dg"] < 0.015
        and qc_r3["abs_ax_minus_dg"] < 0.25 * cub_r3["abs_ax_minus_dg"]
    )
    b1_pass = b1_ewald_ok and b1_pinv_ok and b1_qc_coul_ok and b1_qc_rms_beats_poi and b1_qc_iso_ok

    record_check(
        checks,
        "B1_unified_noncircular_3D_coulomb_from_same_light_operator",
        b1_pass,
        f"Ewald cert: cutoff(coul/gen)={ewald_cutoff_err:.1e}/{gen_cutoff_err:.1e}, gen_b2={gen_beta2_match_err:.1e}, "
        f"alpha_inv={gen_alpha_err:.1e}; L0 pinv resid={coul_qc['pinv_solve_rel_resid']:.1e} "
        f"(n_zero={coul_qc['n_zero_evals']}, vol_sum_err={coul_qc['vertex_vol_sum_err']:.1e}); "
        f"SAME (d0,W1) on QC 3/2: eps_eff(vol)={coul_qc['eps_eff_vol_neutral']:.4f} "
        f"(dipole={coul_qc['eps_eff_neutral_dipole']:.4f}), NON-CIRCULAR p*={coul_qc['noncircular_1_over_R_exponent_p_star']:.4f} "
        f"(beta*={coul_qc['noncircular_generalized_ewald_beta_star']:.4f}), "
        f"pointwise rel RMS={coul_qc['pointwise_rel_rms_far']*100:.2f}% "
        f"(HU={coul_hu['pointwise_rel_rms_far']*100:.2f}%, Poi={coul_poi['pointwise_rel_rms_far']*100:.2f}%); "
        f"radius-controlled r in [2.90,3.10] dir bias: QC={qc_r3['abs_ax_minus_dg']*100:.2f}% "
        f"(dr={qc_r3['abs_mean_r_diff']:.3f}, n={qc_r3['n_ax']}/{qc_r3['n_dg']}) vs "
        f"Cubic={cub_r3['abs_ax_minus_dg']*100:.2f}% (dr={cub_r3['abs_mean_r_diff']:.1e}, exact r=3.0) "
        f"(HU={hu_r3['abs_ax_minus_dg']*100:.2f}%, Poi={poi_r3['abs_ax_minus_dg']*100:.2f}%)",
        metric={
            "qc_eps_eff_vol": coul_qc["eps_eff_vol_neutral"],
            "qc_noncircular_p_star": coul_qc["noncircular_1_over_R_exponent_p_star"],
            "qc_pointwise_rel_rms_far": coul_qc["pointwise_rel_rms_far"],
            "qc_r3_dir_bias": qc_r3["abs_ax_minus_dg"],
            "cub_r3_dir_bias": cub_r3["abs_ax_minus_dg"],
        },
    )

    return {
        "ewald_cutoff_34_vs_56_err": ewald_cutoff_err,
        "generalized_ewald_cutoff_34_vs_56_err": gen_cutoff_err,
        "generalized_ewald_beta2_match_err": gen_beta2_match_err,
        "generalized_ewald_alpha_invariance_err": gen_alpha_err,
        "qc_3_2_coulomb": coul_qc,
        "stealthy_hu_matched_N_L_coulomb": coul_hu,
        "poisson_matched_N_L_coulomb": coul_poi,
        "cubic_nn_unit_density_coulomb": coul_cub,
        "predicates": {
            "ewald_and_generalized_mellin_certified": b1_ewald_ok,
            "pinv_nullspace_residual_and_vol_sum_certified": b1_pinv_ok,
            "same_d0_W1_yields_unit_eps_and_noncircular_1_over_R": b1_qc_coul_ok,
            "qc_coulomb_rms_beats_poisson": b1_qc_rms_beats_poi,
            "qc_radius_controlled_r3_isotropy_beats_cubic": b1_qc_iso_ok,
        },
    }


# ==============================================================================
# Section C: Edge-Orientation-Invariant Deterministic Symplectic Parametric
#            Resonance Toy Model on QC 3/2 (0 RNG, Exact Local Gauss Law)
# ==============================================================================


def run_section_c_symplectic_pair_threshold(checks, P_qc32, L_qc32, dec_qc32):
    """
    Strictly positive-stiffness, globally bounded-below (H >= 0), separable,
    edge-orientation-invariant and vertex-relabeling-invariant classical symplectic
    toy model on QC 3/2:

      H(psi_D, psi_B, s, pi_s) =
          0.5 * sum_e psi_D[e]^2 * (1 + eps_c * tanh(alpha * s[e]^2))
        + 0.5 * ||psi_B||^2
        + 0.5 * ||pi_s||^2 + 0.5 * Omega0^2 * ||s||^2 + 0.5 * kappa_q * ||G^T s||^2

    Properties:
      - Zero static/DC tachyonic buckling at any field amplitude (1 + eps_c tanh >= 1).
      - Exact edge-flip & vertex-relabeling invariance (explicitly tested to < 1e-13!).
      - Effective electric field E = dH/d(psi_D), covariant polarization 1-cochain
        P = psi_D - E = -eps_c tanh(alpha s^2) psi_D, bound charge rho_bound = -G^T P:
        exact pointwise local Gauss law ||G^T E - rho_bound||_inf ~ 1e-15 at EVERY step!
      - Finite-time two-sided parametric amplification through T=60 when photon
        frequency matches dressed gap — tested BOTH at fixed spatial preparation
        (two-sided Omega0 sweep) AND at fixed Omega0 (k1, k2, k3 sweep at fixed bare
        EM energy H_EM_0=50; does NOT locate an exact analytic Floquet boundary).
    """
    print("\n=== Section C: Orientation-Invariant Symplectic Parametric Amplification on QC 3/2 (0 RNG) ===")
    d0, d1, W1, W2 = dec_qc32["d0"], dec_qc32["d1"], dec_qc32["W1"], dec_qc32["W2"]
    sW1 = np.sqrt(W1)
    G = (diags(sW1) @ d0).tocsr()
    B = (diags(np.sqrt(W2)) @ d1 @ diags(1.0 / sW1)).tocsr()
    N = dec_qc32["N"]
    E_n = dec_qc32["E"]
    L0_dense = (G.T @ G).toarray()
    ev_L0, vec_L0 = np.linalg.eigh(L0_dense)
    L0_pinv = (vec_L0[:, 1:] * (1.0 / ev_L0[1:])) @ vec_L0[:, 1:].T
    L0_pin = (G.T @ G).tocsc()[1:, 1:]
    H_harm = build_harmonic_basis_3d(dec_qc32, G, L0_pin)

    # Real normalized divergence-free standing waves at k1=(1,0,0), k2=(2,0,0), k3=(3,0,0)
    modes = {}
    for tag, nvec in [("k1", (1, 0, 0)), ("k2", (2, 0, 0)), ("k3", (3, 0, 0))]:
        kvec = (2.0 * math.pi / L_qc32) * np.array(nvec, dtype=np.float64)
        v_c = project_transverse_plane_wave(dec_qc32, G, L0_pin, H_harm, kvec, np.array([0.0, 1.0, 0.0]))
        v0 = np.real(v_c).copy()
        v0 /= np.linalg.norm(v0)
        modes[tag] = (v0, float(np.linalg.norm(B @ v0)))

    v1, w1 = modes["k1"]
    v2, w2 = modes["k2"]
    v3, w3 = modes["k3"]

    # Deterministic, orientation-covariant, vertex-relabeling-invariant charge-carrying seed:
    # phi_seed(r_v) depends ONLY on physical coordinates; s0 = delta0 * G @ phi_seed / ||G @ phi_seed||
    # lies 100% in the charge-carrying subspace im(G)!
    phi_seed = np.cos(2.0 * math.pi * P_qc32[:, 0] / L_qc32) + 0.5 * np.cos(2.0 * math.pi * P_qc32[:, 1] / L_qc32)
    phi_seed -= np.mean(phi_seed)
    gs_seed = G @ phi_seed
    s_unit = gs_seed / np.linalg.norm(gs_seed)
    delta_seed = 1e-3
    s0_vec = delta_seed * s_unit

    amp = 10.0  # Identical EM energy H_EM(0) = 50.0 across all runs
    eps_c = 1.0
    alpha_c = 10.0
    kappa_q = 0.02

    def integrate_symplectic(B_op, G_op, pD0, s0_in, Omega0, dt, T_end, check_reversibility=False):
        psi_D = pD0.astype(np.float64).copy()
        psi_B = np.zeros(B_op.shape[0], dtype=np.float64)
        s = s0_in.astype(np.float64).copy()
        pi_s = np.zeros_like(s)

        def obs(pD, pB, sv, ps):
            as2 = alpha_c * (sv * sv)
            th = np.tanh(as2)
            E_eff = pD * (1.0 + eps_c * th)
            P_pol = pD - E_eff
            H_em = 0.5 * float(np.dot(pD, E_eff)) + 0.5 * float(np.dot(pB, pB))
            gt_s = G_op.T @ sv
            H_pair = (
                0.5 * float(np.dot(ps, ps))
                + 0.5 * (Omega0**2) * float(np.dot(sv, sv))
                + 0.5 * kappa_q * float(np.dot(gt_s, gt_s))
            )
            rho_s = -gt_s
            rho_b = -(G_op.T @ P_pol)
            gt_E = G_op.T @ E_eff
            local_gauss_err = float(np.max(np.abs(gt_E - rho_b)))
            div_D = float(np.linalg.norm(G_op.T @ pD))
            return (
                H_em + H_pair,
                H_pair,
                float(np.linalg.norm(rho_s)),
                float(np.linalg.norm(rho_b)),
                abs(float(np.sum(rho_s))),
                abs(float(np.sum(rho_b))),
                local_gauss_err,
                div_D,
            )

        def forces(pD, sv):
            as2 = alpha_c * (sv * sv)
            th = np.tanh(as2)
            sech2 = 1.0 - th * th
            E_eff = pD * (1.0 + eps_c * th)
            f_B = -(B_op @ E_eff)
            gt_s = G_op.T @ sv
            f_s = -eps_c * alpha_c * (pD * pD) * sv * sech2 - (Omega0**2) * sv - kappa_q * (G_op @ gt_s)
            return f_B, f_s

        H0, Hp0, rs0, rb0, srs0, srb0, lg0, div0 = obs(psi_D, psi_B, s, pi_s)
        max_rel_dH = 0.0
        max_pair_frac = Hp0 / H0
        max_rho_s = rs0
        max_rho_b = rb0
        max_abs_sum_rho_s = srs0
        max_abs_sum_rho_b = srb0
        max_local_gauss_err = lg0
        max_div_D = div0
        s_at_peak_pair = s.copy()

        f_B, f_s = forces(psi_D, s)
        nsteps = int(round(T_end / dt))
        snap_t20 = int(round(20.0 / dt))
        snap_t45 = int(round(45.0 / dt))
        e_pair_t20 = None
        e_pair_t45 = None
        H_final = H0
        for step in range(1, nsteps + 1):
            psi_B += 0.5 * dt * f_B
            pi_s += 0.5 * dt * f_s
            psi_D += dt * (B_op.T @ psi_B)
            s += dt * pi_s
            f_B, f_s = forces(psi_D, s)
            psi_B += 0.5 * dt * f_B
            pi_s += 0.5 * dt * f_s

            H, Hp, rs, rb, srs, srb, lg, dD = obs(psi_D, psi_B, s, pi_s)
            H_final = H
            max_rel_dH = max(max_rel_dH, abs(H - H0) / H0)
            pf = Hp / H0
            if pf > max_pair_frac:
                max_pair_frac = pf
                s_at_peak_pair = s.copy()
            if step == snap_t20:
                e_pair_t20 = pf
            if step == snap_t45:
                e_pair_t45 = pf
            # Independently update EVERY observable on EVERY step!
            max_rho_s = max(max_rho_s, rs)
            max_rho_b = max(max_rho_b, rb)
            max_abs_sum_rho_s = max(max_abs_sum_rho_s, srs)
            max_abs_sum_rho_b = max(max_abs_sum_rho_b, srb)
            max_local_gauss_err = max(max_local_gauss_err, lg)
            max_div_D = max(max_div_D, dD)

        final_state = (psi_D.copy(), psi_B.copy(), s.copy(), pi_s.copy())
        res = {
            "H0": H0,
            "H_final": H_final,
            "Hpair0_frac": Hp0 / H0,
            "dt": dt,
            "T_end": T_end,
            "max_rel_dH": max_rel_dH,
            "peak_E_pair_frac": max_pair_frac,
            "energy_amplification_gain": max_pair_frac / (Hp0 / H0),
            "peak_rho_s_norm": max_rho_s,
            "peak_rho_bound_norm": max_rho_b,
            "max_abs_sum_rho_s": max_abs_sum_rho_s,
            "max_abs_sum_rho_bound": max_abs_sum_rho_b,
            "max_local_gauss_err": max_local_gauss_err,
            "max_div_D": max_div_D,
        }
        if e_pair_t20 is not None:
            res["E_pair_frac_at_T20"] = e_pair_t20
        if e_pair_t45 is not None:
            res["E_pair_frac_at_T45"] = e_pair_t45

        if check_reversibility:
            # Flip BOTH momenta (psi_B -> -psi_B, pi_s -> -pi_s) and integrate backward,
            # continuing to sample Gauss/neutrality/divergence invariants on EVERY return step!
            psi_B = -psi_B
            pi_s = -pi_s
            f_B, f_s = forces(psi_D, s)
            for _ in range(nsteps):
                psi_B += 0.5 * dt * f_B
                pi_s += 0.5 * dt * f_s
                psi_D += dt * (B_op.T @ psi_B)
                s += dt * pi_s
                f_B, f_s = forces(psi_D, s)
                psi_B += 0.5 * dt * f_B
                pi_s += 0.5 * dt * f_s
                _, _, _, _, srs, srb, lg, dD = obs(psi_D, psi_B, s, pi_s)
                res["max_abs_sum_rho_s"] = max(res["max_abs_sum_rho_s"], srs)
                res["max_abs_sum_rho_bound"] = max(res["max_abs_sum_rho_bound"], srb)
                res["max_local_gauss_err"] = max(res["max_local_gauss_err"], lg)
                res["max_div_D"] = max(res["max_div_D"], dD)
            # Flip both momenta back to compare with (pD0, 0, s0_in, 0)
            psi_B = -psi_B
            pi_s = -pi_s
            psiD_abs = float(np.linalg.norm(psi_D - pD0))
            res["time_rev_psiD_abs_err"] = psiD_abs
            res["time_rev_psiD_rel_err"] = psiD_abs / float(np.linalg.norm(pD0))
            res["time_rev_psiB_abs_err"] = float(np.linalg.norm(psi_B))
            res["time_rev_s_abs_err"] = float(np.linalg.norm(s - s0_in))
            res["time_rev_s_rel_err"] = float(np.linalg.norm(s - s0_in) / np.linalg.norm(s0_in))
            res["time_rev_pi_s_abs_err"] = float(np.linalg.norm(pi_s))

        return res, final_state, s_at_peak_pair

    # 1) FIXED SPATIAL WAVE k2: Two-sided Omega0 detuning scan (ZERO spatial overlap confound!)
    detuning_mults = [0.20, 0.45, 0.72, 0.85, 1.25]
    fixed_k2_scan = {}
    s_peak_res = None
    for mult in detuning_mults:
        Om = mult * w2
        key = f"Om_over_w2_{mult:.2f}"
        r_scan, _, s_pk = integrate_symplectic(B, G, amp * v2, s0_vec, Omega0=Om, dt=0.01, T_end=60.0)
        fixed_k2_scan[key] = r_scan
        if abs(mult - 0.72) < 1e-9:
            s_peak_res = s_pk

    # Compute exact charge-carrying gradient-subspace fraction ||P_{im(G)} s||^2 / ||s||^2 at resonant peak!
    s_grad_proj = G @ (L0_pinv @ (G.T @ s_peak_res))
    charge_subspace_frac_at_peak = float(np.dot(s_grad_proj, s_grad_proj) / np.dot(s_peak_res, s_peak_res))

    # 2) FIXED GAP Omega0 = 0.72 * w2: Multi-k frequency scan (k1, k2, k3 at identical bare EM energy H_EM_0=50!)
    Om_fix = 0.72 * w2
    fixed_Om_k_scan = {}
    for tag, (vk, wk) in [("k1", (v1, w1)), ("k2", (v2, w2)), ("k3", (v3, w3))]:
        r_k, _, _ = integrate_symplectic(B, G, amp * vk, s0_vec, Omega0=Om_fix, dt=0.01, T_end=60.0)
        r_k["w_rms"] = wk
        r_k["w_over_Omega0"] = wk / Om_fix
        fixed_Om_k_scan[tag] = r_k

    # 3) Explicit MACHINE-PRECISION Edge-Reorientation + Vertex-Relabeling Invariance Test!
    # Deterministically flip ~1/3 of all 4,032 edge orientations AND permute all 576 vertices!
    # Run to T = 45.0 inside the active macroscopic parametric growth regime!
    sigma_e = np.where((np.arange(E_n) * 7 + 3) % 3 == 0, -1.0, 1.0)
    # Vertex permutation pi(v) = (173 * v + 29) mod 576 (gcd(173, 576) = 1 -> exact bijection!)
    v_perm = (np.arange(N, dtype=np.int64) * 173 + 29) % N
    v_inv_perm = np.argsort(v_perm)
    P_v = csr_matrix((np.ones(N), (np.arange(N), v_perm)), shape=(N, N))
    S_e = diags(sigma_e)
    # Transformed operators: d0' = S_e d0 P_v^T => G' = S_e G P_v^T, B' = B S_e
    G_tr = (S_e @ G @ P_v.T).tocsr()
    B_tr = (B @ S_e).tocsr()
    # Physical initial state transformed covariantly:
    pD0_tr = sigma_e * (amp * v2)
    phi_seed_tr = phi_seed[v_perm]  # same geometric coordinate function evaluated at relabeled vertices!
    gs_tr = G_tr @ phi_seed_tr
    s0_tr = delta_seed * (gs_tr / np.linalg.norm(gs_tr))

    Om_res = 0.72 * w2
    res_orig_g, st_orig_g, _ = integrate_symplectic(B, G, amp * v2, s0_vec, Omega0=Om_res, dt=0.01, T_end=45.0)
    res_tr_g, st_tr_g, _ = integrate_symplectic(B_tr, G_tr, pD0_tr, s0_tr, Omega0=Om_res, dt=0.01, T_end=45.0)

    # Compare un-permuted endpoint vertex charges and total Hamiltonian at T = 45.0,
    # plus peak polarization-energy fraction through T = 45.0:
    pD_o, _, s_o, _ = st_orig_g
    pD_t, _, s_t, _ = st_tr_g
    rho_s_orig = -(G.T @ s_o)
    rho_s_tr_unperm = (-(G_tr.T @ s_t))[v_inv_perm]
    P_orig = -eps_c * np.tanh(alpha_c * s_o * s_o) * pD_o
    P_tr = -eps_c * np.tanh(alpha_c * s_t * s_t) * pD_t
    rho_b_orig = -(G.T @ P_orig)
    rho_b_tr_unperm = (-(G_tr.T @ P_tr))[v_inv_perm]

    gauge_rho_s_err = float(np.max(np.abs(rho_s_orig - rho_s_tr_unperm)))
    gauge_rho_b_err = float(np.max(np.abs(rho_b_orig - rho_b_tr_unperm)))
    gauge_H_endpoint_err = abs(res_orig_g["H_final"] - res_tr_g["H_final"])
    gauge_Epair_err = abs(res_orig_g["peak_E_pair_frac"] - res_tr_g["peak_E_pair_frac"])

    # 4) Full 4-vector dual-momentum time-reversibility test (T = 45.0 through active resonant growth!)
    rev_res, _, _ = integrate_symplectic(
        B, G, amp * v2, s0_vec, Omega0=Om_res, dt=0.01, T_end=45.0, check_reversibility=True
    )

    # 5) 2nd-order dt refinement (energy, full 4-vector state, AND s-sector) on BOTH resonant & detuned preps!
    def dt_convergence_suite(Om_val, T_conv=45.0):
        r1, st1, _ = integrate_symplectic(B, G, amp * v2, s0_vec, Omega0=Om_val, dt=0.01, T_end=T_conv)
        r2, st2, _ = integrate_symplectic(B, G, amp * v2, s0_vec, Omega0=Om_val, dt=0.005, T_end=T_conv)
        r4, st4, _ = integrate_symplectic(B, G, amp * v2, s0_vec, Omega0=Om_val, dt=0.0025, T_end=T_conv)
        v1_f = np.concatenate(st1)
        v2_f = np.concatenate(st2)
        v4_f = np.concatenate(st4)
        err_12 = float(np.linalg.norm(v1_f - v2_f))
        err_24 = float(np.linalg.norm(v2_f - v4_f))
        s1_f = np.concatenate([st1[2], st1[3]])
        s2_f = np.concatenate([st2[2], st2[3]])
        s4_f = np.concatenate([st4[2], st4[3]])
        serr_12 = float(np.linalg.norm(s1_f - s2_f))
        serr_24 = float(np.linalg.norm(s2_f - s4_f))
        return (
            {
                "T_conv": T_conv,
                "dH_dt001": r1["max_rel_dH"],
                "dH_dt0005": r2["max_rel_dH"],
                "dH_dt00025": r4["max_rel_dH"],
                "dH_ratio_001_0005": r1["max_rel_dH"] / r2["max_rel_dH"],
                "dH_ratio_0005_00025": r2["max_rel_dH"] / r4["max_rel_dH"],
                "full_state_err_dt001_vs_0005": err_12,
                "full_state_err_dt0005_vs_00025": err_24,
                "full_state_order_ratio": err_12 / max(err_24, 1e-30),
                "s_sector_err_dt001_vs_0005": serr_12,
                "s_sector_err_dt0005_vs_00025": serr_24,
                "s_sector_order_ratio": serr_12 / max(serr_24, 1e-30),
            },
            [r1, r2, r4],
        )

    conv_res, conv_res_runs = dt_convergence_suite(0.72 * w2, T_conv=45.0)
    conv_det, conv_det_runs = dt_convergence_suite(1.25 * w2, T_conv=45.0)

    # Extract headline finite-time parametric amplification metrics
    r_low = fixed_k2_scan["Om_over_w2_0.20"]
    r_peak = fixed_k2_scan["Om_over_w2_0.72"]
    r_high = fixed_k2_scan["Om_over_w2_1.25"]
    gain_vs_below_thresh = r_peak["energy_amplification_gain"] / r_high["energy_amplification_gain"]
    gain_vs_low_detune = r_peak["energy_amplification_gain"] / r_low["energy_amplification_gain"]
    k_contrast_below = fixed_Om_k_scan["k2"]["energy_amplification_gain"] / fixed_Om_k_scan["k1"]["energy_amplification_gain"]
    k_contrast_above = fixed_Om_k_scan["k2"]["energy_amplification_gain"] / fixed_Om_k_scan["k3"]["energy_amplification_gain"]

    # Aggregate invariants over 100% of ALL Section C runs (scans, transformed test, reversal fwd+bwd, and dt refinements!)
    all_runs = (
        list(fixed_k2_scan.values())
        + list(fixed_Om_k_scan.values())
        + [res_orig_g, res_tr_g, rev_res]
        + conv_res_runs
        + conv_det_runs
    )
    max_lg_all = max(r["max_local_gauss_err"] for r in all_runs)
    max_divD_all = max(r["max_div_D"] for r in all_runs)
    max_sum_rho_s_all = max(r["max_abs_sum_rho_s"] for r in all_runs)
    max_sum_rho_b_all = max(r["max_abs_sum_rho_bound"] for r in all_runs)

    c1_gauge_ok = (
        gauge_rho_s_err < 1e-13
        and gauge_rho_b_err < 1e-13
        and gauge_H_endpoint_err < 1e-12
        and gauge_Epair_err < 1e-13
        and max_lg_all < 1e-13
        and max_divD_all < 1e-13
        and max_sum_rho_s_all < 1e-13
        and max_sum_rho_b_all < 1e-13
    )
    rev_abs_max = max(
        rev_res["time_rev_psiD_abs_err"],
        rev_res["time_rev_psiB_abs_err"],
        rev_res["time_rev_s_abs_err"],
        rev_res["time_rev_pi_s_abs_err"],
    )
    c1_integrator_ok = (
        3.8 < conv_res["dH_ratio_001_0005"] < 4.2
        and 3.8 < conv_res["full_state_order_ratio"] < 4.2
        and 3.8 < conv_res["s_sector_order_ratio"] < 4.2
        and 3.8 < conv_det["dH_ratio_001_0005"] < 4.2
        and 3.8 < conv_det["full_state_order_ratio"] < 4.2
        and 3.8 < conv_det["s_sector_order_ratio"] < 4.2
        and rev_abs_max < 1e-12
        and rev_res["time_rev_psiD_rel_err"] < 1e-12
        and rev_res["time_rev_s_rel_err"] < 1e-9
    )
    c1_resonance_ok = (
        r_high["energy_amplification_gain"] < 2.0
        and r_peak["energy_amplification_gain"] > 1e4
        and gain_vs_below_thresh > 1e4
        and gain_vs_low_detune > 5.0
        and k_contrast_below > 1e3
        and k_contrast_above > 1e3
        and r_peak["peak_rho_bound_norm"] > 1e-2
        and charge_subspace_frac_at_peak > 0.05
    )
    c1_pass = c1_gauge_ok and c1_integrator_ok and c1_resonance_ok

    record_check(
        checks,
        "C1_qc_3_2_orientation_invariant_symplectic_parametric_amplification",
        c1_pass,
        f"Edge-flip+relabel inv (T=45): |drho_s|={gauge_rho_s_err:.1e}, |drho_b|={gauge_rho_b_err:.1e}, "
        f"|dH(45)|={gauge_H_endpoint_err:.1e}; all-{len(all_runs)}-run local Gauss ||G^T E - rho_b||_inf={max_lg_all:.1e}, "
        f"div(D)={max_divD_all:.1e}, |sum(rho_b)|={max_sum_rho_b_all:.1e}; "
        f"FIXED k2 two-sided detune (H_EM_0=50, T=60): Om=0.20w2 gain={r_low['energy_amplification_gain']:.2f}x, "
        f"Om=0.72w2 PEAK gain={r_peak['energy_amplification_gain']:.0f}x (rho_b={r_peak['peak_rho_bound_norm']:.4f}, "
        f"grad_frac={charge_subspace_frac_at_peak*100:.1f}%), Om=1.25w2 high-gap gain={r_high['energy_amplification_gain']:.2f}x; "
        f"FIXED Om=0.72w2 multi-k: k1={fixed_Om_k_scan['k1']['energy_amplification_gain']:.2f}x, "
        f"k2={fixed_Om_k_scan['k2']['energy_amplification_gain']:.0f}x, k3={fixed_Om_k_scan['k3']['energy_amplification_gain']:.2f}x; "
        f"Verlet 2nd-order full/s-sector (res/det)="
        f"{conv_res['full_state_order_ratio']:.2f}({conv_res['s_sector_order_ratio']:.2f})/"
        f"{conv_det['full_state_order_ratio']:.2f}({conv_det['s_sector_order_ratio']:.2f}), "
        f"T=45 4-vec time-rev abs max={rev_abs_max:.1e} (s_rel={rev_res['time_rev_s_rel_err']:.1e})",
        metric={
            "gauge_rho_b_err": gauge_rho_b_err,
            "gauge_H_endpoint_err": gauge_H_endpoint_err,
            "max_local_gauss_err": max_lg_all,
            "fixed_k2_peak_gain": r_peak["energy_amplification_gain"],
            "fixed_k2_high_gap_gain": r_high["energy_amplification_gain"],
            "fixed_k2_low_detune_gain": r_low["energy_amplification_gain"],
            "fixed_Om_k2_over_k1": k_contrast_below,
            "fixed_Om_k2_over_k3": k_contrast_above,
            "charge_subspace_frac_at_peak": charge_subspace_frac_at_peak,
        },
    )

    return {
        "model_scope": (
            "Classical deterministic edge-orientation-invariant positive-stiffness symplectic "
            "finite-time parametric wave-to-polarization amplification toy model on QC 3/2 "
            "(finite-time scans do NOT locate an exact analytic Floquet instability boundary; "
            "NOT quantized QED pair creation and NOT localized persistent solitons)"
        ),
        "params": {
            "amp": amp,
            "H_EM_0": 0.5 * amp * amp,
            "eps_c": eps_c,
            "alpha_c": alpha_c,
            "kappa_q": kappa_q,
            "delta_seed": delta_seed,
            "w1_rms": w1,
            "w2_rms": w2,
            "w3_rms": w3,
        },
        "gauge_and_relabeling_invariance_test": {
            "T_end": 45.0,
            "n_edges_flipped": int(np.sum(sigma_e < 0)),
            "n_vertices_permuted": N,
            "orig_peak_rho_bound_norm": res_orig_g["peak_rho_bound_norm"],
            "max_abs_rho_s_diff": gauge_rho_s_err,
            "max_abs_rho_bound_diff": gauge_rho_b_err,
            "abs_endpoint_H_diff": gauge_H_endpoint_err,
            "abs_peak_Epair_frac_diff": gauge_Epair_err,
        },
        "exact_local_gauss_and_neutrality_max_over_all_runs": {
            "n_runs_aggregated": len(all_runs),
            "includes_transformed_refinement_and_reversal_return_leg": True,
            "max_local_gauss_inf_err": max_lg_all,
            "max_div_D_l2": max_divD_all,
            "max_abs_sum_rho_s": max_sum_rho_s_all,
            "max_abs_sum_rho_bound": max_sum_rho_b_all,
        },
        "fixed_spatial_k2_two_sided_detuning_scan": fixed_k2_scan,
        "charge_carrying_gradient_subspace_frac_at_resonant_peak": charge_subspace_frac_at_peak,
        "fixed_Omega0_0p72w2_multi_k_scan": fixed_Om_k_scan,
        "dual_momentum_full_4vec_time_reversibility_T45": rev_res,
        "dt_2nd_order_convergence_peak_detune": conv_res,
        "dt_2nd_order_convergence_high_gap_detuned": conv_det,
        "predicates": {
            "edge_flip_vertex_relabel_and_local_gauss_ok": c1_gauge_ok,
            "symplectic_2nd_order_state_and_4vec_reversibility_ok": c1_integrator_ok,
            "two_sided_finite_time_parametric_amplification_ok": c1_resonance_ok,
        },
    }


def main():
    t0 = time.perf_counter()
    print(
        "Probe Step 7 (Track 1 / Path 2 in True 3+1D): Zero-Randomness 3D Periodic Icosahedral "
        "Approximant — Unified Light, Non-Circular 1/R Coulomb & Orientation-Invariant Parametric Amplification"
    )
    checks = []

    sec_a, P_qc32, L_qc32, dec_qc32, P_hu, dec_hu, P_poi, dec_poi = run_section_a_quasicrystal_maxwell(checks)
    sec_b = run_section_b_unified_coulomb(checks, P_qc32, L_qc32, dec_qc32, P_hu, dec_hu, P_poi, dec_poi)
    sec_c = run_section_c_symplectic_pair_threshold(checks, P_qc32, L_qc32, dec_qc32)

    passed = sum(1 for c in checks if c["passed"])
    total = len(checks)
    elapsed = time.perf_counter() - t0
    run_valid = passed == total

    p_a1 = sec_a["A1_qc_2_1"]["predicates"]
    p_a2 = sec_a["A2_qc_3_2_matched_comparison"]["predicates"]
    p_b1 = sec_b["predicates"]
    p_c1 = sec_c["predicates"]
    qc32_modes = sec_a["A2_qc_3_2_matched_comparison"]["qc32_maxwell_modes"]
    uv_downturn_obs = qc32_modes["k3a_300"]["mean_c_phase"] < qc32_modes["k1_100"]["mean_c_phase"]

    # Bind EVERY verdict strictly to its own specific, decoupled measured predicate!
    verdicts = {
        "3p1D_zero_rng_icosahedral_approximant_maxwell_cochain": {
            "imposed_cochain_curl_hamiltonian_not_emergent_from_scalar": "model_input",
            "periodic_T3_mesh_euler_chi0_opposite_face_incidences_and_canon_tet_identity": (
                "pass" if (p_a1["topo_and_tie_ok"] and p_a2["qc_topo_and_tie_ok"]) else "fail"
            ),
            "matched_controls_periodic_mesh_euler_chi0_and_opposite_face_incidences": (
                "pass" if p_a2["controls_topo_ok"] else "fail"
            ),
            "QC_2_1_isolated_12mode_lowest_transverse_multiplet": (
                "pass" if p_a1["cohom_and_12mode_multiplet_ok"] else "fail"
            ),
            "QC_2_1_deterministic_lanczos_vs_dense_eigh_full_state_cert": (
                "pass" if p_a1["lanczos_vs_dense_eigh_cert_ok"] else "fail"
            ),
            "QC_3_2_matched_N_L_isotropy_and_coherence_beats_hu_poisson_yee_sample": (
                "pass"
                if (p_a2["hu_controls_converged_stealthy"] and p_a2["maxwell_numerics_and_lanczos_ok"] and p_a2["isotropy_and_coherence_beats_matched_controls"])
                else "fail"
            ),
            "preferred_rest_frame_by_construction_and_uv_downturn": (
                "observed" if uv_downturn_obs else "not_observed"
            ),
            "lorentz_boost_invariance_test": "not_tested_static_mesh_rest_frame",
        },
        "3p1D_unified_noncircular_coulomb_on_same_plaquette_operator": {
            "generalized_ewald_and_L0_pinv_vol_sum_certified": (
                "pass" if (p_b1["ewald_and_generalized_mellin_certified"] and p_b1["pinv_nullspace_residual_and_vol_sum_certified"]) else "fail"
            ),
            "same_d0_W1_yields_unit_eps_and_noncircular_1_over_R_coulomb": (
                "pass" if p_b1["same_d0_W1_yields_unit_eps_and_noncircular_1_over_R"] else "fail"
            ),
            "QC_3_2_coulomb_rms_beats_poisson_sample": (
                "pass" if p_b1["qc_coulomb_rms_beats_poisson"] else "fail"
            ),
            "QC_3_2_radius_controlled_r3_coulomb_isotropy_beats_cubic_sample": (
                "pass" if p_b1["qc_radius_controlled_r3_isotropy_beats_cubic"] else "fail"
            ),
        },
        "3p1D_orientation_invariant_symplectic_parametric_amplification_toy": {
            "exact_edge_flip_vertex_relabel_invariance_and_pointwise_local_gauss": (
                "pass" if p_c1["edge_flip_vertex_relabel_and_local_gauss_ok"] else "fail"
            ),
            "symplectic_2nd_order_full_state_s_sector_and_4vec_time_reversibility": (
                "pass" if p_c1["symplectic_2nd_order_state_and_4vec_reversibility_ok"] else "fail"
            ),
            "two_sided_finite_time_parametric_amplification_and_bound_charge_growth": (
                "observed" if p_c1["two_sided_finite_time_parametric_amplification_ok"] else "fail"
            ),
            "exact_analytic_floquet_instability_boundary_map": "not_tested_finite_time_scans",
            "quantized_QED_pair_creation_and_localized_solitons": "not_tested_classical_toy",
        },
    }

    payload = {
        "probe": "probe7_3d_quasicrystal_light_charge",
        "environment": {
            "python": sys.version.split()[0],
            "platform": platform.platform(),
            "numpy": np.__version__,
            "scipy": scipy.__version__,
            "qc_path_uses_expm_multiply": False,
        },
        "run_valid": run_valid,
        "checks_passed": passed,
        "checks_total": total,
        "elapsed_seconds": round(elapsed, 3),
        "verdicts": verdicts,
        "checks": checks,
        "section_A_quasicrystal_maxwell": sec_a,
        "section_B_unified_coulomb": sec_b,
        "section_C_symplectic_parametric_resonance": sec_c,
    }
    OUT_JSON.write_text(json.dumps(payload, indent=2), encoding="utf-8")
    print(f"\n=== SUMMARY: {passed}/{total} checks PASS | run_valid={run_valid} | {elapsed:.2f}s ===")
    print(f"Results written to: {OUT_JSON}")
    if not run_valid:
        sys.exit(1)


if __name__ == "__main__":
    main()
