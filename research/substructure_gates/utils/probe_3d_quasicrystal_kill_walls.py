#!/usr/bin/env python3
"""
Probe Step 9 (Kill-First Stress Test of the Static 3D Quasicrystal Plaquette Medium):
  Locating the Three Hard Physical Failure Walls of the Static 3+1D QC 5/3
  Scalar-Stiffness Plaquette Model (Probes 7-8).

Purpose:
  Unlike Probes 7-8 (which checked consistency of chosen Maxwell / scalar-optical
  material laws on QC 5/3), Probe 9 deliberately stress-tests the static 3D
  quasicrystal plaquette medium against three fundamental physical requirements
  to locate its exact breaking points before pivoting back to symptom-first
  root-cause modeling (SYMPTOM_DIAGNOSTIC_PLAN.md / RAW_SYMPTOMS_AND_SYMMETRIES.md):

  Section K0 — Certified QC 5/3 Plaquette Substrate:
    - Identical 6D -> 3D canonical icosahedral rational approximant QC 5/3
      (N=2,440, L=13.462631, E=17,080, F=29,280, 14,640 tets), wrapping periodic
      seam deduplication self-test, toroidal cKDTree verification, canonical tet
      equality (1e-5 vs 1e-6), deterministic-v0 eigsh L_0 nullity & Ewald fit.

  Section K1 — KILL WALL 1 (Spin-2 Gravity, Parallel Light Beams & Preferred-Frame Curvature):
    - K1A (Live 3+1D Parallel vs. Antiparallel Maxwell Light Beams on QC 5/3):
      Exact 3-piece symmetric symplectic coupled Maxwell + live-phi evolution
      (H_1 = U_D, H_2 = U_B + U_phi_grad + U_bg, H_3 = K_phi; ZERO fixed external
      field; algebraic Gauss ||G^T D||_2 < 1e-13 across every run including dt
      refinements and 6-vector reversal). A cylindrical source beam (E_1 = 40,
      uniform in x, carrier +/-k_x) pulls a localized diffracting +x test photon
      (E_2 = 1) in a second field slot coupled through the same scalar stiffness
      field. Establishes direction-insensitive scalar attraction (dy_par / dy_anti
      ~ +1.0 for this preparation), in contrast to aligned null-ray / null-dust
      spin-2 GR cancellation (0.0).
    - K1B (Exact Gauge-Invariant 4D Linearized Riemann & Vacuum Ricci Theorem):
      Uses SymPy to compute exact gauge-invariant 4D Riemann curvature components
      (R_{0yxy}, R_{xyxy}-R_{zyzy}, R_{0x0x}-R_{0z0z}, R_{0x0x}(x)-R_{0y0y}(y))
      AND the full exterior 4D linearized vacuum Ricci tensor R_{mu nu} of a
      stationary spherical mass in a lab moving at speed w through the medium
      rest frame (allowing independent time-time b_00 and transverse-spatial b_perp
      couplings). Proves algebraically within this isotropic-plus-anisotropic ansatz:
        (i)  Pure scalar optical metric (c_v=0, h_aniso=0; Probe 8) fails both
             O(w) gravitomagnetic curvature (R_0yxy = -4w; Will PPN alpha_1=-8,
             alpha_2=-1 for g_0i=0) and O(w^2) spatial isotropy (Delta_R_spatial
             = -4w^2 at c_phi=1; -19w^2/4 and Delta_R_00 = -3w^2/4 at c_phi=2);
        (ii) Adding a tuned vector flow field (c_v=4, h_aniso=0) zeroes R_0yxy,
             yet STILL fails gauge-invariant spatial isotropy (Delta_R_spatial =
             +4w^2 != 0 for every b_00, b_perp);
        (iii) True linearized vacuum spin-2 GR (c_phi=1, c_v=4, h_aniso=4,
             b_00=3/2, b_perp=-1/2) zeroes ALL four curvature differences AND
             ALL 10 exterior vacuum 4D Ricci components R_{mu nu}(0,1,0) == 0.

  Section K2 — KILL WALL 2 (Fixed Rest-Frame UV Dispersion & Boosted-Packet Turnover):
    - K2A (QC 5/3 Trial Plane-Wave Rayleigh-Quotient Dispersion Trend):
      Measures trial plane-wave RMS frequencies across n_k = 1..6 for both
      transverse Maxwell (B^T B) and scalar (L_0), fits the quadratic phase-speed
      droop xi_2 in c_ph(k)/c_0 = 1 - xi_2 (k a)^2, and maps the corresponding
      group-velocity correction v_g(k)/c_0 = 1 - 3 xi_2 (k a)^2 against Level-0
      Fermi-LAT GRB 090510 (v_g/c_0 = 1 - (3/2)(E/E_QG,2)^2, E_QG,2 > 1.3e11 GeV
      => E_lat = sqrt(2 xi_2) E_QG,2, conditional on identifying the Rayleigh fit
      with the propagating IR branch).
    - K2B (Live Boosted Massive Wave-Packets on QC 5/3):
      Prepares pure positive-frequency massive wave-packets (M=2.0, sig=1.8) via
      certified deterministic Lanczos across five sampled momenta n_k in {0, 2, 4,
      6, 8} along (1,0,0) and compares real-time energy-centroid velocity v_meas
      against the matching exact 3D infinite-volume continuum energy-centroid
      velocity <k_x omega>_P / <omega^2>_P. Demonstrates velocity turnover and
      severe high-k breakdown for these preparations.

  Section K3 — KILL WALL 3 (3+1D Derrick Concentration & Classical Non-Quantization):
    - K3A (Linear Packet Dissolution, lam=0): Free massive packet expands over T=4.0.
    - K3B (Attractive Cubic -lam |psi|^4 Concentration Bifurcation on QC 5/3):
      Sweeps lam in {0, 20, 40, 80, 120} with clean per-step halt at 25x initial
      peak |psi|^2 (zero float overflow, zero stderr) plus dt vs dt/2 refinement
      on lam=80 (gating crossing time, top-1 vertex fraction, and dH scaling),
      establishing resolved finite-time concentration through threshold vs.
      subcritical dispersion.
    - K3C (Globally Bounded Saturating Classical Q-Balls -a|psi|^4 + b|psi|^6):
      Solves the exact discrete QC 5/3 fixed-Q energy functional at three chosen
      continuous-parameter charges Q in {35.0, 52.5, 75.0} (bound E/(M Q) < 1,
      multi-vertex participation N_eff = 1/sum(p_v^2) > 15, residual < 1e-6,
      obeying dE/dQ = omega) and verifies live unperturbed symplectic persistence
      over T=6.0 (> 1 full internal phase rotation), showing that classical 3D
      wave phase space admits continuous Q without charge/mass quantization or
      spin-1/2 statistics.

Implementation notes:
  True 3+1D semidiscrete cochain/simplicial operators on QC 5/3 + exact SymPy
  symbolic algebra; zero AST asserts; zero explicit script-level RNG (explicit
  deterministic eigsh v0, deterministic Lanczos, zero scipy expm_multiply — noting
  SciPy's bundled Qhull internal PRNG with verified identical canonical periodic
  tetrahedron sets at eps_tie=1e-5 vs 1e-6).
"""

import hashlib
import json
import math
import platform
import sys
import time
from pathlib import Path

import numpy as np
import scipy
import sympy as sp
from scipy.optimize import minimize
from scipy.sparse import csr_matrix, diags
from scipy.sparse.linalg import eigsh, factorized
from scipy.spatial import Delaunay, cKDTree
from scipy.special import erfc, roots_hermite, roots_laguerre

ROOT = Path(__file__).resolve().parents[1]
RESULTS_DIR = ROOT / "results"
RESULTS_DIR.mkdir(parents=True, exist_ok=True)
OUT_JSON = RESULTS_DIR / "probe9_3d_quasicrystal_kill_walls_results.json"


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
# 3D Periodic Icosahedral Approximant QC 5/3 & Periodic Delaunay DEC
# ==============================================================================


def deduplicate_periodic_points(pts_in, L_box, tol=1e-6):
    """
    Periodic-box deduplication on T^3 = [0, L_box)^3 (up to IEEE-754 floating-point
    roundoff at the exact tol distance cutoff) using wrapping integer spatial-hash
    buckets (width cell = L_box / M_b >= 10 * tol > tol when M_b >= 3, and exhaustive
    bucket scan when M_b in {1, 2}) so seam neighbors across 0 and L_box (faces,
    edges, and corners) always collide in adjacent modulo-M_b buckets.
    """
    pts_arr = np.asarray(pts_in, dtype=np.float64)
    if len(pts_arr) == 0:
        return np.empty((0, 3), dtype=np.float64)
    pts_mod = np.mod(pts_arr, L_box)
    pts_mod = np.where(pts_mod >= L_box, 0.0, pts_mod)

    target_cell = max(1e-2, 10.0 * tol)
    M_b = max(1, int(math.floor(L_box / target_cell)))
    cell = L_box / float(M_b)
    deltas = (-1, 0, 1) if M_b >= 3 else tuple(range(M_b))

    uniq = []
    buckets = {}
    for pt in pts_mod:
        q0 = int(math.floor(float(pt[0]) / cell)) % M_b
        q1 = int(math.floor(float(pt[1]) / cell)) % M_b
        q2 = int(math.floor(float(pt[2]) / cell)) % M_b
        dup = False
        for di in deltas:
            b0 = (q0 + di) % M_b
            for dj in deltas:
                b1 = (q1 + dj) % M_b
                for dk in deltas:
                    cand = buckets.get((b0, b1, (q2 + dk) % M_b))
                    if cand is not None:
                        for prev in cand:
                            d = prev - pt
                            d -= L_box * np.round(d / L_box)
                            if float(np.linalg.norm(d)) < tol:
                                dup = True
                                break
                    if dup:
                        break
                if dup:
                    break
            if dup:
                break
        if not dup:
            uniq.append(pt)
            buckets.setdefault((q0, q1, q2), []).append(pt)
    return np.asarray(uniq, dtype=np.float64)


def build_3d_icosahedral_approximant(p, q):
    """Exact 6D -> 3D canonical icosahedral Fibonacci rational approximant (no explicit RNG)."""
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

    corners_par = np.array(
        [[x, y, z] for x in (0.0, L_raw) for y in (0.0, L_raw) for z in (0.0, L_raw)],
        dtype=np.float64,
    )
    W_radius = float(np.sum(np.linalg.norm(M_perp, axis=0))) * 0.5 + 0.5
    M_inv = np.linalg.inv(np.vstack([M_par, M_perp]))
    n_lo = np.full(6, 10**9, dtype=np.int64)
    n_hi = np.full(6, -(10**9), dtype=np.int64)
    for cp in corners_par:
        for dx in (-W_radius, W_radius):
            for dy in (-W_radius, W_radius):
                for dz in (-W_radius, W_radius):
                    v6 = M_inv @ np.concatenate([cp, win_shift + np.array([dx, dy, dz])])
                    n_lo = np.minimum(n_lo, np.floor(v6).astype(np.int64) - 1)
                    n_hi = np.maximum(n_hi, np.ceil(v6).astype(np.int64) + 1)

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

    par_b_min, par_b_max = np.min(par_b, axis=0), np.max(par_b, axis=0)
    perp_b_min, perp_b_max = np.min(perp_b, axis=0), np.max(perp_b, axis=0)
    keep_a = (
        np.all(par_a + par_b_max[None, :] >= -1e-6, axis=1)
        & np.all(par_a + par_b_min[None, :] <= L_raw + 1e-6, axis=1)
        & np.all(perp_a + perp_b_max[None, :] >= win_shift[None, :] - W_radius, axis=1)
        & np.all(perp_a + perp_b_min[None, :] <= win_shift[None, :] + W_radius, axis=1)
    )
    par_a, perp_a = par_a[keep_a], perp_a[keep_a]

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

    pts_mod = deduplicate_periodic_points(np.vstack(pts_raw), L_raw, tol=1e-6)
    order = np.lexsort((pts_mod[:, 2], pts_mod[:, 1], pts_mod[:, 0]))
    pts_mod = pts_mod[order]

    N = len(pts_mod)
    L_unit = float(N) ** (1.0 / 3.0)
    pts_scaled = pts_mod * (L_unit / L_raw)
    pts_scaled = np.where(pts_scaled >= L_unit, 0.0, pts_scaled)
    return pts_scaled, L_unit


def build_3d_periodic_delaunay_dec(pts_phys, L, eps_tie=0.0):
    """Build 3D periodic simplicial DEC on T^3 with exact unperturbed geometry."""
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
        if det < 0.0:
            v_pos = np.array([v_ord[0], v_ord[1], v_ord[3], v_ord[2]], dtype=np.int64)
            sh_pos = np.array([sh_ord[0], sh_ord[1], sh_ord[3], sh_ord[2]], dtype=np.int64)
            p_pos = np.array([p4[0], p4[1], p4[3], p4[2]], dtype=np.float64)
        else:
            v_pos, sh_pos, p_pos = v_ord, sh_ord, p4
        tets_dict[canon_key] = (v_pos, sh_pos, p_pos, vol)

    canon_tet_set = frozenset(tets_dict.keys())
    n_tets = len(tets_dict)
    tot_vol = sum(t[3] for t in tets_dict.values())
    min_vol = min(t[3] for t in tets_dict.values())
    vol_err = abs(tot_vol - L**3)
    vertex_vols = np.zeros(N, dtype=np.float64)

    edge_map = {}
    edge_vols, edge_vecs, edge_mids, edge_uv = [], [], [], []

    def get_edge(u, su, v, sv, pu, pv):
        if u < v:
            key = (int(u), int(v), int(sv[0] - su[0]), int(sv[1] - su[1]), int(sv[2] - su[2]))
            sgn, ev, uv = 1.0, pv - pu, (int(u), int(v))
        else:
            key = (int(v), int(u), int(su[0] - sv[0]), int(su[1] - sv[1]), int(su[2] - sv[2]))
            sgn, ev, uv = -1.0, pu - pv, (int(v), int(u))
        eid = edge_map.get(key)
        if eid is None:
            eid = len(edge_uv)
            edge_map[key] = eid
            edge_uv.append(uv)
            edge_vecs.append(ev)
            edge_mids.append(np.mod(0.5 * (pu + pv), L))
            edge_vols.append(0.0)
        return eid, sgn

    face_map = {}
    face_vols, face_areas, face_edges_s, face_tet_inc = [], [], [], []

    def get_face_and_orient(va, sa, pa, vb, sb, pb, vc, sc, pc):
        triple = [(int(va), sa, pa), (int(vb), sb, pb), (int(vc), sc, pc)]
        order = np.argsort([triple[0][0], triple[1][0], triple[2][0]])
        inv = sum(
            1 for i in range(3) for j in range(i + 1, 3) if order[i] > order[j]
        )
        sgn = 1.0 if (inv % 2 == 0) else -1.0
        t0, t1, t2 = triple[order[0]], triple[order[1]], triple[order[2]]
        s0 = t0[1]
        key = (
            t0[0], t1[0], t2[0],
            int(t1[1][0] - s0[0]), int(t1[1][1] - s0[1]), int(t1[1][2] - s0[2]),
            int(t2[1][0] - s0[0]), int(t2[1][1] - s0[1]), int(t2[1][2] - s0[2]),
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

    E, F = len(edge_uv), len(face_areas)
    euler_chi = N - E + F - n_tets
    all_faces_2_opp = all(len(inc) == 2 and abs(sum(inc)) < 1e-12 for inc in face_tet_inc)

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


def ewald_3d_coulomb(r_vecs, L, alpha=None, n_real=4, n_rec=5):
    """Exact 3D periodic Green's function (-Delta G = delta - 1/L^3)."""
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


def lanczos_hermitian_basis(matvec, vec0, m_steps=160):
    """100% deterministic complex Lanczos Krylov basis of a Hermitian operator (0 RNG)."""
    n = len(vec0)
    m = min(m_steps, n)
    Q = np.zeros((n, m), dtype=np.complex128)
    alpha = np.zeros(m, dtype=np.float64)
    beta = np.zeros(m - 1, dtype=np.float64)
    q = vec0 / np.linalg.norm(vec0)
    used = m
    for j in range(m):
        Q[:, j] = q
        z = matvec(q)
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


def lanczos_apply_power(Q, t_ev, t_vec, power, ritz_tol=1e-8):
    """Apply A**power to Q[:, 0] filtering roundoff zero-Ritz modes."""
    nz = t_ev > ritz_tol
    disc_w = float(np.sum(np.abs(t_vec[0, ~nz]) ** 2)) if np.any(~nz) else 0.0
    min_pos_ev = float(np.min(t_ev[nz]))
    vals = t_ev[nz] ** power
    t_vec_nz = t_vec[:, nz]
    c0 = t_vec_nz[0, :].conj()
    out = Q @ (t_vec_nz @ (vals * c0))
    return out, min_pos_ev, disc_w


# ==============================================================================
# Section K0: Certified QC 5/3 Plaquette Substrate
# ==============================================================================


def build_qc53_context(checks):
    print("\n=== Section K0: QC 5/3 Plaquette Substrate Certification ===")
    pts, L = build_3d_icosahedral_approximant(5, 3)

    seam_test_pts = np.array(
        [
            [2e-7, 3.1, 4.2],
            [L - 2e-7, 3.1, 4.2],
            [2e-7, 2e-7, 5.5],
            [L - 2e-7, L - 2e-7, 5.5],
            [2e-7, 2e-7, 2e-7],
            [L - 2e-7, L - 2e-7, L - 2e-7],
            [1e-5, 2.0, 2.0],
            [L - 1e-5, 2.0, 2.0],
        ],
        dtype=np.float64,
    )
    seam_dedup_ok = bool(
        len(deduplicate_periodic_points(seam_test_pts[0:2], L, tol=1e-6)) == 1
        and len(deduplicate_periodic_points(seam_test_pts[2:4], L, tol=1e-6)) == 1
        and len(deduplicate_periodic_points(seam_test_pts[4:6], L, tol=1e-6)) == 1
        and len(deduplicate_periodic_points(seam_test_pts[6:8], L, tol=1e-6)) == 2
        and len(deduplicate_periodic_points(seam_test_pts, L, tol=1e-6)) == 5
    )

    tree_torus = cKDTree(pts, boxsize=L)
    nn_dists, _ = tree_torus.query(pts, k=2)
    min_toroidal_pair_dist = float(np.min(nn_dists[:, 1]))

    dec = build_3d_periodic_delaunay_dec(pts, L, eps_tie=1e-5)
    dec6 = build_3d_periodic_delaunay_dec(pts, L, eps_tie=1e-6)
    tie_eq = dec["canon_tet_set"] == dec6["canon_tet_set"]

    N, E_n, F_n = dec["N"], dec["E"], dec["F"]
    d0, d1, W1, W2 = dec["d0"], dec["d1"], dec["W1"], dec["W2"]
    abs_d0 = np.abs(d0).tocsr()
    abs_d1 = np.abs(d1).tocsr()
    edge_vtx_avg = abs_d0 * 0.5
    face_vtx_avg = (abs_d1 @ abs_d0).tocsr() * (1.0 / 6.0)

    Vv = dec["vertex_vols"]
    vol_sum_err = abs(float(np.sum(Vv)) - (L**3))
    inv_Vv = 1.0 / Vv
    v_norm = Vv / float(np.sum(Vv))

    sW1 = np.sqrt(W1)
    G = (diags(sW1) @ d0).tocsr()
    B = (diags(np.sqrt(W2)) @ d1 @ diags(1.0 / sW1)).tocsr()
    L0 = (G.T @ G).tocsc()
    L0_pin_solve = factorized(L0[1:, 1:].tocsc())

    def solve_L0(rhs_zero_sum):
        phi = np.zeros(N, dtype=np.float64)
        phi[1:] = L0_pin_solve(rhs_zero_sum[1:])
        phi -= float(np.dot(v_norm, phi))
        return phi

    inv_sV = diags(1.0 / np.sqrt(Vv))
    L0_vn = (inv_sV @ L0 @ inv_sV).tocsc()
    v0_det = np.sin(1.0 + 0.73 * np.arange(N, dtype=np.float64))
    ev_low, _ = eigsh(L0_vn, k=8, sigma=-1e-4, which="LM", v0=v0_det)
    ev_low = np.sort(np.real(ev_low))
    n_zero_ev = int(np.sum(np.abs(ev_low) < 1e-10))
    max_zero_ev = float(abs(ev_low[0]))
    first_nz_ev = float(ev_low[1])

    rhs_pt = -v_norm.copy()
    rhs_pt[0] += 1.0
    phi_pt = solve_L0(rhs_pt)
    solve_resid = float(np.linalg.norm(L0 @ phi_pt - rhs_pt) / np.linalg.norm(rhs_pt))

    dr0 = pts - pts[0][None, :]
    dr0 -= L * np.round(dr0 / L)
    r0 = np.linalg.norm(dr0, axis=1)
    m_far = (r0 >= 2.2) & (r0 <= 0.48 * L)
    ge_far = ewald_3d_coulomb(dr0[m_far], L, n_real=4, n_rec=5)
    a_ew, _ = np.linalg.lstsq(np.column_stack([ge_far, np.ones(len(ge_far))]), phi_pt[m_far], rcond=None)[0]
    eps_ew = float(1.0 / a_ew)

    h_cols = []
    for axis in range(3):
        raw = sW1 * dec["evec"][:, axis]
        ph_h = solve_L0(G.T @ raw)
        h_cols.append(raw - G @ ph_h)
    H_harm, _ = np.linalg.qr(np.column_stack(h_cols))
    max_harm_B = float(np.max(np.linalg.norm(B @ H_harm, axis=0)))

    k0_ok = bool(
        seam_dedup_ok
        and min_toroidal_pair_dist > 0.5
        and N == 2440
        and dec["euler_chi"] == 0
        and dec["all_faces_have_2_opposite_tets"]
        and dec["vol_err"] < 1e-11
        and vol_sum_err < 1e-11
        and dec["d1d0_err"] == 0.0
        and tie_eq
        and n_zero_ev == 1
        and max_zero_ev < 1e-12
        and first_nz_ev > 0.15
        and solve_resid < 1e-12
        and max_harm_B < 1e-13
        and 0.94 < eps_ew < 1.04
    )

    record_check(
        checks,
        "K0_qc_5_3_substrate_certified",
        k0_ok,
        f"QC 5/3 (N={N}, L={L:.4f}, E={E_n}, F={F_n}, tets={dec['n_tets']}): "
        f"seam_dedup={seam_dedup_ok}, min_torus_dist={min_toroidal_pair_dist:.4f}, "
        f"chi={dec['euler_chi']}, canon_tet_eq={tie_eq}, d1@d0={dec['d1d0_err']:.1e}, "
        f"L0 n_zero={n_zero_ev}, solve_resid={solve_resid:.1e}, Ewald eps={eps_ew:.4f}",
        metric={
            "N": N,
            "L": L,
            "min_toroidal_pair_dist": min_toroidal_pair_dist,
            "solve_resid": solve_resid,
            "ewald_eps_eff": eps_ew,
        },
    )

    ctx = {
        "pts": pts,
        "L": L,
        "dec": dec,
        "N": N,
        "E": E_n,
        "F": F_n,
        "d0": d0,
        "d1": d1,
        "W1": W1,
        "W2": W2,
        "sW1": sW1,
        "abs_d0": abs_d0,
        "edge_vtx_avg": edge_vtx_avg,
        "face_vtx_avg": face_vtx_avg,
        "Vv": Vv,
        "inv_Vv": inv_Vv,
        "v_norm": v_norm,
        "G": G,
        "B": B,
        "L0": L0,
        "L0_vn": L0_vn,
        "solve_L0": solve_L0,
        "H_harm": H_harm,
    }
    report = {
        "N": N,
        "L": L,
        "E": E_n,
        "F": F_n,
        "n_tets": dec["n_tets"],
        "seam_dedup_selftest_ok": seam_dedup_ok,
        "min_toroidal_pair_dist_ckdtree": min_toroidal_pair_dist,
        "euler_chi": dec["euler_chi"],
        "all_faces_have_2_opposite_tets": dec["all_faces_have_2_opposite_tets"],
        "vol_err": dec["vol_err"],
        "vertex_vol_sum_err": vol_sum_err,
        "tie_break_canon_tet_set_equal_1e5_vs_1e6": tie_eq,
        "d1d0_err": dec["d1d0_err"],
        "eigsh_deterministic_v0": True,
        "L0_n_zero_evals": n_zero_ev,
        "L0_max_zero_eval": max_zero_ev,
        "L0_first_nz_eval": first_nz_ev,
        "L0_sparse_solve_rel_resid": solve_resid,
        "max_harm_B_norm": max_harm_B,
        "L0_ewald_eps_eff": eps_ew,
        "predicates": {"qc53_substrate_certified_ok": k0_ok},
    }
    return ctx, report


# ==============================================================================
# Section K1: KILL WALL 1 — Spin-2 Gravity, Parallel Light Beams & 4D Riemann
# ==============================================================================


def run_kill_wall_1_spin2_and_parallel_light(checks, ctx):
    print("\n=== Section K1: KILL WALL 1 — Parallel vs. Antiparallel 3D Light Beams & Gauge-Invariant 4D Riemann ===")
    pts, L, N, E_n, F_n = ctx["pts"], ctx["L"], ctx["N"], ctx["E"], ctx["F"]
    abs_d0, sW1 = ctx["abs_d0"], ctx["sW1"]
    G, B, inv_Vv, v_norm = ctx["G"], ctx["B"], ctx["inv_Vv"], ctx["v_norm"]
    edge_vtx_avg, face_vtx_avg = ctx["edge_vtx_avg"], ctx["face_vtx_avg"]
    L0, solve_L0, H_harm = ctx["L0"], ctx["solve_L0"], ctx["H_harm"]
    emid, evec = ctx["dec"]["emid"], ctx["dec"]["evec"]

    # --- K1A: Live 3+1D Parallel vs. Antiparallel 3D Maxwell Light Beams on QC 5/3 ---
    kx_b = 4.0 * (2.0 * math.pi / L)
    sig_b1, sig_b2 = 1.30, 1.50
    y1, y2, z0 = 0.5 * L - 1.6, 0.5 * L + 1.6, 0.5 * L
    x2_0 = 0.5 * L - 2.0
    r1_c = np.array([0.5 * L, y1, z0])
    r2_c = np.array([x2_0, y2, z0])
    pol_z = np.array([0.0, 0.0, 1.0])

    def mv_btb(v):
        return B.T @ (B @ v)

    def build_maxwell_beam(r_center, sig, cylindrical_x=False, sign_vel=+1.0):
        dr_e = emid - r_center[None, :]
        dr_e -= L * np.round(dr_e / L)
        if cylindrical_x:
            env_e = np.exp(-0.5 * (dr_e[:, 1] ** 2 + dr_e[:, 2] ** 2) / (sig * sig))
        else:
            env_e = np.exp(-0.5 * np.sum(dr_e * dr_e, axis=1) / (sig * sig))
        psi_raw = sW1 * (evec @ pol_z) * env_e * np.exp(1j * kx_b * dr_e[:, 0])
        rhs_c = G.T @ psi_raw
        phi_proj = solve_L0(rhs_c.real) + 1j * solve_L0(rhs_c.imag)
        psi_Ec = psi_raw - (G @ phi_proj)
        psi_Ec = psi_Ec - H_harm @ (H_harm.T @ psi_Ec)
        psi_Ec /= np.linalg.norm(psi_Ec)

        Q160, ev160, vec160 = lanczos_hermitian_basis(mv_btb, psi_Ec, m_steps=160)
        inv_s160, min_ev, disc_w = lanczos_apply_power(Q160, ev160, vec160, -0.5)
        psi_Bc160 = B @ inv_s160
        Q120, ev120, vec120 = lanczos_hermitian_basis(mv_btb, psi_Ec, m_steps=120)
        inv_s120, _, _ = lanczos_apply_power(Q120, ev120, vec120, -0.5)
        psi_Bc120 = B @ inv_s120
        lan_diff = float(np.linalg.norm(psi_Bc160 - psi_Bc120))

        pD0 = np.real(psi_Ec).copy()
        pB0 = float(sign_vel) * np.imag(psi_Bc160).copy()
        nrm = math.sqrt(0.5 * (float(np.dot(pD0, pD0)) + float(np.dot(pB0, pB0))))
        pD0 /= nrm
        pB0 /= nrm
        diag = {
            "lan_120_160_diff": lan_diff,
            "min_pos_ritz_eval": min_ev,
            "discarded_zero_ritz_weight": disc_w,
            "div_D": float(np.linalg.norm(G.T @ pD0)),
        }
        return pD0, pB0, diag

    D1_p, B1_p, diag_b1 = build_maxwell_beam(r1_c, sig_b1, cylindrical_x=True, sign_vel=+1.0)
    D1_m, B1_m = D1_p.copy(), -B1_p.copy()
    D2_0, B2_0, diag_b2 = build_maxwell_beam(r2_c, sig_b2, cylindrical_x=False, sign_vel=+1.0)
    D1_loc_p, B1_loc_p, diag_loc = build_maxwell_beam(r1_c, sig_b1, cylindrical_x=False, sign_vel=+1.0)
    D1_loc_m, B1_loc_m = D1_loc_p.copy(), -B1_loc_p.copy()

    # Verify localized Beam 1 propagation direction flips cleanly under B -> -B
    def free_beam_dx(D0, B0, r_ref, T=2.0, dt=0.01):
        D, Bf = D0.copy(), B0.copy()

        def cm_x(Dv, Bv, ref):
            ev = 0.5 * (abs_d0.T @ (0.5 * Dv * Dv)) + (face_vtx_avg.T @ (0.5 * Bv * Bv))
            dr = pts - ref[None, :]
            dr -= L * np.round(dr / L)
            return ref + (ev @ dr) / float(np.sum(ev))

        cm0 = cm_x(D, Bf, r_ref)
        cm = cm0.copy()
        fB = -(B @ D)
        for _ in range(int(round(T / dt))):
            Bf += 0.5 * dt * fB
            D += dt * (B.T @ Bf)
            fB = -(B @ D)
            Bf += 0.5 * dt * fB
        cm1 = cm_x(D, Bf, cm)
        return float(cm1[0] - cm0[0])

    loc_dx_plus = free_beam_dx(D1_loc_p, B1_loc_p, r1_c)
    loc_dx_minus = free_beam_dx(D1_loc_m, B1_loc_m, r1_c)

    # Exact 3-piece symmetric symplectic coupled live Maxwell + live scalar stiffness (alpha_n = 2):
    #   H1 = 0.5 sum_e e^{-2 g phi_e} (D1^2 + D2^2)
    #   H2 = 0.5 sum_f e^{-2 g phi_f} (B1^2 + B2^2) + 0.5 c_phi^2 phi^T L_0 phi + 2 g E_bg v_norm^T phi
    #   H3 = 0.5 sum_v pi_phi^2 / V_v
    g_em, c_phi_em = 0.25, 2.0
    E1_em, E2_em = 40.0, 1.0

    def init_coupled_2beam(D1_in, B1_in, E1, D2_in, B2_in, E2):
        D1 = D1_in * math.sqrt(E1) if E1 > 0.0 else np.zeros(E_n, dtype=np.float64)
        B1 = B1_in * math.sqrt(E1) if E1 > 0.0 else np.zeros(F_n, dtype=np.float64)
        D2 = D2_in * math.sqrt(E2)
        B2 = B2_in * math.sqrt(E2)
        ph = np.zeros(N, dtype=np.float64)
        for _ in range(6):
            pe = edge_vtx_avg @ ph
            pf = face_vtx_avg @ ph
            ce = np.exp(-2.0 * g_em * pe)
            cf = np.exp(-2.0 * g_em * pf)
            se = g_em * ce * (D1 * D1 + D2 * D2)
            sf = g_em * cf * (B1 * B1 + B2 * B2)
            src = 0.5 * (abs_d0.T @ se) + (face_vtx_avg.T @ sf)
            ph = solve_L0((src - float(np.sum(src)) * v_norm) / (c_phi_em**2))
        E_bg = float(np.sum(src)) / (2.0 * g_em)
        return D1, B1, D2, B2, ph, np.zeros(N, dtype=np.float64), E_bg

    def evolve_coupled_2beam(state_init, T_end=4.0, dt=0.01, check_reversibility=False):
        D1_0, B1_0, D2_0s, B2_0s, ph_0, nph_0, E_bg = state_init
        D1, B1 = D1_0.copy(), B1_0.copy()
        D2, B2 = D2_0s.copy(), B2_0s.copy()
        ph, nph = ph_0.copy(), nph_0.copy()
        has1 = float(np.linalg.norm(D1)) > 0.0

        def tot_H(d1v, b1v, d2v, b2v, qph, kph):
            pe = edge_vtx_avg @ qph
            pf = face_vtx_avg @ qph
            ce = np.exp(-2.0 * g_em * pe)
            cf = np.exp(-2.0 * g_em * pf)
            H1_D = 0.5 * float(np.sum(ce * (d1v * d1v + d2v * d2v)))
            H2_B_phi = (
                0.5 * float(np.sum(cf * (b1v * b1v + b2v * b2v)))
                + 0.5 * (c_phi_em**2) * float(qph @ (L0 @ qph))
                + 2.0 * g_em * E_bg * float(np.dot(v_norm, qph))
            )
            H3_Kphi = 0.5 * float(np.sum(inv_Vv * (kph * kph)))
            return H1_D + H2_B_phi + H3_Kphi

        def cm2(d2v, b2v, qph, ref):
            pe = edge_vtx_avg @ qph
            pf = face_vtx_avg @ qph
            ce = np.exp(-2.0 * g_em * pe)
            cf = np.exp(-2.0 * g_em * pf)
            ev = 0.5 * (abs_d0.T @ (0.5 * ce * d2v * d2v)) + (face_vtx_avg.T @ (0.5 * cf * b2v * b2v))
            dr = pts - ref[None, :]
            dr -= L * np.round(dr / L)
            return ref + (ev @ dr) / float(np.sum(ev))

        def strang_step(h):
            nonlocal D1, B1, D2, B2, ph, nph
            # Flow_3(h/2) generated by H3 = K_phi
            ph = ph + (0.5 * h) * (inv_Vv * nph)
            # Flow_2(h/2) generated by H2 = U_B + U_phi_grad + U_bg
            pe = edge_vtx_avg @ ph
            pf = face_vtx_avg @ ph
            ce = np.exp(-2.0 * g_em * pe)
            cf = np.exp(-2.0 * g_em * pf)
            if has1:
                D1 = D1 + (0.5 * h) * (B.T @ (cf * B1))
            D2 = D2 + (0.5 * h) * (B.T @ (cf * B2))
            sf = g_em * cf * (B1 * B1 + B2 * B2)
            nph = nph + (0.5 * h) * ((face_vtx_avg.T @ sf) - (c_phi_em**2) * (L0 @ ph) - 2.0 * g_em * E_bg * v_norm)
            # Flow_1(h) generated by H1 = U_D
            if has1:
                B1 = B1 - h * (B @ (ce * D1))
            B2 = B2 - h * (B @ (ce * D2))
            se = g_em * ce * (D1 * D1 + D2 * D2)
            nph = nph + h * (0.5 * (abs_d0.T @ se))
            # Flow_2(h/2) generated by H2
            if has1:
                D1 = D1 + (0.5 * h) * (B.T @ (cf * B1))
            D2 = D2 + (0.5 * h) * (B.T @ (cf * B2))
            sf = g_em * cf * (B1 * B1 + B2 * B2)
            nph = nph + (0.5 * h) * ((face_vtx_avg.T @ sf) - (c_phi_em**2) * (L0 @ ph) - 2.0 * g_em * E_bg * v_norm)
            # Flow_3(h/2) generated by H3
            ph = ph + (0.5 * h) * (inv_Vv * nph)

        H0 = tot_H(D1, B1, D2, B2, ph, nph)
        cm0 = cm2(D2, B2, ph, r2_c)
        cm_ref = cm0.copy()
        max_dH = 0.0
        max_div = max(float(np.linalg.norm(G.T @ D1)), float(np.linalg.norm(G.T @ D2)))
        nsteps = int(round(T_end / dt))
        sample_every = max(1, int(round(0.25 / dt)))
        for st in range(1, nsteps + 1):
            strang_step(dt)
            if st % sample_every == 0 or st == nsteps:
                Hn = tot_H(D1, B1, D2, B2, ph, nph)
                max_dH = max(max_dH, abs(Hn - H0) / abs(H0))
                max_div = max(max_div, float(np.linalg.norm(G.T @ D1)), float(np.linalg.norm(G.T @ D2)))
                cm_ref = cm2(D2, B2, ph, cm_ref)

        final_state = (D1.copy(), B1.copy(), D2.copy(), B2.copy(), ph.copy(), nph.copy())
        res = {
            "dt": dt,
            "T_end": T_end,
            "dx": float(cm_ref[0] - cm0[0]),
            "dy": float(cm_ref[1] - cm0[1]),
            "max_rel_dH": max_dH,
            "max_div_D": max_div,
        }
        if check_reversibility:
            B1 = -B1
            B2 = -B2
            nph = -nph
            for _ in range(nsteps):
                strang_step(dt)
                max_div = max(max_div, float(np.linalg.norm(G.T @ D1)), float(np.linalg.norm(G.T @ D2)))
            B1 = -B1
            B2 = -B2
            nph = -nph
            res["max_div_D"] = max_div
            res["time_rev_6vec_abs_max"] = max(
                float(np.linalg.norm(D1 - D1_0)),
                float(np.linalg.norm(B1 - B1_0)),
                float(np.linalg.norm(D2 - D2_0s)),
                float(np.linalg.norm(B2 - B2_0s)),
                float(np.linalg.norm(ph - ph_0)),
                float(np.linalg.norm(nph - nph_0)),
            )
        return res, final_state

    init_par = init_coupled_2beam(D1_p, B1_p, E1_em, D2_0, B2_0, E2_em)
    init_anti = init_coupled_2beam(D1_m, B1_m, E1_em, D2_0, B2_0, E2_em)
    init_ctrl = init_coupled_2beam(D1_p, B1_p, 0.0, D2_0, B2_0, E2_em)

    res_par, _ = evolve_coupled_2beam(init_par, T_end=4.0, dt=0.01)
    res_anti, _ = evolve_coupled_2beam(init_anti, T_end=4.0, dt=0.01)
    res_ctrl, _ = evolve_coupled_2beam(init_ctrl, T_end=4.0, dt=0.01)

    # Symplectic 2nd-order dt convergence + 6-vector time-reversibility on live coupled 2-beam run
    rc1, sc1 = evolve_coupled_2beam(init_par, T_end=1.5, dt=0.02)
    rc2, sc2 = evolve_coupled_2beam(init_par, T_end=1.5, dt=0.01)
    rc4, sc4 = evolve_coupled_2beam(init_par, T_end=1.5, dt=0.005)
    rev_2em, _ = evolve_coupled_2beam(init_par, T_end=1.5, dt=0.01, check_reversibility=True)
    e12 = float(np.linalg.norm(np.concatenate(sc1) - np.concatenate(sc2)))
    e24 = float(np.linalg.norm(np.concatenate(sc2) - np.concatenate(sc4)))
    conv_2em = {
        "dH_ratio_002_001": rc1["max_rel_dH"] / rc2["max_rel_dH"],
        "dH_ratio_001_0005": rc2["max_rel_dH"] / rc4["max_rel_dH"],
        "full_6vec_order_ratio": e12 / max(e24, 1e-30),
        "time_rev_6vec_abs_max": rev_2em["time_rev_6vec_abs_max"],
    }

    all_k1_runs = [res_par, res_anti, res_ctrl, rc1, rc2, rc4, rev_2em]
    max_div_k1 = max([r["max_div_D"] for r in all_k1_runs] + [diag_b1["div_D"], diag_b2["div_D"], diag_loc["div_D"]])
    max_lan_k1 = max(diag_b1["lan_120_160_diff"], diag_b2["lan_120_160_diff"], diag_loc["lan_120_160_diff"])
    max_disc_k1 = max(diag_b1["discarded_zero_ritz_weight"], diag_b2["discarded_zero_ritz_weight"], diag_loc["discarded_zero_ritz_weight"])

    dy_par_net = res_par["dy"] - res_ctrl["dy"]
    dy_anti_net = res_anti["dy"] - res_ctrl["dy"]
    par_over_anti_ratio = dy_par_net / dy_anti_net

    # --- K1B: Exact Gauge-Invariant 4D Linearized Riemann & Vacuum Ricci Theorem (SymPy) ---
    # General boosted rest-frame ansatz allowing independent time-time (b_00) and
    # transverse-spatial (b_perp) O(w^2) source couplings so genuine vacuum linearized GR
    # (b_00 = 3/2, b_perp = -1/2, c_v = 4, h_aniso = 4, c_phi = 1) satisfies ALL 10
    # exterior vacuum 4D Ricci equations R_{mu nu}(0, 1, 0) == 0 identically!
    x_s, y_s, z_s, w_s, c_v, c_p, b_00, b_perp, h_a = sp.symbols(
        "x y z w c_v c_phi b_00 b_perp h_aniso", real=True
    )
    r_s = sp.sqrt(x_s**2 + y_s**2 + z_s**2)
    U_s = 1 / r_s
    U_xx = x_s**2 / r_s**3
    gLw = 1 / sp.sqrt(1 - w_s**2)
    L_lr = sp.Matrix([
        [gLw, gLw * w_s, 0, 0],
        [gLw * w_s, gLw, 0, 0],
        [0, 0, 1, 0],
        [0, 0, 0, 1],
    ])
    phi_00 = U_s + w_s**2 * ((b_00 + 1 / (2 * c_p**2)) * U_s + sp.Rational(1, 2) * (1 - 1 / c_p**2) * U_xx)
    phi_sp = U_s + w_s**2 * ((b_perp + 1 / (2 * c_p**2)) * U_s + sp.Rational(1, 2) * (1 - 1 / c_p**2) * U_xx)
    g_rest = sp.Matrix([
        [-(1 - 2 * phi_00), -c_v * w_s * U_s, 0, 0],
        [-c_v * w_s * U_s, 1 + 2 * phi_sp + h_a * w_s**2 * U_s, 0, 0],
        [0, 0, 1 + 2 * phi_sp, 0],
        [0, 0, 0, 1 + 2 * phi_sp],
    ])
    eta = sp.diag(-1, 1, 1, 1)
    h_lab = sp.Matrix(4, 4, lambda i, j: sp.series((L_lr.T * g_rest * L_lr)[i, j] - eta[i, j], w_s, 0, 3).removeO())
    coords = [None, x_s, y_s, z_s]

    def D_sym(expr, mu):
        return sp.Integer(0) if mu == 0 else sp.diff(expr, coords[mu])

    def R_lin(a, b, c, d):
        return sp.simplify(sp.Rational(1, 2) * (
            D_sym(D_sym(h_lab[a, d], b), c) + D_sym(D_sym(h_lab[b, c], a), d)
            - D_sym(D_sym(h_lab[a, c], b), d) - D_sym(D_sym(h_lab[b, d], a), c)
        ))

    def Ric_lin(mu, nu):
        # Linearized 4D Ricci tensor R_{mu nu} = eta^{alpha beta} R_{alpha mu beta nu}
        eta_inv = [-1, 1, 1, 1]
        return sp.simplify(sum(eta_inv[a] * R_lin(a, mu, a, nu) for a in range(4)))

    pt_010 = {x_s: 0, y_s: 1, z_s: 0}
    R_0yxy_pt = sp.simplify(sp.series(R_lin(0, 2, 1, 2), w_s, 0, 2).removeO().subs(pt_010))
    Delta_R_sp = sp.simplify((R_lin(1, 2, 1, 2) - R_lin(3, 2, 3, 2)).subs(pt_010))
    Delta_R_00_tr = sp.simplify((R_lin(0, 1, 0, 1) - R_lin(0, 3, 0, 3)).subs(pt_010))
    Delta_R_00_rad = sp.simplify(R_lin(0, 1, 0, 1).subs({x_s: 1, y_s: 0, z_s: 0}) - R_lin(0, 2, 0, 2).subs(pt_010))
    Ric_010 = sp.Matrix(4, 4, lambda i, j: sp.simplify(Ric_lin(i, j).subs(pt_010)))

    cases = [
        ("pure_scalar_probe8_cphi1", {c_v: 0, h_a: 0, c_p: 1, b_00: 0, b_perp: 0}),
        ("pure_scalar_probe8_B1_cphi2", {c_v: 0, h_a: 0, c_p: 2, b_00: 0, b_perp: 0}),
        ("scalar_plus_tuned_vector_cv4", {c_v: 4, h_a: 0, c_p: 1, b_00: sp.Rational(3, 2), b_perp: -sp.Rational(1, 2)}),
        ("scalar_plus_half_vector_cv2", {c_v: 2, h_a: 0, c_p: 1, b_00: sp.Rational(1, 2), b_perp: -sp.Rational(1, 2)}),
        ("full_vacuum_spin2_GR_cv4_haniso4", {c_v: 4, h_a: 4, c_p: 1, b_00: sp.Rational(3, 2), b_perp: -sp.Rational(1, 2)}),
    ]
    riemann_table = {}
    for cname, subs in cases:
        ric_eval = Ric_010.subs(subs)
        max_ric_w0_to_w2 = 0.0
        for i in range(4):
            for j in range(4):
                p_ij = sp.Poly(sp.simplify(ric_eval[i, j]), w_s)
                for deg in (0, 1, 2):
                    max_ric_w0_to_w2 = max(max_ric_w0_to_w2, abs(float(p_ij.coeff_monomial(w_s**deg))))
        ric_yy_w2 = float(sp.Poly(sp.simplify(ric_eval[2, 2]), w_s).coeff_monomial(w_s**2))
        riemann_table[cname] = {
            "R_0yxy_coeff_w": float(sp.Poly(sp.simplify(R_0yxy_pt.subs(subs)), w_s).coeff_monomial(w_s)),
            "Delta_R_spatial_coeff_w2": float(sp.Poly(sp.simplify(Delta_R_sp.subs(subs)), w_s).coeff_monomial(w_s**2)),
            "Delta_R_00_tr_coeff_w2": float(sp.Poly(sp.simplify(Delta_R_00_tr.subs(subs)), w_s).coeff_monomial(w_s**2)),
            "Delta_R_00_rad_coeff_w2": float(sp.Poly(sp.simplify(Delta_R_00_rad.subs(subs)), w_s).coeff_monomial(w_s**2)),
            "exterior_Ricci_yy_coeff_w2": ric_yy_w2,
            "exterior_Ricci_max_abs_coeff_O1_to_Ow2": max_ric_w0_to_w2,
        }

    # Exact standard Will (2014) PPN g_0i = -0.5*(4*gam + 3 + alpha_1 - alpha_2) V_i - 0.5*(1 + alpha_2) W_i
    # at gam = 1, zeta_1 = xi = 0 when g_0i = 0:
    a1_sym, a2_sym = sp.symbols("alpha_1 alpha_2")
    ppn_sol = sp.solve([4 * 1 + 3 + a1_sym - a2_sym, 1 + a2_sym], [a1_sym, a2_sym])
    ppn_alpha1_scalar = float(ppn_sol[a1_sym])
    ppn_alpha2_scalar = float(ppn_sol[a2_sym])

    k1_integrator_ok = bool(
        loc_dx_plus > 1.0
        and loc_dx_minus < -1.0
        and max_div_k1 < 1e-13
        and max_lan_k1 < 1e-6
        and max_disc_k1 < 1e-24
        and 3.7 < conv_2em["dH_ratio_002_001"] < 4.3
        and 3.8 < conv_2em["dH_ratio_001_0005"] < 4.2
        and 3.8 < conv_2em["full_6vec_order_ratio"] < 4.2
        and conv_2em["time_rev_6vec_abs_max"] < 1e-12
    )
    k1_parallel_beam_kill_confirmed = bool(
        dy_par_net < -0.01
        and dy_anti_net < -0.01
        and abs(par_over_anti_ratio - 1.0) < 0.05
    )
    k1_riemann_theorem_confirmed = bool(
        riemann_table["pure_scalar_probe8_cphi1"]["R_0yxy_coeff_w"] == -4.0
        and riemann_table["pure_scalar_probe8_cphi1"]["Delta_R_spatial_coeff_w2"] == -4.0
        and riemann_table["pure_scalar_probe8_B1_cphi2"]["Delta_R_00_rad_coeff_w2"] == -0.75
        and riemann_table["scalar_plus_tuned_vector_cv4"]["R_0yxy_coeff_w"] == 0.0
        and riemann_table["scalar_plus_tuned_vector_cv4"]["Delta_R_spatial_coeff_w2"] == 4.0
        and riemann_table["scalar_plus_half_vector_cv2"]["R_0yxy_coeff_w"] == -2.0
        and riemann_table["scalar_plus_half_vector_cv2"]["Delta_R_spatial_coeff_w2"] == 0.0
        and all(v == 0.0 for v in riemann_table["full_vacuum_spin2_GR_cv4_haniso4"].values())
        and ppn_alpha1_scalar == -8.0
        and ppn_alpha2_scalar == -1.0
    )
    k1_pass = k1_integrator_ok and k1_parallel_beam_kill_confirmed and k1_riemann_theorem_confirmed

    record_check(
        checks,
        "K1_kill_wall_1_parallel_light_and_4d_riemann_spin2",
        k1_pass,
        f"Live 3+1D Maxwell beams (div={max_div_k1:.1e}, Strang dH={conv_2em['dH_ratio_002_001']:.2f}/{conv_2em['dH_ratio_001_0005']:.2f}, "
        f"6vec={conv_2em['full_6vec_order_ratio']:.2f}, rev={conv_2em['time_rev_6vec_abs_max']:.1e}; loc_dx={loc_dx_plus:+.2f}/{loc_dx_minus:+.2f}): "
        f"dy_par={dy_par_net:+.5f}, dy_anti={dy_anti_net:+.5f}, ratio={par_over_anti_ratio:.4f} (direction-insensitive scalar vs 0.0 null-ray GR -> KILL); "
        f"Gauge-inv 4D Riemann+Ricci: scalar=(R_0yxy=-4w, dR_sp=-4w^2; PPN a1={ppn_alpha1_scalar:.0f}, a2={ppn_alpha2_scalar:.0f}), "
        f"scalar+vec(c_v=4)=(R_0yxy=0, dR_sp=+4w^2 -> STILL KILLED), vac_spin2_GR=(all 4 diffs=0, max|Ric|=0)",
        metric={
            "dy_par_over_dy_anti": par_over_anti_ratio,
            "scalar_ppn_alpha1": ppn_alpha1_scalar,
            "scalar_ppn_alpha2": ppn_alpha2_scalar,
            "scalar_plus_vec_dR_spatial_w2": riemann_table["scalar_plus_tuned_vector_cv4"]["Delta_R_spatial_coeff_w2"],
            "vac_spin2_GR_max_abs_Ricci": riemann_table["full_vacuum_spin2_GR_cv4_haniso4"]["exterior_Ricci_max_abs_coeff_O1_to_Ow2"],
        },
    )

    return {
        "K1A_live_parallel_vs_antiparallel_3d_light_beams": {
            "params": {"E1": E1_em, "E2": E2_em, "g_em": g_em, "c_phi": c_phi_em, "d_sep": y2 - y1, "kx": kx_b},
            "localized_beam_direction_control_dx": {"plus_vel": loc_dx_plus, "minus_vel": loc_dx_minus},
            "per_prep_lanczos": {"cyl_beam1": diag_b1, "test_photon2": diag_b2, "loc_beam1_ctrl": diag_loc},
            "max_div_D_all_runs": max_div_k1,
            "parallel_run": res_par,
            "antiparallel_run": res_anti,
            "single_beam_control": res_ctrl,
            "dy_parallel_net": dy_par_net,
            "dy_antiparallel_net": dy_anti_net,
            "ratio_dy_parallel_over_dy_antiparallel": par_over_anti_ratio,
            "aligned_null_ray_spin2_GR_benchmark_ratio": 0.0,
            "scope_note": (
                f"Establishes direction-insensitive attraction (ratio {par_over_anti_ratio:.4f}) for this finite-width "
                "cylindrical source beam and diffracting test photon coupled via Probe 8's scalar field, "
                "contrasted with the aligned null-ray / null-dust GR benchmark (0.0); no matched finite-packet "
                "GR or tuned-vector beam evolution is run."
            ),
            "symplectic_verification": conv_2em,
        },
        "K1B_gauge_invariant_4d_riemann_and_ppn_theorem": {
            "symbolic_formulas": {
                "R_0yxy_at_010": str(R_0yxy_pt),
                "Delta_R_spatial_at_010": str(Delta_R_sp),
                "Delta_R_00_tr_at_010": str(Delta_R_00_tr),
                "Delta_R_00_rad": str(Delta_R_00_rad),
            },
            "case_evaluations": riemann_table,
            "standard_ppn_g0i_zero_solution": {
                "alpha_1": ppn_alpha1_scalar,
                "alpha_2": ppn_alpha2_scalar,
                "exp_bound_alpha_1": 1e-4,
                "exp_bound_alpha_2": 1e-9,
                "violation_factor_alpha_2": abs(ppn_alpha2_scalar) / 1e-9,
            },
            "ansatz_scope_note": (
                "Within the isotropic-plus-anisotropic boosted ansatz (arbitrary b_00, b_perp), "
                "zeroing all four gauge-invariant curvature differences requires (c_phi=1, c_v=4, h_aniso=4), "
                "and setting (b_00=3/2, b_perp=-1/2) additionally zeroes all 10 exterior vacuum 4D Ricci "
                "components R_{mu nu}(0,1,0) == 0. Other non-ansatz spatial couplings and radiative TT mode "
                "counts are external to this static calculation."
            ),
        },
        "predicates": {
            "k1a_coupled_maxwell_integrator_and_gauss_ok": k1_integrator_ok,
            "k1a_parallel_beam_kill_confirmed": k1_parallel_beam_kill_confirmed,
            "k1b_gauge_invariant_riemann_spin2_kill_confirmed": k1_riemann_theorem_confirmed,
        },
    }


# ==============================================================================
# Section K2: KILL WALL 2 — Fixed Rest-Frame Dispersion & Boosted-Packet Failure
# ==============================================================================


def run_kill_wall_2_preferred_frame_and_boosts(checks, ctx):
    print("\n=== Section K2: KILL WALL 2 — Fixed Rest-Frame UV Dispersion & Boosted-Packet Breakdown ===")
    pts, L, N = ctx["pts"], ctx["L"], ctx["N"]
    d0, abs_d0, W1, sW1 = ctx["d0"], ctx["abs_d0"], ctx["W1"], ctx["sW1"]
    G, B, Vv, inv_Vv = ctx["G"], ctx["B"], ctx["Vv"], ctx["inv_Vv"]
    L0, L0_vn, solve_L0, H_harm = ctx["L0"], ctx["L0_vn"], ctx["solve_L0"], ctx["H_harm"]
    emid, evec = ctx["dec"]["emid"], ctx["dec"]["evec"]

    k1 = 2.0 * math.pi / L
    a_mean = L / (float(N) ** (1.0 / 3.0))  # mean inter-vertex spacing (= 1.0 by construction)

    # --- K2A: Plane-wave phase velocity droop across n_k = 1..6 (Scalar L_0 vs Maxwell B^T B) ---
    pol_z = np.array([0.0, 0.0, 1.0])
    disp_rows = []
    for n_k in range(1, 7):
        kx = n_k * k1
        # Scalar plane wave Rayleigh quotient
        u_sc = np.exp(1j * kx * pts[:, 0])
        w_sc = math.sqrt(float(np.real(np.vdot(u_sc, L0 @ u_sc)) / np.sum(Vv)))
        c_sc = w_sc / kx
        # Transverse Maxwell plane wave Rayleigh quotient
        psi_raw = sW1 * (evec @ pol_z) * np.exp(1j * kx * emid[:, 0])
        rhs_c = G.T @ psi_raw
        ph_p = solve_L0(rhs_c.real) + 1j * solve_L0(rhs_c.imag)
        psi_t = psi_raw - (G @ ph_p)
        psi_t = psi_t - H_harm @ (H_harm.T @ psi_t)
        psi_t /= np.linalg.norm(psi_t)
        w_em = float(np.linalg.norm(B @ psi_t))
        c_em = w_em / kx
        disp_rows.append(
            {
                "n_k": n_k,
                "k": kx,
                "k_a": kx * a_mean,
                "c_ph_scalar": c_sc,
                "c_ph_maxwell": c_em,
                "speed_mismatch_rel": abs(c_em - c_sc) / c_em,
            }
        )

    # Fit low-k quadratic Lorentz violation c_ph(k) = c0 * (1 - xi_2 * (k a)^2) on n_k = 1..4
    ka_fit = np.array([r["k_a"] for r in disp_rows[:4]], dtype=np.float64)
    c_em_fit = np.array([r["c_ph_maxwell"] for r in disp_rows[:4]], dtype=np.float64)
    c_sc_fit = np.array([r["c_ph_scalar"] for r in disp_rows[:4]], dtype=np.float64)
    A_fit = np.column_stack([np.ones(4), -(ka_fit**2)])
    p_em = np.linalg.lstsq(A_fit, c_em_fit, rcond=None)[0]
    p_sc = np.linalg.lstsq(A_fit, c_sc_fit, rcond=None)[0]
    c0_em, xi2_em = float(p_em[0]), float(p_em[1] / p_em[0])
    c0_sc, xi2_sc = float(p_sc[0]), float(p_sc[1] / p_sc[0])
    # Map phase-speed xi2_em -> group-velocity correction v_g/c_0 = 1 - 3*xi2_em*(k a)^2
    # against Level-0 Fermi-LAT GRB 090510 (standard subluminal n=2 group-velocity convention
    # v_g/c_0 = 1 - (3/2)*(E / E_QG,2)^2 with E_QG,2 > 1.3e11 GeV):
    #   3 * xi2_em / E_lat^2 = (3/2) / E_QG,2^2  =>  E_lat = sqrt(2 * xi2_em) * E_QG,2
    # Conditional on identifying the trial-field Rayleigh fit with the propagating IR branch.
    E_qg2_gev = 1.3e11
    hbar_c_gev_m = 1.973269804e-16
    E_lat_min_gev = math.sqrt(2.0 * max(xi2_em, 1e-12)) * E_qg2_gev
    a_max_grb_m = hbar_c_gev_m / E_lat_min_gev

    # --- K2B: Live Boosted Pure-Positive-Frequency Massive Packets on QC 5/3 ---
    M_mv, sig_mv = 2.0, 1.8
    r_mid = np.array([0.5 * L, 0.5 * L, 0.5 * L])
    dr_m = pts - r_mid[None, :]
    dr_m -= L * np.round(dr_m / L)
    env_m = np.exp(-0.5 * np.sum(dr_m * dr_m, axis=1) / (sig_mv**2))
    sV = np.sqrt(Vv)
    inv_sV_vec = 1.0 / sV

    def mv_kg(u):
        return (M_mv**2) * u + (L0_vn @ u)

    # Exact infinite-volume continuum 3D positive-frequency Gaussian-packet averages via
    # Gauss-Hermite x Gauss-Laguerre quadrature:
    #   k_1 = kx + u_h / sig,  k_perp^2 = u_l / sig^2  (weight P(k) proportional to exp(-u_h^2 - u_l))
    # Energy-centroid velocity matches the lattice observable x_E(t):
    #   v_cont_energy_centroid = <k_x * omega>_P / <omega^2>_P
    gh_x, gh_w = roots_hermite(28)
    gl_x, gl_w = roots_laguerre(28)
    gh_w_n = gh_w / math.sqrt(math.pi)

    def exact_cont_pkt_avg(kx_val):
        k1_grid = kx_val + gh_x[:, None] / sig_mv
        kp2_grid = gl_x[None, :] / (sig_mv**2)
        om_grid = np.sqrt(M_mv**2 + k1_grid**2 + kp2_grid)
        W_grid = gh_w_n[:, None] * gl_w[None, :]
        om_l2_mean = float(np.sum(W_grid * om_grid))
        v_energy_centroid = float(np.sum(W_grid * k1_grid * om_grid) / np.sum(W_grid * (om_grid**2)))
        return om_l2_mean, v_energy_centroid

    boost_rows = []
    max_lan_k2 = 0.0
    max_dH_k2 = 0.0
    max_dQ_k2 = 0.0
    for n_k in (0, 2, 4, 6, 8):
        kx = n_k * k1
        psi0 = (env_m * np.exp(1j * kx * dr_m[:, 0])).astype(np.complex128)
        u0 = sV * psi0
        u0 /= np.linalg.norm(u0)
        psi0 = inv_sV_vec * u0

        # Exact positive-frequency partner via deterministic Lanczos: pi0 = -i V^(1/2) sqrt(M^2 + L0_vn) u0
        Q160, ev160, vec160 = lanczos_hermitian_basis(mv_kg, u0, m_steps=160)
        om_u160, min_ev, disc_w = lanczos_apply_power(Q160, ev160, vec160, +0.5)
        Q120, ev120, vec120 = lanczos_hermitian_basis(mv_kg, u0, m_steps=120)
        om_u120, _, _ = lanczos_apply_power(Q120, ev120, vec120, +0.5)
        lan_diff = float(np.linalg.norm(om_u160 - om_u120))
        max_lan_k2 = max(max_lan_k2, lan_diff)

        om_lat_mean = float(np.real(np.vdot(u0, om_u160)))
        pi0 = -1j * sV * om_u160
        Q0 = -float(np.imag(np.vdot(psi0, pi0)))

        # Symplectic leapfrog over T = 2.5, dt = 0.005
        psi, pi = psi0.copy(), pi0.copy()
        dt_b, T_b = 0.005, 2.5

        def obs_b(ps, pn, ref):
            ev = 0.5 * ((np.abs(pn) ** 2) * inv_Vv + Vv * (M_mv**2) * (np.abs(ps) ** 2)) + 0.5 * (
                abs_d0.T @ (0.5 * W1 * (np.abs(d0 @ ps) ** 2))
            )
            Et = float(np.sum(ev))
            dr_l = pts - ref[None, :]
            dr_l -= L * np.round(dr_l / L)
            cm = ref + (ev @ dr_l) / Et
            Qn = -float(np.imag(np.vdot(ps, pn)))
            return Et, cm, Qn

        E0, cm0, _ = obs_b(psi, pi, r_mid)
        cm_r = cm0.copy()
        dH_m, dQ_m = 0.0, 0.0
        f = -Vv * (M_mv**2) * psi - (L0 @ psi)
        nsteps = int(round(T_b / dt_b))
        for st in range(1, nsteps + 1):
            pi += 0.5 * dt_b * f
            psi += dt_b * (inv_Vv * pi)
            f = -Vv * (M_mv**2) * psi - (L0 @ psi)
            pi += 0.5 * dt_b * f
            if st % 25 == 0 or st == nsteps:
                En, cm_r, Qn = obs_b(psi, pi, cm_r)
                dH_m = max(dH_m, abs(En - E0) / E0)
                dQ_m = max(dQ_m, abs(Qn - Q0) / abs(Q0))
        max_dH_k2 = max(max_dH_k2, dH_m)
        max_dQ_k2 = max(max_dQ_k2, dQ_m)

        v_meas = float(cm_r[0] - cm0[0]) / T_b
        om_cont, v_cont = exact_cont_pkt_avg(kx)
        v_shortfall = (1.0 - v_meas / v_cont) if v_cont > 1e-6 else 0.0
        boost_rows.append(
            {
                "n_k": n_k,
                "kx": kx,
                "om_lat_mean": om_lat_mean,
                "om_cont_l2_exact": om_cont,
                "om_rel_err": (om_lat_mean - om_cont) / om_cont,
                "v_meas_energy_centroid": v_meas,
                "v_cont_energy_centroid_exact": v_cont,
                "v_shortfall_frac": v_shortfall,
                "lan_120_160_diff": lan_diff,
                "min_pos_ritz_eval": min_ev,
                "discarded_zero_ritz_weight": disc_w,
                "max_rel_dH": dH_m,
                "max_rel_dQ": dQ_m,
            }
        )

    peak_row = max(boost_rows, key=lambda r: r["v_meas_energy_centroid"])
    v_peak_meas = peak_row["v_meas_energy_centroid"]
    nk_peak_meas = peak_row["n_k"]
    v_nk8 = boost_rows[4]["v_meas_energy_centroid"]
    v_nk8_cont = boost_rows[4]["v_cont_energy_centroid_exact"]
    k2_sim_ok = bool(max_lan_k2 < 1e-8 and max_dH_k2 < 1e-4 and max_dQ_k2 < 1e-12)
    k2_disp_kill_confirmed = bool(
        disp_rows[0]["c_ph_maxwell"] > disp_rows[3]["c_ph_maxwell"] > disp_rows[5]["c_ph_maxwell"]
        and disp_rows[0]["c_ph_scalar"] > disp_rows[3]["c_ph_scalar"] > disp_rows[5]["c_ph_scalar"]
        and xi2_em > 0.008
        and xi2_sc > 0.02
        and a_max_grb_m < 1e-25
    )
    k2_boost_kill_confirmed = bool(
        v_peak_meas < 0.50
        and nk_peak_meas < 8
        and v_nk8 < 0.15 * v_peak_meas
        and v_nk8_cont > 0.80
        and boost_rows[4]["v_shortfall_frac"] > 0.90
    )
    k2_pass = k2_sim_ok and k2_disp_kill_confirmed and k2_boost_kill_confirmed

    record_check(
        checks,
        "K2_kill_wall_2_preferred_frame_dispersion_and_boost_turnover",
        k2_pass,
        f"QC 5/3 trial-field Rayleigh trend (n_k=1->6): Maxwell c_ph={disp_rows[0]['c_ph_maxwell']:.4f}->{disp_rows[5]['c_ph_maxwell']:.4f} "
        f"(xi2={xi2_em:.4f}, cond. GRB090510 group-vel a_max~{a_max_grb_m:.2e} m), Scalar c_ph={disp_rows[0]['c_ph_scalar']:.4f}->"
        f"{disp_rows[5]['c_ph_scalar']:.4f} (xi2={xi2_sc:.4f}); "
        f"5 sampled boosted packets (M=2, Lan={max_lan_k2:.1e}, dH={max_dH_k2:.1e}, dQ={max_dQ_k2:.1e}): "
        f"v_meas peaks at {v_peak_meas:.3f}c (n_k={nk_peak_meas}) then drops to {v_nk8:.4f}c at n_k=8 vs exact continuum "
        f"energy-centroid {v_nk8_cont:.3f}c ({boost_rows[4]['v_shortfall_frac']*100:.1f}% shortfall -> KILL)",
        metric={
            "xi2_maxwell": xi2_em,
            "xi2_scalar": xi2_sc,
            "a_max_grb090510_group_vel_m": a_max_grb_m,
            "boosted_v_peak_meas": v_peak_meas,
            "boosted_nk_peak_meas": nk_peak_meas,
            "boosted_nk8_shortfall": boost_rows[4]["v_shortfall_frac"],
        },
    )

    return {
        "K2A_trial_plane_wave_uv_dispersion_trend": {
            "a_mean": a_mean,
            "dispersion_rows": disp_rows,
            "quadratic_fit_nk1_to_4": {"c0_maxwell": c0_em, "xi2_maxwell": xi2_em, "c0_scalar": c0_sc, "xi2_scalar": xi2_sc},
            "grb090510_E_QG2_gev": E_qg2_gev,
            "group_velocity_conversion_formula": "v_g/c_0 = 1 - 3*xi2*(k*a)^2 = 1 - (3/2)*(E/E_QG,2)^2 => E_lat = sqrt(2*xi2)*E_QG,2",
            "conditional_min_lattice_energy_gev": E_lat_min_gev,
            "conditional_max_lattice_spacing_m": a_max_grb_m,
            "scope_note": (
                "Rayleigh quotients measure trial plane-wave RMS frequencies on the irregular QC 5/3 mesh; "
                "the GRB spacing limit is conditional on identifying this trial-field trend with the "
                "propagating IR dispersion branch."
            ),
        },
        "K2B_live_boosted_massive_packets": {
            "M": M_mv,
            "sigma": sig_mv,
            "T_end": 2.5,
            "dt": 0.005,
            "max_lan_120_160_diff": max_lan_k2,
            "max_rel_dH": max_dH_k2,
            "max_rel_dQ": max_dQ_k2,
            "boost_rows": boost_rows,
            "sampled_v_peak_meas": v_peak_meas,
            "sampled_nk_peak_meas": nk_peak_meas,
            "scope_note": (
                "Samples one fixed-width Gaussian envelope (sigma=1.8) rephased along (1,0,0) at "
                f"n_k in {{0, 2, 4, 6, 8}}; establishes strong turnover and {boost_rows[4]['v_shortfall_frac']*100:.1f}% "
                "high-k velocity shortfall relative to the matched infinite-volume continuum energy-centroid "
                "velocity for these preparations."
            ),
        },
        "predicates": {
            "k2_lanczos_and_symplectic_ok": k2_sim_ok,
            "k2a_uv_dispersion_droop_kill_confirmed": k2_disp_kill_confirmed,
            "k2b_boosted_velocity_turnover_kill_confirmed": k2_boost_kill_confirmed,
        },
    }


# ==============================================================================
# Section K3: KILL WALL 3 — 3+1D Derrick Instability & Classical Non-Quantization
# ==============================================================================


def run_kill_wall_3_derrick_and_non_quantization(checks, ctx):
    print("\n=== Section K3: KILL WALL 3 — 3+1D Derrick Disperse-vs-Collapse & Classical Non-Quantization ===")
    pts, L = ctx["pts"], ctx["L"]
    d0, W1, Vv, inv_Vv, L0 = ctx["d0"], ctx["W1"], ctx["Vv"], ctx["inv_Vv"], ctx["L0"]

    r_mid = np.array([0.5 * L, 0.5 * L, 0.5 * L])
    dr = pts - r_mid[None, :]
    dr -= L * np.round(dr / L)
    r2_v = np.sum(dr * dr, axis=1)

    # --- K3A & K3B: Free dissolution (lam=0) + Attractive cubic -lam |psi|^4 Derrick sweep ---
    M_d, sig_d = 2.0, 1.6
    env_d = np.exp(-0.5 * r2_v / (sig_d**2))
    psi_d0 = (env_d / math.sqrt(float(np.sum(Vv * M_d * env_d * env_d)))).astype(np.complex128)
    pi_d0 = -1j * Vv * M_d * psi_d0

    def evolve_cubic_derrick(lam, dt=0.005, T_end=4.0, stop_peak_mult=25.0):
        psi, pi = psi_d0.copy(), pi_d0.copy()

        def obs(ps, pn):
            rho = (np.abs(ps) ** 2) * Vv
            tot = float(np.sum(rho))
            rms = math.sqrt(float(np.dot(rho, r2_v) / tot))
            pk = float(np.max(np.abs(ps) ** 2))
            top1 = float(np.max(rho) / tot)
            H = (
                0.5 * float(np.sum((np.abs(pn) ** 2) * inv_Vv + Vv * (M_d**2) * (np.abs(ps) ** 2)))
                + 0.5 * float(np.sum(W1 * (np.abs(d0 @ ps) ** 2)))
                - 0.25 * lam * float(np.sum(Vv * (np.abs(ps) ** 4)))
            )
            Qn = -float(np.imag(np.vdot(ps, pn)))
            return rms, pk, top1, H, Qn

        rms0, pk0, top1_0, H0, Q0 = obs(psi, pi)
        max_dH, max_dQ = 0.0, 0.0
        nsteps = int(round(T_end / dt))
        f = -Vv * (M_d**2) * psi - (L0 @ psi) + lam * Vv * (np.abs(psi) ** 2) * psi
        collapsed = False
        t_stop = T_end
        for st in range(1, nsteps + 1):
            pi += 0.5 * dt * f
            psi += dt * (inv_Vv * pi)
            pk_now = float(np.max(np.abs(psi) ** 2))
            f = -Vv * (M_d**2) * psi - (L0 @ psi) + lam * Vv * (np.abs(psi) ** 2) * psi
            pi += 0.5 * dt * f
            if pk_now >= stop_peak_mult * pk0:
                rmsn, pkn, top1n, Hn, Qn = obs(psi, pi)
                max_dH = max(max_dH, abs(Hn - H0) / abs(H0))
                max_dQ = max(max_dQ, abs(Qn - Q0) / abs(Q0))
                collapsed = True
                t_stop = st * dt
                return {
                    "lam": lam,
                    "dt": dt,
                    "rms_0": rms0,
                    "rms_end": rmsn,
                    "peak_0": pk0,
                    "peak_end": pkn,
                    "peak_ratio": pkn / pk0,
                    "top1_vtx_frac_0": top1_0,
                    "top1_vtx_frac_end": top1n,
                    "max_rel_dH": max_dH,
                    "max_rel_dQ": max_dQ,
                    "collapsed_25x": collapsed,
                    "t_stop": t_stop,
                }
            if st % 20 == 0 or st == nsteps:
                rmsn, pkn, top1n, Hn, Qn = obs(psi, pi)
                max_dH = max(max_dH, abs(Hn - H0) / abs(H0))
                max_dQ = max(max_dQ, abs(Qn - Q0) / abs(Q0))
        rmsn, pkn, top1n, _, _ = obs(psi, pi)
        return {
            "lam": lam,
            "dt": dt,
            "rms_0": rms0,
            "rms_end": rmsn,
            "peak_0": pk0,
            "peak_end": pkn,
            "peak_ratio": pkn / pk0,
            "top1_vtx_frac_0": top1_0,
            "top1_vtx_frac_end": top1n,
            "max_rel_dH": max_dH,
            "max_rel_dQ": max_dQ,
            "collapsed_25x": collapsed,
            "t_stop": t_stop,
        }

    derrick_rows = [evolve_cubic_derrick(lam, dt=0.005) for lam in (0.0, 20.0, 40.0, 80.0, 120.0)]
    derrick_lam80_dt0025 = evolve_cubic_derrick(80.0, dt=0.0025)
    lam80_coarse = derrick_rows[3]
    derrick_dH_ratio = lam80_coarse["max_rel_dH"] / derrick_lam80_dt0025["max_rel_dH"]
    derrick_t_diff = abs(lam80_coarse["t_stop"] - derrick_lam80_dt0025["t_stop"])
    derrick_top1_diff = abs(lam80_coarse["top1_vtx_frac_end"] - derrick_lam80_dt0025["top1_vtx_frac_end"])

    # --- K3C: Globally Positive-Definite Saturating Classical Q-Balls (-a |psi|^4 + b |psi|^6) ---
    # U(s) = 0.5*M^2*s^2 - 0.25*a*s^4 + (1/6)*b*s^6 with M=1.6, a=6.0, b=3.6
    # Min of 2*U(s)/s^2 = M^2 - 3*a^2/(16*b) = 2.56 - 1.875 = 0.685 > 0 => H >= 0 globally!
    # Interior charge density q0 ~ sqrt(0.685)*1.25 ~ 1.035 => Q in (35, 52.5, 75) gives three
    # warm-started multi-vertex localized Q-ball solutions; evolved for T=6.0 (>1 full rotation).
    M_q, a_q, b_q = 1.6, 6.0, 3.6
    om_min_sq = (M_q**2) - 3.0 * (a_q**2) / (16.0 * b_q)
    T_q_live = 6.0
    qball_rows = []
    f_prev = 1.1 * np.exp(-0.5 * r2_v / (2.0**2))
    for Q_tgt in (35.0, 52.5, 75.0):
        f0 = f_prev.copy()

        def e_and_g(f):
            I2 = float(np.sum(Vv * f * f))
            om = Q_tgt / I2
            Lf = L0 @ f
            f2 = f * f
            E_val = (
                0.5 * Q_tgt * om
                + 0.5 * float(f @ Lf)
                + float(np.sum(Vv * (0.5 * (M_q**2) * f2 - 0.25 * a_q * f2 * f2 + (1.0 / 6.0) * b_q * f2 * f2 * f2)))
            )
            grad = Lf + Vv * ((M_q**2 - om * om) * f - a_q * f2 * f + b_q * f2 * f2 * f)
            return E_val, grad

        opt = minimize(e_and_g, f0, jac=True, method="L-BFGS-B", options={"gtol": 1e-10, "ftol": 0.0, "maxiter": 800})
        f_sol = opt.x
        f_prev = f_sol.copy()
        I2_sol = float(np.sum(Vv * f_sol * f_sol))
        om_sol = Q_tgt / I2_sol
        E_sol, g_sol = e_and_g(f_sol)
        grad_norm = float(np.linalg.norm(g_sol))
        rho_q = Vv * (f_sol**2)
        p_q = rho_q / float(np.sum(rho_q))
        n_eff_q = float(1.0 / np.sum(p_q * p_q))
        top1_q = float(np.max(p_q))
        rms_q = math.sqrt(float(np.dot(p_q, r2_v)))

        # Verify live unperturbed symplectic persistence over T = 6.0 (> 1 full internal phase rotation), dt = 0.005
        psi_q = f_sol.astype(np.complex128)
        pi_q = -1j * om_sol * Vv * psi_q
        Q_init = -float(np.imag(np.vdot(psi_q, pi_q)))

        def qball_H(ps, pn):
            p2 = np.abs(ps) ** 2
            return (
                0.5 * float(np.sum((np.abs(pn) ** 2) * inv_Vv))
                + 0.5 * float(np.sum(W1 * (np.abs(d0 @ ps) ** 2)))
                + float(np.sum(Vv * (0.5 * (M_q**2) * p2 - 0.25 * a_q * p2 * p2 + (1.0 / 6.0) * b_q * p2 * p2 * p2)))
            )

        def qball_f(ps):
            p2 = np.abs(ps) ** 2
            return -(L0 @ ps) - Vv * (M_q**2 - a_q * p2 + b_q * p2 * p2) * ps

        Hq0 = qball_H(psi_q, pi_q)
        max_dq_H, max_dq_Q = 0.0, 0.0
        fq = qball_f(psi_q)
        nsteps_q = int(round(T_q_live / 0.005))
        for st in range(1, nsteps_q + 1):
            pi_q += 0.0025 * fq
            psi_q += 0.005 * (inv_Vv * pi_q)
            fq = qball_f(psi_q)
            pi_q += 0.0025 * fq
            if st % 50 == 0 or st == nsteps_q:
                Hqn = qball_H(psi_q, pi_q)
                Qqn = -float(np.imag(np.vdot(psi_q, pi_q)))
                max_dq_H = max(max_dq_H, abs(Hqn - Hq0) / abs(Hq0))
                max_dq_Q = max(max_dq_Q, abs(Qqn - Q_init) / abs(Q_init))
        rho_qe = Vv * (np.abs(psi_q) ** 2)
        rms_qe = math.sqrt(float(np.dot(rho_qe, r2_v) / np.sum(rho_qe)))
        qball_rows.append(
            {
                "Q_target": Q_tgt,
                "Q_meas": Q_init,
                "E_total": E_sol,
                "E_over_M_Q": E_sol / (M_q * Q_tgt),
                "omega": om_sol,
                "phase_rotations_in_T_live": T_q_live * om_sol / (2.0 * math.pi),
                "participation_N_eff": n_eff_q,
                "top1_vtx_frac": top1_q,
                "rms_init": rms_q,
                "rms_live_end": rms_qe,
                "rms_rel_drift_live": abs(rms_qe - rms_q) / rms_q,
                "euler_lagrange_grad_norm": grad_norm,
                "live_max_rel_dH": max_dq_H,
                "live_max_rel_dQ": max_dq_Q,
            }
        )

    # First-law secant check dE/dQ vs midpoint omega along the three Q-ball solutions
    dEdQ_01 = (qball_rows[1]["E_total"] - qball_rows[0]["E_total"]) / (qball_rows[1]["Q_target"] - qball_rows[0]["Q_target"])
    om_mid_01 = 0.5 * (qball_rows[0]["omega"] + qball_rows[1]["omega"])
    dEdQ_12 = (qball_rows[2]["E_total"] - qball_rows[1]["E_total"]) / (qball_rows[2]["Q_target"] - qball_rows[1]["Q_target"])
    om_mid_12 = 0.5 * (qball_rows[1]["omega"] + qball_rows[2]["omega"])
    first_law_rel_err_01 = abs(dEdQ_01 - om_mid_01) / om_mid_01
    first_law_rel_err_12 = abs(dEdQ_12 - om_mid_12) / om_mid_12
    max_q_drift = max(r["rms_rel_drift_live"] for r in qball_rows)
    min_q_neff = min(r["participation_N_eff"] for r in qball_rows)
    min_q_rot = min(r["phase_rotations_in_T_live"] for r in qball_rows)

    k3_derrick_kill_confirmed = bool(
        derrick_rows[0]["rms_end"] > 1.15 * derrick_rows[0]["rms_0"]
        and derrick_rows[0]["peak_ratio"] < 0.75
        and derrick_rows[1]["rms_end"] > 1.10 * derrick_rows[1]["rms_0"]
        and not derrick_rows[0]["collapsed_25x"]
        and not derrick_rows[1]["collapsed_25x"]
        and derrick_rows[3]["collapsed_25x"]
        and derrick_rows[4]["collapsed_25x"]
        and derrick_rows[3]["top1_vtx_frac_end"] > 0.45
        and derrick_rows[3]["rms_end"] < 0.80 * derrick_rows[3]["rms_0"]
        and derrick_lam80_dt0025["collapsed_25x"]
        and derrick_t_diff < 0.02
        and derrick_top1_diff < 0.02
        and 3.2 < derrick_dH_ratio < 5.0
        and max(r["max_rel_dQ"] for r in derrick_rows + [derrick_lam80_dt0025]) < 1e-12
    )
    k3_qball_continuous_kill_confirmed = bool(
        om_min_sq > 0.5
        and min_q_neff > 15.0
        and min_q_rot > 1.0
        and all(r["E_over_M_Q"] < 0.95 for r in qball_rows)
        and all(1.4 < r["rms_init"] < 3.5 for r in qball_rows)
        and all(r["euler_lagrange_grad_norm"] < 1e-6 for r in qball_rows)
        and all(r["rms_rel_drift_live"] < 0.005 for r in qball_rows)
        and all(r["live_max_rel_dH"] < 1e-4 and r["live_max_rel_dQ"] < 1e-12 for r in qball_rows)
        and qball_rows[0]["E_total"] < qball_rows[1]["E_total"] < qball_rows[2]["E_total"]
        and qball_rows[0]["omega"] > qball_rows[1]["omega"] > qball_rows[2]["omega"]
        and qball_rows[0]["rms_init"] < qball_rows[1]["rms_init"] < qball_rows[2]["rms_init"]
        and qball_rows[1]["omega"] < dEdQ_01 < qball_rows[0]["omega"]
        and qball_rows[2]["omega"] < dEdQ_12 < qball_rows[1]["omega"]
        and first_law_rel_err_01 < 0.04
        and first_law_rel_err_12 < 0.02
    )
    k3_pass = k3_derrick_kill_confirmed and k3_qball_continuous_kill_confirmed

    record_check(
        checks,
        "K3_kill_wall_3_derrick_concentration_and_classical_non_quantization",
        k3_pass,
        f"Free lam=0 dissolves (rms {derrick_rows[0]['rms_0']:.3f}->{derrick_rows[0]['rms_end']:.3f}, pk={derrick_rows[0]['peak_ratio']:.2f}x); "
        f"Cubic 25x-peak bifurcation: lam=20 disperses (rms->{derrick_rows[1]['rms_end']:.3f}) while lam=80 concentrates onto 1 vertex "
        f"(top1 {lam80_coarse['top1_vtx_frac_0']*100:.1f}%->{lam80_coarse['top1_vtx_frac_end']*100:.1f}% vs dt/2 {derrick_lam80_dt0025['top1_vtx_frac_end']*100:.1f}%, "
        f"t={lam80_coarse['t_stop']:.4f} vs {derrick_lam80_dt0025['t_stop']:.4f}, dH ratio={derrick_dH_ratio:.2f}x -> KILL); "
        f"Bounded Q-balls (om_min^2={om_min_sq:.4f}>0) at Q=(35.0,52.5,75.0): "
        f"E/(MQ)=({qball_rows[0]['E_over_M_Q']:.3f},{qball_rows[1]['E_over_M_Q']:.3f},{qball_rows[2]['E_over_M_Q']:.3f}), "
        f"N_eff=({qball_rows[0]['participation_N_eff']:.1f},{qball_rows[1]['participation_N_eff']:.1f},{qball_rows[2]['participation_N_eff']:.1f}), "
        f"rms=({qball_rows[0]['rms_init']:.3f},{qball_rows[1]['rms_init']:.3f},{qball_rows[2]['rms_init']:.3f}), "
        f"max secant err={max(first_law_rel_err_01, first_law_rel_err_12)*100:.2f}%, "
        f"max live T=6 ({min_q_rot:.2f}+ rot) drift={max_q_drift*100:.5f}% (continuous Q, spin-0 -> KILL)",
        metric={
            "derrick_lam80_top1_frac": lam80_coarse["top1_vtx_frac_end"],
            "derrick_lam80_top1_diff_dt2": derrick_top1_diff,
            "derrick_lam80_dH_conv_ratio": derrick_dH_ratio,
            "qball_min_participation_N_eff": min_q_neff,
            "qball_max_E_over_MQ": max(r["E_over_M_Q"] for r in qball_rows),
            "qball_max_live_rms_drift": max_q_drift,
            "qball_max_first_law_rel_err": max(first_law_rel_err_01, first_law_rel_err_12),
        },
    )

    return {
        "K3AB_derrick_disperse_vs_concentration_on_qc53": {
            "params": {"M": M_d, "sigma": sig_d, "stop_peak_mult": 25.0},
            "lambda_sweep_dt0005": derrick_rows,
            "lam80_dt00025_convergence_check": derrick_lam80_dt0025,
            "lam80_dH_refinement_ratio": derrick_dH_ratio,
            "lam80_collapse_time_diff": derrick_t_diff,
            "lam80_top1_frac_diff": derrick_top1_diff,
            "scope_note": (
                "Establishes resolved finite-time concentration through the 25x peak |psi|^2 threshold "
                "(converged under dt -> dt/2 in crossing time, top-1 vertex weight, and dH) vs. subcritical "
                "dispersion; halting at 25x does not directly prove mathematical blowup to infinity."
            ),
        },
        "K3C_bounded_classical_qball_continuous_spectrum": {
            "params": {"M": M_q, "a": a_q, "b": b_q, "omega_min_sq_positive": om_min_sq, "T_live": T_q_live},
            "qball_solutions": qball_rows,
            "first_law_dEdQ_check": {
                "dEdQ_01": dEdQ_01,
                "om_mid_01": om_mid_01,
                "rel_err_01": first_law_rel_err_01,
                "dEdQ_12": dEdQ_12,
                "om_mid_12": om_mid_12,
                "rel_err_12": first_law_rel_err_12,
            },
            "scope_note": (
                "Demonstrates three approximate stationary multi-vertex (N_eff > 15) spin-0 solutions at "
                "continuous-parameter charges Q in {35.0, 52.5, 75.0} obeying dE/dQ = omega and persisting "
                "over unperturbed T=6.0 (> 1 full phase rotation); classical phase space admits continuous Q "
                "without charge/mass quantization or spin-1/2 statistics (existence of a stable branch for "
                "every Q >= Q_min is not exhaustively proven by three samples)."
            ),
        },
        "predicates": {
            "k3ab_derrick_concentration_bifurcation_kill_confirmed": k3_derrick_kill_confirmed,
            "k3c_classical_qball_continuous_non_quantization_kill_confirmed": k3_qball_continuous_kill_confirmed,
        },
    }


def main():
    t0 = time.perf_counter()
    print(
        "Probe Step 9 (Kill-First Stress Test): Locating the Three Hard Physical Failure Walls "
        "of the Static 3+1D QC 5/3 Scalar-Stiffness Plaquette Medium"
    )
    checks = []
    ctx, sec_k0 = build_qc53_context(checks)
    sec_k1 = run_kill_wall_1_spin2_and_parallel_light(checks, ctx)
    sec_k2 = run_kill_wall_2_preferred_frame_and_boosts(checks, ctx)
    sec_k3 = run_kill_wall_3_derrick_and_non_quantization(checks, ctx)

    passed = sum(1 for c in checks if c["passed"])
    total = len(checks)
    elapsed = time.perf_counter() - t0
    run_valid = passed == total

    p0 = sec_k0["predicates"]
    p1 = sec_k1["predicates"]
    p2 = sec_k2["predicates"]
    p3 = sec_k3["predicates"]

    verdicts = {
        "K0_qc53_substrate": {
            "qc53_mesh_seam_and_shared_L0_certified": "pass" if p0["qc53_substrate_certified_ok"] else "fail",
        },
        "K1_spin2_gravity_and_preferred_frame_wall": {
            "coupled_3d_maxwell_phi_integrator_verified": (
                "pass" if p1["k1a_coupled_maxwell_integrator_and_gauss_ok"] else "fail"
            ),
            "probe8_scalar_medium_fails_parallel_light_beam_cancellation": (
                "killed_as_predicted" if p1["k1a_parallel_beam_kill_confirmed"] else "not_killed"
            ),
            "scalar_and_scalar_plus_vector_fail_gauge_invariant_4d_riemann_isotropy": (
                "killed_as_predicted" if p1["k1b_gauge_invariant_riemann_spin2_kill_confirmed"] else "not_killed"
            ),
        },
        "K2_preferred_rest_frame_and_lorentz_wall": {
            "lanczos_and_symplectic_boost_evolution_verified": (
                "pass" if p2["k2_lanczos_and_symplectic_ok"] else "fail"
            ),
            "qc53_trial_rayleigh_uv_droop_and_conditional_grb_sub_1e_25m_scale": (
                "killed_as_predicted" if p2["k2a_uv_dispersion_droop_kill_confirmed"] else "not_killed"
            ),
            "qc53_sampled_boosted_massive_packets_turnover_and_high_k_shortfall": (
                "killed_as_predicted" if p2["k2b_boosted_velocity_turnover_kill_confirmed"] else "not_killed"
            ),
        },
        "K3_stable_discrete_particle_wall": {
            "3d_cubic_disperse_vs_25x_peak_concentration_bifurcation": (
                "killed_as_predicted" if p3["k3ab_derrick_concentration_bifurcation_kill_confirmed"] else "not_killed"
            ),
            "bounded_classical_qball_admits_continuous_Q_spin0_samples": (
                "killed_as_predicted" if p3["k3c_classical_qball_continuous_non_quantization_kill_confirmed"] else "not_killed"
            ),
        },
    }

    script_sha256 = hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
    payload = {
        "probe": "probe9_3d_quasicrystal_kill_walls",
        "environment": {
            "python": sys.version.split()[0],
            "platform": platform.platform(),
            "numpy": np.__version__,
            "scipy": scipy.__version__,
            "sympy": sp.__version__,
            "explicit_script_rng": False,
            "eigsh_deterministic_v0": True,
            "qhull_dependency_note": (
                "SciPy bundled Qhull initializes an internal PRNG; mesh coordinates use "
                "deterministic sine tie-breaking with no random joggle and are verified to "
                "identical canonical periodic tetrahedron sets at eps_tie=1e-5 vs 1e-6."
            ),
            "uses_expm_multiply": False,
            "script_sha256": script_sha256,
        },
        "run_valid": run_valid,
        "checks_passed": passed,
        "checks_total": total,
        "elapsed_seconds": round(elapsed, 3),
        "verdicts": verdicts,
        "checks": checks,
        "section_K0_substrate": sec_k0,
        "section_K1_spin2_and_parallel_light": sec_k1,
        "section_K2_preferred_frame_and_boosts": sec_k2,
        "section_K3_derrick_and_non_quantization": sec_k3,
    }
    OUT_JSON.write_text(json.dumps(payload, indent=2), encoding="utf-8")
    print(f"\n=== SUMMARY: {passed}/{total} kill-wall checks PASS | run_valid={run_valid} | {elapsed:.2f}s ===")
    print(f"Results written to: {OUT_JSON}")
    if not run_valid:
        sys.exit(1)


if __name__ == "__main__":
    main()
