#!/usr/bin/env python3
"""
Probe Step 8 (Track 1 / Path 2 in True 3+1D — Core 0PN Gravity Priority):
  3D Periodic Icosahedral Approximant (QC 5/3) —
  0PN Newtonian Free Fall, Weak Equivalence Principle, Live Symplectic
  Two-Body Mutual Attraction, 3D Maxwell Light Bending, and Imposed 2x
  Radiation-Sourcing Response.

What this script tests (true 3+1D semidiscrete cochain/simplicial operators on
QC 5/3: discrete Poisson solve + symplectic Hamiltonian wave evolution; no
continuum finite-difference/FEM grid; no GR field equations imported as axioms;
zero explicit script-level RNG, explicit deterministic eigsh starting vector v0,
deterministic Lanczos preparation, and zero scipy expm_multiply — noting that
SciPy's bundled Qhull initializes an internal PRNG during Delaunay construction,
while our mesh uses deterministic sine tie-breaking and is verified to identical
canonical periodic tetrahedron sets at eps_tie = 1e-5 vs 1e-6):

  Section A — QC 5/3 Mesh Certification, 0PN Free Fall & Equivalence Principle:
    - Exact 6D -> 3D canonical icosahedral Fibonacci rational approximant QC 5/3
      (N=2,440, L=13.462631, E=17,080, F=29,280, 14,640 tets) with wrapping
      periodic spatial-hash deduplication (self-tested on face, edge, and corner
      seam pairs) and independent toroidal cKDTree minimum-distance verification.
    - Exact unperturbed metric weights (W_1 = 3 V_e / l_e^2, W_2 = 3 V_f / A_f^2),
      dual vertex volumes V_v (sum(V_v) == L^3), Euler chi=0, 2 opposite-oriented
      tets/face, d_1 @ d_0 = 0, exact canonical periodic tetrahedron set equality
      between eps_tie = 1e-5 and 1e-6, deterministic-v0 L_0 = G^T G nullity == 1,
      sparse solve residual < 1e-12, and single-shell Ewald fit.
    - Imposed scalar optical-metric stiffness material law (explicitly flagged as
      a material-law hypothesis, NOT derived from spin-2 tensor GR and supplying
      no independent force law for two draining mouths):
        H_mat(psi, pi; phi) =
            0.5 * sum_v e^{-gamma * phi_v} (|pi_v|^2 / V_v + V_v M^2 |psi_v|^2)
          + 0.5 * sum_e e^{-3 * gamma * phi_e} W_{1,e} |(d_0 psi)_e|^2
      sourced by the EXACT SAME L_0 = G^T G operator as Probe 7's light and Coulomb.
    - Finite-mesh width trend (sigma = 1.10 -> 1.50 -> 2.00 in cosine potential
      phi = A cos(k_1 x) vs. initial Gaussian-density average reference).
    - Distance-law check across R in {2.8, 3.6, 4.4} against periodic
      Gaussian-convolved 3D Ewald Newtonian gravity (separating radial-shape
      consistency from absolute normalization and reporting raw, control, and net).
    - Two-direction comparison at matched radius R = 3.6: axis (1,0,0) vs.
      3D body diagonal (1,1,1)/sqrt(3), reporting raw, net, and Ewald-normalized.
    - Weak Equivalence Principle at R = 3.6 across 6 preparations: M in {4, 6, 10},
      +Q (Q0 > 0), -Q (Q0 < 0), neutral real Q=0, and 4x energy/amplitude,
      reporting BOTH raw and subtracted spreads plus exact U(1) conservation.

  Section B — Live Dynamical Two-Body Mutual Free Fall & Bare-Energy Balance:
    - ZERO fixed external potential: TWO live localized massive 3D wave-packets
      with unequal energies (E_1 = 12, +Q left; E_2 = 6, -Q right; R_0 = 4.0)
      coupled dynamically to the live symplectic stiffness field (phi, pi_phi)
      under ONE conservative Hamiltonian H = H_1 + H_2 + H_3 with exact 3-piece
      symmetric Strang splitting:
        H_1 = K_matter,
        H_2 = U_mass + U_edge + U_phi_grad + U_bg,
        H_3 = K_phi,
        Flow_3(dt/2) o Flow_2(dt/2) o Flow_1(dt) o Flow_2(dt/2) o Flow_3(dt/2).
    - Explicit single-body live self-force controls (E_1=12, E_2=0 and E_1=0, E_2=6)
      to separate genuine mutual two-body attraction from discrete mesh self-force.
    - Verifies mutual inward displacement cm(T) - cm(0), approximate bare-energy-
      weighted action-reaction balance (|a_B_mut / a_A_mut| vs bare E_1/E_2 = 2.0;
      no independent total field+matter momentum is measured), exact 2nd-order dt
      convergence (BOTH dH refinement ratios, full 6-vector state, AND phi-sector),
      6-vector dual-momentum time-reversibility, U(1) charge sign & conservation,
      and edge-flip (~1/3 of 17,080 edges) + vertex-relabeling (all 2,440 vertices)
      invariance across ALL SIX evolved fields plus endpoint energy.

  Section C — 3D Maxwell Light Bending & Imposed 2x Radiation-Sourcing Response:
    - Uses the EXACT SAME QC 5/3 Maxwell plaquettes (d_0, d_1, W_1, W_2) with
      H_EM = 0.5 * sum_e e^{-alpha_n gamma phi_e} psi_D^2
           + 0.5 * sum_f e^{-alpha_n gamma phi_f} psi_B^2.
    - Localized 3D transverse +x-traveling photon packets at a single carrier
      k_x = 4 (2*pi/L) prepared via deterministic Lanczos (m=160 vs 120 certified,
      discarded zero-Ritz weight < 1e-24 across all three photon preparations)
      for BOTH orthogonal polarizations (e_z and e_y).
    - Compares alpha_n = 0 (zero gravity), alpha_n = 1 (single-scalar conformal),
      and alpha_n = 2 (imposed optical-GR coupling): verifies inward deflection,
      single-carrier dual-polarization agreement, comparison to a calibrated c_0^2
      periodic ray-optics estimate (without separating diffraction from lattice
      dispersion), ~2.00x weak-field deflection ratio, exact local Gauss's law
      ||G^T psi_D||_2 < 1e-13 across every step of every run (including
      inhomogeneous phi, dt-refinements, reversal return leg, and Tolman photon),
      2nd-order Verlet convergence (BOTH dE ratios + 2-vector state), and 2-vector
      time-reversibility.
    - Imposed 2x radiation-sourcing ("Tolman") consistency check: verifies that
      the alpha_n = 2 coupling input S_EM = 2 g E_EM vs S_rest = g (E + 2 E_grad)
      at equal bare energy and ~0.34%-matched RMS radii produces ~2x integrated
      source and ~1.92x net acceleration of a live test packet in two frozen
      sourced fields (reporting raw falls, zero-gravity control, and RMS radii).

  Explicit Scope & Open Limitations (recorded in JSON verdicts):
    - Tests an imposed scalar optical-metric stiffness material law.
    - Does NOT supply spin-2 gravitomagnetic frame-dragging (g_0i), gravitational
      wave +/x polarizations, preferred-frame PPN alpha_1 = alpha_2 = 0, or an
      independent force law for two draining mouths.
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
from scipy.sparse import csr_matrix, diags
from scipy.sparse.linalg import eigsh, factorized
from scipy.spatial import Delaunay, cKDTree
from scipy.special import erfc

ROOT = Path(__file__).resolve().parents[1]
RESULTS_DIR = ROOT / "results"
RESULTS_DIR.mkdir(parents=True, exist_ok=True)
OUT_JSON = RESULTS_DIR / "probe8_3d_quasicrystal_0pn_gravity_results.json"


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
# 3D Periodic Icosahedral Approximant & Periodic Delaunay DEC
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

    # Deterministic non-boundary offset vector for acceptance window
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


def exact_periodic_convolved_ewald_accel(r_vec, L, E_src, sig_src, sig_pkt_dens, gamma_g, c_phi, n_cut=10):
    """
    Exact periodic-box 3D Newtonian acceleration along unit vector u = r_vec / |r_vec|
    of a Gaussian test energy density (width sig_pkt_dens) at displacement r_vec from
    a Gaussian source energy density (width sig_src, total energy E_src), solving
      -Delta phi = (gamma_g / c_phi^2) * (rho_src - E_src / L^3),  a = +gamma_g * grad(phi).
    Evaluated by exact rapidly converging Fourier sum (exp(-0.5 k^2 sig_eff^2)).
    """
    rv = np.asarray(r_vec, dtype=np.float64)
    uhat = rv / float(np.linalg.norm(rv))
    sig_eff2 = sig_src * sig_src + sig_pkt_dens * sig_pkt_dens
    rng = np.arange(-n_cut, n_cut + 1)
    nx, ny, nz = np.meshgrid(rng, rng, rng, indexing="ij")
    nx, ny, nz = nx.ravel(), ny.ravel(), nz.ravel()
    m = (nx != 0) | (ny != 0) | (nz != 0)
    kvecs = (2.0 * math.pi / L) * np.column_stack([nx[m], ny[m], nz[m]])
    k2 = np.sum(kvecs**2, axis=1)
    ku = kvecs @ uhat
    kr = kvecs @ rv
    dG_du = -(1.0 / (L**3)) * float(np.sum((ku * np.sin(kr) / k2) * np.exp(-0.5 * k2 * sig_eff2)))
    return (gamma_g * gamma_g * E_src / (c_phi * c_phi)) * dG_du


def lanczos_maxwell_basis(B, psi_E, m_steps=160):
    """100% deterministic complex Lanczos Krylov basis of A = B^T B (0 RNG)."""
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


def lanczos_pos_B_partner(B, Q, t_ev, t_vec, ritz_tol=1e-8):
    """Compute B (B^T B)^(-1/2) psi_E filtering roundoff zero-Ritz modes."""
    nz = t_ev > ritz_tol
    disc_w = float(np.sum(np.abs(t_vec[0, ~nz]) ** 2)) if np.any(~nz) else 0.0
    min_pos_ev = float(np.min(t_ev[nz]))
    w = np.sqrt(t_ev[nz])
    t_vec_nz = t_vec[:, nz]
    c0 = t_vec_nz[0, :].conj()
    psi_B = B @ (Q @ (t_vec_nz @ ((1.0 / w) * c0)))
    return psi_B, min_pos_ev, disc_w


# ==============================================================================
# Build Shared QC 5/3 Substrate Context
# ==============================================================================


def build_qc53_context(checks):
    print("\n=== Section A0: QC 5/3 Plaquette Substrate, Seam Dedup & Shared L_0 Certification ===")
    pts, L = build_3d_icosahedral_approximant(5, 3)

    # Self-test wrapping periodic deduplication on face, edge, and corner seam pairs + non-dup control
    seam_L = L
    seam_test_pts = np.array(
        [
            # Face seam pair (dist = 4e-7 < 1e-6 -> merge to 1)
            [2e-7, 3.1, 4.2],
            [seam_L - 2e-7, 3.1, 4.2],
            # Edge seam pair (dist = sqrt(2)*4e-7 = 5.66e-7 < 1e-6 -> merge to 1)
            [2e-7, 2e-7, 5.5],
            [seam_L - 2e-7, seam_L - 2e-7, 5.5],
            # Corner seam pair (dist = sqrt(3)*4e-7 = 6.93e-7 < 1e-6 -> merge to 1)
            [2e-7, 2e-7, 2e-7],
            [seam_L - 2e-7, seam_L - 2e-7, seam_L - 2e-7],
            # Non-duplicate seam-adjacent control pair (dist = 2e-5 > 1e-6 -> keep 2)
            [1e-5, 2.0, 2.0],
            [seam_L - 1e-5, 2.0, 2.0],
        ],
        dtype=np.float64,
    )
    seam_face_out = len(deduplicate_periodic_points(seam_test_pts[0:2], seam_L, tol=1e-6))
    seam_edge_out = len(deduplicate_periodic_points(seam_test_pts[2:4], seam_L, tol=1e-6))
    seam_corner_out = len(deduplicate_periodic_points(seam_test_pts[4:6], seam_L, tol=1e-6))
    seam_ctrl_out = len(deduplicate_periodic_points(seam_test_pts[6:8], seam_L, tol=1e-6))
    seam_all_out = len(deduplicate_periodic_points(seam_test_pts, seam_L, tol=1e-6))
    seam_dedup_ok = bool(
        seam_face_out == 1
        and seam_edge_out == 1
        and seam_corner_out == 1
        and seam_ctrl_out == 2
        and seam_all_out == 5
    )

    # Independent periodic nearest-neighbor check on actual 2,440 QC 5/3 vertices via cKDTree(boxsize=L)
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
    edge_row_err = float(np.max(np.abs(np.asarray(edge_vtx_avg.sum(axis=1)).ravel() - 1.0)))
    face_row_err = float(np.max(np.abs(np.asarray(face_vtx_avg.sum(axis=1)).ravel() - 1.0)))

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

    # Certify L_0 nullity == 1 and lowest shell-1 eigenvalues with explicit deterministic Krylov v0
    inv_sV = diags(1.0 / np.sqrt(Vv))
    L0_vn = (inv_sV @ L0 @ inv_sV).tocsc()
    v0_det = np.sin(1.0 + 0.73 * np.arange(N, dtype=np.float64))
    ev_low, _ = eigsh(L0_vn, k=8, sigma=-1e-4, which="LM", v0=v0_det)
    ev_low = np.sort(np.real(ev_low))
    n_zero_ev = int(np.sum(np.abs(ev_low) < 1e-10))
    max_zero_ev = float(abs(ev_low[0]))
    k1 = 2.0 * math.pi / L
    shell1_eps_mean = float(np.mean(ev_low[1:7]) / (k1 * k1))
    first_nz_ev = float(ev_low[1])

    # Certify sparse solve residual & single-shell (2.2 <= r <= 0.48 L) Ewald fit of L_0^(-1)
    rhs_pt = -v_norm.copy()
    rhs_pt[0] += 1.0
    phi_pt = solve_L0(rhs_pt)
    solve_resid = float(np.linalg.norm(L0 @ phi_pt - rhs_pt) / np.linalg.norm(rhs_pt))

    dr0 = pts - pts[0][None, :]
    dr0 -= L * np.round(dr0 / L)
    r0 = np.linalg.norm(dr0, axis=1)
    m_far = (r0 >= 2.2) & (r0 <= 0.48 * L)
    ge_far = ewald_3d_coulomb(dr0[m_far], L, n_real=4, n_rec=5)
    a_ew, b_ew = np.linalg.lstsq(np.column_stack([ge_far, np.ones(len(ge_far))]), phi_pt[m_far], rcond=None)[0]
    eps_ew = float(1.0 / a_ew)
    pt_rms_ew = float(
        np.sqrt(np.mean(((phi_pt[m_far] - (a_ew * ge_far + b_ew)) / (a_ew / (4.0 * math.pi * r0[m_far]))) ** 2))
    )

    # Certify harmonic 1-form basis H_harm (3 modes on T^3)
    h_cols = []
    for axis in range(3):
        raw = sW1 * dec["evec"][:, axis]
        ph_h = solve_L0(G.T @ raw)
        h_cols.append(raw - G @ ph_h)
    H_harm, _ = np.linalg.qr(np.column_stack(h_cols))
    max_harm_B = float(np.max(np.linalg.norm(B @ H_harm, axis=0)))

    a0_topo_ok = bool(
        seam_dedup_ok
        and min_toroidal_pair_dist > 0.5
        and N == 2440
        and dec["euler_chi"] == 0
        and dec["all_faces_have_2_opposite_tets"]
        and dec["vol_err"] < 1e-11
        and vol_sum_err < 1e-11
        and dec["min_vol"] > 0.10
        and dec["d1d0_err"] == 0.0
        and tie_eq
        and edge_row_err < 1e-14
        and face_row_err < 1e-14
    )
    a0_op_ok = bool(
        n_zero_ev == 1
        and max_zero_ev < 1e-12
        and first_nz_ev > 0.15
        and solve_resid < 1e-12
        and max_harm_B < 1e-13
        and 0.94 < eps_ew < 1.04
        and pt_rms_ew < 0.035
    )
    a0_pass = a0_topo_ok and a0_op_ok

    record_check(
        checks,
        "A0_qc_5_3_mesh_seam_cert_and_shared_L0_ewald",
        a0_pass,
        f"QC 5/3 (N={N}, L={L:.4f}, E={E_n}, F={F_n}, tets={dec['n_tets']}): "
        f"seam_dedup={seam_dedup_ok}, min_torus_dist={min_toroidal_pair_dist:.4f}, "
        f"chi={dec['euler_chi']}, opp2={dec['all_faces_have_2_opposite_tets']}, "
        f"canon_tet_eq(1e-5==1e-6)={tie_eq}, vol_err={dec['vol_err']:.1e}, "
        f"vol_sum_err={vol_sum_err:.1e}, d1@d0={dec['d1d0_err']:.1e}; "
        f"shared L0 (det v0): n_zero={n_zero_ev}, solve_resid={solve_resid:.1e}, harm_B={max_harm_B:.1e}, "
        f"shell1 eps={shell1_eps_mean:.4f}, shell-fit Ewald eps={eps_ew:.4f}, rel RMS={pt_rms_ew*100:.2f}%",
        metric={
            "N": N,
            "L": L,
            "min_toroidal_pair_dist": min_toroidal_pair_dist,
            "solve_resid": solve_resid,
            "shell1_eps_mean": shell1_eps_mean,
            "ewald_eps_eff": eps_ew,
            "ewald_pointwise_rms": pt_rms_ew,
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
        "abs_d1": abs_d1,
        "edge_vtx_avg": edge_vtx_avg,
        "face_vtx_avg": face_vtx_avg,
        "Vv": Vv,
        "inv_Vv": inv_Vv,
        "v_norm": v_norm,
        "G": G,
        "B": B,
        "L0": L0,
        "solve_L0": solve_L0,
        "H_harm": H_harm,
    }
    report = {
        "N": N,
        "L": L,
        "E": E_n,
        "F": F_n,
        "n_tets": dec["n_tets"],
        "periodic_seam_dedup_selftest": {
            "face_pair_out": seam_face_out,
            "edge_pair_out": seam_edge_out,
            "corner_pair_out": seam_corner_out,
            "non_dup_control_out": seam_ctrl_out,
            "combined_8_to_5_out": seam_all_out,
            "passed": seam_dedup_ok,
        },
        "min_toroidal_pair_dist_ckdtree": min_toroidal_pair_dist,
        "euler_chi": dec["euler_chi"],
        "all_faces_2_opposite_tets": dec["all_faces_have_2_opposite_tets"],
        "tie_break_canon_tet_set_equal_1e5_vs_1e6": tie_eq,
        "min_vol": dec["min_vol"],
        "vol_err": dec["vol_err"],
        "vertex_vol_sum_err": vol_sum_err,
        "d1d0_err": dec["d1d0_err"],
        "edge_vtx_avg_rowsum_err": edge_row_err,
        "face_vtx_avg_rowsum_err": face_row_err,
        "eigsh_deterministic_v0": True,
        "L0_n_zero_evals": n_zero_ev,
        "L0_max_zero_eval": max_zero_ev,
        "L0_first_nz_eval": first_nz_ev,
        "L0_shell1_eps_mean": shell1_eps_mean,
        "L0_sparse_solve_rel_resid": solve_resid,
        "max_harm_B_norm": max_harm_B,
        "L0_single_shell_ewald_fit": {
            "r_min": 2.2,
            "r_max": 0.48 * L,
            "n_vertices_in_shell": int(np.sum(m_far)),
            "fit_slope_inv_eps_eff": eps_ew,
            "fit_offset_b_ew": float(b_ew),
            "residual_rms_norm_by_a_over_4pir": pt_rms_ew,
        },
        "predicates": {
            "qc53_seam_topo_and_canon_tet_ok": a0_topo_ok,
            "shared_L0_and_ewald_ok": a0_op_ok,
        },
    }
    return ctx, report


# ==============================================================================
# Shared Massive Wave-Packet Helpers
# ==============================================================================


def make_scalar_packet(ctx, r0, sigma, M, E_target=1.0, sgn_q=1):
    """
    Build a localized massive 3D scalar wave-packet centered at r0 with width sigma,
    mass M, bare rest energy E_target, and U(1) charge sign sgn_q in {+1, -1, 0}.
    """
    pts, L, Vv, N = ctx["pts"], ctx["L"], ctx["Vv"], ctx["N"]
    dr = pts - np.asarray(r0, dtype=np.float64)[None, :]
    dr -= L * np.round(dr / L)
    env = np.exp(-0.5 * np.sum(dr * dr, axis=1) / (sigma * sigma))
    if sgn_q != 0:
        norm = math.sqrt(float(np.sum(Vv * (M * M) * (env * env))) / E_target)
        psi = (env / norm).astype(np.complex128)
        pi = (-1j * float(sgn_q)) * Vv * M * psi
    else:
        norm = math.sqrt(0.5 * float(np.sum(Vv * (M * M) * (env * env))) / E_target)
        psi = (env / norm).astype(np.complex128)
        pi = np.zeros(N, dtype=np.complex128)
    return psi, pi


def scalar_packet_energy_cm_charge(ctx, psi, pi, M, phi, phi_e, gamma_g, r_ref, grad_exp=3.0):
    """Compute packet energy, unwrapped center-of-energy, and conserved U(1) charge Q."""
    pts, L, Vv, inv_Vv = ctx["pts"], ctx["L"], ctx["Vv"], ctx["inv_Vv"]
    d0, abs_d0, W1 = ctx["d0"], ctx["abs_d0"], ctx["W1"]
    ef_m = np.exp(-gamma_g * phi)
    e_v = 0.5 * ef_m * ((np.abs(pi) ** 2) * inv_Vv + Vv * (M * M) * (np.abs(psi) ** 2))
    e_edge = 0.5 * np.exp(-grad_exp * gamma_g * phi_e) * W1 * (np.abs(d0 @ psi) ** 2)
    e_v = e_v + 0.5 * (abs_d0.T @ e_edge)
    E_tot = float(np.sum(e_v))
    dr = pts - np.asarray(r_ref, dtype=np.float64)[None, :]
    dr -= L * np.round(dr / L)
    cm = np.asarray(r_ref, dtype=np.float64) + (e_v @ dr) / E_tot
    # Conserved canonical U(1) Noether charge Q = -Im(sum_v psi_v^* pi_v),
    # so positive-frequency pi = -i sgn_q V_v M psi carries Q = +sgn_q * E_target / M.
    Q_u1 = -float(np.imag(np.vdot(psi, pi)))
    return E_tot, cm, Q_u1


# ==============================================================================
# Section A: 0PN Free Fall, Width Trend, Distance Shape, Two-Direction & WEP
# ==============================================================================


def run_section_a_0pn_free_fall_and_wep(checks, ctx):
    print("\n=== Section A: 0PN Newtonian Free Fall, Distance Shape, Two-Direction Check & WEP ===")
    pts, L, N = ctx["pts"], ctx["L"], ctx["N"]
    d0, W1, Vv, inv_Vv, v_norm = ctx["d0"], ctx["W1"], ctx["Vv"], ctx["inv_Vv"], ctx["v_norm"]
    edge_vtx_avg, solve_L0 = ctx["edge_vtx_avg"], ctx["solve_L0"]

    def evolve_static_packet(r2, uhat, M2, sigma, phi_in, gamma_g, sgn_q=1, E_target=1.0, dt=0.005, T_end=2.5):
        psi, pi = make_scalar_packet(ctx, r2, sigma, M2, E_target=E_target, sgn_q=sgn_q)
        phi_e = edge_vtx_avg @ phi_in
        ef_m = np.exp(-gamma_g * phi_in)
        L_eff = (d0.T @ diags(np.exp(-3.0 * gamma_g * phi_e) * W1) @ d0).tocsr()

        E0, cm0, Q0 = scalar_packet_energy_cm_charge(ctx, psi, pi, M2, phi_in, phi_e, gamma_g, r2)
        ts = [0.0]
        s_proj = [0.0]
        max_rel_dE = 0.0
        max_dQ = 0.0

        f = -ef_m * Vv * (M2 * M2) * psi - (L_eff @ psi)
        nsteps = int(round(T_end / dt))
        for st in range(1, nsteps + 1):
            pi += 0.5 * dt * f
            psi += dt * (ef_m * inv_Vv * pi)
            f = -ef_m * Vv * (M2 * M2) * psi - (L_eff @ psi)
            pi += 0.5 * dt * f
            if st % 10 == 0:
                En, cmn, Qn = scalar_packet_energy_cm_charge(ctx, psi, pi, M2, phi_in, phi_e, gamma_g, r2)
                max_rel_dE = max(max_rel_dE, abs(En - E0) / E0)
                if abs(Q0) > 1e-12:
                    max_dQ = max(max_dQ, abs(Qn - Q0) / abs(Q0))
                else:
                    max_dQ = max(max_dQ, abs(Qn))
                ts.append(st * dt)
                s_proj.append(float(np.dot(cmn - cm0, uhat)))
        p2 = np.polyfit(ts, s_proj, 2)
        return {
            "Q0": Q0,
            "a_meas": 2.0 * float(p2[0]),
            "disp_end": float(s_proj[-1]),
            "max_rel_dE": max_rel_dE,
            "max_dQ": max_dQ,
        }

    # 1) Finite-mesh packet-width trend in cosine potential phi = A cos(k1 x) vs initial Gaussian-avg ref
    k1 = 2.0 * math.pi / L
    g_cos, A_cos = 0.10, 0.20
    phi_cos = A_cos * np.cos(k1 * pts[:, 0])
    r_cos = np.array([0.25 * L, 0.5 * L, 0.5 * L])
    u_x = np.array([1.0, 0.0, 0.0])
    width_trend_scan = []
    for sig_c in (1.10, 1.50, 2.00):
        r_g = evolve_static_packet(r_cos, u_x, M2=8.0, sigma=sig_c, phi_in=phi_cos, gamma_g=g_cos)
        r_0 = evolve_static_packet(r_cos, u_x, M2=8.0, sigma=sig_c, phi_in=np.zeros(N), gamma_g=0.0)
        a_net = r_g["a_meas"] - r_0["a_meas"]
        a_ref = -g_cos * A_cos * k1 * math.exp(-0.5 * ((k1 * sig_c / math.sqrt(2.0)) ** 2))
        width_trend_scan.append(
            {
                "sigma": sig_c,
                "a_raw": r_g["a_meas"],
                "a_zero_grav_baseline": r_0["a_meas"],
                "a_net": a_net,
                "a_initial_gaussian_avg_ref": a_ref,
                "ratio_net_to_ref": a_net / a_ref,
            }
        )

    # 2) Build static central stiffness field phi_src from localized source mass (E_src = 12, sig_src = 0.85)
    r1 = np.array([0.5 * L, 0.5 * L, 0.5 * L])
    gamma_g = 0.30
    c_phi = 1.0
    E_src = 12.0
    sig_src = 0.85
    dr_s = pts - r1[None, :]
    dr_s -= L * np.round(dr_s / L)
    rho_s = Vv * np.exp(-0.5 * np.sum(dr_s * dr_s, axis=1) / (sig_src * sig_src))
    rho_s *= E_src / float(np.sum(rho_s))
    phi_src = solve_L0((gamma_g / (c_phi * c_phi)) * (rho_s - E_src * v_norm))
    phi_zero = np.zeros(N, dtype=np.float64)

    # 3) Distance scaling across R in {2.8, 3.6, 4.4} at M = 6.0, sig = 1.50
    sig_test = 1.50
    sig_pkt_dens = sig_test / math.sqrt(2.0)
    dist_rows = []
    for R in (2.8, 3.6, 4.4):
        r2 = r1 + R * u_x
        rg = evolve_static_packet(r2, u_x, M2=6.0, sigma=sig_test, phi_in=phi_src, gamma_g=gamma_g)
        r0 = evolve_static_packet(r2, u_x, M2=6.0, sigma=sig_test, phi_in=phi_zero, gamma_g=0.0)
        a_net = rg["a_meas"] - r0["a_meas"]
        a_ew = exact_periodic_convolved_ewald_accel(R * u_x, L, E_src, sig_src, sig_pkt_dens, gamma_g, c_phi)
        dist_rows.append(
            {
                "R": R,
                "a_raw": rg["a_meas"],
                "a_zero_grav_baseline": r0["a_meas"],
                "a_net": a_net,
                "a_exact_periodic_conv_ewald": a_ew,
                "ratio_raw_to_ewald": rg["a_meas"] / a_ew,
                "ratio_net_to_ewald": a_net / a_ew,
                "disp_raw_end": rg["disp_end"],
                "max_rel_dE": rg["max_rel_dE"],
                "max_dQ": rg["max_dQ"],
            }
        )

    dist_ratios = [row["ratio_net_to_ewald"] for row in dist_rows]
    mean_dist_ratio = float(np.mean(dist_ratios))
    dist_ratio_spread = (max(dist_ratios) - min(dist_ratios)) / mean_dist_ratio
    dist_amp_deficit = 1.0 - mean_dist_ratio

    # 4) Two-direction comparison at matched radius R = 3.6: axis (1,0,0) vs body diagonal (1,1,1)/sqrt(3)
    u_dg = np.array([1.0, 1.0, 1.0]) / math.sqrt(3.0)
    r2_dg = r1 + 3.6 * u_dg
    rg_dg = evolve_static_packet(r2_dg, u_dg, M2=6.0, sigma=sig_test, phi_in=phi_src, gamma_g=gamma_g)
    r0_dg = evolve_static_packet(r2_dg, u_dg, M2=6.0, sigma=sig_test, phi_in=phi_zero, gamma_g=0.0)
    a_raw_ax = dist_rows[1]["a_raw"]
    a_net_ax = dist_rows[1]["a_net"]
    a_ew_ax = dist_rows[1]["a_exact_periodic_conv_ewald"]
    a_raw_dg = rg_dg["a_meas"]
    a_net_dg = rg_dg["a_meas"] - r0_dg["a_meas"]
    a_ew_dg = exact_periodic_convolved_ewald_accel(3.6 * u_dg, L, E_src, sig_src, sig_pkt_dens, gamma_g, c_phi)
    iso_raw_accel_diff = abs(a_raw_ax - a_raw_dg) / (0.5 * (abs(a_raw_ax) + abs(a_raw_dg)))
    iso_net_accel_diff = abs(a_net_ax - a_net_dg) / (0.5 * (abs(a_net_ax) + abs(a_net_dg)))
    iso_ewald_norm_diff = abs((a_net_ax / a_ew_ax) - (a_net_dg / a_ew_dg)) / (
        0.5 * ((a_net_ax / a_ew_ax) + (a_net_dg / a_ew_dg))
    )

    # 5) Weak Equivalence Principle across 6 preparations at R = 3.6, sig = 1.50
    r2_wep = r1 + 3.6 * u_x
    wep_specs = [
        ("M4_plusQ", 4.0, +1, 1.0),
        ("M6_plusQ", 6.0, +1, 1.0),
        ("M10_plusQ", 10.0, +1, 1.0),
        ("M6_minusQ", 6.0, -1, 1.0),
        ("M6_neutral_Q0", 6.0, 0, 1.0),
        ("M6_plusQ_4xE", 6.0, +1, 4.0),
    ]
    wep_rows = {}
    for label, M2, sq, Et in wep_specs:
        dt_w = 0.0025 if M2 >= 8.0 else 0.005
        rg = evolve_static_packet(r2_wep, u_x, M2=M2, sigma=sig_test, phi_in=phi_src, gamma_g=gamma_g, sgn_q=sq, E_target=Et, dt=dt_w)
        r0 = evolve_static_packet(r2_wep, u_x, M2=M2, sigma=sig_test, phi_in=phi_zero, gamma_g=0.0, sgn_q=sq, E_target=Et, dt=dt_w)
        a_net = rg["a_meas"] - r0["a_meas"]
        wep_rows[label] = {
            "M": M2,
            "charge_sign_label": sq,
            "Q0": rg["Q0"],
            "E_target": Et,
            "a_raw": rg["a_meas"],
            "a_zero_grav": r0["a_meas"],
            "a_net": a_net,
            "ratio_net_to_ewald": a_net / a_ew_ax,
            "max_rel_dE": rg["max_rel_dE"],
            "max_dQ": rg["max_dQ"],
        }

    wep_raws = [r["a_raw"] for r in wep_rows.values()]
    wep_nets = [r["a_net"] for r in wep_rows.values()]
    wep_raw_spread = (max(wep_raws) - min(wep_raws)) / abs(float(np.mean(wep_raws)))
    wep_net_spread = (max(wep_nets) - min(wep_nets)) / abs(float(np.mean(wep_nets)))
    wep_q_sym_err = abs(wep_rows["M6_plusQ"]["a_raw"] - wep_rows["M6_minusQ"]["a_raw"])
    wep_amp_sym_err = abs(wep_rows["M6_plusQ"]["a_raw"] - wep_rows["M6_plusQ_4xE"]["a_raw"])
    max_wep_dQ = max(r["max_dQ"] for r in wep_rows.values())
    max_wep_dE = max(r["max_rel_dE"] for r in wep_rows.values())
    wep_charge_signs_ok = bool(
        wep_rows["M4_plusQ"]["Q0"] > 0.0
        and wep_rows["M6_plusQ"]["Q0"] > 0.0
        and wep_rows["M10_plusQ"]["Q0"] > 0.0
        and wep_rows["M6_plusQ_4xE"]["Q0"] > 0.0
        and wep_rows["M6_minusQ"]["Q0"] < 0.0
        and abs(wep_rows["M6_neutral_Q0"]["Q0"]) < 1e-14
        and abs(wep_rows["M6_plusQ"]["Q0"] + wep_rows["M6_minusQ"]["Q0"]) < 1e-14
    )

    r_w0 = width_trend_scan[0]["ratio_net_to_ref"]
    r_w1 = width_trend_scan[1]["ratio_net_to_ref"]
    r_w2 = width_trend_scan[2]["ratio_net_to_ref"]
    a1_width_ok = bool(
        r_w0 > 0.0
        and r_w1 > 0.0
        and r_w2 > 0.0
        and abs(r_w0 - 1.0) > abs(r_w1 - 1.0) > abs(r_w2 - 1.0)
        and abs(r_w2 - 1.0) < 0.15
    )
    a1_shape_ok = bool(
        all(r["a_raw"] < 0.0 and r["a_net"] < 0.0 for r in dist_rows)
        and abs(dist_rows[0]["a_net"]) > abs(dist_rows[1]["a_net"]) > abs(dist_rows[2]["a_net"])
        and dist_ratio_spread < 0.06
    )
    a1_norm_ok = bool(all(0.75 < r["ratio_net_to_ewald"] < 1.05 for r in dist_rows))
    a1_two_dir_ok = bool(iso_net_accel_diff < 0.04 and iso_ewald_norm_diff < 0.04)
    a1_wep_ok = bool(
        wep_charge_signs_ok
        and all(a < 0.0 for a in wep_nets)
        and wep_net_spread < 0.03
        and wep_raw_spread < 0.08
        and wep_q_sym_err < 1e-13
        and wep_amp_sym_err < 1e-13
        and max_wep_dQ < 1e-12
        and max_wep_dE < 5e-4
    )
    a1_pass = a1_width_ok and a1_shape_ok and a1_norm_ok and a1_two_dir_ok and a1_wep_ok

    record_check(
        checks,
        "A1_0pn_free_fall_width_trend_shape_two_dir_and_wep",
        a1_pass,
        f"Width trend (sig 1.1->1.5->2.0): {width_trend_scan[0]['ratio_net_to_ref']:.3f}->"
        f"{width_trend_scan[1]['ratio_net_to_ref']:.3f}->{width_trend_scan[2]['ratio_net_to_ref']:.3f}; "
        f"R=(2.8,3.6,4.4) a_net/Ewald=({dist_ratios[0]:.3f},{dist_ratios[1]:.3f},{dist_ratios[2]:.3f}) "
        f"(shape spread={dist_ratio_spread*100:.2f}%, mean={mean_dist_ratio:.3f}, deficit={dist_amp_deficit*100:.1f}%); "
        f"R=3.6 2-dir axis vs (1,1,1) net diff={iso_net_accel_diff*100:.2f}% "
        f"(raw={iso_raw_accel_diff*100:.2f}%, Ewald-norm={iso_ewald_norm_diff*100:.2f}%); "
        f"WEP 6-prep spread: net={wep_net_spread*100:.2f}% / raw={wep_raw_spread*100:.2f}% "
        f"(Q_signs_ok={wep_charge_signs_ok}, +Q/-Q err={wep_q_sym_err:.1e}, 4xE err={wep_amp_sym_err:.1e}, max dQ={max_wep_dQ:.1e})",
        metric={
            "width_trend_sig2_ratio": width_trend_scan[2]["ratio_net_to_ref"],
            "dist_shape_spread": dist_ratio_spread,
            "dist_mean_ratio_to_ewald": mean_dist_ratio,
            "two_dir_ewald_norm_diff": iso_ewald_norm_diff,
            "wep_6prep_net_spread": wep_net_spread,
            "wep_6prep_raw_spread": wep_raw_spread,
        },
    )

    return {
        "source_params": {"E_src": E_src, "sig_src": sig_src, "gamma_g": gamma_g, "c_phi": c_phi},
        "finite_mesh_width_trend_cosine_well": width_trend_scan,
        "distance_scaling_rows": dist_rows,
        "mean_distance_ratio_net_to_ewald": mean_dist_ratio,
        "systematic_amplitude_deficit_vs_ewald_ref": dist_amp_deficit,
        "distance_ratio_spread": dist_ratio_spread,
        "two_direction_R3p6_axis_vs_body_diag": {
            "a_raw_axis": a_raw_ax,
            "a_net_axis": a_net_ax,
            "a_ewald_axis": a_ew_ax,
            "a_raw_body_diag": a_raw_dg,
            "a_net_body_diag": a_net_dg,
            "a_ewald_body_diag": a_ew_dg,
            "raw_accel_rel_diff": iso_raw_accel_diff,
            "net_accel_rel_diff": iso_net_accel_diff,
            "ewald_normalized_rel_diff": iso_ewald_norm_diff,
        },
        "weak_equivalence_principle_R3p6": wep_rows,
        "wep_6prep_raw_rel_spread": wep_raw_spread,
        "wep_6prep_net_rel_spread": wep_net_spread,
        "wep_charge_signs_verified": wep_charge_signs_ok,
        "wep_plusQ_minusQ_diff": wep_q_sym_err,
        "wep_1xE_4xE_diff": wep_amp_sym_err,
        "wep_symmetry_note": (
            "+Q/-Q and 1xE/4xE equalities follow from charge conjugation and linearity in the prescribed external field; "
            "M in {4, 6, 10} and neutral Q=0 test mass/phase-content universality."
        ),
        "max_wep_dQ": max_wep_dQ,
        "max_wep_rel_dE": max_wep_dE,
        "predicates": {
            "finite_mesh_width_trend_ok": a1_width_ok,
            "distance_radial_shape_matches_periodic_ewald_ok": a1_shape_ok,
            "distance_amplitude_within_0p75_to_1p05_band_ok": a1_norm_ok,
            "two_direction_R3p6_agreement_ok": a1_two_dir_ok,
            "weak_equivalence_principle_and_u1_charge_ok": a1_wep_ok,
        },
    }


# ==============================================================================
# Section B: Live Dynamical Two-Body Mutual Free Fall & Bare-Energy Balance
# ==============================================================================


def run_section_b_live_two_body_gravity(checks, ctx):
    print("\n=== Section B: Live Dynamical Two-Body Mutual Free Fall (ZERO Fixed External Field) ===")
    L, N, E_n = ctx["L"], ctx["N"], ctx["E"]
    d0, abs_d0, W1 = ctx["d0"], ctx["abs_d0"], ctx["W1"]
    Vv, inv_Vv, v_norm = ctx["Vv"], ctx["inv_Vv"], ctx["v_norm"]
    edge_vtx_avg, L0, solve_L0 = ctx["edge_vtx_avg"], ctx["L0"], ctx["solve_L0"]

    rA = np.array([0.5 * L - 2.0, 0.5 * L, 0.5 * L])
    rB = np.array([0.5 * L + 2.0, 0.5 * L, 0.5 * L])
    R0 = 4.0
    M_b = 6.0
    sig_b = 1.50
    sig_b_dens = sig_b / math.sqrt(2.0)
    c_phi_d = 2.0
    g_d = 0.60  # G_eff = g_d^2 / (4 pi c_phi_d^2) = 0.09 / (4 pi)

    def build_init_2body(E1, E2):
        if E1 > 0.0:
            p1, n1 = make_scalar_packet(ctx, rA, sig_b, M_b, E_target=E1, sgn_q=+1)
        else:
            p1, n1 = np.zeros(N, dtype=np.complex128), np.zeros(N, dtype=np.complex128)
        if E2 > 0.0:
            p2, n2 = make_scalar_packet(ctx, rB, sig_b, M_b, E_target=E2, sgn_q=-1)
        else:
            p2, n2 = np.zeros(N, dtype=np.complex128), np.zeros(N, dtype=np.complex128)

        # Self-consistent quasi-static initial equilibrium phi(0) (zero turn-on shock!)
        ph = np.zeros(N, dtype=np.float64)
        for _ in range(6):
            ph_e = edge_vtx_avg @ ph
            ef_m = np.exp(-g_d * ph)
            ef_g = np.exp(-3.0 * g_d * ph_e)
            sv = g_d * 0.5 * ef_m * ((np.abs(n1) ** 2 + np.abs(n2) ** 2) * inv_Vv + Vv * (M_b**2) * (np.abs(p1) ** 2 + np.abs(p2) ** 2))
            se = 3.0 * g_d * 0.5 * ef_g * W1 * (np.abs(d0 @ p1) ** 2 + np.abs(d0 @ p2) ** 2)
            src_tot = sv + 0.5 * (abs_d0.T @ se)
            ph = solve_L0((src_tot - float(np.sum(src_tot)) * v_norm) / (c_phi_d**2))
        E_bg = float(np.sum(src_tot)) / g_d
        return p1, n1, p2, n2, ph, np.zeros(N, dtype=np.float64), E_bg

    def evolve_live_system(
        d0_op, abs_d0_op, e_avg_op, L0_op, Vv_op, inv_Vv_op, v_norm_op,
        p1_0, n1_0, p2_0, n2_0, ph_0, nph_0, E_bg, dt, T_end,
        track_cm=True, check_reversibility=False
    ):
        p1, n1 = p1_0.copy(), n1_0.copy()
        p2, n2 = p2_0.copy(), n2_0.copy()
        ph, nph = ph_0.copy(), nph_0.copy()
        has1 = float(np.linalg.norm(p1)) > 0.0
        has2 = float(np.linalg.norm(p2)) > 0.0

        def total_H(q1, k1, q2, k2, qph, kph):
            """
            Exact 3-piece Hamiltonian partition matching the 5 Strang substeps:
              H1 = K_matter
              H2 = U_mass + U_edge + U_phi_grad + U_bg
              H3 = K_phi
            """
            pe = e_avg_op @ qph
            em = np.exp(-g_d * qph)
            eg = np.exp(-3.0 * g_d * pe)
            H1_K_matter = 0.5 * float(np.sum(em * ((np.abs(k1) ** 2 + np.abs(k2) ** 2) * inv_Vv_op)))
            H2_pot_and_phi_grad = (
                0.5 * float(np.sum(em * Vv_op * (M_b**2) * (np.abs(q1) ** 2 + np.abs(q2) ** 2)))
                + 0.5 * float(np.sum(eg * W1 * (np.abs(d0_op @ q1) ** 2 + np.abs(d0_op @ q2) ** 2)))
                + 0.5 * (c_phi_d**2) * float(qph @ (L0_op @ qph))
                + g_d * E_bg * float(np.dot(v_norm_op, qph))
            )
            H3_K_phi = 0.5 * float(np.sum(inv_Vv_op * (kph**2)))
            return H1_K_matter + H2_pot_and_phi_grad + H3_K_phi

        H0 = total_H(p1, n1, p2, n2, ph, nph)
        Q1_0 = -float(np.imag(np.vdot(p1, n1)))
        Q2_0 = -float(np.imag(np.vdot(p2, n2)))
        max_rel_dH = 0.0
        max_dQ1, max_dQ2 = 0.0, 0.0

        ts, dxA_list, dxB_list = [0.0], [0.0], [0.0]
        cmA0, cmB0 = None, None
        if track_cm:
            pe0 = e_avg_op @ ph
            if has1:
                _, cmA0, _ = scalar_packet_energy_cm_charge(ctx, p1, n1, M_b, ph, pe0, g_d, rA)
            if has2:
                _, cmB0, _ = scalar_packet_energy_cm_charge(ctx, p2, n2, M_b, ph, pe0, g_d, rB)

        def strang_step(h):
            nonlocal p1, n1, p2, n2, ph, nph
            # Flow_3(h/2) generated by H3 = K_phi
            ph = ph + (0.5 * h) * (inv_Vv_op * nph)
            # Flow_2(h/2) generated by H2 = U_mass + U_edge + U_phi_grad + U_bg
            pe = e_avg_op @ ph
            em = np.exp(-g_d * ph)
            eg = np.exp(-3.0 * g_d * pe)
            we = eg * W1
            dp1 = d0_op @ p1 if has1 else np.zeros(E_n, dtype=np.complex128)
            dp2 = d0_op @ p2 if has2 else np.zeros(E_n, dtype=np.complex128)
            if has1:
                n1 = n1 + (0.5 * h) * (-em * Vv_op * (M_b**2) * p1 - (d0_op.T @ (we * dp1)))
            if has2:
                n2 = n2 + (0.5 * h) * (-em * Vv_op * (M_b**2) * p2 - (d0_op.T @ (we * dp2)))
            sv = g_d * 0.5 * em * Vv_op * (M_b**2) * (np.abs(p1) ** 2 + np.abs(p2) ** 2)
            se = 3.0 * g_d * 0.5 * eg * W1 * (np.abs(dp1) ** 2 + np.abs(dp2) ** 2)
            nph = nph + (0.5 * h) * (sv + 0.5 * (abs_d0_op.T @ se) - (c_phi_d**2) * (L0_op @ ph) - g_d * E_bg * v_norm_op)
            # Flow_1(h) generated by H1 = K_matter
            if has1:
                p1 = p1 + h * (em * inv_Vv_op * n1)
            if has2:
                p2 = p2 + h * (em * inv_Vv_op * n2)
            nph = nph + h * (g_d * 0.5 * em * ((np.abs(n1) ** 2 + np.abs(n2) ** 2) * inv_Vv_op))
            # Flow_2(h/2) generated by H2 = U_mass + U_edge + U_phi_grad + U_bg
            dp1 = d0_op @ p1 if has1 else np.zeros(E_n, dtype=np.complex128)
            dp2 = d0_op @ p2 if has2 else np.zeros(E_n, dtype=np.complex128)
            if has1:
                n1 = n1 + (0.5 * h) * (-em * Vv_op * (M_b**2) * p1 - (d0_op.T @ (we * dp1)))
            if has2:
                n2 = n2 + (0.5 * h) * (-em * Vv_op * (M_b**2) * p2 - (d0_op.T @ (we * dp2)))
            sv = g_d * 0.5 * em * Vv_op * (M_b**2) * (np.abs(p1) ** 2 + np.abs(p2) ** 2)
            se = 3.0 * g_d * 0.5 * eg * W1 * (np.abs(dp1) ** 2 + np.abs(dp2) ** 2)
            nph = nph + (0.5 * h) * (sv + 0.5 * (abs_d0_op.T @ se) - (c_phi_d**2) * (L0_op @ ph) - g_d * E_bg * v_norm_op)
            # Flow_3(h/2) generated by H3 = K_phi
            ph = ph + (0.5 * h) * (inv_Vv_op * nph)

        nsteps = int(round(T_end / dt))
        sample_every = max(1, int(round(0.05 / dt)))
        H_end = H0
        for st in range(1, nsteps + 1):
            strang_step(dt)
            if st % sample_every == 0 or st == nsteps:
                H_now = total_H(p1, n1, p2, n2, ph, nph)
                H_end = H_now
                max_rel_dH = max(max_rel_dH, abs(H_now - H0) / abs(H0))
                if has1:
                    Q1_now = -float(np.imag(np.vdot(p1, n1)))
                    max_dQ1 = max(max_dQ1, abs(Q1_now - Q1_0) / abs(Q1_0))
                if has2:
                    Q2_now = -float(np.imag(np.vdot(p2, n2)))
                    max_dQ2 = max(max_dQ2, abs(Q2_now - Q2_0) / abs(Q2_0))
                if track_cm:
                    pe = e_avg_op @ ph
                    ts.append(st * dt)
                    if has1:
                        _, cmA, _ = scalar_packet_energy_cm_charge(ctx, p1, n1, M_b, ph, pe, g_d, rA)
                        dxA_list.append(float(cmA[0] - cmA0[0]))
                    else:
                        dxA_list.append(0.0)
                    if has2:
                        _, cmB, _ = scalar_packet_energy_cm_charge(ctx, p2, n2, M_b, ph, pe, g_d, rB)
                        dxB_list.append(float(cmB[0] - cmB0[0]))
                    else:
                        dxB_list.append(0.0)

        final_state = (p1.copy(), n1.copy(), p2.copy(), n2.copy(), ph.copy(), nph.copy())
        res = {
            "H0": H0,
            "H_end": H_end,
            "Q1_0": Q1_0,
            "Q2_0": Q2_0,
            "dt": dt,
            "T_end": T_end,
            "max_rel_dH": max_rel_dH,
            "max_dQ1": max_dQ1,
            "max_dQ2": max_dQ2,
        }
        if track_cm:
            res["aA"] = 2.0 * float(np.polyfit(ts, dxA_list, 2)[0]) if has1 else 0.0
            res["aB"] = 2.0 * float(np.polyfit(ts, dxB_list, 2)[0]) if has2 else 0.0
            res["disp_A_end"] = float(dxA_list[-1])
            res["disp_B_end"] = float(dxB_list[-1])

        if check_reversibility:
            # Flip ALL THREE momenta (n1 -> -n1, n2 -> -n2, nph -> -nph) and integrate backward!
            n1 = -n1
            n2 = -n2
            nph = -nph
            for _ in range(nsteps):
                strang_step(dt)
            n1 = -n1
            n2 = -n2
            nph = -nph
            res["time_rev_psi1_abs"] = float(np.linalg.norm(p1 - p1_0))
            res["time_rev_pi1_abs"] = float(np.linalg.norm(n1 - n1_0))
            res["time_rev_psi2_abs"] = float(np.linalg.norm(p2 - p2_0))
            res["time_rev_pi2_abs"] = float(np.linalg.norm(n2 - n2_0))
            res["time_rev_phi_abs"] = float(np.linalg.norm(ph - ph_0))
            res["time_rev_pi_phi_abs"] = float(np.linalg.norm(nph - nph_0))
            res["time_rev_6vec_abs_max"] = max(
                res["time_rev_psi1_abs"], res["time_rev_pi1_abs"],
                res["time_rev_psi2_abs"], res["time_rev_pi2_abs"],
                res["time_rev_phi_abs"], res["time_rev_pi_phi_abs"],
            )
        return res, final_state

    # 1) Live 2-body run (E1 = 12, +Q vs E2 = 6, -Q) + single-body self-force controls!
    E1_b, E2_b = 12.0, 6.0
    init_2b = build_init_2body(E1_b, E2_b)
    init_1a = build_init_2body(E1_b, 0.0)
    init_1b = build_init_2body(0.0, E2_b)

    res_2b, _ = evolve_live_system(
        d0, abs_d0, edge_vtx_avg, L0, Vv, inv_Vv, v_norm, *init_2b, dt=0.005, T_end=2.5, track_cm=True
    )
    res_1a, _ = evolve_live_system(
        d0, abs_d0, edge_vtx_avg, L0, Vv, inv_Vv, v_norm, *init_1a, dt=0.005, T_end=2.5, track_cm=True
    )
    res_1b, _ = evolve_live_system(
        d0, abs_d0, edge_vtx_avg, L0, Vv, inv_Vv, v_norm, *init_1b, dt=0.005, T_end=2.5, track_cm=True
    )

    aA_mut = res_2b["aA"] - res_1a["aA"]
    aB_mut = res_2b["aB"] - res_1b["aB"]
    dispA_mut = res_2b["disp_A_end"] - res_1a["disp_A_end"]
    dispB_mut = res_2b["disp_B_end"] - res_1b["disp_B_end"]
    bare_accel_ratio = abs(aB_mut / aA_mut)
    bare_energy_balance_err = abs(E1_b * aA_mut + E2_b * aB_mut) / (E1_b * abs(aA_mut) + E2_b * abs(aB_mut))

    u_x = np.array([1.0, 0.0, 0.0])
    aA_ew = -exact_periodic_convolved_ewald_accel(R0 * u_x, L, E2_b, sig_b_dens, sig_b_dens, g_d, c_phi_d)
    aB_ew = +exact_periodic_convolved_ewald_accel(R0 * u_x, L, E1_b, sig_b_dens, sig_b_dens, g_d, c_phi_d)

    # 2) 2nd-order dt convergence (dt = 0.01 -> 0.005 -> 0.0025) on energy, full 6-vec state, AND phi-sector!
    r_dt1, st_dt1 = evolve_live_system(
        d0, abs_d0, edge_vtx_avg, L0, Vv, inv_Vv, v_norm, *init_2b, dt=0.01, T_end=1.5, track_cm=False
    )
    r_dt2, st_dt2 = evolve_live_system(
        d0, abs_d0, edge_vtx_avg, L0, Vv, inv_Vv, v_norm, *init_2b, dt=0.005, T_end=1.5, track_cm=False
    )
    r_dt4, st_dt4 = evolve_live_system(
        d0, abs_d0, edge_vtx_avg, L0, Vv, inv_Vv, v_norm, *init_2b, dt=0.0025, T_end=1.5, track_cm=False
    )

    def pack6(st):
        return np.concatenate(
            [st[0].real, st[0].imag, st[1].real, st[1].imag, st[2].real, st[2].imag, st[3].real, st[3].imag, st[4], st[5]]
        )

    err6_12 = float(np.linalg.norm(pack6(st_dt1) - pack6(st_dt2)))
    err6_24 = float(np.linalg.norm(pack6(st_dt2) - pack6(st_dt4)))
    errphi_12 = float(np.linalg.norm(np.concatenate([st_dt1[4], st_dt1[5]]) - np.concatenate([st_dt2[4], st_dt2[5]])))
    errphi_24 = float(np.linalg.norm(np.concatenate([st_dt2[4], st_dt2[5]]) - np.concatenate([st_dt4[4], st_dt4[5]])))
    conv_2b = {
        "T_conv": 1.5,
        "dH_dt001": r_dt1["max_rel_dH"],
        "dH_dt0005": r_dt2["max_rel_dH"],
        "dH_dt00025": r_dt4["max_rel_dH"],
        "dH_ratio_001_0005": r_dt1["max_rel_dH"] / r_dt2["max_rel_dH"],
        "dH_ratio_0005_00025": r_dt2["max_rel_dH"] / r_dt4["max_rel_dH"],
        "full_6vec_order_ratio": err6_12 / max(err6_24, 1e-30),
        "phi_sector_order_ratio": errphi_12 / max(errphi_24, 1e-30),
    }

    # 3) Exact 6-vector dual-momentum time-reversibility test (T = 1.5, dt = 0.005)
    rev_2b, _ = evolve_live_system(
        d0, abs_d0, edge_vtx_avg, L0, Vv, inv_Vv, v_norm, *init_2b,
        dt=0.005, T_end=1.5, track_cm=False, check_reversibility=True
    )

    # 4) Explicit edge-flip (~1/3 of 17,080 edges) + vertex permutation (all 2,440 vertices) invariance
    #    checked across ALL SIX evolved fields plus endpoint energy!
    sigma_e = np.where((np.arange(E_n) * 7 + 3) % 3 == 0, -1.0, 1.0)
    # gcd(347, 2440) == 1 (347 is prime, 2440 = 8 * 5 * 61) -> exact bijection!
    v_perm = (np.arange(N, dtype=np.int64) * 347 + 41) % N
    v_inv_perm = np.argsort(v_perm)
    P_v = csr_matrix((np.ones(N), (np.arange(N), v_perm)), shape=(N, N))
    S_e = diags(sigma_e)
    d0_tr = (S_e @ d0 @ P_v.T).tocsr()
    abs_d0_tr = np.abs(d0_tr).tocsr()
    e_avg_tr = abs_d0_tr * 0.5
    L0_tr = (d0_tr.T @ diags(W1) @ d0_tr).tocsr()
    Vv_tr = Vv[v_perm]
    inv_Vv_tr = 1.0 / Vv_tr
    v_norm_tr = v_norm[v_perm]
    p1_0, n1_0, p2_0, n2_0, ph_0, nph_0, E_bg0 = init_2b
    res_tr, st_tr = evolve_live_system(
        d0_tr, abs_d0_tr, e_avg_tr, L0_tr, Vv_tr, inv_Vv_tr, v_norm_tr,
        p1_0[v_perm], n1_0[v_perm], p2_0[v_perm], n2_0[v_perm], ph_0[v_perm], nph_0[v_perm], E_bg0,
        dt=0.005, T_end=1.5, track_cm=False
    )
    gauge_psi1_err = float(np.max(np.abs(st_dt2[0] - st_tr[0][v_inv_perm])))
    gauge_pi1_err = float(np.max(np.abs(st_dt2[1] - st_tr[1][v_inv_perm])))
    gauge_psi2_err = float(np.max(np.abs(st_dt2[2] - st_tr[2][v_inv_perm])))
    gauge_pi2_err = float(np.max(np.abs(st_dt2[3] - st_tr[3][v_inv_perm])))
    gauge_phi_err = float(np.max(np.abs(st_dt2[4] - st_tr[4][v_inv_perm])))
    gauge_piphi_err = float(np.max(np.abs(st_dt2[5] - st_tr[5][v_inv_perm])))
    gauge_6field_max_err = max(
        gauge_psi1_err, gauge_pi1_err, gauge_psi2_err, gauge_pi2_err, gauge_phi_err, gauge_piphi_err
    )
    gauge_H_err = abs(r_dt2["H_end"] - res_tr["H_end"])

    b1_mutual_ok = bool(
        res_2b["aA"] > 0.0
        and res_2b["aB"] < 0.0
        and aA_mut > 0.0
        and aB_mut < 0.0
        and res_2b["disp_A_end"] > 0.0
        and res_2b["disp_B_end"] < 0.0
        and 0.70 < (aA_mut / aA_ew) < 1.05
        and 0.70 < (aB_mut / aB_ew) < 1.05
        and abs(bare_accel_ratio - 2.0) < 0.25
        and bare_energy_balance_err < 0.06
    )
    b1_symp_ok = bool(
        res_2b["Q1_0"] > 0.0
        and res_2b["Q2_0"] < 0.0
        and 3.7 < conv_2b["dH_ratio_001_0005"] < 4.2
        and 3.85 < conv_2b["dH_ratio_0005_00025"] < 4.15
        and 3.8 < conv_2b["full_6vec_order_ratio"] < 4.2
        and 3.8 < conv_2b["phi_sector_order_ratio"] < 4.2
        and rev_2b["time_rev_6vec_abs_max"] < 1e-11
        and max(res_2b["max_dQ1"], res_2b["max_dQ2"]) < 1e-12
    )
    b1_gauge_ok = bool(
        gauge_6field_max_err < 1e-12
        and gauge_H_err < 1e-12
    )
    b1_pass = b1_mutual_ok and b1_symp_ok and b1_gauge_ok

    record_check(
        checks,
        "B1_live_two_body_mutual_free_fall_and_bare_energy_balance",
        b1_pass,
        f"Live 2-body (E1=12,Q1={res_2b['Q1_0']:+.1f} vs E2=6,Q2={res_2b['Q2_0']:+.1f}, R0=4.0, ZERO fixed field): "
        f"disp=({res_2b['disp_A_end']:+.4f}, {res_2b['disp_B_end']:+.4f}); "
        f"self-force-controlled a_mut=({aA_mut:+.5f}, {aB_mut:+.5f}) vs Ewald=({aA_ew:+.5f}, {aB_ew:+.5f}) "
        f"(ratios {aA_mut/aA_ew:.3f}/{aB_mut/aB_ew:.3f}); approx bare-energy balance |aB/aA|={bare_accel_ratio:.3f} "
        f"(bare E1/E2=2.0, bal_err={bare_energy_balance_err*100:.2f}%); "
        f"Strang 2nd-order (dH1/dH2/6vec/phi)={conv_2b['dH_ratio_001_0005']:.2f}/"
        f"{conv_2b['dH_ratio_0005_00025']:.2f}/{conv_2b['full_6vec_order_ratio']:.2f}/"
        f"{conv_2b['phi_sector_order_ratio']:.2f}, "
        f"6-vec time-rev={rev_2b['time_rev_6vec_abs_max']:.1e}, "
        f"edge-flip+relabel max 6-field diff={gauge_6field_max_err:.1e}",
        metric={
            "aA_mut_over_ewald": aA_mut / aA_ew,
            "aB_mut_over_ewald": aB_mut / aB_ew,
            "bare_accel_ratio": bare_accel_ratio,
            "bare_energy_balance_err": bare_energy_balance_err,
            "time_rev_6vec_abs_max": rev_2b["time_rev_6vec_abs_max"],
            "gauge_6field_max_err": gauge_6field_max_err,
        },
    )

    return {
        "params": {"E1": E1_b, "E2": E2_b, "M": M_b, "sigma": sig_b, "R0": R0, "gamma_d": g_d, "c_phi": c_phi_d},
        "two_body_run": res_2b,
        "single_body_A_self_force_control": res_1a,
        "single_body_B_self_force_control": res_1b,
        "mutual_accelerations": {
            "aA_mut": aA_mut,
            "aB_mut": aB_mut,
            "aA_ewald_exact": aA_ew,
            "aB_ewald_exact": aB_ew,
            "ratio_aA_to_ewald": aA_mut / aA_ew,
            "ratio_aB_to_ewald": aB_mut / aB_ew,
            "dispA_mut_end": dispA_mut,
            "dispB_mut_end": dispB_mut,
            "accel_ratio_abs_aB_over_aA_vs_bare_E1_over_E2": bare_accel_ratio,
            "bare_energy_weighted_accel_balance_err": bare_energy_balance_err,
            "balance_scope_note": (
                "Compares E1*aA_mut + E2*aB_mut using bare rest energies E1=12, E2=6; "
                "no independent total matter+field momentum is measured."
            ),
        },
        "symplectic_3split_dt_convergence": conv_2b,
        "dual_momentum_6vec_time_reversibility": rev_2b,
        "edge_flip_and_vertex_relabel_invariance": {
            "n_edges_flipped": int(np.sum(sigma_e < 0)),
            "n_vertices_permuted": N,
            "max_abs_psi1_diff": gauge_psi1_err,
            "max_abs_pi1_diff": gauge_pi1_err,
            "max_abs_psi2_diff": gauge_psi2_err,
            "max_abs_pi2_diff": gauge_pi2_err,
            "max_abs_phi_diff": gauge_phi_err,
            "max_abs_pi_phi_diff": gauge_piphi_err,
            "max_abs_all_6fields_diff": gauge_6field_max_err,
            "abs_endpoint_H_diff": gauge_H_err,
        },
        "predicates": {
            "live_two_body_mutual_attraction_and_approx_bare_energy_balance_ok": b1_mutual_ok,
            "symplectic_2nd_order_and_6vec_reversibility_ok": b1_symp_ok,
            "edge_flip_and_vertex_relabeling_6field_invariance_ok": b1_gauge_ok,
        },
    }


# ==============================================================================
# Section C: 3D Maxwell Light Bending & Imposed 2x Radiation-Sourcing Response
# ==============================================================================


def run_section_c_light_bending_and_tolman(checks, ctx):
    print("\n=== Section C: 3D Maxwell Light Bending & Imposed 2x Radiation-Sourcing Response ===")
    pts, L, N, E_n, F_n = ctx["pts"], ctx["L"], ctx["N"], ctx["E"], ctx["F"]
    d0, abs_d0, W1, sW1 = ctx["d0"], ctx["abs_d0"], ctx["W1"], ctx["sW1"]
    G, B, Vv, inv_Vv, v_norm = ctx["G"], ctx["B"], ctx["Vv"], ctx["inv_Vv"], ctx["v_norm"]
    edge_vtx_avg, face_vtx_avg = ctx["edge_vtx_avg"], ctx["face_vtx_avg"]
    solve_L0, H_harm = ctx["solve_L0"], ctx["H_harm"]
    emid, evec = ctx["dec"]["emid"], ctx["dec"]["evec"]

    # Central weak-field mass well (E_src = 10, sig_src = 0.85, g_w = 0.15 -> max g*phi ~ 0.015)
    r1 = np.array([0.5 * L, 0.5 * L, 0.5 * L])
    E_src = 10.0
    sig_src = 0.85
    g_w = 0.15
    dr_s = pts - r1[None, :]
    dr_s -= L * np.round(dr_s / L)
    rho_s = Vv * np.exp(-0.5 * np.sum(dr_s * dr_s, axis=1) / (sig_src * sig_src))
    rho_s *= E_src / float(np.sum(rho_s))
    phi_L = solve_L0(g_w * (rho_s - E_src * v_norm))
    phi_eL = edge_vtx_avg @ phi_L
    phi_fL = face_vtx_avg @ phi_L

    b_imp = 3.0
    x0_rel = -2.2
    sig_L = 1.60
    kx_ph = 4.0 * (2.0 * math.pi / L)
    r_ph0 = r1 + np.array([x0_rel, b_imp, 0.0])

    def build_right_moving_photon(pol_vec, r_center):
        dr_e = emid - r_center[None, :]
        dr_e -= L * np.round(dr_e / L)
        env_e = np.exp(-0.5 * np.sum(dr_e * dr_e, axis=1) / (sig_L * sig_L))
        psi_raw = sW1 * (evec @ pol_vec) * env_e * np.exp(1j * kx_ph * dr_e[:, 0])
        rhs_c = G.T @ psi_raw
        phi_proj = solve_L0(rhs_c.real) + 1j * solve_L0(rhs_c.imag)
        psi_Ec = psi_raw - (G @ phi_proj)
        psi_Ec = psi_Ec - H_harm @ (H_harm.T @ psi_Ec)
        psi_Ec /= np.linalg.norm(psi_Ec)

        Q160, ev160, vec160 = lanczos_maxwell_basis(B, psi_Ec, m_steps=160)
        psi_Bc160, min_ev, disc_w = lanczos_pos_B_partner(B, Q160, ev160, vec160)
        Q120, ev120, vec120 = lanczos_maxwell_basis(B, psi_Ec, m_steps=120)
        psi_Bc120, _, _ = lanczos_pos_B_partner(B, Q120, ev120, vec120)
        lan_diff = float(np.linalg.norm(psi_Bc160 - psi_Bc120))

        # Real-valued +x traveling Maxwell wave: Z_B = -i * B (B^T B)^(-1/2) Z_D => Re(Z_B) = Im(psi_Bc)
        pD0 = np.real(psi_Ec).copy()
        pB0 = np.imag(psi_Bc160).copy()
        nrm = math.sqrt(0.5 * (float(np.dot(pD0, pD0)) + float(np.dot(pB0, pB0))))
        pD0 /= nrm
        pB0 /= nrm
        return pD0, pB0, lan_diff, min_ev, disc_w

    def evolve_maxwell_light(pD0, pB0, alpha_n, dt=0.01, T_end=4.5, check_reversibility=False):
        c_e = np.exp(-alpha_n * g_w * phi_eL) if alpha_n > 0.0 else np.ones(E_n, dtype=np.float64)
        c_f = np.exp(-alpha_n * g_w * phi_fL) if alpha_n > 0.0 else np.ones(F_n, dtype=np.float64)
        pD, pB = pD0.copy(), pB0.copy()

        def em_obs(D, Bf, r_ref):
            e_v = 0.5 * (abs_d0.T @ (0.5 * c_e * (D * D))) + (face_vtx_avg.T @ (0.5 * c_f * (Bf * Bf)))
            Et = float(np.sum(e_v))
            dr = pts - r_ref[None, :]
            dr -= L * np.round(dr / L)
            cm = r_ref + (e_v @ dr) / Et
            div_D = float(np.linalg.norm(G.T @ D))
            return Et, cm, div_D

        E0, cm0, div0 = em_obs(pD, pB, r_ph0)
        max_rel_dE = 0.0
        max_div_D = div0
        cm_ref = cm0.copy()
        fB = -(B @ (c_e * pD))
        nsteps = int(round(T_end / dt))
        sample_every = max(1, int(round(0.25 / dt)))
        for st in range(1, nsteps + 1):
            pB += 0.5 * dt * fB
            pD += dt * (B.T @ (c_f * pB))
            fB = -(B @ (c_e * pD))
            pB += 0.5 * dt * fB
            div_now = float(np.linalg.norm(G.T @ pD))
            max_div_D = max(max_div_D, div_now)
            if st % sample_every == 0 or st == nsteps:
                En, cm_ref, _ = em_obs(pD, pB, cm_ref)
                max_rel_dE = max(max_rel_dE, abs(En - E0) / E0)

        E_end, cm_end, _ = em_obs(pD, pB, cm_ref)
        max_rel_dE = max(max_rel_dE, abs(E_end - E0) / E0)
        final_state = (pD.copy(), pB.copy())
        res = {
            "alpha_n": alpha_n,
            "dt": dt,
            "T_end": T_end,
            "dx": float(cm_end[0] - cm0[0]),
            "dy": float(cm_end[1] - cm0[1]),
            "max_rel_dE": max_rel_dE,
            "max_div_D": max_div_D,
        }
        if check_reversibility:
            pB = -pB
            fB = -(B @ (c_e * pD))
            for _ in range(nsteps):
                pB += 0.5 * dt * fB
                pD += dt * (B.T @ (c_f * pB))
                fB = -(B @ (c_e * pD))
                pB += 0.5 * dt * fB
                max_div_D = max(max_div_D, float(np.linalg.norm(G.T @ pD)))
            pB = -pB
            res["max_div_D"] = max_div_D
            res["time_rev_psiD_abs"] = float(np.linalg.norm(pD - pD0))
            res["time_rev_psiB_abs"] = float(np.linalg.norm(pB - pB0))
            res["time_rev_2vec_abs_max"] = max(res["time_rev_psiD_abs"], res["time_rev_psiB_abs"])
        return res, final_state

    # 1) Single-carrier dual-polarization 3D light bending (pol_z and pol_y across alpha_n = 0, 1, 2)
    pol_results = {}
    per_prep_lanczos = {}
    max_lan_diff = 0.0
    min_pos_ritz = 1e9
    max_disc_w = 0.0
    all_em_runs = []
    saved_polz_init = None

    for pol_name, pol_vec in [("pol_z", np.array([0.0, 0.0, 1.0])), ("pol_y", np.array([0.0, 1.0, 0.0]))]:
        pD0, pB0, ldiff, mrev, dw = build_right_moving_photon(pol_vec, r_ph0)
        if pol_name == "pol_z":
            saved_polz_init = (pD0, pB0)
        per_prep_lanczos[f"{pol_name}_lens"] = {
            "lan_120_160_diff": ldiff,
            "min_pos_ritz_eval": mrev,
            "discarded_zero_ritz_weight": dw,
            "div_D": float(np.linalg.norm(G.T @ pD0)),
        }
        max_lan_diff = max(max_lan_diff, ldiff)
        min_pos_ritz = min(min_pos_ritz, mrev)
        max_disc_w = max(max_disc_w, dw)
        r0, _ = evolve_maxwell_light(pD0, pB0, 0.0)
        r1_l, _ = evolve_maxwell_light(pD0, pB0, 1.0)
        r2_l, _ = evolve_maxwell_light(pD0, pB0, 2.0)
        all_em_runs.extend([r0, r1_l, r2_l])
        dy1_net = r1_l["dy"] - r0["dy"]
        dy2_net = r2_l["dy"] - r0["dy"]
        pol_results[pol_name] = {
            "alpha0": r0,
            "alpha1": r1_l,
            "alpha2": r2_l,
            "dy1_net": dy1_net,
            "dy2_net": dy2_net,
            "ratio_alpha2_over_alpha1": dy2_net / dy1_net,
            "free_speed_c0": r0["dx"] / 4.5,
        }

    # Calibrated c_0^2 periodic ray-optics estimate for alpha_n = 1 and alpha_n = 2
    # (uses measured longitudinal centroid speed c0_avg = dx / T; does not separate
    # 3D diffraction from lattice dispersion).
    c0_avg = 0.5 * (pol_results["pol_z"]["free_speed_c0"] + pol_results["pol_y"]["free_speed_c0"])
    sig_eff2 = sig_src * sig_src + (sig_L / math.sqrt(2.0)) ** 2
    rng = np.arange(-10, 11)
    nx, ny, nz = np.meshgrid(rng, rng, rng, indexing="ij")
    nx, ny, nz = nx.ravel(), ny.ravel(), nz.ravel()
    m = (nx != 0) | (ny != 0) | (nz != 0)
    kvx = (2.0 * math.pi / L) * nx[m]
    kvy = (2.0 * math.pi / L) * ny[m]
    kvz = (2.0 * math.pi / L) * nz[m]
    k2 = kvx * kvx + kvy * kvy + kvz * kvz
    wk = (E_src * g_w * g_w / (L**3)) * np.exp(-0.5 * k2 * sig_eff2) / k2
    ts_r = np.linspace(0.0, 4.5, 451)
    dt_r = ts_r[1] - ts_r[0]
    vy_r, y_ray1 = 0.0, 0.0
    for tr in ts_r[:-1]:
        xr = x0_rel + c0_avg * tr
        ay1 = -(c0_avg**2) * float(np.sum(wk * kvy * np.sin(kvx * xr + kvy * b_imp)))
        vy_r += ay1 * dt_r
        y_ray1 += vy_r * dt_r
    y_ray2 = 2.0 * y_ray1

    # 2) Maxwell Verlet 2nd-order dt refinement + 2-vector time-reversibility (on inhomogeneous alpha_n = 2 well!)
    pDz0, pBz0 = saved_polz_init
    rm1, sm1 = evolve_maxwell_light(pDz0, pBz0, 2.0, dt=0.01, T_end=2.5)
    rm2, sm2 = evolve_maxwell_light(pDz0, pBz0, 2.0, dt=0.005, T_end=2.5)
    rm4, sm4 = evolve_maxwell_light(pDz0, pBz0, 2.0, dt=0.0025, T_end=2.5)
    rev_em, _ = evolve_maxwell_light(pDz0, pBz0, 2.0, dt=0.01, T_end=2.5, check_reversibility=True)
    all_em_runs.extend([rm1, rm2, rm4, rev_em])
    em_err12 = float(np.linalg.norm(np.concatenate(sm1) - np.concatenate(sm2)))
    em_err24 = float(np.linalg.norm(np.concatenate(sm2) - np.concatenate(sm4)))
    conv_em = {
        "dE_ratio_001_0005": rm1["max_rel_dE"] / rm2["max_rel_dE"],
        "dE_ratio_0005_00025": rm2["max_rel_dE"] / rm4["max_rel_dE"],
        "full_2vec_order_ratio": em_err12 / max(em_err24, 1e-30),
    }

    # 3) Imposed 2x radiation-sourcing ("Tolman") consistency test:
    #    The chosen alpha_n = 2 optical-metric coupling gives local source S_EM = 2 g E_EM vs.
    #    S_rest = g (E + 2 E_grad) by construction. Here we certify the centered photon's
    #    Lanczos preparation & Gauss divergence, match total bare energy E=10 and RMS radius,
    #    and measure the resulting live test-body acceleration in two frozen sourced fields.
    pD_c, pB_c, ldiff_c, mrev_c, dw_c = build_right_moving_photon(np.array([0.0, 0.0, 1.0]), r1)
    max_lan_diff = max(max_lan_diff, ldiff_c)
    min_pos_ritz = min(min_pos_ritz, mrev_c)
    max_disc_w = max(max_disc_w, dw_c)
    pD_c *= math.sqrt(E_src)
    pB_c *= math.sqrt(E_src)
    tolman_photon_div_D = float(np.linalg.norm(G.T @ pD_c))
    per_prep_lanczos["tolman_centered"] = {
        "lan_120_160_diff": ldiff_c,
        "min_pos_ritz_eval": mrev_c,
        "discarded_zero_ritz_weight": dw_c,
        "div_D": tolman_photon_div_D,
    }

    # Local Hamiltonian source (-dH_EM/dphi_v)|_{phi=0} for imposed alpha_n = 2:
    em_e_v = 0.5 * (abs_d0.T @ (0.5 * (pD_c * pD_c))) + (face_vtx_avg.T @ (0.5 * (pB_c * pB_c)))
    src_em_v = 2.0 * g_w * em_e_v
    # Match the rest-mass packet's spatial RMS radius to the projected Maxwell photon energy density
    # (note: higher spatial moments are not matched):
    r2_from_r1 = np.sum(dr_s * dr_s, axis=1)
    rms_r_em = math.sqrt(float(np.dot(em_e_v, r2_from_r1) / np.sum(em_e_v)))
    sig_rm_matched = math.sqrt(float(np.dot(em_e_v, r2_from_r1) / np.sum(em_e_v)) / 1.5)
    p_rm, n_rm = make_scalar_packet(ctx, r1, sig_rm_matched, M=10.0, E_target=E_src, sgn_q=+1)
    rm_e_v_raw = 0.5 * ((np.abs(n_rm) ** 2) * inv_Vv + Vv * (100.0) * (np.abs(p_rm) ** 2)) + 0.5 * (
        abs_d0.T @ (0.5 * W1 * (np.abs(d0 @ p_rm) ** 2))
    )
    sc_rm = math.sqrt(E_src / float(np.sum(rm_e_v_raw)))
    p_rm *= sc_rm
    n_rm *= sc_rm
    rm_e_v = rm_e_v_raw * (sc_rm * sc_rm)
    rms_r_rm = math.sqrt(float(np.dot(rm_e_v, r2_from_r1) / np.sum(rm_e_v)))
    rms_r_rel_diff = abs(rms_r_em - rms_r_rm) / (0.5 * (rms_r_em + rms_r_rm))
    src_rm_v = g_w * 0.5 * ((np.abs(n_rm) ** 2) * inv_Vv + Vv * (100.0) * (np.abs(p_rm) ** 2)) + 3.0 * g_w * 0.5 * (
        abs_d0.T @ (0.5 * W1 * (np.abs(d0 @ p_rm) ** 2))
    )
    tolman_integrated_source_ratio = float(np.sum(src_em_v) / np.sum(src_rm_v))

    # Frozen-field detector response: accelerate a live test massive body (M = 6, sig = 1.50) at R = 4.2
    # in frozen phi_from_em vs. frozen phi_from_rm (using g_tol = 0.30 for crisp signal).
    g_tol = 0.30
    phi_from_em = solve_L0((g_tol / g_w) * (src_em_v - float(np.sum(src_em_v)) * v_norm))
    phi_from_rm = solve_L0((g_tol / g_w) * (src_rm_v - float(np.sum(src_rm_v)) * v_norm))
    r2_t = r1 + np.array([4.2, 0.0, 0.0])

    def quick_test_fall(phi_in, g_val):
        ps, pn = make_scalar_packet(ctx, r2_t, 1.50, 6.0, E_target=1.0, sgn_q=+1)
        pe = edge_vtx_avg @ phi_in
        em = np.exp(-g_val * phi_in)
        Le = (d0.T @ diags(np.exp(-3.0 * g_val * pe) * W1) @ d0).tocsr()
        _, cm0, _ = scalar_packet_energy_cm_charge(ctx, ps, pn, 6.0, phi_in, pe, g_val, r2_t)
        ts, xs = [0.0], [0.0]
        f = -em * Vv * 36.0 * ps - (Le @ ps)
        for st in range(1, 501):
            pn += 0.0025 * f
            ps += 0.005 * (em * inv_Vv * pn)
            f = -em * Vv * 36.0 * ps - (Le @ ps)
            pn += 0.0025 * f
            if st % 10 == 0:
                _, cmn, _ = scalar_packet_energy_cm_charge(ctx, ps, pn, 6.0, phi_in, pe, g_val, r2_t)
                ts.append(st * 0.005)
                xs.append(float(cmn[0] - cm0[0]))
        return 2.0 * float(np.polyfit(ts, xs, 2)[0])

    a_tol_0 = quick_test_fall(np.zeros(N), 0.0)
    a_tol_em_raw = quick_test_fall(phi_from_em, g_tol)
    a_tol_rm_raw = quick_test_fall(phi_from_rm, g_tol)
    a_tol_em = a_tol_em_raw - a_tol_0
    a_tol_rm = a_tol_rm_raw - a_tol_0
    tolman_dynamic_accel_ratio = a_tol_em / a_tol_rm

    max_div_D_all_em = max([r["max_div_D"] for r in all_em_runs] + [tolman_photon_div_D])
    pol_z_dy2 = pol_results["pol_z"]["dy2_net"]
    pol_y_dy2 = pol_results["pol_y"]["dy2_net"]
    pol_single_carrier_diff = abs(pol_z_dy2 - pol_y_dy2) / (0.5 * (abs(pol_z_dy2) + abs(pol_y_dy2)))
    ratio_z = pol_results["pol_z"]["ratio_alpha2_over_alpha1"]
    ratio_y = pol_results["pol_y"]["ratio_alpha2_over_alpha1"]
    ray_ratio1 = (0.5 * (pol_results["pol_z"]["dy1_net"] + pol_results["pol_y"]["dy1_net"])) / y_ray1
    ray_ratio2 = (0.5 * (pol_z_dy2 + pol_y_dy2)) / y_ray2

    c1_gauss_lan_ok = bool(
        max_div_D_all_em < 1e-13
        and max_lan_diff < 1e-6
        and min_pos_ritz > 0.05
        and max_disc_w < 1e-24
    )
    c1_bend_ok = bool(
        pol_z_dy2 < 0.0
        and pol_y_dy2 < 0.0
        and abs(ratio_z - 2.0) < 0.05
        and abs(ratio_y - 2.0) < 0.05
        and pol_single_carrier_diff < 0.03
        and 0.85 < ray_ratio1 < 1.15
        and 0.85 < ray_ratio2 < 1.15
    )
    c1_symp_ok = bool(
        3.8 < conv_em["dE_ratio_001_0005"] < 4.2
        and 3.8 < conv_em["dE_ratio_0005_00025"] < 4.2
        and 3.8 < conv_em["full_2vec_order_ratio"] < 4.2
        and rev_em["time_rev_2vec_abs_max"] < 1e-12
    )
    c1_tolman_ok = bool(
        rms_r_rel_diff < 0.01
        and abs(tolman_integrated_source_ratio - 2.0) < 0.03
        and a_tol_em < 0.0
        and a_tol_rm < 0.0
        and abs(tolman_dynamic_accel_ratio - 2.0) < 0.10
    )
    c1_pass = c1_gauss_lan_ok and c1_bend_ok and c1_symp_ok and c1_tolman_ok

    record_check(
        checks,
        "C1_3d_maxwell_light_bending_and_imposed_2x_radiation_sourcing",
        c1_pass,
        f"Inhomogeneous-well Gauss max div(D) across {len(all_em_runs)} runs+Tolman photon={max_div_D_all_em:.1e}, "
        f"Lan120v160 (all 3 preps)={max_lan_diff:.1e}; single-carrier dual-pol bending (alpha=2/alpha=1): "
        f"pol_z={ratio_z:.4f}, pol_y={ratio_y:.4f}, pol diff={pol_single_carrier_diff*100:.2f}%, "
        f"vs calibrated c0^2 ray est=({ray_ratio1:.3f},{ray_ratio2:.3f}); "
        f"Verlet 2nd-order (dE1/dE2/2vec)={conv_em['dE_ratio_001_0005']:.2f}/"
        f"{conv_em['dE_ratio_0005_00025']:.2f}/{conv_em['full_2vec_order_ratio']:.2f}, "
        f"2-vec time-rev={rev_em['time_rev_2vec_abs_max']:.1e}; "
        f"imposed 2x radiation source (RMS r={rms_r_em:.3f} vs {rms_r_rm:.3f}, diff={rms_r_rel_diff*100:.2f}%): "
        f"source={tolman_integrated_source_ratio:.4f}, frozen-field detector ratio={tolman_dynamic_accel_ratio:.4f} "
        f"(net={a_tol_em:+.5f}/{a_tol_rm:+.5f}, raw={a_tol_em_raw:+.5f}/{a_tol_rm_raw:+.5f}, ctrl={a_tol_0:+.5f})",
        metric={
            "ratio_alpha2_over_alpha1_polz": ratio_z,
            "ratio_alpha2_over_alpha1_poly": ratio_y,
            "pol_single_carrier_rel_diff": pol_single_carrier_diff,
            "calibrated_ray_est_ratio_alpha2": ray_ratio2,
            "tolman_rms_r_rel_diff": rms_r_rel_diff,
            "tolman_integrated_source_ratio": tolman_integrated_source_ratio,
            "tolman_frozen_field_detector_ratio": tolman_dynamic_accel_ratio,
        },
    )

    return {
        "params": {"E_src": E_src, "sig_src": sig_src, "g_weak": g_w, "b_imp": b_imp, "sig_L": sig_L, "kx_ph": kx_ph},
        "lanczos_and_gauss_cert": {
            "n_em_runs_aggregated": len(all_em_runs),
            "n_photon_preps_certified": 3,
            "includes_refinement_reversal_return_leg_and_tolman_photon": True,
            "tolman_photon_div_D": tolman_photon_div_D,
            "max_div_D_all_runs": max_div_D_all_em,
            "max_lan_120_160_diff": max_lan_diff,
            "min_pos_lanczos_ritz_eval": min_pos_ritz,
            "max_discarded_zero_ritz_weight": max_disc_w,
            "per_prep_lanczos": per_prep_lanczos,
        },
        "single_carrier_dual_polarization_light_bending": pol_results,
        "pol_z_vs_pol_y_single_carrier_rel_diff": pol_single_carrier_diff,
        "calibrated_c0_sq_ray_optics_estimate": {
            "c0_avg": c0_avg,
            "dy_ray_alpha1": y_ray1,
            "dy_ray_alpha2": y_ray2,
            "measured_over_ray_alpha1": ray_ratio1,
            "measured_over_ray_alpha2": ray_ratio2,
            "scope_note": (
                "Single carrier frequency kx_ph=4*(2*pi/L) only (not broadband achromaticity). "
                "c0_avg is measured longitudinal centroid speed dx/T; the calibrated c0^2 ray estimate "
                "does not separate 3D packet diffraction from lattice dispersion, and weak-field doubling "
                "(alpha=2 vs alpha=1) holds already at linear order in coupling."
            ),
        },
        "maxwell_dt_2nd_order_convergence": conv_em,
        "maxwell_2vec_time_reversibility": rev_em,
        "imposed_2x_radiation_sourcing_tolman_test": {
            "source_rms_radius_EM": rms_r_em,
            "source_rms_radius_rest_matched": rms_r_rm,
            "source_rms_radius_rel_diff": rms_r_rel_diff,
            "integrated_source_ratio_EM_over_rest": tolman_integrated_source_ratio,
            "detector_raw_accel_from_EM": a_tol_em_raw,
            "detector_raw_accel_from_rest": a_tol_rm_raw,
            "detector_zero_grav_control_accel": a_tol_0,
            "detector_net_accel_from_EM": a_tol_em,
            "detector_net_accel_from_rest": a_tol_rm,
            "frozen_field_detector_net_accel_ratio_EM_over_rest": tolman_dynamic_accel_ratio,
            "scope_note": (
                "Factor 2 in S_EM = 2 g E_EM is an input of the chosen alpha_n=2 optical-metric coupling; "
                "the ~1.92x live detector acceleration ratio is its measured consequence in two frozen "
                "sourced fields at equal bare energy and ~0.34% matched RMS radius (higher moments unmatched)."
            ),
        },
        "predicates": {
            "inhomogeneous_maxwell_gauss_and_lanczos_ok": c1_gauss_lan_ok,
            "single_carrier_dual_pol_2x_bending_and_calibrated_ray_est_ok": c1_bend_ok,
            "maxwell_symplectic_2nd_order_and_reversibility_ok": c1_symp_ok,
            "tolman_source_and_frozen_field_detector_ok": c1_tolman_ok,
        },
    }


def main():
    t0 = time.perf_counter()
    print(
        "Probe Step 8 (Track 1 / Path 2 in True 3+1D — 0PN Gravity Priority): "
        "3D Periodic Icosahedral Approximant QC 5/3 — "
        "0PN Free Fall, Live Two-Body Mutual Attraction, 3D Light Bending & Imposed 2x Radiation Sourcing"
    )
    checks = []
    ctx, sec_a0 = build_qc53_context(checks)
    sec_a1 = run_section_a_0pn_free_fall_and_wep(checks, ctx)
    sec_b = run_section_b_live_two_body_gravity(checks, ctx)
    sec_c = run_section_c_light_bending_and_tolman(checks, ctx)

    passed = sum(1 for c in checks if c["passed"])
    total = len(checks)
    elapsed = time.perf_counter() - t0
    run_valid = passed == total

    p_a0 = sec_a0["predicates"]
    p_a1 = sec_a1["predicates"]
    p_b = sec_b["predicates"]
    p_c = sec_c["predicates"]

    # Bind EVERY verdict key strictly to its own specific decoupled predicate!
    verdicts = {
        "3p1D_qc_5_3_shared_substrate": {
            "periodic_T3_mesh_seam_dedup_chi0_opposite_faces_and_canon_tet_identity": (
                "pass" if p_a0["qc53_seam_topo_and_canon_tet_ok"] else "fail"
            ),
            "shared_L0_nullity_sparse_solve_and_single_shell_ewald_fit": (
                "pass" if p_a0["shared_L0_and_ewald_ok"] else "fail"
            ),
        },
        "3p1D_0pn_free_fall_and_weak_equivalence_principle": {
            "imposed_scalar_optical_metric_material_law_not_derived_from_spin2_GR": "model_input",
            "finite_mesh_width_trend_toward_reference": (
                "pass" if p_a1["finite_mesh_width_trend_ok"] else "fail"
            ),
            "0pn_radial_shape_matches_periodic_convolved_ewald": (
                "pass" if p_a1["distance_radial_shape_matches_periodic_ewald_ok"] else "fail"
            ),
            "0pn_absolute_normalization_in_0p75_to_1p05_band_not_continuum_unity": (
                "pass" if p_a1["distance_amplitude_within_0p75_to_1p05_band_ok"] else "fail"
            ),
            "two_direction_R3p6_axis_vs_body_diagonal_agreement": (
                "pass" if p_a1["two_direction_R3p6_agreement_ok"] else "fail"
            ),
            "weak_equivalence_principle_mass_charge_amplitude_and_u1_signs": (
                "pass" if p_a1["weak_equivalence_principle_and_u1_charge_ok"] else "fail"
            ),
        },
        "3p1D_live_dynamical_two_body_mutual_gravity": {
            "live_two_body_mutual_attraction_self_force_controlled_and_approx_bare_energy_balance": (
                "pass" if p_b["live_two_body_mutual_attraction_and_approx_bare_energy_balance_ok"] else "fail"
            ),
            "symplectic_3split_2nd_order_and_6vec_time_reversibility": (
                "pass" if p_b["symplectic_2nd_order_and_6vec_reversibility_ok"] else "fail"
            ),
            "edge_flip_and_vertex_relabeling_6field_invariance": (
                "pass" if p_b["edge_flip_and_vertex_relabeling_6field_invariance_ok"] else "fail"
            ),
        },
        "3p1D_maxwell_light_bending_and_imposed_2x_radiation_sourcing": {
            "inhomogeneous_well_local_gauss_and_lanczos_cert_all_3_preps": (
                "pass" if p_c["inhomogeneous_maxwell_gauss_and_lanczos_ok"] else "fail"
            ),
            "single_carrier_dual_pol_2x_bending_and_calibrated_c0_sq_ray_estimate": (
                "pass" if p_c["single_carrier_dual_pol_2x_bending_and_calibrated_ray_est_ok"] else "fail"
            ),
            "maxwell_symplectic_2nd_order_and_2vec_reversibility": (
                "pass" if p_c["maxwell_symplectic_2nd_order_and_reversibility_ok"] else "fail"
            ),
            "imposed_alpha_n_2_radiation_coupling_2x_source_law": "model_input",
            "tolman_matched_rms_source_and_frozen_field_detector_response": (
                "pass" if p_c["tolman_source_and_frozen_field_detector_ok"] else "fail"
            ),
            "spin2_gravitomagnetism_g0i_gw_polarizations_and_ppn_alpha1_alpha2": (
                "not_supplied_by_scalar_stiffness_field_open"
            ),
            "independent_force_law_for_two_draining_mouths": (
                "not_supplied_by_this_probe"
            ),
        },
    }

    script_sha256 = hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
    payload = {
        "probe": "probe8_3d_quasicrystal_0pn_gravity",
        "environment": {
            "python": sys.version.split()[0],
            "platform": platform.platform(),
            "numpy": np.__version__,
            "scipy": scipy.__version__,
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
        "section_A0_qc53_substrate": sec_a0,
        "section_A1_0pn_free_fall_and_wep": sec_a1,
        "section_B_live_two_body_gravity": sec_b,
        "section_C_light_bending_and_tolman": sec_c,
    }
    OUT_JSON.write_text(json.dumps(payload, indent=2), encoding="utf-8")
    print(f"\n=== SUMMARY: {passed}/{total} checks PASS | run_valid={run_valid} | {elapsed:.2f}s ===")
    print(f"Results written to: {OUT_JSON}")
    if not run_valid:
        sys.exit(1)


if __name__ == "__main__":
    main()
