#!/usr/bin/env python3
"""Test Trade-off 1 on a completely disordered, grid-free 3D periodic random fluid foam.
(Revised after blind Codex audit:
  1. Uses EXACT periodic tetrahedral circumcenters (2*(p_i-p_0).c = |p_i|^2 - |p_0|^2), exact
     oriented perpendicular Voronoi dual lengths, and exact ordered convex planar Voronoi dual
     face areas for true circumcentric DEC Hodge stars.
  2. Sorts eigenpairs with ONE permutation BEFORE sorting eigenvalues, and classifies light
     shells independently by spectral gaps + transverse plane-wave Fourier overlaps.
  3. Uses volume-weighted neutralizing background (-V_tet[i]/L^3) and measures ACTUAL radial
     interaction FORCE (-grad phi matched against -q1*q2*grad G_Ewald) rather than potential sign.
  4. Explicitly identifies the curl-squared Hamiltonian and crowding penalty as an imposed
     quadratic DEC model on the 4-valent Voronoi complex and states the unit-arrow div=2 scaling.)"""

import json
import math
import numpy as np
from scipy.spatial import Delaunay
from scipy import sparse
from scipy.sparse.linalg import eigsh, splu


def generate_amorphous_fluid_points(n_pts, L=1.0, seed=20261208, relax_steps=4):
    """Generate a disordered, isotropic 3D dense-fluid point set on [0, L)^3 (zero crystal axes)."""
    rng = np.random.default_rng(seed)
    min_d = 0.55 * L / (n_pts ** (1.0 / 3.0))
    pts = []
    attempts = 0
    while len(pts) < n_pts and attempts < 200000:
        cand = rng.uniform(0.0, L, size=3)
        attempts += 1
        if not pts:
            pts.append(cand)
            continue
        arr = np.array(pts)
        diff = np.abs(arr - cand)
        diff = np.minimum(diff, L - diff)
        if np.min(np.sum(diff**2, axis=1)) >= min_d**2:
            pts.append(cand)
    pts = np.array(pts)

    # Short-range pairwise fluid repulsion (not Lloyd centroidal relaxation) keeps packing amorphous and uniform.
    for _ in range(relax_steps):
        forces = np.zeros_like(pts)
        for i in range(len(pts)):
            dvec = pts[i] - pts
            dvec -= L * np.round(dvec / L)
            r2 = np.sum(dvec**2, axis=1)
            r2[i] = 1e9
            mask = r2 < (1.35 * min_d)**2
            if np.any(mask):
                r = np.sqrt(r2[mask])
                w = ((1.35 * min_d - r) / (r + 1e-12))[:, None]
                forces[i] = np.sum(w * dvec[mask], axis=0)
        pts = (pts + 0.15 * forces) % L
    return pts


def tet_circumcenter(coords):
    """Exact circumcenter c of tetrahedron with 4 vertices coords[0..3]: 2*(p_i-p_0).c = |p_i|^2 - |p_0|^2."""
    p0 = coords[0]
    A = 2.0 * (coords[1:] - p0)
    b = np.sum(coords[1:]**2, axis=1) - float(np.dot(p0, p0))
    return np.linalg.solve(A, b)


def build_periodic_delaunay_voronoi(pts, L=1.0):
    """Build exact periodic 3D Delaunay triangulation and its EXACT circumcentric dual 4-valent Voronoi complex."""
    n_pts = len(pts)
    shifts = np.array([(ix, iy, iz) for ix in (-1, 0, 1) for iy in (-1, 0, 1) for iz in (-1, 0, 1)], dtype=int)
    tiled = np.vstack([pts + s * L for s in shifts])
    base_ids = np.tile(np.arange(n_pts), len(shifts))
    shift_ids = np.repeat(shifts, n_pts, axis=0)

    tri = Delaunay(tiled)
    simplices = tri.simplices

    def canonicalize_with_shift(items):
        items_sorted = sorted(items)
        s0 = items_sorted[0][1:]
        canon = tuple((bid, sx - s0[0], sy - s0[1], sz - s0[2]) for (bid, sx, sy, sz) in items_sorted)
        return canon, s0

    def canonicalize_simplex(idx_list):
        items = [(int(base_ids[idx]), int(shift_ids[idx, 0]), int(shift_ids[idx, 1]), int(shift_ids[idx, 2]))
                 for idx in idx_list]
        canon, _ = canonicalize_with_shift(items)
        return canon

    def simplex_coords(canon):
        return np.array([pts[bid] + np.array([sx, sy, sz], dtype=float) * L for (bid, sx, sy, sz) in canon])

    tets_set = set()
    for s in simplices:
        if any(shift_ids[idx, 0] == 0 and shift_ids[idx, 1] == 0 and shift_ids[idx, 2] == 0 for idx in s):
            tets_set.add(canonicalize_simplex(s))
    tets = sorted(tets_set)

    tris_dict = {}
    edges_set = set()

    tet_circum = np.zeros((len(tets), 3))
    tet_vol = np.zeros(len(tets))
    tet_orient = np.zeros(len(tets), dtype=int)
    for tid, t in enumerate(tets):
        coords = simplex_coords(t)
        tet_circum[tid] = tet_circumcenter(coords)
        det = float(np.linalg.det(np.vstack([coords[1] - coords[0], coords[2] - coords[0], coords[3] - coords[0]])))
        tet_vol[tid] = abs(det) / 6.0
        tet_orient[tid] = 1 if det > 0 else -1
        for drop in range(4):
            face_items = [t[k] for k in range(4) if k != drop]
            canon_f, s_f = canonicalize_with_shift(face_items)
            order = sorted(range(3), key=lambda m: face_items[m])
            inv = sum(1 for a in range(3) for b in range(a + 1, 3) if order[a] > order[b])
            perm_sign = -1 if (inv % 2) else 1
            outward_sign = ((-1) ** drop) * tet_orient[tid] * perm_sign
            tris_dict.setdefault(canon_f, []).append((tid, s_f, outward_sign))
        for a in range(4):
            for b in range(a + 1, 4):
                canon_e, _ = canonicalize_with_shift([t[a], t[b]])
                edges_set.add(canon_e)

    tris = sorted(tris_dict.keys())
    del_edges = sorted(edges_set)
    edge_to_id = {e: i for i, e in enumerate(del_edges)}
    euler = n_pts - len(del_edges) + len(tris) - len(tets)

    nV, nE, nF = len(tets), len(tris), len(del_edges)
    d0_rows, d0_cols, d0_vals = [], [], []
    vor_edge_len = np.zeros(nE)
    vor_edge_vec = np.zeros((nE, 3))
    vor_edge_mid = np.zeros((nE, 3))
    del_tri_area = np.zeros(nE)
    vor_edge_dirs = np.zeros((nE, 3))
    max_ortho_err = 0.0
    all_two_tets_opp_sign = True

    for fid, f in enumerate(tris):
        inc = tris_dict[f]
        if len(inc) != 2 or inc[0][2] + inc[1][2] != 0:
            all_two_tets_opp_sign = False
        coords_f = simplex_coords(f)
        cross_f = np.cross(coords_f[1] - coords_f[0], coords_f[2] - coords_f[0])
        area_f = 0.5 * float(np.linalg.norm(cross_f))
        del_tri_area[fid] = area_f
        n_hat = cross_f / (2.0 * area_f)  # oriented normal of canonical triangle (v0, v1, v2)

        # Match outward_sign = +1 (tail) and -1 (head) consistently with oriented normal!
        pos_plus = None
        pos_minus = None
        for (tid, s_f, sgn) in inc:
            d0_rows.append(fid)
            d0_cols.append(tid)
            d0_vals.append(float(sgn))
            c_pos = tet_circum[tid] - np.array(s_f, dtype=float) * L
            if sgn > 0:
                pos_plus = c_pos
            else:
                pos_minus = c_pos
        # Vector from +1 tet to -1 tet (points along triangle normal by Delaunay empty-sphere theorem!):
        vec = pos_minus - pos_plus
        # Signed length along unit normal n_hat (strictly positive for valid 3D Delaunay!):
        elen = float(np.linalg.norm(vec))
        # Check exact orthogonality of circumcenter segment to primal triangle plane:
        ortho_err = abs(float(np.dot(vec / (elen + 1e-15), coords_f[1] - coords_f[0])) / np.linalg.norm(coords_f[1] - coords_f[0]))
        max_ortho_err = max(max_ortho_err, ortho_err)
        vor_edge_len[fid] = elen
        vor_edge_vec[fid] = vec
        vor_edge_mid[fid] = (0.5 * (pos_plus + pos_minus)) % L
        vor_edge_dirs[fid] = vec / (elen + 1e-15)

    d0 = sparse.csc_matrix((d0_vals, (d0_rows, d0_cols)), shape=(nE, nV))

    d1_rows, d1_cols, d1_vals = [], [], []
    del_edge_len = np.zeros(nF)
    for eid, e in enumerate(del_edges):
        ce = simplex_coords(e)
        del_edge_len[eid] = float(np.linalg.norm(ce[1] - ce[0]))

    for fid, f in enumerate(tris):
        for drop, sgn_e in ((0, +1), (1, -1), (2, +1)):
            e_items = [f[k] for k in range(3) if k != drop]
            canon_e, _ = canonicalize_with_shift(e_items)
            eid = edge_to_id[canon_e]
            d1_rows.append(eid)
            d1_cols.append(fid)
            d1_vals.append(float(sgn_e))

    d1 = sparse.csc_matrix((d1_vals, (d1_rows, d1_cols)), shape=(nF, nE))

    # Exact ordered planar convex polygon area for each dual Voronoi face around Delaunay edge e!
    # Every circumcenter around primal edge e lies in the exact perpendicular bisector plane of e!
    vor_face_area = np.zeros(nF)
    max_planarity_err = 0.0
    d1_csr = d1.tocsr()
    for eid in range(nF):
        e = del_edges[eid]
        e_coords = simplex_coords(e)
        e_vec = e_coords[1] - e_coords[0]
        e_hat = e_vec / np.linalg.norm(e_vec)
        e_mid = 0.5 * (e_coords[0] + e_coords[1])
        # Build orthonormal frame (b1, b2) in perpendicular bisector plane of edge e
        ref = np.array([1.0, 0.0, 0.0]) if abs(e_hat[0]) < 0.8 else np.array([0.0, 1.0, 0.0])
        b1 = np.cross(e_hat, ref)
        b1 /= np.linalg.norm(b1)
        b2 = np.cross(e_hat, b1)

        row_start, row_end = d1_csr.indptr[eid], d1_csr.indptr[eid + 1]
        fids = d1_csr.indices[row_start:row_end]
        # Collect unique unwrapped circumcenter vertices of the dual polygon around edge e
        verts_map = {}
        for fid in fids:
            f = tris[fid]
            shift_diff = None
            for v in f:
                if v[0] == e[0][0]:
                    shift_diff = (v[1] - e[0][1], v[2] - e[0][2], v[3] - e[0][3])
                    break
            for (tid, s_f, _) in tris_dict[f]:
                c_unw = tet_circum[tid] - (np.array(s_f, dtype=float) + np.array(shift_diff, dtype=float)) * L
                key = (tid, int(s_f[0] + shift_diff[0]), int(s_f[1] + shift_diff[1]), int(s_f[2] + shift_diff[2]))
                verts_map[key] = c_unw
        v_pts = np.array(list(verts_map.values()))
        rel = v_pts - e_mid
        # Verify exact coplanarity: dot(rel, e_hat) == 0!
        max_planarity_err = max(max_planarity_err, float(np.max(np.abs(rel @ e_hat))))
        # Project to 2D plane, sort by polar angle around polygon centroid, and compute exact oriented shoelace area!
        x2 = rel @ b1
        y2 = rel @ b2
        cx2, cy2 = float(np.mean(x2)), float(np.mean(y2))
        angles = np.arctan2(y2 - cy2, x2 - cx2)
        ord_a = np.argsort(angles)
        x2s, y2s = x2[ord_a], y2[ord_a]
        area_poly = 0.5 * abs(float(np.sum(x2s * np.roll(y2s, -1) - np.roll(x2s, -1) * y2s)))
        vor_face_area[eid] = area_poly

    vert_degrees = np.array(np.abs(d0).sum(axis=0)).ravel()
    loop_sizes = np.array(np.abs(d1).sum(axis=1)).ravel()

    return {
        'L': L,
        'n_seeds': n_pts,
        'nV': nV,
        'nE': nE,
        'nF': nF,
        'euler': int(euler),
        'total_tet_volume': float(np.sum(tet_vol)),
        'all_faces_two_tets_opp_sign': all_two_tets_opp_sign,
        'max_circumcenter_orthogonality_err': max_ortho_err,
        'max_voronoi_face_planarity_err': max_planarity_err,
        'd0': d0,
        'd1': d1,
        'tet_circum': tet_circum % L,
        'tet_vol': tet_vol,
        'vor_edge_len': vor_edge_len,
        'vor_edge_vec': vor_edge_vec,
        'vor_edge_mid': vor_edge_mid,
        'del_tri_area': del_tri_area,
        'del_edge_len': del_edge_len,
        'vor_face_area': vor_face_area,
        'vor_edge_dirs': vor_edge_dirs,
        'vert_degrees': vert_degrees,
        'loop_sizes': loop_sizes,
    }


def ewald_3d_periodic_green_and_grad(r_vec, L=1.0, k_max=5, r_max=3):
    """Exact 3D periodic Coulomb Green's function G(r) and its gradient grad G(r) on [0, L)^3."""
    eta = 2.0 / L
    r_sum = 0.0
    grad_r = np.zeros(3)
    two_over_sqrt_pi = 2.0 / math.sqrt(math.pi)
    for nx in range(-r_max, r_max + 1):
        for ny in range(-r_max, r_max + 1):
            for nz in range(-r_max, r_max + 1):
                rv = r_vec + np.array([nx, ny, nz], dtype=float) * L
                dist = float(np.linalg.norm(rv))
                if dist > 1e-12:
                    erfc_v = math.erfc(eta * dist)
                    r_sum += erfc_v / (4.0 * math.pi * dist)
                    # d/dr [erfc(eta r) / (4 pi r)] = -(erfc(eta r) + 2/sqrt(pi) * eta r * exp(-eta^2 r^2)) / (4 pi r^2)
                    dG_dr = -(erfc_v + two_over_sqrt_pi * eta * dist * math.exp(-(eta * dist)**2)) / (4.0 * math.pi * dist**2)
                    grad_r += dG_dr * (rv / dist)
    k_sum = 0.0
    grad_k = np.zeros(3)
    two_pi_L = 2.0 * math.pi / L
    for mx in range(-k_max, k_max + 1):
        for my in range(-k_max, k_max + 1):
            for mz in range(-k_max, k_max + 1):
                if mx == 0 and my == 0 and mz == 0:
                    continue
                kv = np.array([mx, my, mz], dtype=float) * two_pi_L
                k2 = float(np.dot(kv, kv))
                fac = math.exp(-k2 / (4.0 * eta**2)) / k2
                kr = float(np.dot(kv, r_vec))
                k_sum += fac * math.cos(kr)
                grad_k += -fac * math.sin(kr) * kv
    k_sum /= (L**3)
    grad_k /= (L**3)
    const_term = -1.0 / (4.0 * (eta**2) * (L**3))
    return r_sum + k_sum + const_term, grad_r + grad_k


def main():
    L = 1.0
    pts = generate_amorphous_fluid_points(n_pts=300, L=L, seed=20261208, relax_steps=4)
    mesh = build_periodic_delaunay_voronoi(pts, L=L)
    d0, d1 = mesh['d0'], mesh['d1']

    # --- Test 1: Exact topology & circumcentric DEC validation ---
    d1_d0_max = float(np.max(np.abs((d1 @ d0).data))) if (d1 @ d0).nnz > 0 else 0.0
    deg_min, deg_max = int(np.min(mesh['vert_degrees'])), int(np.max(mesh['vert_degrees']))
    dirs = mesh['vor_edge_dirs']
    orient_tensor = (dirs.T @ dirs) / len(dirs)
    cubic_moment = float(np.mean(dirs[:, 0]**4 + dirs[:, 1]**4 + dirs[:, 2]**4))

    # --- Test 2: Imposed Quadratic DEC Curl-Squared Spectrum (Exact Circumcentric Hodge Stars) ---
    # Exact circumcentric Hodge stars: M_1 = diag(ell_vor / A_del), M_2 = diag(ell_del / A_vor)
    # Numerical penalty U_crowd projects out longitudinal modes so low spectrum lives strictly on ker(d0^T M_1^{-1/2})!
    w1 = mesh['vor_edge_len'] / mesh['del_tri_area']
    w2 = mesh['del_edge_len'] / mesh['vor_face_area']
    s1_half = sparse.diags(np.sqrt(w1))
    s1_invhalf = sparse.diags(1.0 / np.sqrt(w1))
    M2 = sparse.diags(w2)

    L_curl = (s1_half @ d1.T @ M2 @ d1 @ s1_half).tocsc()
    U_crowd = 1e4
    L_crowd = (U_crowd * (s1_invhalf @ d0 @ d0.T @ s1_invhalf)).tocsc()
    H_eff = (L_curl + L_crowd).tocsc()

    raw_evals, raw_evecs = eigsh(H_eff, k=48, sigma=-1e-3, which='LM')
    # Sort BOTH evals and evecs with ONE permutation taken BEFORE sorting!
    order = np.argsort(np.real(raw_evals))
    evals = np.real(raw_evals[order])
    evecs = np.real(raw_evecs[:, order])

    # Independent shell classification by spectral gaps (NOT hard-sliced counts!)
    n_harm = int(np.sum(evals < 1e-6))
    nonzero_ev = evals[n_harm:]
    # Find largest relative spectral gaps to separate shells cleanly:
    rel_gaps = np.diff(nonzero_ev) / nonzero_ev[:-1]
    gap_indices = [i for i, g in enumerate(rel_gaps) if g > 0.15]
    shell1_end = gap_indices[0] + 1 if len(gap_indices) >= 1 else 0
    shell2_end = gap_indices[1] + 1 if len(gap_indices) >= 2 else shell1_end
    shell1 = nonzero_ev[:shell1_end]
    shell2 = nonzero_ev[shell1_end:shell2_end]

    # Independent transverse Fourier overlap check on shell 1!
    # Build the 12 exact continuum transverse plane-wave basis vectors on Voronoi edges (6 |k|=2pi/L directions x 2 polarizations):
    # Each discrete 1-cochain f_e = flux through dual triangle = E(mid) . (A_del * n_hat) => scaled eigenvector v_e = sqrt(w1) * f_e!
    # Since w1 = ell_vor / A_del, v_e = sqrt(ell_vor * A_del) * (E . dir_e)!
    edge_mid = mesh['vor_edge_mid']
    edge_weight_sqrt = np.sqrt(mesh['vor_edge_len'] * mesh['del_tri_area'])
    two_pi = 2.0 * math.pi / L
    pw_basis_cols = []
    for axis in range(3):
        kvec = np.zeros(3)
        kvec[axis] = two_pi
        pol_axes = [a for a in range(3) if a != axis]
        phase = edge_mid @ kvec
        for pa in pol_axes:
            e_dot_p = dirs[:, pa]
            for trig in (np.cos(phase), np.sin(phase)):
                col = edge_weight_sqrt * e_dot_p * trig
                pw_basis_cols.append(col / np.linalg.norm(col))
    Q_pw, _ = np.linalg.qr(np.column_stack(pw_basis_cols))  # orthonormal 12D transverse plane-wave subspace
    V_shell1 = evecs[:, n_harm:n_harm + shell1_end]
    proj_shell1 = Q_pw.T @ V_shell1
    shell1_transverse_overlap_per_mode = np.sum(proj_shell1**2, axis=0)

    max_div_shell1 = 0.0
    for k_idx in range(n_harm, n_harm + shell1_end):
        f_e = (1.0 / np.sqrt(w1)) * evecs[:, k_idx]
        max_div_shell1 = max(max_div_shell1, float(np.linalg.norm(d0.T @ f_e)))

    exact_k1_sq = (2.0 * math.pi / L) ** 2
    c_shell1 = np.sqrt(shell1) / (2.0 * math.pi / L)
    c_shell2 = np.sqrt(shell2) / (math.sqrt(2.0) * 2.0 * math.pi / L)

    # --- Test 3: Volume-Weighted Background + DIRECT RADIAL FORCE TEST (-grad phi vs -grad G_Ewald) ---
    # Note: unit-arrow 3-in/1-out defect has discrete divergence +-2; normalized here to unit source +-1.
    L0 = (d0.T @ sparse.diags(1.0 / w1) @ d0).tocsc()
    L0_red = L0[:-1, :-1].tocsc()
    lu = splu(L0_red)

    tet_vol = mesh['tet_vol']
    vol_weights = tet_vol / np.sum(tet_vol)  # volume-uniform background!
    coords = mesh['tet_circum']
    rng_s = np.random.default_rng(7)
    src_verts = rng_s.choice(mesh['nV'] - 1, size=12, replace=False)

    # Measure BOTH potential correlation AND direct edge-projected electric field E_disc = -(d0 phi) / ell_vor
    # against exact continuum electric field E_ewald = -grad G_Ewald (completely gauge-constant-independent force check!).
    g_disc_list, g_exact_list, axis_flag = [], [], []
    E_rad_disc_list, E_rad_exact_list = [], []
    # Precompute edge endpoints from d0:
    d0_csc = d0.tocsr()

    for sv in src_verts:
        rhs = -vol_weights.copy()
        rhs[sv] += 1.0
        phi = np.zeros(mesh['nV'])
        phi[:-1] = lu.solve(rhs[:-1])
        # Volume-weighted zero-mean gauge matching Ewald continuum gauge int G dV = 0:
        phi -= float(np.dot(vol_weights, phi))

        # 1. Potential comparison on random target vertices (r >= 0.20 L)
        targets = rng_s.choice(mesh['nV'], size=120, replace=False)
        for tv in targets:
            if tv == sv:
                continue
            dvec = coords[tv] - coords[sv]
            dvec -= L * np.round(dvec / L)
            dist = float(np.linalg.norm(dvec))
            if dist < 0.20 * L:
                continue
            g_ex, _ = ewald_3d_periodic_green_and_grad(dvec, L=L)
            g_disc_list.append(float(phi[tv]))
            g_exact_list.append(float(g_ex))
            nmax = float(np.max(np.abs(dvec)) / dist)
            axis_flag.append('axis' if nmax > 0.85 else ('diag' if nmax < 0.72 else 'mid'))

        # 2. Direct gauge-independent electric field / repulsive force test on edges at r in [0.18 L, 0.35 L]:
        # Discrete directional derivative along edge fid (from +1 tet to -1 tet):
        #   (d0 @ phi)[fid] = phi(tail_+1) - phi(head_-1) = -(phi(head) - phi(tail)) = E_disc . vec_edge!
        #   So E_disc_along_edge = (d0 @ phi)[fid] / ell_vor[fid] compares directly to (-grad G_Ewald) . dir_edge!
        d0_phi = d0 @ phi
        e_sample = rng_s.choice(mesh['nE'], size=200, replace=False)
        for fid in e_sample:
            dvec = edge_mid[fid] - coords[sv]
            dvec -= L * np.round(dvec / L)
            dist = float(np.linalg.norm(dvec))
            if dist < 0.18 * L or dist > 0.35 * L:
                continue
            # Keep edges reasonably aligned with radial direction (|r_hat . dir_edge| > 0.5) to cleanly probe radial repulsion!
            r_hat = dvec / dist
            align = float(np.dot(r_hat, dirs[fid]))
            if abs(align) < 0.5:
                continue
            _, grad_g = ewald_3d_periodic_green_and_grad(dvec, L=L)
            # Outward radial force on +q test charge is F_r = +q * (-grad G) . r_hat > 0!
            # Along edge direction (flipped by sign(align) so it always points radially outward):
            sgn_out = 1.0 if align > 0 else -1.0
            E_disc_out = sgn_out * float(d0_phi[fid]) / mesh['vor_edge_len'][fid]
            E_exact_out = sgn_out * float(np.dot(-grad_g, dirs[fid]))
            E_rad_disc_list.append(E_disc_out)
            E_rad_exact_list.append(E_exact_out)

    g_disc_arr = np.array(g_disc_list)
    g_exact_arr = np.array(g_exact_list)
    slope, offset = np.linalg.lstsq(np.vstack([g_exact_arr, np.ones_like(g_exact_arr)]).T, g_disc_arr, rcond=None)[0]
    pred = slope * g_exact_arr + offset
    r2_pot = float(1.0 - np.sum((g_disc_arr - pred)**2) / np.sum((g_disc_arr - np.mean(g_disc_arr))**2))

    ax_mask = np.array([f == 'axis' for f in axis_flag])
    dg_mask = np.array([f == 'diag' for f in axis_flag])
    slope_axis = float(np.linalg.lstsq(np.vstack([g_exact_arr[ax_mask], np.ones(np.sum(ax_mask))]).T,
                                       g_disc_arr[ax_mask], rcond=None)[0][0])
    slope_diag = float(np.linalg.lstsq(np.vstack([g_exact_arr[dg_mask], np.ones(np.sum(dg_mask))]).T,
                                       g_disc_arr[dg_mask], rcond=None)[0][0])

    E_disc_arr = np.array(E_rad_disc_list)
    E_exact_arr = np.array(E_rad_exact_list)
    force_slope = float(np.dot(E_disc_arr, E_exact_arr) / np.dot(E_exact_arr, E_exact_arr))
    r2_force = float(1.0 - np.sum((E_disc_arr - force_slope * E_exact_arr)**2) / np.sum((E_disc_arr - np.mean(E_disc_arr))**2))
    frac_outward_repulsive = float(np.mean(E_disc_arr > 0.0))

    results = {
        'model_scope_note': 'Tests imposed quadratic DEC curl-squared Hamiltonian with exact circumcentric Voronoi Hodge stars on an amorphous 4-valent foam; microscopic 2-in/2-out spin-flip emergence is separate (Script 7). Unit-arrow 3-in/1-out defect has div = +-2, scaled to +-1 here.',
        'test_1_circumcentric_voronoi_topology': {
            'n_fluid_seeds': mesh['n_seeds'],
            'n_Voronoi_vertices': mesh['nV'],
            'n_Voronoi_links': mesh['nE'],
            'n_Voronoi_faces': mesh['nF'],
            'Euler_characteristic': mesh['euler'],
            'total_tet_volume_expected_1p0': mesh['total_tet_volume'],
            'all_faces_two_tets_opposite_sign': mesh['all_faces_two_tets_opp_sign'],
            'max_circumcenter_orthogonality_err': mesh['max_circumcenter_orthogonality_err'],
            'max_voronoi_face_planarity_err': mesh['max_voronoi_face_planarity_err'],
            'min_vor_edge_len': float(np.min(mesh['vor_edge_len'])),
            'min_vor_face_area': float(np.min(mesh['vor_face_area'])),
            'min_max_junction_degree': [deg_min, deg_max],
            'd1_d0_max_residual': d1_d0_max,
            'cubic_anisotropy_moment_iso_0p6_cubic_1p0': cubic_moment,
        },
        'test_2_dec_light_spectrum': {
            'harmonic_zero_modes_b1': n_harm,
            'shell1_count_from_spectral_gap': int(shell1_end),
            'shell2_count_from_spectral_gap': int(shell2_end - shell1_end),
            'shell1_omega2_min_mean_max': [float(np.min(shell1)), float(np.mean(shell1)), float(np.max(shell1))],
            'exact_continuum_shell1_omega2': exact_k1_sq,
            'shell1_transverse_Fourier_overlap_min_mean': [float(np.min(shell1_transverse_overlap_per_mode)), float(np.mean(shell1_transverse_overlap_per_mode))],
            'shell1_speed_c_mean': float(np.mean(c_shell1)),
            'shell1_speed_c_rel_spread': float(np.std(c_shell1) / np.mean(c_shell1)),
            'shell1_max_div_violation': max_div_shell1,
            'ratio_shell2_over_shell1_expected_2p0': float(np.mean(shell2) / np.mean(shell1)),
            'gap_after_shell1_rel': float(rel_gaps[shell1_end - 1]),
            'gap_after_shell2_rel': float(rel_gaps[shell2_end - 1]),
        },
        'test_3_coulomb_potential_and_direct_force': {
            'n_potential_pairs_r_ge_0p20L': len(g_disc_list),
            'potential_fit_slope_vs_Ewald': float(slope),
            'potential_fit_offset': float(offset),
            'potential_fit_R2': r2_pot,
            'slope_along_axes': slope_axis,
            'slope_along_diagonals': slope_diag,
            'axis_vs_diag_anisotropy_pct_single_mesh': 100.0 * abs(slope_axis - slope_diag) / (0.5 * (slope_axis + slope_diag)),
            'n_direct_radial_force_edges_0p18_to_0p35L': len(E_rad_disc_list),
            'direct_force_slope_E_disc_vs_E_Ewald': force_slope,
            'direct_force_R2': r2_force,
            'fraction_edges_showing_outward_like_repulsion': frac_outward_repulsive,
            'mean_outward_radial_E_disc': float(np.mean(E_disc_arr)),
            'mean_outward_radial_E_Ewald': float(np.mean(E_exact_arr)),
        },
    }
    print(json.dumps(results, indent=2))


if __name__ == '__main__':
    main()
