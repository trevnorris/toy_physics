#!/usr/bin/env python3
"""
Probe Step 6 (Track 1 / Path 2 in True 3+1D): 3D Stealthy Hyperuniform Unitary Networks
& Grid-Free 3D Simplicial Maxwell Cochain Model (3D Periodic Delaunay Complex).

Strictly non-Standard-Model, grid-free 3+1D unitary substrate probe. Zero classical PDEs
and zero SM/GR field axioms imported. Pure numpy/scipy, 0 AST asserts, deterministic RNG.

Scope note:
  - Both Section B (scalar/massive bipartite graph Hamiltonian) and Section D (simplicial
    cochain curl Hamiltonian H_Max = [[0, B^T], [B, 0]]) test imposed local unitary models
    on disordered 3D networks; neither derives Maxwell dynamics from a purely scalar field.
  - Because the 3D point cloud / simplicial complex is static in space, every model here
    selects a preferred rest frame by construction; no Lorentz boost test is performed.

Sections:
  A. 3D Stealthy Hyperuniform Disordered Point Clouds (L = 8, N = 512, 4 realizations):
       - Collective-coordinate L-BFGS-B optimization from PURE UNIFORM RANDOM initial points
         (zero cubic grid seeding!) zeroing S(k) on all M_k = 462 half-space 3D reciprocal
         wavevectors 0 < |n|^2 <= 36 (K_cut = 4.7124, chi_finite = M_k / [3(N-1)] = 0.3014)
         with short-range soft-sphere repulsion (r_cut = 0.60).
       - Verifies finite-band stealthiness S(0 < |k| <= K_cut) < 1e-12, soft exclusion min_r > 0.59,
         and absence of the tested simple-cubic Bragg signature at k = (2 pi, 0, 0), (0, 2 pi, 0),
         (0, 0, 2 pi) (S_Bragg ~ O(1) vs. 512 for the cubic lattice; finite-N check, not thermodynamic proof).
  B. True 3+1D Scalar & Massive Bipartite Unitary Network (H_m = [[mI, B], [B^T, -mI]]):
       - Upgrades Probe 4 to true 3D space (L = 8, N = 512) with exact weighted incidence factor
         B B^T == L_g, exact unitarity U^dagger U = I, exact spectral gap (constant vertex mode at E = +m,
         edge-kernel modes at E = -m, retained nonzero modes at |E| >= sqrt(m^2 + lam_1) > m), and exact
         pure positive-branch eigen-preparation (eigh(L_g), lam > 1e-12).
       - Compares 3D Stealthy HU vs. 3D Poisson vs. BOTH Nearest-Neighbor 3D Cubic AND identical-stencil
         Gaussian 3D Cubic on coherent plane-wave survival |C(10)|, dephasing 1 - |C(10)|, and
         the equal-|k| 3D Pythagorean direction pair (3,0,0) vs. (2,2,1) (|k| = 3 pi / 4 = 2.3562;
         sample comparison on 4 realizations and one direction pair). Records rest-frame UV downturn.
  C. Long-Wavelength 3D 2-Point Vector Bond Longitudinal No-Go Theorem:
       - For isotropically distributed 3D bonds, affine plane-wave displacements in the O(k^2)
         long-wavelength limit, and any nonzero PSD bond tensor M(rhat) = a P_perp + b P_par (a,b >= 0),
         proves and verifies (20,000-point S^2 quadrature) that omega_L^2 / omega_T^2 = (2a + 3b)/(4a + b) >= 1/2.
       - Corroborates via long-wavelength trial-state Rayleigh-quotient ratio on the discrete 3D
         Stealthy HU graph at k_1 (not full eigenfrequencies; finite-k ratios vary at large k r),
         motivating 3-body face/curl couplings (d_1 d_0 == 0) to eliminate propagating longitudinal modes.
  D. Grid-Free 3+1D Simplicial Maxwell Cochain Model on 3D Periodic Delaunay Complex:
       - Uses strictly positive diagonal barycentric metric weights W_1 = V_e / l_e^2, W_2 = V_f / A_f^2
         (a positive-definite lumped approximation, not an exact circumcentric Euclidean Hodge star).
       - D1 (Exact Topology, Closed-Manifold Check, 12-Mode Lowest Transverse Multiplet Count, &
         Sign-Sensitive Lanczos Vector Verification on L = 6, N = 216):
           * Verifies sum(V_tet) = L^3, d_1 @ d_0 == 0.0, every triangular face incident to EXACTLY
             2 tetrahedra, and Euler characteristic N - E + F - T == 0 (closed 3-manifold T^3).
           * Verifies dense PSD spectrum (min_eval > -1e-11), exact nullity N + 2 = 218 separated by
             a >10^{11}x spectral gap from the lowest nonzero mode.
           * Explicitly COUNTS the lowest propagating band: verifies the 12 lowest nonzero modes
             (6 directions +-x,+-y,+-z x 2 transverse polarizations) form an isolated 12D cluster
             separated by a clear spectral gap from mode 13 (eval[12]/eval[11] > 1.4), and proves
             the 12 projected continuum transverse plane waves have >95% projection into V_12 with
             full-rank bijective overlap (min singular value of V_12^H PW_12 > 0.90) and small
             mutual polarization overlap.
           * Directly certifies Lanczos positive-branch preparation against dense eigh via:
             (1) direct magnetic-partner vector error ||psi_B_lan - psi_B_exact||,
             (2) COMPLEX overlap error |C_lan(8) - C_exact(8)| (sensitive to branch sign!), and
             (3) positive Hamiltonian expectation Re<psi_E | B^T psi_B_lan> == +<w> > 0.
       - D2 (Large-Box 3+1D Maxwell Waves on L = 8, N = 512, 4 realizations of HU & Poisson vs. Cubic Yee):
           * Verifies closed-manifold Euler chi == 0 and 2 tets/face on all 8 meshes, w_L < 1e-13,
             dynamical Gauss's law ||G^T psi_E(t=8)|| < 1e-13, unitary norm preservation, Lanczos
             m=120 vs m=180 vector convergence on BOTH HU and Poisson, mutual polarization orthogonality
             & cross-polarization mixing, time-step-refined unwrapped phase speed c_ph (with saved
             min overlap & linear fit residual), and honest 3D (3,0,0) vs (2,2,1) comparison across
             Cubic Yee, HU Delaunay, and Poisson Delaunay (both disordered meshes crush Yee grid
             anisotropy while HU beats Poisson on coherent survival |C(8)| and D1 multiplet sharpness).

Output JSON: research/substructure_gates/results/probe6_3d_hyperuniform_unitary_results.json
"""

import json
import math
import os
import time
import numpy as np
from scipy.optimize import minimize
from scipy.sparse import bmat, csr_matrix, diags
from scipy.sparse.linalg import expm_multiply, spsolve
from scipy.spatial import Delaunay
from scipy.special import erf

RESULTS_PATH = os.path.join(
    os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
    "results",
    "probe6_3d_hyperuniform_unitary_results.json",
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


def halfspace_3d_ks(L, n2_cut):
    m_max = int(math.floor(math.sqrt(n2_cut)))
    ns = []
    for nx in range(-m_max, m_max + 1):
        for ny in range(-m_max, m_max + 1):
            for nz in range(-m_max, m_max + 1):
                if 0 < nx * nx + ny * ny + nz * nz <= n2_cut:
                    if (nx > 0) or (nx == 0 and ny > 0) or (nx == 0 and ny == 0 and nz > 0):
                        ns.append((nx, ny, nz))
    ns_arr = np.array(ns, dtype=np.float64)
    return (2.0 * math.pi / L) * ns_arr, ns_arr


def structure_factor_3d(pts, ks):
    N = len(pts)
    ph = pts @ ks.T
    Rc = np.cos(ph).sum(axis=0)
    Rs = np.sin(ph).sum(axis=0)
    return (Rc * Rc + Rs * Rs) / float(N)


def min_pair_distance_3d(pts, L):
    diff = pts[:, None, :] - pts[None, :, :]
    diff -= L * np.round(diff / L)
    d2 = np.sum(diff * diff, axis=2)
    np.fill_diagonal(d2, 999.0)
    return float(np.sqrt(np.min(d2)))


def generate_3d_stealthy_hu(L, n2_cut, seed, r_cut=0.60):
    """Generate 3D finite-band stealthy hyperuniform cloud from PURE UNIFORM RANDOM initial points."""
    L_int = int(round(L))
    N = L_int**3
    ks, _ = halfspace_3d_ks(L, n2_cut)
    Mk = len(ks)
    chi_fin = Mk / (3.0 * (N - 1))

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
        options={"maxiter": 700, "ftol": 0.0, "gtol": 1e-13},
    )
    P = res.x.reshape(N, 3) % L
    S_vals = structure_factor_3d(P, ks)
    min_r = min_pair_distance_3d(P, L)
    k_bragg = np.array([[2.0 * math.pi, 0.0, 0.0], [0.0, 2.0 * math.pi, 0.0], [0.0, 0.0, 2.0 * math.pi]])
    S_bragg = structure_factor_3d(P, k_bragg)
    return P, {
        "N": N,
        "L": float(L),
        "n2_cut": int(n2_cut),
        "K_cut": float((2.0 * math.pi / L) * math.sqrt(n2_cut)),
        "Mk_halfspace": int(Mk),
        "chi_finite": float(chi_fin),
        "max_S_in_exclusion": float(np.max(S_vals)),
        "min_pair_dist": min_r,
        "max_cubic_bragg_S_2pi": float(np.max(S_bragg)),
        "nit": int(res.nit),
    }


def make_cubic_grid_3d(L_int):
    g = np.arange(L_int, dtype=np.float64)
    return np.stack(np.meshgrid(g, g, g, indexing="ij"), axis=-1).reshape(-1, 3)


# ==============================================================================
# Section A: 3D Stealthy Hyperuniform Disordered Point Clouds (L = 8, N = 512)
# ==============================================================================
def run_section_a_3d_stealthy_hu(checks, rng):
    print("\n=== Section A: 3D Stealthy Hyperuniform Disordered Point Clouds (L=8, N=512, 4 realizations) ===")
    L = 8.0
    n2_cut = 36
    n_real = 4
    ks, _ = halfspace_3d_ks(L, n2_cut)
    P_cub = make_cubic_grid_3d(8)
    k_bragg = np.array([[2.0 * math.pi, 0.0, 0.0], [0.0, 2.0 * math.pi, 0.0], [0.0, 0.0, 2.0 * math.pi]])
    cubic_bragg_S = float(np.max(structure_factor_3d(P_cub, k_bragg)))

    hu_clouds = []
    hu_meta = []
    poi_clouds = []
    poi_S_means = []
    for i in range(n_real):
        P_h, meta_h = generate_3d_stealthy_hu(L, n2_cut, seed=4200 + i, r_cut=0.60)
        hu_clouds.append(P_h)
        hu_meta.append(meta_h)
        P_p = rng.uniform(0.0, L, size=(512, 3))
        poi_clouds.append(P_p)
        poi_S_means.append(float(np.mean(structure_factor_3d(P_p, ks))))

    worst_hu_S = max(m["max_S_in_exclusion"] for m in hu_meta)
    min_hu_r = min(m["min_pair_dist"] for m in hu_meta)
    max_hu_bragg = max(m["max_cubic_bragg_S_2pi"] for m in hu_meta)
    mean_poi_S = float(np.mean(poi_S_means))

    record_check(
        checks,
        "A1_3D_stealthy_hyperuniform_zero_S_soft_exclusion_and_disorder",
        (
            worst_hu_S < 1e-12
            and min_hu_r > 0.59
            and max_hu_bragg < 10.0
            and abs(cubic_bragg_S - 512.0) < 1e-9
            and 0.7 < mean_poi_S < 1.3
        ),
        (
            f"4 random-start 3D Stealthy HU clouds (L=8, N=512, M_k={hu_meta[0]['Mk_halfspace']}, "
            f"K_cut={hu_meta[0]['K_cut']:.4f}, chi_finite={hu_meta[0]['chi_finite']:.4f}): "
            f"worst S(0<|k|<=K_cut)={worst_hu_S:.2e}, soft-exclusion min_r={min_hu_r:.4f} (r_cut=0.60); "
            f"absent cubic Bragg peaks: max S(2pi)={max_hu_bragg:.2f} vs Cubic={cubic_bragg_S:.0f}; "
            f"3D Poisson mean S={mean_poi_S:.4f}"
        ),
        metric={
            "worst_hu_S": worst_hu_S,
            "min_hu_r": min_hu_r,
            "max_hu_bragg": max_hu_bragg,
            "mean_poi_S": mean_poi_S,
        },
    )

    return P_cub, hu_clouds, poi_clouds, {
        "L": L,
        "N": 512,
        "n_realizations": n_real,
        "n2_cut": n2_cut,
        "K_cut": hu_meta[0]["K_cut"],
        "Mk_halfspace": hu_meta[0]["Mk_halfspace"],
        "chi_finite": hu_meta[0]["chi_finite"],
        "worst_S_in_exclusion": worst_hu_S,
        "min_pair_dist": min_hu_r,
        "max_hu_cubic_bragg_S_2pi": max_hu_bragg,
        "cubic_bragg_S_2pi": cubic_bragg_S,
        "poisson_mean_S": mean_poi_S,
        "realizations": hu_meta,
    }


# ==============================================================================
# Section B: True 3+1D Scalar & Massive Bipartite Unitary Network
# ==============================================================================
def build_3d_scalar_laplacian(pts, L, sigma=0.75, r_max=3.2, nearest_cubic=False):
    N = len(pts)
    diff = pts[:, None, :] - pts[None, :, :]
    diff -= L * np.round(diff / L)
    d2 = np.sum(diff * diff, axis=2)
    np.fill_diagonal(d2, 999.0)
    if nearest_cubic:
        W = (np.abs(d2 - 1.0) < 1e-6).astype(np.float64)
        scale = 1.0
    else:
        W = np.where(d2 <= r_max * r_max, np.exp(-0.5 * d2 / (sigma * sigma)), 0.0)
        rm = r_max / (math.sqrt(2.0) * sigma)
        I4 = (3.0 / 8.0) * math.sqrt(math.pi) * erf(rm) - 0.25 * rm * (2.0 * rm * rm + 3.0) * math.exp(-rm * rm)
        m2_axis = (4.0 * math.pi / 3.0) * ((math.sqrt(2.0) * sigma) ** 5) * I4
        scale = 2.0 / m2_axis
    Lg = scale * (np.diag(W.sum(axis=1)) - W)
    ii, jj = np.where(np.triu(W, k=1) > 0.0)
    E_g = len(ii)
    w_sqrt = np.sqrt(scale * W[ii, jj])
    rows = np.concatenate([ii, jj])
    cols = np.concatenate([np.arange(E_g), np.arange(E_g)])
    vals = np.concatenate([w_sqrt, -w_sqrt])
    B_inc = csr_matrix((vals, (rows, cols)), shape=(N, E_g))
    return Lg, B_inc


def eval_3d_scalar_modes(pts, Lg, L, mass_val, t_eval=10.0):
    N = len(pts)
    evals, evecs = np.linalg.eigh(Lg)
    evals = np.maximum(evals, 0.0)
    mask_nz = evals > 1e-12
    ev_nz = evals[mask_nz]
    V_nz = evecs[:, mask_nz]
    E_pos = np.sqrt(mass_val * mass_val + ev_nz)

    k_specs = [
        ("k1_100", (1, 0, 0)),
        ("k2_200", (2, 0, 0)),
        ("k3a_300", (3, 0, 0)),
        ("k3b_221", (2, 2, 1)),
    ]
    out = {}
    for label, nvec in k_specs:
        kvec = (2.0 * math.pi / L) * np.array(nvec, dtype=np.float64)
        kmag = float(np.linalg.norm(kvec))
        psi_k = np.exp(1j * (pts @ kvec)) / math.sqrt(N)
        coeffs = V_nz.T.conj() @ psi_k
        coeffs /= np.linalg.norm(coeffs)
        w2 = np.abs(coeffs) ** 2
        E_eff = float(np.sum(w2 * E_pos))
        E_cont = math.sqrt(mass_val * mass_val + kmag * kmag)
        C_t = complex(np.sum(w2 * np.exp(-1j * E_pos * t_eval)))
        abs_C = abs(C_t)
        out[label] = {
            "kmag": kmag,
            "E_eff": E_eff,
            "E_cont": E_cont,
            "E_ratio": E_eff / E_cont,
            "abs_C_t10": float(abs_C),
            "dephasing_1_minus_C": float(1.0 - abs_C),
        }
    return out, float(np.min(E_pos))


def run_section_b_3d_scalar_bipartite(checks, P_cub, hu_clouds, poi_clouds):
    print("\n=== Section B: True 3+1D Scalar & Massive Bipartite Unitary Network (L=8, N=512) ===")
    L = 8.0

    Lg_h0, B_h0 = build_3d_scalar_laplacian(hu_clouds[0], L)
    bbt_err = float(np.max(np.abs((B_h0 @ B_h0.T).toarray() - Lg_h0)))

    N = 512
    m_test = 1.0
    E_g = B_h0.shape[1]
    H_m = bmat([[m_test * diags(np.ones(N)), B_h0], [B_h0.T, -m_test * diags(np.ones(E_g))]], format="csr")
    k1 = (2.0 * math.pi / L) * np.array([1.0, 0.0, 0.0])
    v_test = np.zeros(N + E_g, dtype=np.complex128)
    v_test[:N] = np.exp(1j * (hu_clouds[0] @ k1)) / math.sqrt(N)
    v_evolved = expm_multiply(-1j * H_m * 4.0, v_test)
    unitary_norm_err = abs(float(np.linalg.norm(v_evolved)) - 1.0)

    evals0, evecs0 = np.linalg.eigh(Lg_h0)
    nz0 = evals0 > 1e-12
    c0 = evecs0[:, nz0].T.conj() @ v_test[:N]
    c0 /= np.linalg.norm(c0)
    E_j = np.sqrt(m_test * m_test + evals0[nz0])
    a_j = np.sqrt((E_j + m_test) / (2.0 * E_j))
    b_j = 1.0 / np.sqrt(2.0 * E_j * (E_j + m_test))
    psi_pos_top = evecs0[:, nz0] @ (c0 * a_j)
    psi_pos_bot = B_h0.T @ (evecs0[:, nz0] @ (c0 * b_j))
    psi_pos_0 = np.concatenate([psi_pos_top, psi_pos_bot])
    psi_pos_t_expm = expm_multiply(-1j * H_m * 4.0, psi_pos_0)
    C_expm = complex(np.vdot(psi_pos_0, psi_pos_t_expm))
    C_eig = complex(np.sum((np.abs(c0) ** 2) * np.exp(-1j * E_j * 4.0)))
    pos_branch_match_err = abs(C_expm - C_eig)

    # Evaluate BOTH Nearest-Neighbor 3D Cubic AND identical-stencil Gaussian 3D Cubic!
    Lg_cub_nn, _ = build_3d_scalar_laplacian(P_cub, L, nearest_cubic=True)
    cub_nn_m0, _ = eval_3d_scalar_modes(P_cub, Lg_cub_nn, L, mass_val=0.0)
    cub_nn_m1, _ = eval_3d_scalar_modes(P_cub, Lg_cub_nn, L, mass_val=1.0)

    Lg_cub_g, _ = build_3d_scalar_laplacian(P_cub, L, nearest_cubic=False)
    cub_g_m0, _ = eval_3d_scalar_modes(P_cub, Lg_cub_g, L, mass_val=0.0)
    cub_g_m1, _ = eval_3d_scalar_modes(P_cub, Lg_cub_g, L, mass_val=1.0)

    def agg_ensemble(clouds, mass_val):
        rows = []
        min_Es = []
        for pts in clouds:
            Lg, _ = build_3d_scalar_laplacian(pts, L)
            r, minE = eval_3d_scalar_modes(pts, Lg, L, mass_val=mass_val)
            rows.append(r)
            min_Es.append(minE)
        splits = [
            (r["k3a_300"]["E_eff"] - r["k3b_221"]["E_eff"]) / (0.5 * (r["k3a_300"]["E_eff"] + r["k3b_221"]["E_eff"]))
            for r in rows
        ]
        return {
            "min_E_all_modes_const_vertex": float(mass_val),
            "min_E_retained_nonzero": float(min(min_Es)),
            "k1_mean_abs_C10": float(np.mean([r["k1_100"]["abs_C_t10"] for r in rows])),
            "k1_mean_dephasing": float(np.mean([r["k1_100"]["dephasing_1_minus_C"] for r in rows])),
            "k2_mean_abs_C10": float(np.mean([r["k2_200"]["abs_C_t10"] for r in rows])),
            "k3a_mean_abs_C10": float(np.mean([r["k3a_300"]["abs_C_t10"] for r in rows])),
            "k1_mean_E_ratio": float(np.mean([r["k1_100"]["E_ratio"] for r in rows])),
            "k2_mean_E_ratio": float(np.mean([r["k2_200"]["E_ratio"] for r in rows])),
            "k3a_mean_E_ratio": float(np.mean([r["k3a_300"]["E_ratio"] for r in rows])),
            "k3b_mean_E_ratio": float(np.mean([r["k3b_221"]["E_ratio"] for r in rows])),
            "dir_split_signed_mean": float(np.mean(splits)),
            "dir_split_rms": float(math.sqrt(float(np.mean(np.square(splits))))),
            "per_realization_splits": [float(s) for s in splits],
        }

    hu_m0 = agg_ensemble(hu_clouds, 0.0)
    poi_m0 = agg_ensemble(poi_clouds, 0.0)
    hu_m1 = agg_ensemble(hu_clouds, 1.0)
    poi_m1 = agg_ensemble(poi_clouds, 1.0)

    def rel_split(d):
        return abs(d["k3a_300"]["E_eff"] - d["k3b_221"]["E_eff"]) / (0.5 * (d["k3a_300"]["E_eff"] + d["k3b_221"]["E_eff"]))

    cub_nn_m0_split = rel_split(cub_nn_m0)
    cub_nn_m1_split = rel_split(cub_nn_m1)
    cub_g_m0_split = rel_split(cub_g_m0)
    cub_g_m1_split = rel_split(cub_g_m1)

    deph_ratio_m0 = poi_m0["k1_mean_dephasing"] / hu_m0["k1_mean_dephasing"]
    deph_ratio_m1 = poi_m1["k1_mean_dephasing"] / hu_m1["k1_mean_dephasing"]
    iso_gain_nn_m0 = cub_nn_m0_split / hu_m0["dir_split_rms"]
    iso_gain_g_m0 = cub_g_m0_split / hu_m0["dir_split_rms"]
    iso_gain_nn_m1 = cub_nn_m1_split / hu_m1["dir_split_rms"]
    iso_gain_g_m1 = cub_g_m1_split / hu_m1["dir_split_rms"]

    record_check(
        checks,
        "B1_3p1D_bipartite_unitary_dephasing_mass_gap_and_isotropy",
        (
            bbt_err < 1e-12
            and unitary_norm_err < 1e-13
            and pos_branch_match_err < 1e-12
            and hu_m1["min_E_retained_nonzero"] > 1.0
            and deph_ratio_m0 > 5000.0
            and deph_ratio_m1 > 5000.0
            and iso_gain_nn_m0 > 40.0
            and iso_gain_g_m0 > 2.0
            and hu_m0["k3a_mean_E_ratio"] < hu_m0["k1_mean_E_ratio"] - 0.15
        ),
        (
            f"B@B^T==Lg err={bbt_err:.2e}, U(4) norm err={unitary_norm_err:.2e}, complex pure-pos err={pos_branch_match_err:.2e}; "
            f"m=0 k1 dephasing HU={hu_m0['k1_mean_dephasing']:.2e} vs Poisson={poi_m0['k1_mean_dephasing']:.3f} ({deph_ratio_m0:.0f}x); "
            f"m=1 min_E_all=1.0, min_E_retained={hu_m1['min_E_retained_nonzero']:.4f}, dephasing gain={deph_ratio_m1:.0f}x; "
            f"3D (3,0,0) vs (2,2,1) RMS split (4 realizations): HU={100*hu_m0['dir_split_rms']:.3f}% vs "
            f"Gauss-Cubic={100*cub_g_m0_split:.3f}% ({iso_gain_g_m0:.1f}x) & NN-Cubic={100*cub_nn_m0_split:.2f}% ({iso_gain_nn_m0:.0f}x); "
            f"rest-frame UV downturn E/k: {hu_m0['k1_mean_E_ratio']:.3f}->{hu_m0['k3a_mean_E_ratio']:.3f}"
        ),
        metric={
            "deph_ratio_m0": deph_ratio_m0,
            "deph_ratio_m1": deph_ratio_m1,
            "iso_gain_g_m0": iso_gain_g_m0,
            "iso_gain_nn_m0": iso_gain_nn_m0,
            "hu_m0_rms_split": hu_m0["dir_split_rms"],
        },
    )

    return {
        "B_BT_eq_Lg_err": bbt_err,
        "unitary_norm_err": unitary_norm_err,
        "pure_positive_branch_expm_vs_eigh_complex_err": pos_branch_match_err,
        "cubic_nn_m0_dir_split": cub_nn_m0_split,
        "cubic_gauss_m0_dir_split": cub_g_m0_split,
        "cubic_nn_m1_dir_split": cub_nn_m1_split,
        "cubic_gauss_m1_dir_split": cub_g_m1_split,
        "hu_m0": hu_m0,
        "poisson_m0": poi_m0,
        "hu_m1": hu_m1,
        "poisson_m1": poi_m1,
        "dephasing_suppression_m0": deph_ratio_m0,
        "dephasing_suppression_m1": deph_ratio_m1,
        "isotropy_rms_gain_m0_vs_gauss_cubic": iso_gain_g_m0,
        "isotropy_rms_gain_m0_vs_nn_cubic": iso_gain_nn_m0,
        "isotropy_rms_gain_m1_vs_gauss_cubic": iso_gain_g_m1,
        "isotropy_rms_gain_m1_vs_nn_cubic": iso_gain_nn_m1,
    }


# ==============================================================================
# Section C: Long-Wavelength 3D 2-Point Vector Bond Longitudinal No-Go Theorem
# ==============================================================================
def run_section_c_3d_2point_nogo(checks, P_hu):
    print("\n=== Section C: Long-Wavelength 3D 2-Point Vector Bond Longitudinal No-Go Theorem ===")
    # Hypotheses: isotropically distributed 3D bonds, affine plane-wave displacements in the O(k^2)
    # long-wavelength limit, and nonzero PSD bond stiffness M(rhat) = a P_perp(rhat) + b P_par(rhat) (a,b >= 0).
    n_sph = 20000
    idx = np.arange(n_sph, dtype=np.float64) + 0.5
    z = 1.0 - 2.0 * idx / n_sph
    r_xy = np.sqrt(1.0 - z * z)
    phi = math.pi * (3.0 - math.sqrt(5.0)) * idx
    rhat = np.column_stack([r_xy * np.cos(phi), r_xy * np.sin(phi), z])
    khat = np.array([1.0, 0.0, 0.0])
    eps = np.array([0.0, 1.0, 0.0])
    kr2 = (rhat @ khat) ** 2
    er2 = (rhat @ eps) ** 2

    ab_cases = [(1.0, 0.0), (1.0, 1.0), (0.0, 1.0), (2.0, 0.5)]
    sph_rows = []
    for a, b in ab_cases:
        dL = float(np.mean(kr2 * (a * (1.0 - kr2) + b * kr2)))
        dT = float(np.mean(kr2 * (a * (1.0 - er2) + b * er2)))
        ratio_num = dL / dT
        ratio_ex = (2.0 * a + 3.0 * b) / (4.0 * a + b)
        sph_rows.append(
            {
                "a": a,
                "b": b,
                "wL2_over_wT2_num": ratio_num,
                "wL2_over_wT2_exact": ratio_ex,
                "abs_err": abs(ratio_num - ratio_ex),
            }
        )

    # Discrete long-wavelength trial-state Rayleigh-quotient ratio on 3D Stealthy HU at k_1 (a=1, b=0)
    # (note: trial-state Rayleigh quotient ratio at finite k_1, not full eigenfrequencies; large kr ratios approach 1)
    L = 8.0
    sigma = 0.75
    r_max = 3.2
    diff = P_hu[:, None, :] - P_hu[None, :, :]
    diff -= L * np.round(diff / L)
    d2 = np.sum(diff * diff, axis=2)
    np.fill_diagonal(d2, 999.0)
    mask = d2 <= r_max * r_max
    ii, jj = np.where(mask)
    rvec = diff[ii, jj]
    rlen = np.sqrt(d2[ii, jj])
    rhat_g = rvec / rlen[:, None]
    w_g = np.exp(-0.5 * d2[ii, jj] / (sigma * sigma))

    k1 = (2.0 * math.pi / L) * np.array([1.0, 0.0, 0.0])
    one_m_cos = 1.0 - np.cos(rvec @ k1)
    qL = float(np.sum(w_g * one_m_cos * (1.0 - rhat_g[:, 0] ** 2)))
    qT = float(np.sum(w_g * one_m_cos * (1.0 - rhat_g[:, 1] ** 2)))
    graph_rayleigh_ratio = qL / qT
    max_sph_err = max(r["abs_err"] for r in sph_rows)

    record_check(
        checks,
        "C1_3D_long_wavelength_2point_vector_bond_nogo_verified",
        (max_sph_err < 1e-7 and abs(graph_rayleigh_ratio - 0.5) < 0.03),
        (
            f"O(k^2) isotropic affine-displacement PSD bond bound w_L^2/w_T^2=(2a+3b)/(4a+b)>=1/2 (max S^2 err={max_sph_err:.2e}); "
            f"3D Stealthy HU trial-state Rayleigh ratio at k1 (pure transverse springs a=1,b=0): "
            f"R_L/R_T={graph_rayleigh_ratio:.5f} (continuum O(k^2) limit 0.50000; motivates multi-body curl couplings d1 d0=0)"
        ),
        metric={"max_sph_err": max_sph_err, "graph_rayleigh_ratio": graph_rayleigh_ratio},
    )

    return {
        "hypotheses": "O(k^2) long-wavelength limit, isotropic 3D bond distribution, affine plane-wave displacements, nonzero PSD M(rhat)=a P_perp + b P_par",
        "spherical_quadrature_cases": sph_rows,
        "discrete_3D_hu_k1_trial_rayleigh_ratio_pure_trans": graph_rayleigh_ratio,
    }


# ==============================================================================
# Section D: Grid-Free 3+1D Simplicial Maxwell Cochain Model on 3D Delaunay
# ==============================================================================
def build_3d_periodic_delaunay_dec(pts, L):
    """
    Construct 3D periodic Delaunay simplicial complex on T^3 with exact cochain boundaries
    d_0 (E x N), d_1 (F x E), closed-manifold verification (2 tets per face, Euler chi == 0),
    and strictly positive diagonal barycentric metric weights W_1 = V_e / l_e^2, W_2 = V_f / A_f^2.
    """
    N = len(pts)
    shifts = np.array([[i, j, k] for i in (-1, 0, 1) for j in (-1, 0, 1) for k in (-1, 0, 1)], dtype=np.float64) * L
    tiled = (pts[None, :, :] + shifts[:, None, :]).reshape(-1, 3)
    tri = Delaunay(tiled)
    simps = tri.simplices
    verts = tiled[simps]
    cent = verts.mean(axis=1)
    in_box = np.all((cent >= 0.0) & (cent < L), axis=1)
    simps = simps[in_box]
    verts = verts[in_box]

    v0 = verts[:, 0]
    v1 = verts[:, 1] - v0
    v2 = verts[:, 2] - v0
    v3 = verts[:, 3] - v0
    signed_det = np.einsum("ij,ij->i", v1, np.cross(v2, v3))
    tet_orient = np.where(signed_det >= 0.0, 1, -1)
    vols = np.abs(signed_det) / 6.0
    vol_err = abs(float(np.sum(vols)) - (L**3))

    base = simps % N
    cell = np.rint(shifts[simps // N] / L).astype(int)

    edge_map = {}
    edge_list = []
    edge_V = []
    face_map = {}
    face_edges = []
    face_area = []
    face_V = []
    face_tet_inc = []
    face_signed_inc = []

    def get_edge(u, cu, v, cv):
        d = (int(cv[0] - cu[0]), int(cv[1] - cu[1]), int(cv[2] - cu[2]))
        if (u < v) or (u == v and d > (0, 0, 0)):
            key = (int(u), int(v), d)
            sgn = 1
        else:
            key = (int(v), int(u), (-d[0], -d[1], -d[2]))
            sgn = -1
        eid = edge_map.get(key)
        if eid is None:
            eid = len(edge_list)
            edge_map[key] = eid
            vec = (pts[key[1]] + np.array(key[2], dtype=np.float64) * L) - pts[key[0]]
            edge_list.append((key[0], key[1], vec))
            edge_V.append(0.0)
        return eid, sgn

    def get_face(a, ca, b, cb, c, cc):
        tv = [
            (int(a), (int(ca[0]), int(ca[1]), int(ca[2]))),
            (int(b), (int(cb[0]), int(cb[1]), int(cb[2]))),
            (int(c), (int(cc[0]), int(cc[1]), int(cc[2]))),
        ]
        idx = sorted(range(3), key=lambda i: (tv[i][0], tv[i][1]))
        # Permutation parity of (a, b, c) -> canonical vertex order idx: +1 even, -1 odd
        inv = int(idx[0] > idx[1]) + int(idx[0] > idx[2]) + int(idx[1] > idx[2])
        perm_sgn = 1 if (inv % 2 == 0) else -1
        ac = tv[idx[0]][1]
        canon = tuple(
            (tv[i][0], (tv[i][1][0] - ac[0], tv[i][1][1] - ac[1], tv[i][1][2] - ac[2]))
            for i in idx
        )
        fid = face_map.get(canon)
        if fid is None:
            fid = len(face_edges)
            face_map[canon] = fid
            (u0, c0), (u1, c1), (u2, c2) = canon
            e01, s01 = get_edge(u0, c0, u1, c1)
            e12, s12 = get_edge(u1, c1, u2, c2)
            e20, s20 = get_edge(u2, c2, u0, c0)
            face_edges.append((e01, s01, e12, s12, e20, s20))
            p0 = pts[u0] + np.array(c0, dtype=np.float64) * L
            p1 = pts[u1] + np.array(c1, dtype=np.float64) * L
            p2 = pts[u2] + np.array(c2, dtype=np.float64) * L
            face_area.append(0.5 * float(np.linalg.norm(np.cross(p1 - p0, p2 - p0))))
            face_V.append(0.0)
            face_tet_inc.append(0)
            face_signed_inc.append(0)
        return fid, perm_sgn

    # Standard oriented simplicial boundary of tet (0,1,2,3):
    #   d(0,1,2,3) = +(1,2,3) - (0,2,3) + (0,1,3) - (0,1,2)
    tet_face_specs = ((1, 2, 3, +1), (0, 2, 3, -1), (0, 1, 3, +1), (0, 1, 2, -1))
    for ti in range(len(simps)):
        vol = float(vols[ti])
        ori = int(tet_orient[ti])
        b = base[ti]
        c = cell[ti]
        for i, j in ((0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)):
            eid, _ = get_edge(b[i], c[i], b[j], c[j])
            edge_V[eid] += vol / 6.0
        for i, j, k, bnd_sgn in tet_face_specs:
            fid, perm_sgn = get_face(b[i], c[i], b[j], c[j], b[k], c[k])
            face_V[fid] += vol / 4.0
            face_tet_inc[fid] += 1
            face_signed_inc[fid] += ori * bnd_sgn * perm_sgn

    E = len(edge_list)
    F = len(face_edges)
    T_tets = int(len(simps))
    euler_chi = N - E + F - T_tets
    all_faces_have_2_opposite_tets = all(cnt == 2 and s_inc == 0 for cnt, s_inc in zip(face_tet_inc, face_signed_inc))

    r0, c0_i, d0_v = [], [], []
    evec = np.empty((E, 3), dtype=np.float64)
    emid = np.empty((E, 3), dtype=np.float64)
    elen = np.empty(E, dtype=np.float64)
    for eid, (u, v, vec) in enumerate(edge_list):
        r0.extend([eid, eid])
        c0_i.extend([u, v])
        d0_v.extend([-1.0, 1.0])
        evec[eid] = vec
        elen[eid] = float(np.linalg.norm(vec))
        emid[eid] = (pts[u] + 0.5 * vec) % L
    d0 = csr_matrix((d0_v, (r0, c0_i)), shape=(E, N))

    r1, c1_i, d1_v = [], [], []
    for fid, (e0, s0, e1, s1, e2, s2) in enumerate(face_edges):
        r1.extend([fid, fid, fid])
        c1_i.extend([e0, e1, e2])
        d1_v.extend([float(s0), float(s1), float(s2)])
    d1 = csr_matrix((d1_v, (r1, c1_i)), shape=(F, E))

    d1d0_err = float(abs(d1 @ d0).max())
    W1 = np.array(edge_V, dtype=np.float64) / (elen**2)
    W2 = np.array(face_V, dtype=np.float64) / (np.array(face_area, dtype=np.float64) ** 2)
    return {
        "N": N,
        "E": E,
        "F": F,
        "n_tets": T_tets,
        "euler_chi": int(euler_chi),
        "all_faces_have_2_opposite_tets": bool(all_faces_have_2_opposite_tets),
        "vol_err": vol_err,
        "d1d0_err": d1d0_err,
        "d0": d0,
        "d1": d1,
        "W1": W1,
        "W2": W2,
        "evec": evec,
        "emid": emid,
    }


def build_harmonic_basis_3d(dec, G, L0_pin):
    """Build exact orthonormal basis for the b_1(T^3) = 3 harmonic cohomology 1-forms."""
    N = dec["N"]
    sW1 = np.sqrt(dec["W1"])
    cols = []
    for a in range(3):
        raw = sW1 * dec["evec"][:, a]
        phi = np.zeros(N, dtype=np.float64)
        phi[1:] = spsolve(L0_pin, (G.T @ raw)[1:])
        h = raw - G @ phi
        for prev in cols:
            h = h - float(np.dot(prev, h)) * prev
        h /= float(np.linalg.norm(h))
        cols.append(h)
    return np.column_stack(cols)


def project_transverse_plane_wave(dec, G, L0_pin, H_harm, kvec, eps):
    N = dec["N"]
    sW1 = np.sqrt(dec["W1"])
    kd = dec["evec"] @ kvec
    E_e = (dec["evec"] @ eps) * np.exp(1j * (dec["emid"] @ kvec)) * np.sinc(kd / (2.0 * math.pi))
    psi_raw = sW1 * E_e
    phi = np.zeros(N, dtype=np.complex128)
    phi[1:] = spsolve(L0_pin, (G.T @ psi_raw)[1:])
    psi_E = psi_raw - G @ phi
    psi_E = psi_E - H_harm @ (H_harm.T @ psi_E)
    psi_E /= np.linalg.norm(psi_E)
    return psi_E


def lanczos_positive_magnetic_partner(B, psi_E, m_steps=80):
    """
    Compute exact pure positive-frequency magnetic partner psi_B = +B (B^T B)^{-1/2} psi_E
    via two-pass full-reorthogonalized Lanczos on K = B^T B.
    """
    E = len(psi_E)
    m = min(m_steps, E)
    Q = np.zeros((E, m), dtype=np.complex128)
    alpha = np.zeros(m, dtype=np.float64)
    beta = np.zeros(m - 1, dtype=np.float64)
    q = psi_E.copy()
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
    T_mat = np.diag(alpha[:used]) + np.diag(beta[: used - 1], 1) + np.diag(beta[: used - 1], -1)
    t_ev, t_vec = np.linalg.eigh(T_mat)
    t_ev_safe = np.maximum(t_ev, 1e-15)
    inv_sqrt_v = Q @ (t_vec @ ((t_ev_safe**-0.5) * t_vec[0, :].conj()))
    psi_B = B @ inv_sqrt_v
    return psi_B


def eval_3d_maxwell_waves(pts, L, dec):
    N = dec["N"]
    d0, d1, W1, W2 = dec["d0"], dec["d1"], dec["W1"], dec["W2"]
    sW1 = np.sqrt(W1)
    G = diags(sW1) @ d0
    B = diags(np.sqrt(W2)) @ d1 @ diags(1.0 / sW1)
    L0_pin = (G.T @ G).tocsc()[1:, 1:]
    H_harm = build_harmonic_basis_3d(dec, G, L0_pin)
    max_harm_B = float(np.max(np.linalg.norm(B @ H_harm, axis=0)))
    H = bmat([[None, B.T], [B, None]], format="csr")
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
    max_lan_120_180_diff = 0.0
    max_pol_overlap = 0.0
    max_pol_cross_t8 = 0.0
    min_phase_overlap = 1.0
    max_phase_fit_resid = 0.0
    max_cph_dt_refine_diff = 0.0
    all_pos_energy_sign = True

    t_coarse = np.linspace(0.0, 2.0, 9)   # dt = 0.25
    t_fine = np.linspace(0.0, 2.0, 17)    # dt = 0.125 (step-refinement unwrapping verification!)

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

        psi_Es = [project_transverse_plane_wave(dec, G, L0_pin, H_harm, kvec, ep) for ep in (eps1, eps2)]
        pol_ov = abs(complex(np.vdot(psi_Es[0], psi_Es[1])))
        max_pol_overlap = max(max_pol_overlap, pol_ov)

        psi0s = []
        psi_t8s = []
        pol_rows = []
        for p_idx, psi_E in enumerate(psi_Es):
            div0 = float(np.linalg.norm(G.T @ psi_E))
            max_div0 = max(max_div0, div0)

            B_psi = B @ psi_E
            w_rms = float(np.linalg.norm(B_psi))

            # Verify Lanczos convergence directly via m=120 vs m=180 vector norm on k1 and k3a!
            psi_B180 = lanczos_positive_magnetic_partner(B, psi_E, m_steps=180)
            if label in ("k1_100", "k3a_300") and p_idx == 0:
                psi_B120 = lanczos_positive_magnetic_partner(B, psi_E, m_steps=120)
                max_lan_120_180_diff = max(max_lan_120_180_diff, float(np.linalg.norm(psi_B180 - psi_B120)))

            # Verify positive-branch Hamiltonian expectation Re<psi0 | H | psi0> == Re<B psi_E | psi_B> > 0!
            w_mean = float(np.vdot(B_psi, psi_B180).real)
            if w_mean <= 0.0:
                all_pos_energy_sign = False

            psi0 = np.concatenate([psi_E, psi_B180]) / math.sqrt(2.0)
            psi0s.append(psi0)

            psi_t8 = expm_multiply(-1j * H * 8.0, psi0)
            psi_t8s.append(psi_t8)
            norm_err = abs(float(np.linalg.norm(psi_t8)) - 1.0)
            div_t8 = float(np.linalg.norm(G.T @ psi_t8[:E]))
            max_norm_err = max(max_norm_err, norm_err)
            max_div_t8 = max(max_div_t8, div_t8)
            coh8 = abs(complex(np.vdot(psi0, psi_t8)))

            # Unwrapped packet overlap phase speed over t in [0, 2.0] with dt=0.25 (and dt=0.125 check on pol 0)
            psi_seq = expm_multiply(-1j * H, psi0, start=0.0, stop=2.0, num=len(t_coarse), endpoint=True)
            overlaps = np.array([complex(np.vdot(psi0, psi_seq[j])) for j in range(len(t_coarse))])
            min_ov = float(np.min(np.abs(overlaps)))
            min_phase_overlap = min(min_phase_overlap, min_ov)
            phases = np.unwrap(np.angle(overlaps))
            slope, intercept = np.polyfit(t_coarse, phases, 1)
            fit_resid = float(np.sqrt(np.mean((phases - (slope * t_coarse + intercept)) ** 2)))
            max_phase_fit_resid = max(max_phase_fit_resid, fit_resid)
            c_ph = -float(slope) / kmag

            if p_idx == 0 and label in ("k1_100", "k3a_300"):
                psi_seq_f = expm_multiply(-1j * H, psi0, start=0.0, stop=2.0, num=len(t_fine), endpoint=True)
                ov_f = np.array([complex(np.vdot(psi0, psi_seq_f[j])) for j in range(len(t_fine))])
                ph_f = np.unwrap(np.angle(ov_f))
                c_ph_f = -float(np.polyfit(t_fine, ph_f, 1)[0]) / kmag
                max_cph_dt_refine_diff = max(max_cph_dt_refine_diff, abs(c_ph_f - c_ph))

            pol_rows.append(
                {
                    "w_mean_pos": w_mean,
                    "w_mean_over_k": w_mean / kmag,
                    "w_rms": w_rms,
                    "w_rms_over_k": w_rms / kmag,
                    "c_phase": c_ph,
                    "min_overlap_0_2": min_ov,
                    "phase_fit_rms_resid": fit_resid,
                    "abs_C_t8": float(coh8),
                }
            )

        cross_mix_t8 = abs(complex(np.vdot(psi0s[1], psi_t8s[0])))
        max_pol_cross_t8 = max(max_pol_cross_t8, cross_mix_t8)

        out[label] = {
            "kmag": kmag,
            "w_L": w_L,
            "pol_init_overlap": pol_ov,
            "pol_cross_mix_t8": cross_mix_t8,
            "pol1": pol_rows[0],
            "pol2": pol_rows[1],
            "mean_w_mean_over_k": 0.5 * (pol_rows[0]["w_mean_over_k"] + pol_rows[1]["w_mean_over_k"]),
            "mean_w_rms_over_k": 0.5 * (pol_rows[0]["w_rms_over_k"] + pol_rows[1]["w_rms_over_k"]),
            "pol_split_rel": abs(pol_rows[0]["w_mean_pos"] - pol_rows[1]["w_mean_pos"])
            / (0.5 * (pol_rows[0]["w_mean_pos"] + pol_rows[1]["w_mean_pos"])),
            "mean_c_phase": 0.5 * (pol_rows[0]["c_phase"] + pol_rows[1]["c_phase"]),
            "mean_abs_C_t8": 0.5 * (pol_rows[0]["abs_C_t8"] + pol_rows[1]["abs_C_t8"]),
        }
    return out, {
        "max_w_L": max_wL,
        "max_harm_B": max_harm_B,
        "max_div0": max_div0,
        "max_div_t8": max_div_t8,
        "max_unitary_norm_err": max_norm_err,
        "max_lan_120_180_vec_diff": max_lan_120_180_diff,
        "all_pos_energy_sign": all_pos_energy_sign,
        "max_pol_init_overlap": max_pol_overlap,
        "max_pol_cross_mix_t8": max_pol_cross_t8,
        "min_phase_overlap_0_2": min_phase_overlap,
        "max_phase_fit_resid": max_phase_fit_resid,
        "max_cph_dt_refine_diff": max_cph_dt_refine_diff,
    }


def run_section_d_3d_delaunay_maxwell(checks, hu_clouds, poi_clouds, rng):
    print("\n=== Section D: Grid-Free 3+1D Simplicial Maxwell Cochain Model on 3D Periodic Delaunay ===")

    # D1: Exact Closed-Manifold Topology, PSD Spectral Gap, 12-Mode Lowest Transverse Multiplet Count,
    #     and Sign-Sensitive Direct Lanczos Vector Verification on L = 6, N = 216
    P_hu6, _ = generate_3d_stealthy_hu(6.0, n2_cut=9, seed=6100, r_cut=0.60)
    P_poi6 = rng.uniform(0.0, 6.0, size=(216, 3))
    dec_hu6 = build_3d_periodic_delaunay_dec(P_hu6, 6.0)
    dec_poi6 = build_3d_periodic_delaunay_dec(P_poi6, 6.0)

    def dense_spectrum_audit(dec):
        B = diags(np.sqrt(dec["W2"])) @ dec["d1"] @ diags(1.0 / np.sqrt(dec["W1"]))
        K_dense = (B.T @ B).toarray()
        evals, evecs = np.linalg.eigh(K_dense)
        min_ev = float(evals[0])
        n_zero = int(np.sum(np.abs(evals) < 1e-9))
        max_zero = float(np.max(np.abs(evals[:n_zero])))
        nz = evals[n_zero:]
        return {
            "min_eval": min_ev,
            "n_zero": n_zero,
            "max_zero_eval": max_zero,
            "first_nz": float(nz[0]),
            "twelfth_nz": float(nz[11]),
            "thirteenth_nz": float(nz[12]),
            "gap_13_over_12": float(nz[12] / nz[11]),
            "first12_spread": float((nz[11] - nz[0]) / np.mean(nz[:12])),
            "evals": evals,
            "evecs": evecs,
            "B": B,
        }

    sp_hu6 = dense_spectrum_audit(dec_hu6)
    sp_poi6 = dense_spectrum_audit(dec_poi6)
    exact_nullity = 216 + 2  # (N - 1) longitudinal gauge + b_1(T^3) = 3 harmonic torus modes = 218!

    # Explicitly COUNT the 12 lowest transverse modes on L = 6 HU:
    # Build all 12 projected continuum transverse plane waves (+-x, +-y, +-z x 2 pols) and prove they span
    # the exact 12-dimensional lowest nonzero eigenspace V_12 = evecs[:, 218:230]!
    sW1_6 = np.sqrt(dec_hu6["W1"])
    G6 = diags(sW1_6) @ dec_hu6["d0"]
    L0_6 = (G6.T @ G6).tocsc()[1:, 1:]
    H_harm6 = build_harmonic_basis_3d(dec_hu6, G6, L0_6)
    B_hu6 = sp_hu6["B"]
    harm6_B_err = float(np.max(np.linalg.norm(B_hu6 @ H_harm6, axis=0)))

    V12 = sp_hu6["evecs"][:, exact_nullity : exact_nullity + 12]
    pw12 = []
    pol_ov_12 = []
    for nvec in ((1, 0, 0), (-1, 0, 0), (0, 1, 0), (0, -1, 0), (0, 0, 1), (0, 0, -1)):
        kv = (2.0 * math.pi / 6.0) * np.array(nvec, dtype=np.float64)
        kh = kv / np.linalg.norm(kv)
        ref = np.array([0.0, 0.0, 1.0]) if abs(kh[2]) < 0.9 else np.array([1.0, 0.0, 0.0])
        e1 = np.cross(kh, ref)
        e1 /= np.linalg.norm(e1)
        e2 = np.cross(kh, e1)
        p1 = project_transverse_plane_wave(dec_hu6, G6, L0_6, H_harm6, kv, e1)
        p2 = project_transverse_plane_wave(dec_hu6, G6, L0_6, H_harm6, kv, e2)
        pol_ov_12.append(abs(complex(np.vdot(p1, p2))))
        pw12.extend([p1, p2])
    PW12 = np.column_stack(pw12)
    proj_in_V12 = [float(np.linalg.norm(V12.T.conj() @ p) ** 2) for p in pw12]
    min_proj_V12 = min(proj_in_V12)
    mean_proj_V12 = float(np.mean(proj_in_V12))
    sv_V12_PW12 = np.linalg.svd(V12.T.conj() @ PW12, compute_uv=False)
    min_sv_V12 = float(sv_V12_PW12[-1])
    max_pol_ov_L6 = max(pol_ov_12)

    # Sign-sensitive direct Lanczos verification vs dense eigh on L = 6 HU (first transverse state pw12[0])!
    pE0 = pw12[0]
    ev_nz6 = sp_hu6["evals"][exact_nullity:]
    V_nz6 = sp_hu6["evecs"][:, exact_nullity:]
    c_nz6 = V_nz6.T.conj() @ pE0
    zero_mode_leak_6 = abs(float(1.0 - np.linalg.norm(c_nz6) ** 2))
    psi_B_exact6 = B_hu6 @ (V_nz6 @ ((ev_nz6**-0.5) * c_nz6))
    psi_B_lan6 = lanczos_positive_magnetic_partner(B_hu6, pE0, m_steps=80)
    psiB_vec_err = float(np.linalg.norm(psi_B_lan6 - psi_B_exact6))

    # Compare COMPLEX overlap C(8) (sensitive to +w vs -w branch sign!) and positive energy expectation!
    w_nz6 = np.sqrt(ev_nz6)
    C8_exact_complex = complex(np.sum((np.abs(c_nz6) ** 2) * np.exp(-1j * w_nz6 * 8.0)))
    psi0_6 = np.concatenate([pE0, psi_B_lan6]) / math.sqrt(2.0)
    H6 = bmat([[None, B_hu6.T], [B_hu6, None]], format="csr")
    C8_lan_complex = complex(np.vdot(psi0_6, expm_multiply(-1j * H6 * 8.0, psi0_6)))
    complex_C8_err = abs(C8_lan_complex - C8_exact_complex)
    w_mean_exact6 = float(np.sum((np.abs(c_nz6) ** 2) * w_nz6))
    w_mean_lan6 = float(np.vdot(B_hu6 @ pE0, psi_B_lan6).real)
    w_mean_sign_err = abs(w_mean_lan6 - w_mean_exact6)

    record_check(
        checks,
        "D1_3D_delaunay_topology_12mode_multiplet_and_lanczos_sign_cert",
        (
            dec_hu6["vol_err"] < 1e-11
            and dec_poi6["vol_err"] < 1e-11
            and dec_hu6["d1d0_err"] == 0.0
            and dec_poi6["d1d0_err"] == 0.0
            and dec_hu6["euler_chi"] == 0
            and dec_poi6["euler_chi"] == 0
            and dec_hu6["all_faces_have_2_opposite_tets"]
            and dec_poi6["all_faces_have_2_opposite_tets"]
            and sp_hu6["min_eval"] > -1e-11
            and sp_poi6["min_eval"] > -1e-11
            and sp_hu6["n_zero"] == exact_nullity
            and sp_poi6["n_zero"] == exact_nullity
            and sp_hu6["max_zero_eval"] < 1e-11
            and sp_poi6["max_zero_eval"] < 1e-11
            and sp_hu6["first_nz"] > 0.7
            and sp_poi6["first_nz"] > 0.7
            and sp_hu6["gap_13_over_12"] > 1.4
            and min_proj_V12 > 0.95
            and min_sv_V12 > 0.90
            and max_pol_ov_L6 < 0.05
            and harm6_B_err < 1e-14
            and zero_mode_leak_6 < 1e-13
            and psiB_vec_err < 1e-8
            and complex_C8_err < 1e-11
            and w_mean_sign_err < 1e-10
            and sp_hu6["first12_spread"] < sp_poi6["first12_spread"]
        ),
        (
            f"L=6 (N=216) orientable closed T^3: chi=0, 2 opp-oriented tets/face, d1@d0=0.0, PSD min_ev={sp_hu6['min_eval']:.1e}, "
            f"EXACT nullity={sp_hu6['n_zero']},{sp_poi6['n_zero']}==N+2=218 (max_zero HU={sp_hu6['max_zero_eval']:.1e} "
            f"Poi={sp_poi6['max_zero_eval']:.1e}, first_nz HU={sp_hu6['first_nz']:.4f} Poi={sp_poi6['first_nz']:.4f}); "
            f"12-mode lowest photon multiplet gap ev[13]/ev[12]={sp_hu6['gap_13_over_12']:.3f}, "
            f"12 PW states proj in V12 min={min_proj_V12:.4f}, min_sv(V12^H PW12)={min_sv_V12:.4f}, max|<p1|p2>|={max_pol_ov_L6:.4f}; "
            f"Lanczos vs eigh: ||dpsi_B||={psiB_vec_err:.2e}, complex |dC(8)|={complex_C8_err:.2e}, <H>={w_mean_lan6:+.6f}; "
            f"12-mode spread HU={100*sp_hu6['first12_spread']:.2f}% vs Poisson={100*sp_poi6['first12_spread']:.2f}%"
        ),
        metric={
            "gap_13_over_12": sp_hu6["gap_13_over_12"],
            "min_proj_V12": min_proj_V12,
            "min_sv_V12": min_sv_V12,
            "psiB_vec_err": psiB_vec_err,
            "complex_C8_err": complex_C8_err,
        },
    )

    # D2: Large-box 3+1D Maxwell Waves (L = 8, N = 512, 4 realizations each of HU & Poisson vs. 3D Cubic Yee)
    L = 8.0
    yee_modes = {}
    for label, nvec in (("k1_100", (1, 0, 0)), ("k2_200", (2, 0, 0)), ("k3a_300", (3, 0, 0)), ("k3b_221", (2, 2, 1))):
        kv = (2.0 * math.pi / L) * np.array(nvec, dtype=np.float64)
        km = float(np.linalg.norm(kv))
        w_yee = 2.0 * math.sqrt(float(np.sum(np.sin(0.5 * kv) ** 2)))
        yee_modes[label] = {"kmag": km, "w_yee": w_yee, "w_over_k": w_yee / km}
    yee_dir_split = abs(yee_modes["k3a_300"]["w_yee"] - yee_modes["k3b_221"]["w_yee"]) / (
        0.5 * (yee_modes["k3a_300"]["w_yee"] + yee_modes["k3b_221"]["w_yee"])
    )

    def eval_maxwell_ensemble(clouds):
        rows = []
        diag_list = []
        for pts in clouds:
            dec = build_3d_periodic_delaunay_dec(pts, L)
            r, dg = eval_3d_maxwell_waves(pts, L, dec)
            dg["vol_err"] = dec["vol_err"]
            dg["d1d0_err"] = dec["d1d0_err"]
            dg["euler_chi"] = dec["euler_chi"]
            dg["all_faces_have_2_opposite_tets"] = dec["all_faces_have_2_opposite_tets"]
            dg["E"] = dec["E"]
            dg["F"] = dec["F"]
            rows.append(r)
            diag_list.append(dg)
        splits_w = [
            (r["k3a_300"]["mean_w_mean_over_k"] - r["k3b_221"]["mean_w_mean_over_k"])
            / (0.5 * (r["k3a_300"]["mean_w_mean_over_k"] + r["k3b_221"]["mean_w_mean_over_k"]))
            for r in rows
        ]
        splits_cph = [
            (r["k3a_300"]["mean_c_phase"] - r["k3b_221"]["mean_c_phase"])
            / (0.5 * (r["k3a_300"]["mean_c_phase"] + r["k3b_221"]["mean_c_phase"]))
            for r in rows
        ]
        return {
            "max_vol_err": float(max(d["vol_err"] for d in diag_list)),
            "max_d1d0_err": float(max(d["d1d0_err"] for d in diag_list)),
            "all_euler_chi_zero": all(d["euler_chi"] == 0 for d in diag_list),
            "all_faces_2_opposite_tets": all(d["all_faces_have_2_opposite_tets"] for d in diag_list),
            "max_w_L": float(max(d["max_w_L"] for d in diag_list)),
            "max_harm_B": float(max(d["max_harm_B"] for d in diag_list)),
            "max_div0": float(max(d["max_div0"] for d in diag_list)),
            "max_div_t8": float(max(d["max_div_t8"] for d in diag_list)),
            "max_unitary_norm_err": float(max(d["max_unitary_norm_err"] for d in diag_list)),
            "max_lan_120_180_vec_diff": float(max(d["max_lan_120_180_vec_diff"] for d in diag_list)),
            "all_pos_energy_sign": all(d["all_pos_energy_sign"] for d in diag_list),
            "max_pol_init_overlap": float(max(d["max_pol_init_overlap"] for d in diag_list)),
            "max_pol_cross_mix_t8": float(max(d["max_pol_cross_mix_t8"] for d in diag_list)),
            "min_phase_overlap_0_2": float(min(d["min_phase_overlap_0_2"] for d in diag_list)),
            "max_phase_fit_resid": float(max(d["max_phase_fit_resid"] for d in diag_list)),
            "max_cph_dt_refine_diff": float(max(d["max_cph_dt_refine_diff"] for d in diag_list)),
            "mean_E": float(np.mean([d["E"] for d in diag_list])),
            "mean_F": float(np.mean([d["F"] for d in diag_list])),
            "k1_mean_w_over_k": float(np.mean([r["k1_100"]["mean_w_mean_over_k"] for r in rows])),
            "k1_mean_c_phase": float(np.mean([r["k1_100"]["mean_c_phase"] for r in rows])),
            "k1_mean_pol_split": float(np.mean([r["k1_100"]["pol_split_rel"] for r in rows])),
            "k1_mean_abs_C_t8": float(np.mean([r["k1_100"]["mean_abs_C_t8"] for r in rows])),
            "k2_mean_abs_C_t8": float(np.mean([r["k2_200"]["mean_abs_C_t8"] for r in rows])),
            "k3a_mean_w_over_k": float(np.mean([r["k3a_300"]["mean_w_mean_over_k"] for r in rows])),
            "k3b_mean_w_over_k": float(np.mean([r["k3b_221"]["mean_w_mean_over_k"] for r in rows])),
            "k3a_mean_c_phase": float(np.mean([r["k3a_300"]["mean_c_phase"] for r in rows])),
            "k3b_mean_c_phase": float(np.mean([r["k3b_221"]["mean_c_phase"] for r in rows])),
            "k3a_mean_abs_C_t8": float(np.mean([r["k3a_300"]["mean_abs_C_t8"] for r in rows])),
            "k3b_mean_abs_C_t8": float(np.mean([r["k3b_221"]["mean_abs_C_t8"] for r in rows])),
            "dir_split_w_signed_mean": float(np.mean(splits_w)),
            "dir_split_w_rms": float(math.sqrt(float(np.mean(np.square(splits_w))))),
            "dir_split_cph_signed_mean": float(np.mean(splits_cph)),
            "dir_split_cph_rms": float(math.sqrt(float(np.mean(np.square(splits_cph))))),
            "per_realization_splits_w": [float(s) for s in splits_w],
            "per_realization_splits_cph": [float(s) for s in splits_cph],
        }

    hu_em = eval_maxwell_ensemble(hu_clouds)
    poi_em = eval_maxwell_ensemble(poi_clouds)

    hu_iso_gain_w = yee_dir_split / hu_em["dir_split_w_rms"]
    hu_iso_gain_cph = yee_dir_split / hu_em["dir_split_cph_rms"]
    poi_iso_gain_w = yee_dir_split / poi_em["dir_split_w_rms"]
    poi_iso_gain_cph = yee_dir_split / poi_em["dir_split_cph_rms"]
    k3_coh_gain = hu_em["k3a_mean_abs_C_t8"] / poi_em["k3a_mean_abs_C_t8"]

    record_check(
        checks,
        "D2_3p1D_delaunay_maxwell_gauss_law_lanczos_isotropy_and_coherence",
        (
            hu_em["max_vol_err"] < 1e-11
            and poi_em["max_vol_err"] < 1e-11
            and hu_em["max_d1d0_err"] == 0.0
            and poi_em["max_d1d0_err"] == 0.0
            and hu_em["all_euler_chi_zero"]
            and poi_em["all_euler_chi_zero"]
            and hu_em["all_faces_2_opposite_tets"]
            and poi_em["all_faces_2_opposite_tets"]
            and hu_em["max_w_L"] < 1e-13
            and poi_em["max_w_L"] < 1e-13
            and hu_em["max_harm_B"] < 1e-13
            and hu_em["max_div0"] < 1e-13
            and hu_em["max_div_t8"] < 1e-13
            and hu_em["max_unitary_norm_err"] < 1e-12
            and hu_em["max_lan_120_180_vec_diff"] < 1e-6
            and poi_em["max_lan_120_180_vec_diff"] < 1e-6
            and hu_em["all_pos_energy_sign"]
            and poi_em["all_pos_energy_sign"]
            and hu_em["max_pol_init_overlap"] < 0.05
            and hu_em["max_pol_cross_mix_t8"] < 0.08
            and hu_em["min_phase_overlap_0_2"] > 0.70
            and hu_em["max_phase_fit_resid"] < 0.05
            and hu_em["max_cph_dt_refine_diff"] < 1e-3
            and abs(hu_em["k1_mean_w_over_k"] - 1.0) < 0.05
            and hu_em["k1_mean_pol_split"] < 0.01
            and hu_iso_gain_w > 15.0
            and hu_iso_gain_cph > 10.0
            and poi_iso_gain_w > 10.0
            and poi_iso_gain_cph > 10.0
            and hu_em["k3a_mean_abs_C_t8"] > 1.4 * poi_em["k3a_mean_abs_C_t8"]
            and hu_em["k3a_mean_c_phase"] < hu_em["k1_mean_c_phase"] - 0.03
        ),
        (
            f"L=8 (N=512, 4+4 orientable T^3 meshes, chi=0, 2 opp-oriented tets/face): HU w_L={hu_em['max_w_L']:.1e}, "
            f"Gauss div(t=8)={hu_em['max_div_t8']:.1e}, U(8) err={hu_em['max_unitary_norm_err']:.1e}, "
            f"Lanczos 120v180 vec diff HU={hu_em['max_lan_120_180_vec_diff']:.1e} Poi={poi_em['max_lan_120_180_vec_diff']:.1e}; "
            f"pol ov={hu_em['max_pol_init_overlap']:.3f}, cross_t8={hu_em['max_pol_cross_mix_t8']:.3f}; "
            f"phase min_ov={hu_em['min_phase_overlap_0_2']:.3f}, dt_ref={hu_em['max_cph_dt_refine_diff']:.1e}; "
            f"(3,0,0) vs (2,2,1) RMS split: HU w={100*hu_em['dir_split_w_rms']:.2f}%/c_ph={100*hu_em['dir_split_cph_rms']:.2f}%, "
            f"Poi w={100*poi_em['dir_split_w_rms']:.2f}%/c_ph={100*poi_em['dir_split_cph_rms']:.2f}% (both crush Cubic Yee={100*yee_dir_split:.2f}%); "
            f"coherence k3 |C(8)| HU={hu_em['k3a_mean_abs_C_t8']:.3f} vs Poi={poi_em['k3a_mean_abs_C_t8']:.3f} ({k3_coh_gain:.2f}x)"
        ),
        metric={
            "yee_dir_split": yee_dir_split,
            "hu_dir_split_w_rms": hu_em["dir_split_w_rms"],
            "poi_dir_split_w_rms": poi_em["dir_split_w_rms"],
            "hu_iso_gain_w": hu_iso_gain_w,
            "poi_iso_gain_w": poi_iso_gain_w,
            "k3_coh_gain": k3_coh_gain,
        },
    )

    return {
        "D1_L6_topology_12mode_and_lanczos_audit": {
            "N": 216,
            "hu6_euler_chi": dec_hu6["euler_chi"],
            "poi6_euler_chi": dec_poi6["euler_chi"],
            "hu6_all_faces_2_opposite_tets": dec_hu6["all_faces_have_2_opposite_tets"],
            "poi6_all_faces_2_opposite_tets": dec_poi6["all_faces_have_2_opposite_tets"],
            "exact_expected_nullity_N_plus_2": exact_nullity,
            "hu6_min_eval": sp_hu6["min_eval"],
            "poi6_min_eval": sp_poi6["min_eval"],
            "hu6_nullity": sp_hu6["n_zero"],
            "poi6_nullity": sp_poi6["n_zero"],
            "hu6_max_zero_eval": sp_hu6["max_zero_eval"],
            "poi6_max_zero_eval": sp_poi6["max_zero_eval"],
            "hu6_first_nz_eval": sp_hu6["first_nz"],
            "poi6_first_nz_eval": sp_poi6["first_nz"],
            "hu6_12th_nz_eval": sp_hu6["twelfth_nz"],
            "hu6_13th_nz_eval": sp_hu6["thirteenth_nz"],
            "hu6_gap_13_over_12": sp_hu6["gap_13_over_12"],
            "hu6_first12_eval_spread": sp_hu6["first12_spread"],
            "poi6_first12_eval_spread": sp_poi6["first12_spread"],
            "hu6_12pw_min_proj_in_V12": min_proj_V12,
            "hu6_12pw_mean_proj_in_V12": mean_proj_V12,
            "hu6_12pw_min_sv_in_V12": min_sv_V12,
            "hu6_12pw_max_pol_overlap": max_pol_ov_L6,
            "hu6_harm_B_err": harm6_B_err,
            "hu6_zero_mode_leak": zero_mode_leak_6,
            "hu6_lanczos_vs_eigh_psiB_vec_err": psiB_vec_err,
            "hu6_lanczos_vs_eigh_complex_C8_err": complex_C8_err,
            "hu6_w_mean_exact": w_mean_exact6,
            "hu6_w_mean_lanczos": w_mean_lan6,
        },
        "D2_L8_maxwell_comparison": {
            "metric_weight_note": "Strictly positive diagonal barycentric weights W_1=V_e/l_e^2, W_2=V_f/A_f^2 (lumped approximation, not exact circumcentric Euclidean Hodge star)",
            "cubic_yee_modes": yee_modes,
            "cubic_yee_dir_split": yee_dir_split,
            "hu_delaunay_maxwell": hu_em,
            "poisson_delaunay_maxwell": poi_em,
            "hu_isotropy_rms_gain_w_vs_yee": hu_iso_gain_w,
            "hu_isotropy_rms_gain_cph_vs_yee": hu_iso_gain_cph,
            "poi_isotropy_rms_gain_w_vs_yee": poi_iso_gain_w,
            "poi_isotropy_rms_gain_cph_vs_yee": poi_iso_gain_cph,
            "k3_coherence_gain_hu_vs_poisson": k3_coh_gain,
        },
    }


def main():
    t0 = time.time()
    print("Probe Step 6 (Track 1 / Path 2 in True 3+1D): 3D Stealthy Hyperuniform Unitary & Grid-Free Delaunay Maxwell")
    rng = np.random.default_rng(202612086)
    checks = []

    P_cub, hu_clouds, poi_clouds, sec_a = run_section_a_3d_stealthy_hu(checks, rng)
    sec_b = run_section_b_3d_scalar_bipartite(checks, P_cub, hu_clouds, poi_clouds)
    sec_c = run_section_c_3d_2point_nogo(checks, hu_clouds[0])
    sec_d = run_section_d_3d_delaunay_maxwell(checks, hu_clouds, poi_clouds, rng)

    n_pass = sum(1 for c in checks if c["passed"])
    n_total = len(checks)
    elapsed = time.time() - t0
    cmap = {c["name"]: bool(c["passed"]) for c in checks}

    def status_if(ok, pass_val, fail_val="undetermined"):
        return pass_val if ok else fail_val

    ok_a = cmap["A1_3D_stealthy_hyperuniform_zero_S_soft_exclusion_and_disorder"]
    ok_b = cmap["B1_3p1D_bipartite_unitary_dephasing_mass_gap_and_isotropy"]
    ok_c = cmap["C1_3D_long_wavelength_2point_vector_bond_nogo_verified"]
    ok_d1 = cmap["D1_3D_delaunay_topology_12mode_multiplet_and_lanczos_sign_cert"]
    ok_d2 = cmap["D2_3p1D_delaunay_maxwell_gauss_law_lanczos_isotropy_and_coherence"]

    verdicts = {
        "3p1D_stealthy_hyperuniform_bipartite_scalar_and_massive": {
            "exact_unitarity_and_massive_gap": status_if(ok_b, "pass"),
            "coherent_3D_wave_propagation_vs_poisson_sample": status_if(ok_a and ok_b, "pass"),
            "3D_directional_isotropy_vs_cubic_pair_sample": status_if(ok_a and ok_b, "pass"),
            "preferred_rest_frame_by_construction_and_uv_downturn": status_if(ok_b, "observed"),
            "lorentz_boost_invariance_test": "not_tested_static_mesh_rest_frame",
        },
        "3p1D_long_wavelength_2point_vector_bond_networks": {
            "zero_longitudinal_mode_O_k2_isotropic_PSD": status_if(ok_c, "fail"),
            "finding": status_if(
                ok_c,
                "w_L^2 / w_T^2 = (2a + 3b) / (4a + b) >= 1/2 in O(k^2) isotropic affine-displacement limit",
            ),
        },
        "3p1D_simplicial_delaunay_maxwell_cochain_model": {
            "imposed_cochain_curl_hamiltonian_not_emergent_from_scalar": "model_input",
            "exact_unitarity_and_dynamical_gauss_law": status_if(ok_d1 and ok_d2, "pass"),
            "L6_isolated_12mode_lowest_transverse_multiplet_count": status_if(ok_d1, "pass"),
            "L8_sample_isotropy_vs_cubic_yee_both_HU_and_poisson": status_if(ok_a and ok_d2, "pass"),
            "L8_sample_coherence_gain_HU_vs_poisson": status_if(ok_a and ok_d2, "pass"),
            "preferred_rest_frame_by_construction_and_uv_downturn": status_if(ok_d2, "observed"),
            "lorentz_boost_invariance_test": "not_tested_static_mesh_rest_frame",
        },
    }

    summary = {
        "probe": "probe6_3d_hyperuniform_unitary",
        "run_valid": (n_pass == n_total),
        "checks_passed": n_pass,
        "checks_total": n_total,
        "elapsed_seconds": round(elapsed, 3),
        "verdicts": verdicts,
        "checks": checks,
        "section_A_3d_stealthy_hu": sec_a,
        "section_B_3d_scalar_bipartite": sec_b,
        "section_C_3d_2point_nogo": sec_c,
        "section_D_3d_delaunay_maxwell": sec_d,
    }

    os.makedirs(os.path.dirname(RESULTS_PATH), exist_ok=True)
    with open(RESULTS_PATH, "w", encoding="utf-8") as fh:
        json.dump(summary, fh, indent=2)

    print(f"\n=== SUMMARY: {n_pass}/{n_total} checks PASS | run_valid={summary['run_valid']} | {elapsed:.2f}s ===")
    print(f"Results written to: {RESULTS_PATH}")
    return 0 if summary["run_valid"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
