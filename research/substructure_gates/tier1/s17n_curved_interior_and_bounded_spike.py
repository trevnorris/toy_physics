#!/usr/bin/env python3
"""Tier-1 Sprint 17N: Neutral Sector — Independent Verification of MirrorCheck,
Tube, and Spike/SpikeInterval; Conserved-Source Decomposition, Pin Release, and
Widened 2-Column Free-Interior Curved Pure-Spatial Weyl Tube; Bounded Grain-Length
1D-Ray Cutoff-Collapse & Local Packing Potential No-Go vs 5D EH gamma_5=1/2; and
Direct Nonlinear Multi-State 2-Slab Mirror Gram K_4 = B^T B Benchmark.

Four independent first-principles physics gates (zero MC, zero AST assertions,
zero _scratch/ reads; imports the committed sibling S16N geometry/Bloch builders):
  Gate 1: Independent verification of all four neutral Sprint 17 companions:
          - 1A (MirrorCheck): Algebraic pre-Fourier interior elimination &
            bordered Ward-verified solve on axis1_IR (ks=[0.05,0,0,0], nt=2,
            A0=0.05, kap=0.50) across npt=256, 512, 1024: the reduced 2-layer
            pencil has 10 negative roots whose squares give floating-point
            4-layer min4 = +5.153e-13 > 0 and 5 luminal speeds 1.000705..1.001263;
            bordered Fourier D^* D matches +5.15e-13 while direct C[2] retains
            O(1e-9) cancellation noise.
          - 1B (Tube): Pinned 1-column periodic pure-spatial Weyl tube (122
            edges/period, eps=0, 0.004, 0.002, -0.002): negative normal
            stiffness -0.0875*eps^2 coexisting with positive reduced spatial
            poles s_max=0.2071 < 1 (E_cell=4.514 vs flat 0.0633, 6.904; full
            Hessian remains indefinite), direct-vs-reduced inverse <=3e-11,
            and 1/|eps| crossing-edge norm blowup at nonzero q.
          - 1C (Spike + SpikeInterval): Symbolic-rational + mpmath.iv (dps=32)
            enclosure of the 62-spoke single-vertex spike verified directly in
            interval arithmetic with outward-rounded endpoints inside
            [-45.675043, -45.675041] (ray threshold kappa_hat=4.5586, link
            volume slope 2*sqrt(3)=3.4641), plus finite-height convergence
            t=0.05..200 (sampled local maximum +0.00642 at t=0.30 before
            crossing below zero by t=0.40).
  Gate 2: Decisive Neutral Kill-Test #1 — Curved Pure-Spatial Weyl Tube
          Conserved-Source Audit, Pin Release, and Widened 2-Column Interior:
          - 2A: Decompose Tube's crossing-edge response into flat-constraint-
            orthogonal (W_cons, dim=50) vs flat-constraint-violating (W_viol,
            dim=2) spatial loads across eps=0.004, 0.002, 0.001 (bounded at
            q=0; 1/|eps| at q=0.83, pi sits inside W_cons), and directly
            measure the linear O(eps) lapse-to-W_cons constraint coupling norm.
          - 2B: Release all 8 artificial tangential center pins on the 1-column
            tube (eps=0.004, 0.002, 0.001), solving the unpinned stationary
            equation ||g|| < 2e-14: measures an apparent O(1) vertex slide
            across sampled curvatures (max|L_free - L_pin| = 0.00704..0.00698,
            with full 122-edge tangent/perp decomposition), verifies the
            unpinned 30+30 spatial pencil stays strictly positive definite across
            all three eps (s_max=0.2145), and contrasts sampled O(1/eps^2) flat-
            load leakage against clean O(1) response orthogonal to curved U_bd.
          - 2C: Widen the free spatial interior to an inversion-symmetric
            2-column periodic curved Weyl tube (4 completely free interior
            vertices/period, 240 periodic edges, eps=0, 0.004, 0.003): verifies
            flat Ward residual <1e-12, unpinned stationary solve ||g|| < 1e-12,
            full periodic 2-slab Schur reduction against the Bloch matrix across
            q in {0, 0.83, pi} and static direct inverse, positive 59+59 spatial
            pencil, and elevated s_max ~ 0.321 < 1 (E_cell ~ 3.60).
  Gate 3: Decisive Neutral Kill-Test #2 — Bounded Grain-Length 1D-Ray Cutoff
          Collapse, Local Packing Potential Tests vs 5D EH gamma_5=1/2, and
          Direct Nonlinear Multi-State 2-Slab Mirror Gram K_4 = B^T B:
          - 3A: Numerically cross-checked (graded boundary-layer composite
            Gauss-Legendre n=32 vs n=64, split explicitly at the tail thresholds)
            1D-ray real Euclidean Boltzmann expectations (fixed flat exterior,
            measures d_lam and dt) on bounded boxes along uniform conformal
            scaling (1+lam) s_spoke (step-0.01 finite-diff c2 = -12.266 at
            lam=0) and additive spike s_spoke+t^2, quantifying severe cutoff-
            wall collapse at beta_G in {1, 10, 100}.
          - 3B: Local mirror-factorizing packing tests: on the single vertex
            star, linear V_5 has nonzero flat gradient, quadratic (lam_V/2)
            sum(V_5-V_{5,0})^2 needs lam_V_crit ~ 7,534 and violates flat
            diffeo invariance (||J_V V|| = 0.1291), and quartic (c4/4)
            sum(ds^4) leaves flat space unstable (Mexican-hat double well); on
            the planar periodic Bloch lattice using exact S16N conventions
            (phi = B_sc @ q, volume 2|det B|, sinc edge factor, calibrated at
            c2=0 to <1e-12), quadratic (c2/2) sum(ds^2) at c2_crit=0.370625
            retaining lifted gauge modes destroys 5D EH / gamma_5=1/2 at BOTH
            q=0.01 and q=0.02 (gamma_5 -> 0.1667, 30% longitudinal leak, flat
            O(q^0) mass-gap response replacing 1/q^2).
          - 3C: Direct nonlinear multi-state 2-slab mirror Gram K_4(a, b) on the
            single-vertex 720-simplex StarFanMesh across M=6 bounded lower-slab
            deformations and Q=9 distinct inversion-invariant middle-slice
            states (fixed flat exterior): cross-slab additivity <1e-13,
            ||K_dir - B^T B||_F < 1e-11, min_eig(K_dir) > 0, plus finite-
            amplitude ambient Euclidean normal-displacement flatness control.
  Gate 4: Paired consistency, sensitivity, and MUST-FAIL controls (MirrorCheck
          bordered D^* D vs pre-Fourier min4 agreement, common-convention c2=0
          5D EH calibration, adaptive quadrature convergence, normal-shift
          flatness control, Spike kappa_hat=5.0 ray sign flip vs 0.50, Pure
          Sine cross-slab & negative mirror Gram MUST-FAIL, and Mismatched
          non-mirror shift MUST-FAIL).
"""

from __future__ import annotations

import json
import math
import os
import sys
import time
from collections import Counter
from functools import lru_cache
from itertools import combinations
from pathlib import Path

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

THIS_DIR = Path(__file__).resolve().parent
if str(THIS_DIR) not in sys.path:
    sys.path.insert(0, str(THIS_DIR))

import numpy as np
import sympy as sy
from mpmath import iv
from numpy.linalg import eigvalsh, norm
from scipy.linalg import null_space
from scipy.optimize import minimize_scalar

import s16n_linear_regge_fan_mirror_and_response as s16n

RESULTS_PATH = THIS_DIR / "results" / "s17n_curved_interior_and_bounded_spike.json"


def _sym(A: np.ndarray) -> np.ndarray:
    return 0.5 * (A + A.conj().T)


# =============================================================================
# GATE 1: INDEPENDENT VERIFICATION OF MIRRORCHECK, TUBE, AND SPIKE/INTERVAL
# =============================================================================


def run_gate1a_mirrorcheck() -> dict:
    """Pre-Fourier interior elimination and bordered Ward-verified solve on axis1_IR."""
    B = s16n._skew_basis_5d()
    bo = s16n.build_periodic_bloch_terms(B, 0.05, 0, 2)
    ks = np.array([0.05, 0.0, 0.0, 0.0])
    sel = np.r_[0:15, 31:46]
    g = np.repeat(np.exp(1j * ks[0] * np.array([0.0, 1.0, -0.5, 0.5])), 31)
    H = np.zeros((3, 124, 124), dtype=complex)
    max_gt1 = 0.0
    for name, c in (("odd_t", 1.0), ("fan_t", 0.5)):
        for sh, M in bo[name].items():
            if abs(sh[0]) > 1:
                max_gt1 = max(max_gt1, float(norm(M)))
                continue
            H[sh[0]] += c * M * np.exp(1j * ks[0] * (2 * sh[1] - sh[0]))
    H *= g[None, None, :] * g[None, :, None].conj()

    V = np.zeros((2, 124, 20), dtype=complex)
    for a in range(4):
        z = np.array([a // 2, a % 2, 0, 0, 0])
        for i, e in enumerate(s16n.EDGE_TYPES):
            y = z + e
            v = 2.0 * (bo["pos_fn"](tuple(y)) - bo["pos_fn"](tuple(z)))
            b = y[1] % 2 + 2 * (y[0] % 2)
            V[0, 31 * a + i, 5 * a : 5 * a + 5] -= v
            V[y[0] // 2, 31 * a + i, 5 * b : 5 * b + 5] += v * np.exp(1j * ks[0] * (e[1] - e[0] / 2.0))
    U_s, s_v, _ = np.linalg.svd(V[0, sel])
    Y = U_s[:, int(np.sum(s_v > 1e-10)) :]
    J_b = np.eye(144)[:, sel] @ Y
    v1_sel_norm = float(norm(V[1, sel]))

    bordered_rows = {}
    for npt in (256, 512, 1024):
        C = np.zeros((3, Y.shape[1], Y.shape[1]), dtype=complex)
        w_err = 0.0
        for u in np.exp(2j * math.pi * (np.arange(npt) + 0.5) / npt):
            h_u = H[0] + H[1] * u + H[2] * u.conjugate()
            v_u = V[0] + V[1] * u
            w_err = max(w_err, float(norm(h_u @ v_u) / norm(v_u)))
            A_b = np.block([[_sym(h_u), v_u], [v_u.conj().T, np.zeros((20, 20), dtype=complex)]])
            X_b = np.linalg.solve(A_b, J_b)
            C += np.array([1.0, u, u * u])[:, None, None] * (J_b.conj().T @ X_b) / npt
        d_c, P_c = np.linalg.eigh(_sym(C[0]))
        W_c = P_c[:, d_c > 1e-9] / np.sqrt(d_c[d_c > 1e-9])
        T_c = W_c.conj().T @ C @ W_c
        a_m, b_m = T_c[1], T_c[2]
        D2 = a_m.conj().T @ a_m
        r_pin = s16n.analyze_time_transfer(B, bo, ks, 0.50, npt=npt)["mirror"]
        bordered_rows[str(npt)] = {
            "pinned_pinv_min4": float(r_pin["D4_min"]),
            "bordered_ward_err": w_err,
            "bordered_min4": float(eigvalsh(_sym(b_m))[0]),
            "bordered_gram_err": float(norm(b_m - D2)),
            "bordered_min_DstarD": float(eigvalsh(_sym(D2))[0]),
            "bordered_antiH": float(norm(a_m - a_m.conj().T)),
        }

    # Exact pre-Fourier two-layer pencil (eliminating interior complement directly)
    d_idx = np.setdiff1d(np.arange(124), sel)
    def sub(M: np.ndarray, r: np.ndarray, c: np.ndarray) -> np.ndarray:
        return M[np.ix_(r, c)]

    dd_off_err = max(float(norm(sub(H[i], d_idx, d_idx))) for i in (1, 2))
    d_sel_2_err = float(norm(sub(H[2], d_idx, sel)))
    b_int, L_int = np.linalg.eigh(_sym(sub(H[0], d_idx, d_idx)))
    C_in = sub(H[0], d_idx, sel) @ Y
    E_in = sub(H[1], d_idx, sel) @ Y
    N_int = L_int[:, np.abs(b_int) < 1e-9]
    R_con = np.vstack([N_int.conj().T @ C_in, N_int.conj().T @ E_in])
    _, sv_con, Q_con = np.linalg.svd(R_con)
    rk = int(np.sum(sv_con > 1e-9))
    rank_phase_ok = all(
        int(np.sum(np.linalg.svd(N_int.conj().T @ (C_in + np.exp(1j * ph) * E_in), compute_uv=False) > 1e-9)) == rk
        for ph in (0.0, 0.2, 2.0, math.pi)
    )
    Z_q = Q_con[rk:].conj().T
    C_r, E_r, W_r = C_in @ Z_q, E_in @ Z_q, Y @ Z_q
    G_int = np.linalg.pinv(_sym(sub(H[0], d_idx, d_idx)), rcond=1e-11, hermitian=True)
    A_p = _sym(W_r.conj().T @ sub(H[0], sel, sel) @ W_r - C_r.conj().T @ G_int @ C_r - E_r.conj().T @ G_int @ E_r)
    B_p = -C_r.conj().T @ G_int @ E_r
    val_A, T_A = np.linalg.eigh(A_p)
    T_A = T_A / np.sqrt(val_A)
    U_p = T_A.conj().T @ B_p @ T_A
    antiH_p = float(norm(U_p - U_p.conj().T))
    b_eig = eigvalsh(_sym(U_p))
    roots = -2.0 * b_eig / (1.0 + np.sqrt(1.0 - 4.0 * b_eig * b_eig))
    k_phys_norm = float(norm(np.linalg.inv(B) @ np.r_[-ks.sum() / 2.0, ks]))
    speeds = [float(-math.log(abs(float(r_v))) / math.sqrt(2.0) / k_phys_norm) for r_v in roots[:5]]
    min4_exact = float(np.min(roots * roots))
    n_neg_roots = int(np.sum(roots < 0.0))

    ok = bool(
        max_gt1 < 1e-9
        and v1_sel_norm == 0.0
        and dd_off_err < 1e-11
        and d_sel_2_err < 1e-11
        and rank_phase_ok
        and float(val_A[0]) > 0.0
        and antiH_p < 1e-9
        and float(np.max(np.abs(b_eig))) < 0.5
        and n_neg_roots == 10
        and min4_exact > 5e-13
        and all(abs(c - 1.0) < 2e-3 for c in speeds)
        and all(
            r["bordered_ward_err"] < 1e-12
            and r["bordered_min_DstarD"] > 5e-13
            and r["bordered_gram_err"] < 5e-9
            for r in bordered_rows.values()
        )
    )
    return {
        "pass": ok,
        "spatial_quotient_dim": int(Y.shape[1]),
        "interior_nullity": int(N_int.shape[1]),
        "constraint_rank": rk,
        "reduced_dim": int(len(val_A)),
        "min_A": float(val_A[0]),
        "whitened_antiH": antiH_p,
        "n_negative_2layer_roots": n_neg_roots,
        "exact_min4": min4_exact,
        "five_light_speeds": speeds,
        "bordered_by_npt": bordered_rows,
    }


def _build_tube_1col(mesh: s16n.StarFanMesh, kap: float = 0.5):
    unit = np.array([1, 0, 0, 0, 0])
    period = np.array([2, 1, 1, 1, 1])

    def center(z: np.ndarray) -> bool:
        return bool(np.array_equal(z, (z[0] // 2) * period + (z[0] % 2) * unit))

    def canonical(p: np.ndarray, q: np.ndarray):
        sh = int(min(p[0], q[0])) // 2
        return tuple(sorted((tuple(int(x) for x in (p - sh * period)), tuple(int(x) for x in (q - sh * period))))), sh

    points = np.array([[s16n._decode_vertex(i) for i in e] for e in mesh.allE])
    keyset = set()
    for p, q in points[:62]:
        keyset.add(canonical(p, q)[0])
        keyset.add(canonical(unit - p, unit - q)[0])
    keys = sorted(keyset)
    idx = {k: j for j, k in enumerate(keys)}
    n = len(keys)

    def mapping(z_pts: np.ndarray) -> np.ndarray:
        pairs = []
        for i, (p, q) in enumerate(z_pts):
            if not (center(p) or center(q)):
                continue
            k, h = canonical(p, q)
            pairs.append((i, idx[k], h))
        return np.array(pairs, dtype=int).T

    first = mapping(points)
    second = mapping(unit - points)
    inv_perm = np.array([idx[canonical(unit - np.array(p), unit - np.array(q))[0]] for p, q in keys], dtype=int)
    rt_perm = np.array(
        [
            idx[canonical(np.array(p) - int(p[0]) * period, np.array(q) - int(q[0]) * period)[0]]
            for p, q in keys
        ],
        dtype=int,
    )

    def gauged(eps: float = 0.0) -> np.ndarray:
        pos = (points - unit / 2.0) @ mesh.B
        p, q = pos.transpose(1, 0, 2)
        curv = sum(w * (p[:, i] * q[:, j] - p[:, j] * q[:, i]) ** 2 for i, j, w in [(1, 3, 1), (2, 4, 1), (2, 3, -1), (1, 4, -1)])
        return ((p - q) ** 2).sum(1) - eps * curv / 3.0

    def displacement(z: complex = 1.0) -> np.ndarray:
        T = np.zeros((n, 2, 5), dtype=complex)
        for j, (p, q) in enumerate(np.array(keys)):
            for a, b in ((p, q), (q, p)):
                if center(a):
                    T[j, a[0] % 2] += (z ** (a[0] // 2)) * 2.0 * ((a - b) @ mesh.B)
        return T

    def symvectors(a: np.ndarray) -> np.ndarray:
        g = np.zeros(n)
        cnt = np.zeros(n)
        for _, jj, _ in (first, second):
            np.add.at(g, jj[:62], a)
            np.add.at(cnt, jj[:62], 1.0)
        return g / cnt

    def grad(L: np.ndarray) -> np.ndarray:
        mesh.freeze(L)
        return mesh.actions_and_grad(L, kappa=kap)["grad"]

    def blocks(L: np.ndarray) -> tuple[list[np.ndarray], float]:
        ii, jj, _ = first
        span = points[:, :, 0]
        cols = np.where((span[ii].max(1) <= 1) & (span[ii].min(1) >= -1))[0]
        C = np.zeros((62, len(cols)))
        for ti, c in enumerate(cols):
            b = L.astype(complex)
            b[ii[c]] += 1j * 1e-18
            C[:, ti] = grad(b).imag / 1e-18
        H = {k: np.zeros((n, n)) for k in (-1, 0, 1)}
        cnt = np.zeros(n)
        for _, j_m, h_m in (first, second):
            for row in range(62):
                cnt[j_m[row]] += 1.0
                for c, tv in zip(cols, C[row]):
                    dh = int(h_m[c] - h_m[row])
                    if abs(dh) > 1:
                        if abs(tv) > 1e-11:
                            raise RuntimeError(f"Unexpected 2-cell coupling dh={dh}")
                        continue
                    H[dh][j_m[row], j_m[c]] += tv
        for k in H:
            H[k] /= cnt[:, None]
        raw_asym = max(float(norm(H[k] - H[-k].T)) for k in H)
        return [0.5 * (H[k] + H[-k].T) for k in (-1, 0, 1)], raw_asym

    return {
        "n": n,
        "keys": keys,
        "first": first,
        "second": second,
        "inv_perm": inv_perm,
        "rt_perm": rt_perm,
        "gauged": gauged,
        "displacement": displacement,
        "symvectors": symvectors,
        "grad": grad,
        "blocks": blocks,
    }


def _bloch(Z: list[np.ndarray], z: complex) -> np.ndarray:
    return Z[0] / z + Z[1] + z * Z[2]


def run_gate1b_and_gate2_curved_tube(mesh: s16n.StarFanMesh) -> tuple[dict, dict]:
    """Gate 1B (pinned Tube.py verification) + Gate 2 (conserved-source decomposition,
    1-column unpinned release across eps=0.004..0.001, and widened 2-column unpinned tube)."""
    tb = _build_tube_1col(mesh, kap=0.5)
    n = tb["n"]
    keys = tb["keys"]
    first = tb["first"]
    V0 = tb["displacement"](1.0).real.reshape(n, 10)
    same = np.array([k[0][0] == k[1][0] for k in keys])
    t_l = np.array([k[0][0] for k in keys])
    pin = V0.copy()
    pin[~same] = 0.0
    pins = pin[:, [i for i in range(10) if i % 5 != 0]]
    P0 = null_space(np.column_stack((V0[:, ::5], pins)).T)

    def pinned_basis(layer: int) -> np.ndarray:
        Eb = np.eye(n)[:, same & (t_l == layer)]
        Db = pin[:, 5 * layer + 1 : 5 * layer + 5]
        return Eb @ null_space(Db.T @ Eb)

    X_p, Y_p = pinned_basis(0), pinned_basis(1)
    X_u = np.eye(n)[:, same & (t_l == 0)]
    Y_u = np.eye(n)[:, same & (t_l == 1)]
    E_m = np.eye(n)[:, (~same) & (t_l == 0)]
    F_m = np.eye(n)[:, (~same) & (t_l == 1)]
    U_cr = np.column_stack((E_m, F_m))
    W_p = np.column_stack((X_p, Y_p))

    Z0, asym0 = tb["blocks"](tb["gauged"](0.0))
    H0 = Z0[1]
    wC0, vC0 = np.linalg.eigh(E_m.T @ H0 @ E_m)
    G0 = vC0[:, :2].T @ E_m.T @ H0
    X_cons = X_p @ null_space(G0 @ X_p, rcond=1e-10)
    Y_cons = Y_p @ null_space(G0 @ Y_p, rcond=1e-10)
    W_cons = np.column_stack((X_cons, Y_cons))
    P_cons_in_W = W_p.T @ W_cons
    P_viol_in_W = null_space(P_cons_in_W.T)

    # Flat reference pinned reduce
    ci0 = (vC0[:, 2:] / wC0[2:]) @ vC0[:, 2:].T
    T0_m = W_cons.T @ H0 @ E_m
    Q0_m = T0_m @ ci0 @ T0_m.T
    na0 = X_cons.shape[1]
    A0_r = X_cons.T @ H0 @ X_cons / 2.0 - Q0_m[:na0, :na0]
    B0_r = Y_cons.T @ H0 @ Y_cons / 2.0 - Q0_m[na0:, na0:]
    D0_r = X_cons.T @ H0 @ Y_cons - Q0_m[:na0, na0:]
    P_ch0 = np.linalg.inv(np.linalg.cholesky(A0_r))
    R_ch0 = np.linalg.inv(np.linalg.cholesky(B0_r))
    _, s_flat, _ = np.linalg.svd(P_ch0 @ D0_r @ R_ch0.T)
    flat_info = {
        "raw_asym": asym0,
        "C_min3": [float(x) for x in wC0[:3]],
        "s_max": float(s_flat[0]),
        "E_cell": float(2.0 * math.acosh(1.0 / float(s_flat[0]))),
    }

    P0_inv = P0 @ np.linalg.inv(P0.T @ sum(Z0) @ P0) @ P0.T

    inv1 = tb["inv_perm"]
    rt1 = tb["rt_perm"]

    def _sym_dL1(dL: np.ndarray) -> np.ndarray:
        return 0.25 * (dL + dL[inv1] + dL[rt1] + dL[inv1[rt1]])

    def solve_pinned(eps: float) -> tuple[np.ndarray, float]:
        L = tb["gauged"](eps).copy()
        g = np.zeros(n)
        for _ in range(15):
            g = tb["symvectors"](tb["grad"](L))
            if float(norm(P0.T @ g)) < 3e-14:
                break
            dL = _sym_dL1(-P0_inv @ g)
            L[first[0]] += dL[first[1]]
        if float(norm(P0.T @ g)) + float(norm(V0[:, ::5].T @ g)) > 1e-11:
            raise RuntimeError(f"Pinned stationary solve failed at eps={eps}")
        return L, float(norm(g))

    g1b_eps = {}
    g2a_decomp = {}
    g2b_unpinned = {}
    Vt = V0[:, [i for i in range(10) if i % 5 != 0]]
    Qt, _ = np.linalg.qr(Vt)

    for eps in (0.004, 0.002, -0.002, 0.001):
        L_pin, g_pin_norm = solve_pinned(eps)
        Z_pin, asym_p = tb["blocks"](L_pin)
        # Normal-mode Schur stiffness at q=0
        A_n = tb["displacement"](1.0).real[:, :, 0] / 8.0
        B_n = null_space(np.column_stack((A_n, pins)).T)
        H_sum = sum(Z_pin)
        G_n = B_n.T @ H_sum @ B_n
        off_n = B_n.T @ H_sum @ A_n
        S_n = A_n.T @ H_sum @ A_n - off_n.T @ np.linalg.solve(G_n, off_n)
        s_norm_eigs = [float(x / (eps * eps)) for x in eigvalsh(_sym(S_n))]

        # Pinned spatial reduction + direct O(eps) lapse-to-W_cons constraint rotation measurement
        Hp = Z_pin[1]
        Cp = _sym(E_m.T @ Hp @ E_m)
        wCp, vCp = np.linalg.eigh(Cp)
        lapse_Wcons_coupling = float(norm(vCp[:, :2].T @ E_m.T @ Hp @ W_cons, 2))
        cip = np.linalg.inv(Cp)
        Tp = W_p.T @ Hp @ E_m
        Qp = Tp @ cip @ Tp.T
        nap = X_p.shape[1]
        Ap = X_p.T @ Hp @ X_p / 2.0 - Qp[:nap, :nap]
        Bp = Y_p.T @ Hp @ Y_p / 2.0 - Qp[nap:, nap:]
        Dp = X_p.T @ Hp @ Y_p - Qp[:nap, nap:]
        min_slab_p = float(eigvalsh(np.block([[Ap, Dp], [Dp.T, Bp]]))[0])
        Pc = np.linalg.inv(np.linalg.cholesky(Ap))
        Rc = np.linalg.inv(np.linalg.cholesky(Bp))
        Vp, sp_sv, _ = np.linalg.svd(Pc @ Dp @ Rc.T)
        # Direct vs reduced inverse at q=0, plus conserved vs non-conserved load decomposition
        GU = np.column_stack((W_p, U_cr))
        J_all = np.eye(GU.shape[1])[:, : W_p.shape[1]]
        sol0 = np.linalg.solve(GU.T @ H_sum @ GU, J_all)
        gx0, gu0 = np.split(sol0, [W_p.shape[1]])
        ds_p = np.block([[2.0 * Ap, 2.0 * Dp], [2.0 * Dp.T, 2.0 * Bp]])
        inv_res = float(norm(np.linalg.inv(ds_p) - gx0) / norm(gx0))

        decomp_q = {
            "dim_W_cons": int(W_cons.shape[1]),
            "dim_W_viol": int(P_viol_in_W.shape[1]),
            "lapse_to_Wcons_coupling_norm": lapse_Wcons_coupling,
            "lapse_to_Wcons_over_eps": float(lapse_Wcons_coupling / abs(eps)),
        }
        for q_lbl, qv in (("0", 0.0), ("0.83", 0.83), ("pi", math.pi)):
            Hz = _bloch(Z_pin, np.exp(1j * qv))
            Mz = GU.T @ Hz @ GU
            s_all = np.linalg.solve(Mz, J_all)
            _, gu_all = np.split(s_all, [W_p.shape[1]])
            s_c = np.linalg.solve(Mz, J_all @ P_cons_in_W)
            gx_c, gu_c = np.split(s_c, [W_p.shape[1]])
            s_v = np.linalg.solve(Mz, J_all @ P_viol_in_W)
            _, gu_v = np.split(s_v, [W_p.shape[1]])
            decomp_q[q_lbl] = {
                "gu_all": float(norm(gu_all, 2)),
                "gu_cons": float(norm(gu_c, 2)),
                "gu_cons_times_eps": float(abs(eps) * norm(gu_c, 2)),
                "gu_viol": float(norm(gu_v, 2)),
                "gx_cons": float(norm(gx_c, 2)),
            }
        if eps in (0.004, 0.002, -0.002):
            g1b_eps[str(eps)] = {
                "raw_asym": asym_p,
                "normal_stiff_over_eps2": s_norm_eigs,
                "C_min3": [float(x) for x in wCp[:3]],
                "min_slab_eig": min_slab_p,
                "s_max": float(sp_sv[0]),
                "E_cell": float(2.0 * math.acosh(1.0 / float(sp_sv[0]))),
                "direct_vs_reduced_inv_res": inv_res,
                "gu_norm_q0": decomp_q["0"]["gu_all"],
                "gu_norm_q083": decomp_q["0.83"]["gu_all"],
                "gu_norm_qpi": decomp_q["pi"]["gu_all"],
            }
        if eps > 0.0:
            g2a_decomp[str(eps)] = decomp_q

            # 2B: Release all 8 artificial tangential pins and solve unpinned stationary point!
            # Project Newton updates onto the exact star-inversion (inv1) and slab-reflection (rt1)
            # symmetry group of the curved Weyl tube so O(1/eps^2)-conditioned solves cannot inject
            # symmetry-breaking floating-point drift along the negative breathing mode.
            L_free = L_pin.copy()
            Hc = H_sum
            for it in range(6):
                g_f = tb["symvectors"](tb["grad"](L_free))
                if float(norm(g_f)) < 1e-13:
                    break
                if it > 0:
                    Z_tmp, _ = tb["blocks"](L_free)
                    Hc = sum(Z_tmp)
                dL_f = _sym_dL1(-np.linalg.solve(Hc, g_f))
                L_free[first[0]] += dL_f[first[1]]
            g_free_norm = float(norm(tb["symvectors"](tb["grad"](L_free))))
            Z_free, asym_f = tb["blocks"](L_free)
            # Assemble the COMPLETE 122-edge displacement difference across BOTH stars (first & second)!
            dL_raw = L_free - L_pin
            dL_vec = np.zeros(n)
            dL_cnt = np.zeros(n)
            for mp in (tb["first"], tb["second"]):
                np.add.at(dL_vec, mp[1, :62], dL_raw[:62])
                np.add.at(dL_cnt, mp[1, :62], 1.0)
            if not np.all(dL_cnt > 0.0):
                raise RuntimeError("Incomplete 122-edge assembly for dL_vec")
            dL_vec /= dL_cnt
            dL_tan = float(norm(Qt.T @ dL_vec))
            dL_perp = float(norm(dL_vec - Qt @ (Qt.T @ dL_vec)))
            # Unpinned 30+30 spatial reduction across all eps in (0.004, 0.002, 0.001)
            Hf = Z_free[1]
            Cf = _sym(E_m.T @ Hf @ E_m)
            wCf = eigvalsh(Cf)
            cif = np.linalg.inv(Cf)
            Wu = np.column_stack((X_u, Y_u))
            Tf = Wu.T @ Hf @ E_m
            Qf = _sym(Tf @ cif @ Tf.T)
            nau = X_u.shape[1]
            Af = _sym(X_u.T @ Hf @ X_u / 2.0 - Qf[:nau, :nau])
            Bf = _sym(Y_u.T @ Hf @ Y_u / 2.0 - Qf[nau:, nau:])
            Df = X_u.T @ Hf @ Y_u - Qf[:nau, nau:]
            ev_Af_min = float(eigvalsh(Af)[0])
            ev_Bf_min = float(eigvalsh(Bf)[0])
            ev_ABf_min = float(eigvalsh(_sym(np.block([[Af, Df], [Df.T, Bf]])))[0])
            Pcf = np.linalg.inv(np.linalg.cholesky(Af))
            Rcf = np.linalg.inv(np.linalg.cholesky(Bf))
            _, sf_sv, _ = np.linalg.svd(Pcf @ Df @ Rcf.T)
            s_max_unp = float(sf_sv[0])
            E_cell_unp = float(2.0 * math.acosh(1.0 / s_max_unp))
            # Flat-conserved load leakage vs curved-U_bd orthogonal response at q=0, 0.83, pi
            unp_q = {}
            for q_lbl, qv in (("0", 0.0), ("0.83", 0.83), ("pi", math.pi)):
                z_ph = np.exp(1j * qv)
                Hz = _sym(_bloch(Z_free, z_ph))
                evz, Uvz = np.linalg.eigh(Hz)
                idx_bd = np.where(np.abs(evz) < 1e-4)[0]
                idx_st = np.where(np.abs(evz) >= 1e-4)[0]
                Vz = tb["displacement"](z_ph).reshape(n, 10)
                Qv, _ = np.linalg.qr(Vz)
                Q_flat_cons = null_space(Vz.conj().T)
                sol_fc = np.linalg.solve(Hz, Q_flat_cons)
                ov_sv = np.linalg.svd(Uvz[:, idx_bd].conj().T @ Qv, compute_uv=False)
                unp_q[q_lbl] = {
                    "n_broken_diffeo": int(len(idx_bd)),
                    "min_stiff_gap_curv_orth": float(np.min(np.abs(evz[idx_st]))),
                    "flat_load_G_phys": float(norm(Q_flat_cons.conj().T @ sol_fc, 2)),
                    "flat_load_disp_leak": float(norm(Qv.conj().T @ sol_fc, 2)),
                    "flat_load_disp_leak_times_eps2": float((eps * eps) * norm(Qv.conj().T @ sol_fc, 2)),
                    "sv_min_Ubd_vs_flatV": float(ov_sv.min()),
                    "rotation_angle_rad": float(math.acos(min(1.0, float(ov_sv.min())))),
                }
            g2b_unpinned[str(eps)] = {
                "grad_norm": g_free_norm,
                "raw_asym": asym_f,
                "max_abs_dL_free_vs_pin": float(np.max(np.abs(L_free - L_pin))),
                "dL_tan_norm": dL_tan,
                "dL_perp_norm": dL_perp,
                "C_min3": [float(x) for x in wCf[:3]],
                "A_min_eig": ev_Af_min,
                "B_min_eig": ev_Bf_min,
                "slab_min_eig": ev_ABf_min,
                "s_max": s_max_unp,
                "E_cell": E_cell_unp,
                "by_q": unp_q,
            }

    # 2C: Widened 2-column free-interior curved pure-spatial Weyl tube (4 free vertices/period, 240 edges)
    unit = np.array([1, 0, 0, 0, 0])
    dx1 = np.array([0, 1, 0, 0, 0])
    period = np.array([2, 1, 1, 1, 1])
    mid = (unit + dx1) / 2.0
    site_map = {(0, 0, 0, 0, 0): 0, (0, 1, 0, 0, 0): 1, (1, 0, 0, 0, 0): 2, (1, 1, 0, 0, 0): 3}

    def is_free2(z: np.ndarray) -> bool:
        sh = int(z[0]) // 2
        return tuple(int(x) for x in (z - sh * period)) in site_map

    def canon2(p: np.ndarray, q: np.ndarray):
        sh = int(min(p[0], q[0])) // 2
        return tuple(sorted((tuple(int(x) for x in (p - sh * period)), tuple(int(x) for x in (q - sh * period))))), sh

    pts0 = np.array([[s16n._decode_vertex(i) for i in e] for e in mesh.allE])
    stars2 = [pts0, pts0 + dx1, unit + dx1 - pts0, unit - pts0]
    ks2 = set()
    for pts in stars2:
        for p, q in pts[:62]:
            ks2.add(canon2(p, q)[0])
    keys2 = sorted(ks2)
    idx2 = {k: j for j, k in enumerate(keys2)}
    n2 = len(keys2)
    maps2 = []
    for pts in stars2:
        pr = []
        for i, (p, q) in enumerate(pts):
            if not (is_free2(p) or is_free2(q)):
                continue
            k, h = canon2(p, q)
            pr.append((i, idx2[k], h))
        maps2.append(np.array(pr, dtype=int).T)

    def gauged2(pts: np.ndarray, eps: float) -> np.ndarray:
        pos = (pts - mid) @ mesh.B
        p, q = pos.transpose(1, 0, 2)
        curv = sum(w * (p[:, i] * q[:, j] - p[:, j] * q[:, i]) ** 2 for i, j, w in [(1, 3, 1), (2, 4, 1), (2, 3, -1), (1, 4, -1)])
        return ((p - q) ** 2).sum(1) - eps * curv / 3.0

    def grad2(L: np.ndarray) -> np.ndarray:
        mesh.freeze(L)
        return mesh.actions_and_grad(L, kappa=0.5)["grad"]

    def sym_grad2(L_pair: list[np.ndarray]) -> np.ndarray:
        g0_s = grad2(L_pair[0])
        g1_s = grad2(L_pair[1])
        g = np.zeros(n2)
        cnt = np.zeros(n2)
        for mp, ga in ((maps2[0], g0_s), (maps2[1], g1_s), (maps2[2], g0_s), (maps2[3], g1_s)):
            np.add.at(g, mp[1, :62], ga)
            np.add.at(cnt, mp[1, :62], 1.0)
        return g / cnt

    def blocks2(L_pair: list[np.ndarray]) -> tuple[list[np.ndarray], float]:
        H = {k: np.zeros((n2, n2)) for k in (-1, 0, 1)}
        cnt = np.zeros(n2)
        for s_i, mir_i in ((0, 2), (1, 3)):
            ii, _, _ = maps2[s_i]
            span = stars2[s_i][:, :, 0]
            cols = np.where((span[ii].max(1) <= 1) & (span[ii].min(1) >= -1))[0]
            C = np.zeros((62, len(cols)))
            for ti, c in enumerate(cols):
                b = L_pair[s_i].astype(complex)
                b[ii[c]] += 1j * 1e-18
                C[:, ti] = grad2(b).imag / 1e-18
            for mp in (maps2[s_i], maps2[mir_i]):
                jm, hm = mp[1], mp[2]
                for row in range(62):
                    cnt[jm[row]] += 1.0
                    for c, tv in zip(cols, C[row]):
                        dh = int(hm[c] - hm[row])
                        if abs(dh) > 1:
                            if abs(tv) > 1e-10:
                                raise RuntimeError(f"2-col 2-cell coupling dh={dh}")
                            continue
                        H[dh][jm[row], jm[c]] += tv
        for k in H:
            H[k] /= cnt[:, None]
        raw_a = max(float(norm(H[k] - H[-k].T)) for k in H)
        return [0.5 * (H[k] + H[-k].T) for k in (-1, 0, 1)], raw_a

    Z0_2, asym0_2 = blocks2([gauged2(stars2[0], 0.0), gauged2(stars2[1], 0.0)])
    V0_2 = np.zeros((n2, 4, 5))
    for j, (p, q) in enumerate(np.array(keys2)):
        for a, b in ((p, q), (q, p)):
            sh = int(a[0]) // 2
            r = tuple(int(x) for x in (a - sh * period))
            if r in site_map:
                V0_2[j, site_map[r]] += 2.0 * ((a - b) @ mesh.B)
    V0_2 = V0_2.reshape(n2, 20)
    H0_2_sum = sum(Z0_2)
    flat2_ward = float(norm(H0_2_sum @ V0_2))
    P0_2 = null_space(V0_2.T)
    P0_2_inv = P0_2 @ np.linalg.inv(P0_2.T @ H0_2_sum @ P0_2) @ P0_2.T
    same2 = np.array([k[0][0] == k[1][0] for k in keys2])
    t2 = np.array([k[0][0] for k in keys2])
    X2 = np.eye(n2)[:, same2 & (t2 == 0)]
    Y2 = np.eye(n2)[:, same2 & (t2 == 1)]
    E2 = np.eye(n2)[:, (~same2) & (t2 == 0)]
    F2 = np.eye(n2)[:, (~same2) & (t2 == 1)]
    U2_cr = np.column_stack((E2, F2))
    inv2 = np.array([idx2[canon2(unit + dx1 - np.array(p), unit + dx1 - np.array(q))[0]] for p, q in keys2], dtype=int)
    rt2 = np.array(
        [
            idx2[canon2(np.array(p) - int(p[0]) * period, np.array(q) - int(q[0]) * period)[0]]
            for p, q in keys2
        ],
        dtype=int,
    )

    def _sym_dL2(dL: np.ndarray) -> np.ndarray:
        return 0.25 * (dL + dL[inv2] + dL[rt2] + dL[inv2[rt2]])

    g2c_2col = {}
    for eps in (0.004, 0.003):
        L_st = [gauged2(stars2[0], eps), gauged2(stars2[1], eps)]
        for _ in range(15):
            g = sym_grad2(L_st)
            if float(norm(P0_2.T @ g)) < 3e-14:
                break
            dL = _sym_dL2(-P0_2_inv @ g)
            for s_i in (0, 1):
                L_st[s_i][maps2[s_i][0]] += dL[maps2[s_i][1]]
        L_pin2 = [x.copy() for x in L_st]
        Z_p2, _ = blocks2(L_pin2)
        Hc2 = sum(Z_p2)
        L_free2 = [x.copy() for x in L_pin2]
        for it in range(10):
            g = sym_grad2(L_free2)
            if float(norm(g)) < 1e-13:
                break
            if it > 0:
                Z_tmp, _ = blocks2(L_free2)
                Hc2 = sum(Z_tmp)
            dL = _sym_dL2(-np.linalg.solve(Hc2, g))
            for s_i in (0, 1):
                L_free2[s_i][maps2[s_i][0]] += dL[maps2[s_i][1]]
        g_f2 = float(norm(sym_grad2(L_free2)))
        Z_f2, asym_f2 = blocks2(L_free2)
        H2 = Z_f2[1]
        C2 = _sym(E2.T @ H2 @ E2)
        ci2 = np.linalg.inv(C2)
        W2 = np.column_stack((X2, Y2))
        T2 = W2.T @ H2 @ E2
        Q2 = _sym(T2 @ ci2 @ T2.T)
        na2 = X2.shape[1]
        A2 = _sym(X2.T @ H2 @ X2 / 2.0 - Q2[:na2, :na2])
        B2 = _sym(Y2.T @ H2 @ Y2 / 2.0 - Q2[na2:, na2:])
        D2 = X2.T @ H2 @ Y2 - Q2[:na2, na2:]
        ev_A2 = eigvalsh(A2)
        ev_B2 = eigvalsh(B2)
        ev_AB2 = eigvalsh(_sym(np.block([[A2, D2], [D2.T, B2]])))
        Pc2 = np.linalg.inv(np.linalg.cholesky(A2))
        Rc2 = np.linalg.inv(np.linalg.cholesky(B2))
        _, s2_sv, _ = np.linalg.svd(Pc2 @ D2 @ Rc2.T)
        # Verify full periodic 2-slab Schur reduction (eliminating BOTH E2 and F2 crossing slabs!) across q in {0, 0.83, pi}
        Hcc2 = _sym(U2_cr.T @ H2 @ U2_cr)
        cci2 = np.linalg.inv(Hcc2)
        mir_res2 = 0.0
        for q_v in (0.0, 0.83, math.pi):
            z_ph = np.exp(1j * q_v)
            HH2 = _bloch(Z_f2, z_ph)
            from_bl = W2.T @ (HH2 - HH2 @ U2_cr @ cci2 @ U2_cr.T @ HH2) @ W2
            exact_bl = np.block([[2.0 * A2, (1.0 + 1.0 / z_ph) * D2], [(1.0 + z_ph) * D2.T, 2.0 * B2]])
            mir_res2 = max(mir_res2, float(norm(from_bl - exact_bl) / norm(exact_bl)))
        # Static direct-vs-reduced inverse check on the full 240-edge periodic Hessian
        # (Unpinned ds2 has O(eps^2) tangential modes -> cond(ds2) ~ 1e7, so report Higham backward residual and inverse rel diff)
        GU2 = np.column_stack((W2, U2_cr))
        J2 = np.eye(n2)[:, : W2.shape[1]]
        sol2_0 = np.linalg.solve(GU2.T @ sum(Z_f2) @ GU2, J2)
        gx2_0 = sol2_0[: W2.shape[1]]
        ds2 = np.block([[2.0 * A2, 2.0 * D2], [2.0 * D2.T, 2.0 * B2]])
        bwd_res2 = float(norm(ds2 @ gx2_0 - np.eye(W2.shape[1])) / (norm(ds2) * norm(gx2_0)))
        inv_res2 = float(norm(np.linalg.inv(ds2) - gx2_0) / norm(gx2_0))
        g2c_2col[str(eps)] = {
            "grad_norm": g_f2,
            "raw_asym": asym_f2,
            "max_abs_dL_free_vs_pin": float(max(np.max(np.abs(L_free2[0] - L_pin2[0])), np.max(np.abs(L_free2[1] - L_pin2[1])))),
            "C_min5": [float(x) for x in eigvalsh(C2)[:5]],
            "A_min_eig": float(ev_A2[0]),
            "B_min_eig": float(ev_B2[0]),
            "slab_min_eig": float(ev_AB2[0]),
            "periodic_mirror_pencil_rel_res": mir_res2,
            "static_backward_inv_res": bwd_res2,
            "static_direct_vs_reduced_inv_res": inv_res2,
            "s_max_top3": [float(x) for x in s2_sv[:3]],
            "E_cell": float(2.0 * math.acosh(1.0 / float(s2_sv[0]))),
        }

    g1b_ok = bool(
        flat_info["raw_asym"] < 1e-12
        and abs(flat_info["s_max"] - 0.06330411) < 1e-5
        and all(
            r["normal_stiff_over_eps2"][0] < -0.087
            and r["min_slab_eig"] > 1.8
            and abs(r["s_max"] - 0.2071) < 5e-4
            and r["direct_vs_reduced_inv_res"] < 5e-11
            for r in g1b_eps.values()
        )
        and abs(g1b_eps["0.002"]["gu_norm_q083"] / g1b_eps["0.004"]["gu_norm_q083"] - 2.0) < 0.01
    )
    g2_ok = bool(
        # 2A: 1/|eps| blowup sits in W_cons (>99.9% of gu_all) while W_viol stays O(1)
        all(
            d["pi"]["gu_cons"] / d["pi"]["gu_all"] > 0.999 and d["pi"]["gu_viol"] < 2.0
            for d in g2a_decomp.values()
        )
        # 2B: unpinned 1-col O(1) vertex slide, raw_asym < 1e-12, positive spatial pencil & s_max ~ 0.2145 < 1 across all eps=0.004..0.001
        and all(
            d["grad_norm"] < 1e-12
            and d["raw_asym"] < 1e-12
            and 0.0065 < d["max_abs_dL_free_vs_pin"] < 0.0075
            and d["slab_min_eig"] > 0.0
            and 0.21 < d["s_max"] < 0.22
            for d in g2b_unpinned.values()
        )
        # 2C: 2-col widened interior (240 edges) flat Ward exact, raw_asym < 1e-12, periodic Schur verified, unpinned slide > 1-col, s_max ~ 0.321 < 1
        and n2 == 240
        and flat2_ward < 1e-12
        and all(
            d["grad_norm"] < 1e-12
            and d["raw_asym"] < 1e-12
            and d["max_abs_dL_free_vs_pin"] > g2b_unpinned["0.004"]["max_abs_dL_free_vs_pin"]
            and d["slab_min_eig"] > 0.0
            and d["periodic_mirror_pencil_rel_res"] < 1e-8
            and d["static_backward_inv_res"] < 1e-8
            and d["static_direct_vs_reduced_inv_res"] < 5e-5
            and 0.31 < d["s_max_top3"][0] < 0.34
            for d in g2c_2col.values()
        )
    )
    return (
        {"pass": g1b_ok, "n_edges_1col": n, "flat": flat_info, "curved_pinned": g1b_eps},
        {
            "pass": g2_ok,
            "gate2a_conserved_load_decomp": g2a_decomp,
            "gate2b_unpinned_1col": g2b_unpinned,
            "gate2c_widened_2col_unpinned": {
                "n_edges_2col": n2,
                "flat_raw_asym": asym0_2,
                "flat_ward_err": flat2_ward,
                "by_eps": g2c_2col,
            },
        },
    )


def run_gate1c_spike_and_interval(mesh: s16n.StarFanMesh) -> dict:
    """Exact symbolic-rational + mpmath.iv interval enclosure of the 62-spoke spike
    plus finite-height convergence t=0.05..200."""
    iv.dps = 32
    one = iv.mpf(1)

    def cv(x):
        return one * int(sy.numer(x)) / int(sy.denom(x))

    def mul(a, b):
        return a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0]

    def turn(a):
        return -a[0], a[1]

    @lru_cache(None)
    def loc(d: int, base: tuple[int, ...]):
        M = sy.zeros(d)
        for v_i, (i, j) in zip(base, list(combinations(range(d), 2))):
            M[i, j] = M[j, i] = sy.Rational(v_i, 6)
        F_m = (-sy.ones(1, d - 1)).col_join(sy.eye(d - 1))
        G_m = -F_m.T * M * F_m / 2
        if G_m.det() <= 0:
            raise RuntimeError("Non-positive rational Gram determinant")
        if d <= 3:
            return iv.sqrt(cv(G_m.det())) / math.factorial(d)
        N_m = F_m * G_m.inv() * F_m.T
        out = []
        for i, j in combinations(range(d), 2):
            c = -cv(N_m[i, j]) / iv.sqrt(cv(N_m[i, i] * N_m[j, j]))
            out.append((c, iv.sqrt(one - c * c)))
        return out

    s_int = []
    for e in mesh.allE:
        x = [j - i for i, j in zip(s16n._decode_vertex(e[0]), s16n._decode_vertex(e[1]))]
        s_int.append(6 * sum(i * i for i in x) - sum(x) ** 2)

    def link_iv(d: int):
        out = []
        for row in mesh.ix[d][: mesh.nt[d]]:
            mask = row >= mesh.N
            vals = loc(d, tuple(s_int[int(i)] for i in row[mask]))
            if d <= 3:
                out.append(vals)
            else:
                it_v = iter(vals)
                out.extend(next(it_v) if ok_m else None for ok_m in mask)
        return out

    A_iv, V_iv, alpha_iv, theta_iv = [link_iv(d) for d in (2, 3, 4, 5)]
    tot = [iv.pi * 2 for _ in V_iv]
    prod = [(one, one * 0) for _ in range(2 * len(V_iv))]
    for i, x in enumerate(theta_iv):
        if x is None:
            continue
        j_h = int(mesh.hidx.flat[i])
        tot[j_h] -= iv.atan2(x[1], x[0])
        j_c = int(mesh.cidx.flat[i])
        if j_c >= 0:
            prod[j_c] = mul(prod[j_c], x)
    R_iv = -sum(a * t for a, t in zip(V_iv, tot))
    F_iv = iv.mpf(0)
    for k, (ii, ia, ib) in mesh.groups.items():
        for i_f, ai, bi in zip(ii, ia, ib):
            if int(i_f) >= len(A_iv):
                continue
            x, y, z = one, one * 0, one * 0
            for j in range(k - 1):
                c, h = alpha_iv[int(ai[j])]
                cb, sb = turn(prod[int(bi[j])]) if j else (one, one * 0)
                u_v, z = cb * y + sb * z, -sb * y + cb * z
                x, y = c * x + h * u_v, -h * x + c * u_v
            c, h = alpha_iv[int(ai[-1])]
            cost = one - c * x - h * iv.sqrt(one - x * x)
            F_iv += A_iv[int(i_f)] * cost / (2 * k)
    S_iv = R_iv + F_iv / 2
    kap_thr = -R_iv / F_iv

    # Link volume slope + finite-height convergence
    s0 = mesh.lengths()
    mesh.freeze(s0)
    _, T4 = mesh.dd[4]
    w_vol = float(
        sum(
            math.sqrt(float(np.linalg.det(np.tensordot(s0[row[row >= mesh.N]], T4, axes=1)))) / math.factorial(5)
            for row in mesh.ix[5][: mesh.nt[5]]
        )
    )
    finite_t = []
    for tv in (0.05, 0.15, 0.25, 0.30, 0.35, 0.40, 0.50, 1.0, 2.0, 5.0, 10.0, 50.0, 200.0):
        s = s0.copy()
        s[: mesh.N] += tv * tv
        out = mesh.actions_and_grad(s, kappa=0.50)
        Sr, Sf = float(out["S_regge"]), float(out["S_fan"])
        finite_t.append({"t": tv, "S_regge": Sr, "S_fan": Sf, "S_tot": Sr + 0.5 * Sf, "S_tot_over_t": (Sr + 0.5 * Sf) / tv})

    def _outward_iv(x) -> dict:
        # Preserve rigorous enclosure when exporting to IEEE-754 float64 via directed outward rounding
        lo_f = math.nextafter(float(x.a), -math.inf)
        hi_f = math.nextafter(float(x.b), +math.inf)
        return {"lo_outward": lo_f, "hi_outward": hi_f, "lo_str": str(x.a), "hi_str": str(x.b)}

    # Verify outer bounds directly inside mpmath.iv (no premature float truncation)
    s_encl_ok = bool(S_iv.a > iv.mpf("-45.675043") and S_iv.b < iv.mpf("-45.675041"))
    k_encl_ok = bool(kap_thr.a > iv.mpf("4.5585") and kap_thr.b < iv.mpf("4.5587"))
    r_out, f_out, s_out, k_out = _outward_iv(R_iv), _outward_iv(F_iv), _outward_iv(S_iv), _outward_iv(kap_thr)
    s_mid = 0.5 * (s_out["lo_outward"] + s_out["hi_outward"])
    barrier_peak = max(r["S_tot"] for r in finite_t if r["t"] <= 0.35)
    t200 = finite_t[-1]["S_tot_over_t"]

    ok = bool(
        s_encl_ok
        and k_encl_ok
        and abs(t200 - s_mid) < 0.6
        and barrier_peak > 0.005
        and next(r["S_tot"] for r in finite_t if r["t"] == 0.40) < 0.0
    )
    return {
        "pass": ok,
        "interval_R": r_out,
        "interval_F": f_out,
        "interval_R_plus_05F": s_out,
        "ray_kappa_threshold": k_out,
        "link_volume_slope": w_vol,
        "volume_coeff_threshold": float(-s_mid / w_vol),
        "sampled_barrier_peak_t030": barrier_peak,
        "finite_t_rows": finite_t,
    }


# =============================================================================
# GATE 3: BOUNDED CUTOFF COLLAPSE, PACKING NO-GO, & NONLINEAR 4-LAYER GRAM
# =============================================================================


def run_gate3_bounded_spike_packing_and_nonlinear_mirror(mesh: s16n.StarFanMesh) -> dict:
    """Gate 3A: Bounded-domain cutoff collapse; Gate 3B: Local packing no-go vs 5D EH
    gamma_5=1/2; Gate 3C: Direct nonlinear multi-state 4-layer mirror Gram K_4 = B^T B."""
    s0 = mesh.lengths()
    mesh.freeze(s0)

    # 3A: Graded boundary-layer composite Gauss-Legendre (n=32 vs n=64 per panel, split explicitly
    # at exact tail boundaries) 1D-ray real Euclidean Boltzmann expectations (measures d_lam and dt)
    gl_cache = {n_g: np.polynomial.legendre.leggauss(n_g) for n_g in (32, 64)}

    def _S_conf(lm: float) -> float:
        o = mesh.actions_and_grad(np.r_[s0[: mesh.N] * (1.0 + lm), s0[mesh.N :]], kappa=0.50)
        return float(o["S_regge"] + 0.5 * o["S_fan"])

    def _S_spike(tv: float) -> float:
        o = mesh.actions_and_grad(np.r_[s0[: mesh.N] + tv * tv, s0[mesh.N :]], kappa=0.50)
        return float(o["S_regge"] + 0.5 * o["S_fan"])

    def _eval_graded_panels(fn, knots: list[float], tail_panel_indices: set[int], beta_list: tuple[float, ...], abs_x: bool) -> tuple[float, dict, float]:
        # Evaluate S(x) ONCE on n=32 and n=64 panel grids, then compute exact expectations across all beta_G
        panel_data = {}
        s_min = float("inf")
        for n_g in (32, 64):
            xg, wg = gl_cache[n_g]
            p_list = []
            for p_i in range(len(knots) - 1):
                a_p, b_p = knots[p_i], knots[p_i + 1]
                mid_p, half_p = 0.5 * (a_p + b_p), 0.5 * (b_p - a_p)
                xs = mid_p + half_p * xg
                ws = half_p * wg
                sv = np.array([fn(float(xv)) for xv in xs], dtype=float)
                s_min = min(s_min, float(sv.min()))
                p_list.append((xs, ws, sv, p_i in tail_panel_indices))
            panel_data[n_g] = p_list
        s_min = min(s_min, fn(knots[0]), fn(knots[-1]))
        by_b = {}
        max_diff = 0.0
        for bG in beta_list:
            res_n = {}
            for n_g in (32, 64):
                Z = M = P = 0.0
                for xs, ws, sv, is_tail in panel_data[n_g]:
                    wt = np.exp(-bG * (sv - s_min)) * ws
                    Z += float(np.sum(wt))
                    M += float(np.sum((np.abs(xs) if abs_x else xs) * wt))
                    if is_tail:
                        P += float(np.sum(wt))
                res_n[n_g] = (M / Z, P / Z)
            mean_64, p_64 = res_n[64]
            mean_32, p_32 = res_n[32]
            diff = max(abs(mean_64 - mean_32), abs(p_64 - p_32))
            max_diff = max(max_diff, diff)
            by_b[str(int(bG))] = (mean_64, p_64, diff)
        return s_min, by_b, max_diff

    def _fan_closure_gap(lm: float) -> float:
        s_v = np.r_[s0[: mesh.N] * (1.0 + lm), s0[mesh.N :]]
        yy = {d: np.concatenate((mesh.local(s_v, d, 0, mesh.nt[d])[0], mesh.base[d])) for d in (2, 3, 4, 5)}
        alpha, theta = yy[4], yy[5]
        K_v = np.zeros(2 * len(yy[3]) + 1)
        np.add.at(K_v, mesh.cidx, theta)
        bend_v = math.pi - K_v[:-1]
        mx = -1.0
        for k_g, (ii_g, ia_g, ib_g) in mesh.groups.items():
            th_g = alpha.ravel()[ia_g]
            be_g = bend_v[ib_g]
            xv = np.ones(len(ii_g))
            yv = np.zeros(len(ii_g))
            zv = np.zeros(len(ii_g))
            for i_s in range(k_g - 1):
                t_a = th_g[:, i_s]
                b_a = be_g[:, i_s] if i_s > 0 else np.zeros(len(ii_g))
                ct, st = np.cos(t_a), np.sin(t_a)
                cb, sb = np.cos(b_a), np.sin(b_a)
                uv = cb * yv + sb * zv
                zv = -sb * yv + cb * zv
                xv, yv = ct * xv + st * uv, -st * xv + ct * uv
            mx = max(mx, float(np.max(np.abs(xv))))
        return 1.0 - mx

    # Locate the exact arccos(x=1) fan-closure fold cusp inside [-0.50, -0.485] so composite GL panels
    # stay C^inf smooth on every sub-interval (and never evaluate on the fold knot itself)
    fold_res = minimize_scalar(_fan_closure_gap, bounds=(-0.493, -0.490), method="bounded", options={"xatol": 1e-14})
    lm_fold = float(fold_res.x)

    c2_conf_fd001 = 0.5 * (_S_conf(0.01) + _S_conf(-0.01)) / (0.01 ** 2)
    max_quad_discrepancy = 0.0

    conformal_box = []
    for a_box in (0.10, 0.20, 0.50):
        # Graded boundary-layer panels explicitly split at -0.8*a_box, 0.0 (|lam| cusp), +0.8*a_box,
        # and at lm_fold when inside (-a_box, a_box)
        raw_knots = [
            -a_box, -0.995 * a_box, -0.97 * a_box, -0.90 * a_box, -0.80 * a_box,
            -0.40 * a_box, 0.0, 0.40 * a_box,
            0.80 * a_box, 0.90 * a_box, 0.97 * a_box, 0.995 * a_box, a_box,
        ]
        if -a_box < lm_fold < a_box:
            raw_knots.append(lm_fold)
        knots_c = sorted(raw_knots)
        tail_idx_c = {
            p_i for p_i in range(len(knots_c) - 1) if abs(0.5 * (knots_c[p_i] + knots_c[p_i + 1])) > 0.80 * a_box
        }
        S_min_c, by_b_raw, qd = _eval_graded_panels(_S_conf, knots_c, tail_idx_c, (1.0, 10.0, 100.0), abs_x=True)
        max_quad_discrepancy = max(max_quad_discrepancy, qd)
        b_rows = {
            bk: {"mean_abs_lam": m_v, "ratio_to_wall": m_v / a_box, "P_near_wall_gt_0p8a": p_v, "gl32_vs_gl64_err": d_v}
            for bk, (m_v, p_v, d_v) in by_b_raw.items()
        }
        conformal_box.append({"a_box": a_box, "S_min": S_min_c, "c2_fd_step0p01": c2_conf_fd001, "by_beta_G": b_rows})

    spike_box = []
    for tmax in (1.0, 2.0, 5.0):
        knots_s = [0.0, 0.90 * tmax, 0.97 * tmax, 0.995 * tmax, 0.999 * tmax, tmax]
        tail_idx_s = {1, 2, 3, 4}
        S_min_s, by_b_raw, qd = _eval_graded_panels(_S_spike, knots_s, tail_idx_s, (1.0, 10.0), abs_x=False)
        max_quad_discrepancy = max(max_quad_discrepancy, qd)
        b_rows = {
            bk: {"mean_t": m_v, "ratio_to_wall": m_v / tmax, "P_near_wall_gt_0p9tmax": p_v, "gl32_vs_gl64_err": d_v}
            for bk, (m_v, p_v, d_v) in by_b_raw.items()
        }
        spike_box.append({"t_max": tmax, "S_min": S_min_s, "by_beta_G": b_rows})

    # 3B: Local packing potential no-go vs 5D EH gamma_5=1/2
    F5, T5 = mesh.dd[5]
    ix5 = mesh.ix[5][: mesh.nt[5]]
    G5_0 = (s0[ix5] @ T5.reshape(-1, 25)).reshape(-1, 5, 5)
    v5_0 = np.sqrt(np.linalg.det(G5_0)) / math.factorial(5)
    g5_inv = np.linalg.inv(G5_0)
    dV_loc = (0.5 * v5_0)[:, None] * (g5_inv.reshape(len(v5_0), -1) @ T5.reshape(-1, 25).T)
    J_V = np.zeros((mesh.nt[5], mesh.N))
    for i in range(mesh.nt[5]):
        for j, e in enumerate(ix5[i]):
            if e < mesh.N:
                J_V[i, e] += dV_loc[i, j]
    grad_V5_flat = np.sum(J_V, axis=0)
    H_Vsq_star = J_V.T @ J_V

    H_RF_star = np.zeros((mesh.N, mesh.N))
    for j in range(mesh.N):
        hc = s0.astype(complex)
        hc[j] += 1j * 1e-18
        H_RF_star[:, j] = mesh.actions_and_grad(hc, kappa=0.50)["grad"].imag / 1e-18
    H_RF_star = 0.5 * (H_RF_star + H_RF_star.T)
    ev_star, U_star = np.linalg.eigh(H_RF_star)
    c_vec = s0[: mesh.N]
    ov_conf = float(abs(c_vec @ U_star[:, 0]) / norm(c_vec))
    c2_crit = float(-ev_star[0])
    # Exact threshold lam_V where min eig(H_RF_star + lam_V * H_Vsq_star) crosses 0
    lo_lv, hi_lv = 0.0, 20000.0
    for _ in range(40):
        mid_lv = 0.5 * (lo_lv + hi_lv)
        if float(eigvalsh(H_RF_star + mid_lv * H_Vsq_star)[0]) > 0.0:
            hi_lv = mid_lv
        else:
            lo_lv = mid_lv
    lam_V_crit = hi_lv
    j_v_diffeo_norm = float(norm(J_V @ mesh.V))

    # Impact of (c2/2)*sum(ds^2) on planar periodic Bloch 5D EH & static Newtonian response at TWO momenta
    # q=(0, 0.01, 0, 0, 0) and q=(0, 0.02, 0, 0, 0), using the EXACT S16N conventions (phi = B_sc @ q,
    # action-density division by det_sc = 2*|det B|, edge-integrated sinc factor, and full 15-dim solve
    # retaining lifted gauge modes when c2 > 0).
    B_5 = s16n._skew_basis_5d()
    bo_pl = s16n.build_periodic_bloch_terms(B_5, 0.0, 0, 1)
    B_sc = B_5.copy()
    B_sc[1] *= 2.0
    det_sc = abs(float(np.linalg.det(B_sc)))

    def eval_pack_bloch(qv_in: np.ndarray, c2_val: float) -> dict:
        phi = B_sc @ qv_in
        H = np.zeros((62, 62), dtype=complex)
        for name, coef in (("odd_t", 1.0), ("fan_t", 0.50)):
            for sh, M in bo_pl[name].items():
                H += M * (coef * np.exp(1j * float(np.dot(sh, phi))))
        H = _sym(H) / det_sc
        P_met = np.zeros((62, 15), dtype=complex)
        V_g = np.zeros((62, 10), dtype=complex)
        for a in range(2):
            z_u = (0, a, 0, 0, 0)
            xu = bo_pl["pos_fn"](z_u)
            for i in range(31):
                z_v = tuple(z_u[m] + int(s16n.EDGE_TYPES[i, m]) for m in range(5))
                xv = bo_pl["pos_fn"](z_v)
                dx = xv - xu
                s_q = float(dx @ qv_in)
                fac = np.exp(1j * float(xu @ qv_in)) * np.sinc(s_q / (2.0 * math.pi)) * np.exp(0.5j * s_q)
                row = 31 * a + i
                P_met[row, :] = fac * np.einsum("i,j,bij->b", dx, dx, s16n.SYM_BASES_5D)
                b_v = z_v[1] & 1
                cell_v = (z_v[0], z_v[1] >> 1, z_v[2], z_v[3], z_v[4])
                V_g[row, 5 * b_v : 5 * b_v + 5] += 2.0 * np.exp(1j * float(np.dot(cell_v, phi))) * dx
                V_g[row, 5 * a : 5 * a + 5] -= 2.0 * dx
        H_tot = H + (c2_val / det_sc) * np.eye(62)
        ward_c = float(norm(H_tot @ V_g) / (norm(H_tot) * norm(V_g)))
        w_n = float(norm(qv_in))
        n_h = qv_in / w_n
        tr_m = np.eye(5) - np.outer(n_h, n_h)
        T0_m = np.array([[np.trace(tr_m @ a @ tr_m @ b) - np.trace(tr_m @ a) * np.trace(tr_m @ b) for a in s16n.SYM_BASES_5D] for b in s16n.SYM_BASES_5D], dtype=float)
        div_o = np.einsum("kij,j->ik", s16n.SYM_BASES_5D, qv_in)
        _, _, Vt_o = np.linalg.svd(div_o, full_matrices=True)
        Q_c = Vt_o[5:].T
        t00_v = np.zeros(15, dtype=complex)
        t00_v[0] = 1.0
        P_pp = np.eye(5) - np.outer(n_h, n_h)
        P_pp[0, 0] = 0.0
        if c2_val == 0.0:
            U_a, svs, _ = np.linalg.svd(np.hstack([P_met, V_g]))
            U_m = U_a[:, int((svs > 1e-10).sum()) :]
            H_mm = _sym(U_m.conj().T @ H_tot @ U_m)
            Z_mp = U_m.conj().T @ H_tot @ P_met
            h_eff = _sym(P_met.conj().T @ H_tot @ P_met - Z_mp.conj().T @ np.linalg.solve(H_mm, Z_mp))
            H0_c = h_eff * 4.0 / (w_n * w_n)
            K_c = _sym(Q_c.T @ H0_c @ Q_c)
            h_resp = Q_c @ np.linalg.solve(K_c, Q_c.T @ t00_v)
            long_frac = 0.0
        else:
            # Gauge invariance is broken: eliminate the 47-dim complement of P_met (retaining lifted gauge modes)
            # and solve the full 15-dim metric response H0_c @ h_resp = t00 without dropping longitudinal mixing.
            Q_a, _ = np.linalg.qr(P_met, mode="complete")
            U_m = Q_a[:, 15:]
            H_mm = _sym(U_m.conj().T @ H_tot @ U_m)
            Z_mp = U_m.conj().T @ H_tot @ P_met
            h_eff = _sym(P_met.conj().T @ H_tot @ P_met - Z_mp.conj().T @ np.linalg.solve(H_mm, Z_mp))
            H0_c = h_eff * 4.0 / (w_n * w_n)
            h_resp = np.linalg.solve(H0_c, t00_v)
            long_frac = float(norm(h_resp - Q_c @ (Q_c.T @ h_resp)) / norm(h_resp))
        h_mat = np.einsum("k,kij->ij", h_resp.real, s16n.SYM_BASES_5D)
        h00 = float(h_mat[0, 0])
        h_perp = float(np.trace(P_pp @ h_mat) / 3.0)
        return {
            "c2": c2_val,
            "ward_err": ward_c,
            "rel_EH": float(norm(H0_c - T0_m) / norm(T0_m)),
            "gamma_5": float(-h_perp / h00),
            "h00_scaled": h00,
            "h00_phys": float(h00 * 4.0 / (w_n * w_n)),
            "longitudinal_frac": long_frac,
        }

    q01 = np.array([0.0, 0.01, 0.0, 0.0, 0.0])
    q02 = np.array([0.0, 0.02, 0.0, 0.0, 0.0])
    base_eh_01 = s16n._macro_eh_and_newtonian(B_5, bo_pl, q01, kap=0.50)
    base_eh_02 = s16n._macro_eh_and_newtonian(B_5, bo_pl, q02, kap=0.50)
    cal_01 = eval_pack_bloch(q01, 0.0)
    cal_02 = eval_pack_bloch(q02, 0.0)
    c2_zero_calib_err = max(
        abs(cal_01["rel_EH"] - base_eh_01["rel_EH"]),
        abs(cal_01["gamma_5"] - base_eh_01["static_newtonian"]["gamma_5"]),
        abs(cal_02["rel_EH"] - base_eh_02["rel_EH"]),
        abs(cal_02["gamma_5"] - base_eh_02["static_newtonian"]["gamma_5"]),
    )
    packing_eh_by_q = {}
    for q_lbl, q_vec, cal_ref in (("q_0p01", q01, cal_01), ("q_0p02", q02, cal_02)):
        rows_q = {"c2_0_calib": cal_ref}
        for lbl, c2_v in (("c2_1e-4", 1e-4), ("c2_1e-2", 1e-2), ("c2_crit_0p3706", c2_crit)):
            r_c = eval_pack_bloch(q_vec, c2_v)
            r_c["h00_suppression_vs_c2_0"] = float(cal_ref["h00_phys"] / r_c["h00_phys"])
            rows_q[lbl] = r_c
        packing_eh_by_q[q_lbl] = rows_q
    massless_q2_ratio = float(cal_02["h00_phys"] / cal_01["h00_phys"])
    massive_crit_q2_ratio = float(
        packing_eh_by_q["q_0p02"]["c2_crit_0p3706"]["h00_phys"]
        / packing_eh_by_q["q_0p01"]["c2_crit_0p3706"]["h00_phys"]
    )

    # Quartic potential c4/4 * sum((s_e - s_{e,0})^4): exact 0 quadratic shift, Mexican-hat double well!
    # Along conformal ray s_spoke*(1+lam), ds4 = sum(s0[:62]^4) * lam^4 = 201.9 * lam^4 while S_RF ~ -12.266 * lam^2!
    s4_sum = float(np.sum(s0[: mesh.N] ** 4))
    c4_test = 10.0
    lams_q = np.linspace(0.0, 0.25, 101)
    S_q4 = np.array(
        [
            float((lambda o: o["S_regge"] + 0.5 * o["S_fan"])(mesh.actions_and_grad(np.r_[s0[: mesh.N] * (1.0 + lm), s0[mesh.N :]], kappa=0.50)))
            + 0.25 * c4_test * s4_sum * (lm ** 4)
            for lm in lams_q
        ]
    )
    i_min_q4 = int(np.argmin(S_q4))

    # 3C: Direct nonlinear multi-state 4-layer mirror Gram K_4 = B^T B & constraint regeneration
    layers_e = np.array([[s16n._decode_vertex(v)[0] for v in e] for e in mesh.allE[: mesh.N]])
    idx_down = np.where(np.min(layers_e, axis=1) == -1)[0]
    idx_same = np.where((layers_e[:, 0] == 0) & (layers_e[:, 1] == 0))[0]
    idx_up = np.where(np.max(layers_e, axis=1) == +1)[0]

    v_map_inv = {}
    for i, e in enumerate(mesh.allE[: mesh.N]):
        c0 = tuple(-x for x in s16n._decode_vertex(e[0]))
        c1 = tuple(-x for x in s16n._decode_vertex(e[1]))
        e_inv = tuple(sorted((s16n._encode_vertex(c0), s16n._encode_vertex(c1))))
        v_map_inv[i] = mesh.allE.index(e_inv)
    perm_inv = np.array([v_map_inv[i] for i in range(mesh.N)], dtype=int)

    def eval_lin_and_sine(s_vec: np.ndarray) -> tuple[float, float]:
        out = mesh.actions_and_grad(s_vec, kappa=0.50)
        S_lin_fan = float(out["S_regge"] + 0.5 * out["S_fan"])
        v_loc3, _ = mesh.local(s_vec, 3, 0, mesh.nt[3])
        v_loc5, _ = mesh.local(s_vec, 5, 0, mesh.nt[5])
        V = np.concatenate((v_loc3, mesh.base[3]))
        theta = np.concatenate((v_loc5, mesh.base[5]))
        H_sum = np.zeros(len(V) + 1)
        np.add.at(H_sum, mesh.hidx, theta)
        D = 2.0 * math.pi - H_sum[:-1]
        S_sine_fan = float(-V @ np.sin(D) + 0.5 * out["S_fan"])
        return S_lin_fan, S_sine_fan

    dx_down = np.zeros(len(s0))
    dx_down[idx_down] = 0.08 * np.sin(np.arange(1, len(idx_down) + 1) * 1.3)
    dx_up = np.zeros(len(s0))
    dx_up[idx_up] = 0.08 * np.cos(np.arange(1, len(idx_up) + 1) * 1.7)
    dx_same = np.zeros(len(s0))
    dx_same[idx_same] = 0.05 * np.sin(np.arange(1, len(idx_same) + 1) * 0.9)
    a00, b00 = eval_lin_and_sine(s0 + dx_same)
    ad0, bd0 = eval_lin_and_sine(s0 + dx_same + dx_down)
    a0u, b0u = eval_lin_and_sine(s0 + dx_same + dx_up)
    adu, bdu = eval_lin_and_sine(s0 + dx_same + dx_down + dx_up)
    cross_lin = (adu - a00) - ((ad0 - a00) + (a0u - a00))
    cross_sine = (bdu - b00) - ((bd0 - b00) + (b0u - b00))

    M_st, Q_mid, beta_t = 6, 9, 2.0
    D_states = np.zeros((M_st, len(s0)))
    for a_i in range(1, M_st):
        D_states[a_i, idx_down] = 0.04 * (a_i / 3.0) * np.sin((a_i + 1) * np.arange(1, len(idx_down) + 1) * 0.7)
    M_states = np.zeros((Q_mid, len(s0)))
    for q_i in range(1, Q_mid):
        raw = np.zeros(mesh.N)
        raw[idx_same] = 0.03 * ((q_i - 4.5) / 4.5) * np.cos((q_i + 1) * np.arange(1, len(idx_same) + 1) * 0.5)
        M_states[q_i, : mesh.N] = 0.5 * (raw + raw[perm_inv])

    K_lin_dir = np.zeros((M_st, M_st))
    K_sine_dir = np.zeros((M_st, M_st))
    K_mism_dir = np.zeros((M_st, M_st))
    B_lin = np.zeros((Q_mid, M_st))
    B_sine = np.zeros((Q_mid, M_st))
    for q_i in range(Q_mid):
        s0l, s0s = eval_lin_and_sine(s0 + M_states[q_i])
        for a_i in range(M_st):
            sl, ss = eval_lin_and_sine(s0 + M_states[q_i] + D_states[a_i])
            B_lin[q_i, a_i] = math.exp(-beta_t * (sl - s0l))
            B_sine[q_i, a_i] = math.exp(-beta_t * (ss - s0s))
        for a_i in range(M_st):
            for b_i in range(M_st):
                up_b = np.zeros(len(s0))
                up_b[: mesh.N] = D_states[b_i, perm_inv]
                sl, ss = eval_lin_and_sine(s0 + M_states[q_i] + D_states[a_i] + up_b)
                K_lin_dir[a_i, b_i] += math.exp(-beta_t * (sl - s0l))
                K_sine_dir[a_i, b_i] += math.exp(-beta_t * (ss - s0s))
                up_bad = np.zeros(len(s0))
                up_bad[idx_up] = np.roll(up_b[idx_up], 3)
                sl_bad, _ = eval_lin_and_sine(s0 + M_states[q_i] + D_states[a_i] + up_bad)
                K_mism_dir[a_i, b_i] += math.exp(-beta_t * (sl_bad - s0l))

    K_lin_gram = B_lin.T @ B_lin
    K_sine_gram = B_sine.T @ B_sine
    # Flat-vs-deformed state mixing diagnostic (P_flat = |e_0><e_0| on the 6-state basis)
    P_flat = np.zeros((M_st, M_st))
    P_flat[0, 0] = 1.0
    flat_deformed_mixing = float(norm((np.eye(M_st) - P_flat) @ K_lin_dir @ P_flat) / norm(K_lin_dir))
    # Finite-amplitude ambient Euclidean normal-displacement flatness control (moving the central vertex
    # in flat R^5 preserves exact flatness, so S_regge + 0.5*S_fan must vanish to numerical roundoff)
    s_n005 = mesh.lengths(shift=np.array([0.05, 0.0, 0.0, 0.0, 0.0]))
    o_n005 = mesh.actions_and_grad(s_n005, kappa=0.50)
    normal_shift_flatness_err = float(abs(o_n005["S_regge"] + 0.5 * o_n005["S_fan"]))

    ok = bool(
        c2_conf_fd001 < -12.0
        and max_quad_discrepancy < 1e-8
        and conformal_box[0]["by_beta_G"]["100"]["ratio_to_wall"] > 0.90
        and spike_box[0]["by_beta_G"]["10"]["ratio_to_wall"] > 0.98
        and float(norm(grad_V5_flat)) > 0.1
        and j_v_diffeo_norm > 0.1
        and c2_zero_calib_err < 1e-12
        and abs(massless_q2_ratio - 0.25) < 1e-3
        and abs(massive_crit_q2_ratio - 1.0) < 1e-3
        and packing_eh_by_q["q_0p01"]["c2_crit_0p3706"]["rel_EH"] > 1e5
        and abs(packing_eh_by_q["q_0p01"]["c2_crit_0p3706"]["gamma_5"] - 0.5) > 0.3
        and float(S_q4[i_min_q4]) < -0.005
        and float(lams_q[i_min_q4]) > 0.05
        and abs(cross_lin) < 1e-13
        and float(norm(K_lin_dir - K_lin_gram)) < 1e-11
        and float(eigvalsh(_sym(K_lin_dir))[0]) > 0.0
        and normal_shift_flatness_err < 1e-11
    )
    return {
        "pass": ok,
        "gate3a_cutoff_collapse": {
            "scope_note": (
                "Graded boundary-layer composite Gauss-Legendre (n=32 vs n=64 per panel, split explicitly at tail "
                "boundaries) 1D-ray real Euclidean Boltzmann expectations (measures d_lam and dt) at fixed flat exterior "
                "(not full 62D path integrals)."
            ),
            "max_gl32_vs_gl64_err": float(max_quad_discrepancy),
            "fan_fold_cusp_lam": lm_fold,
            "conformal_box": conformal_box,
            "spike_box": spike_box,
        },
        "gate3b_packing_nogo": {
            "scope_note": (
                "Single-star thresholds for (lam_V/2) sum(V_5-V_{5,0})^2, (c2/2) sum(ds^2), and (c4/4) sum(ds^4); "
                "periodic Bloch 5D EH / static Newtonian response (exact S16N conventions, full 15-dim solve retaining "
                "lifted gauge modes at q=0.01 and q=0.02) is evaluated for quadratic edge packing (c2/2) sum(ds^2) only."
            ),
            "single_star_conformal_eig": float(ev_star[0]),
            "conformal_overlap_s0": ov_conf,
            "linear_V5_flat_grad_norm": float(norm(grad_V5_flat)),
            "quad_V5_crit_lam_V": lam_V_crit,
            "quad_V5_diffeo_violation": j_v_diffeo_norm,
            "quad_edge_crit_c2": c2_crit,
            "c2_zero_s16n_calib_err": float(c2_zero_calib_err),
            "massless_h00_q02_over_q01": massless_q2_ratio,
            "c2_crit_h00_q02_over_q01": massive_crit_q2_ratio,
            "quad_edge_eh_by_q": packing_eh_by_q,
            "quartic_edge_c4_10_mexican_hat": {
                "c4": c4_test,
                "lam_min": float(lams_q[i_min_q4]),
                "S_min": float(S_q4[i_min_q4]),
                "leaves_flat_unstable": bool(S_q4[i_min_q4] < -0.005),
            },
        },
        "gate3c_nonlinear_4layer_mirror": {
            "scope_note": (
                "Finite-state 2-slab mirror Gram K_4 = B^T B on the single-vertex 720-simplex StarFanMesh "
                "(M=6 bounded lower-slab deformations, Q=9 distinct inversion-invariant middle-slice states, fixed flat exterior)."
            ),
            "n_distinct_middle_states": int(len({tuple(np.round(row[: mesh.N], 12)) for row in M_states})),
            "inversion_maps_down_to_up": bool(set(perm_inv[idx_down]) == set(idx_up)),
            "cross_slab_residual_lin_fan": float(cross_lin),
            "cross_slab_residual_sine_fan": float(cross_sine),
            "lin_fan_gram_err": float(norm(K_lin_dir - K_lin_gram)),
            "lin_fan_min_eig": float(eigvalsh(_sym(K_lin_dir))[0]),
            "lin_fan_flat_vs_deformed_mixing": flat_deformed_mixing,
            "normal_shift_0p05_flatness_control_err": normal_shift_flatness_err,
            "sine_fan_gram_err": float(norm(K_sine_dir - K_sine_gram)),
            "sine_fan_min_eig": float(eigvalsh(_sym(K_sine_dir))[0]),
            "mismatched_asym": float(norm(K_mism_dir - K_mism_dir.T)),
            "mismatched_min_eig_sym": float(eigvalsh(_sym(K_mism_dir))[0]),
        },
    }


# =============================================================================
# GATE 4: PAIRED CONSISTENCY, SENSITIVITY, & MUST-FAIL CONTROLS
# =============================================================================


def run_gate4_controls(g1a: dict, g1c: dict, g3: dict) -> dict:
    r_mid = 0.5 * (g1c["interval_R"]["lo_outward"] + g1c["interval_R"]["hi_outward"])
    f_mid = 0.5 * (g1c["interval_F"]["lo_outward"] + g1c["interval_F"]["hi_outward"])
    slope_k05 = r_mid + 0.50 * f_mid
    slope_k50 = r_mid + 5.00 * f_mid
    m_c = g3["gate3c_nonlinear_4layer_mirror"]
    exact_m4 = g1a["exact_min4"]
    max_bordered_rel = max(abs(r["bordered_min_DstarD"] - exact_m4) / exact_m4 for r in g1a["bordered_by_npt"].values())

    checks = {
        "mirrorcheck_bordered_DstarD_matches_reduced_min4": bool(
            max_bordered_rel < 1e-3 and all(r["bordered_ward_err"] < 1e-12 for r in g1a["bordered_by_npt"].values())
        ),
        "common_convention_c2_zero_5d_eh_calib": g3["gate3b_packing_nogo"]["c2_zero_s16n_calib_err"] < 1e-12,
        "graded_gl32_vs_gl64_converged": g3["gate3a_cutoff_collapse"]["max_gl32_vs_gl64_err"] < 1e-10,
        "normal_shift_ambient_flatness_control": m_c["normal_shift_0p05_flatness_control_err"] < 1e-11,
        "spike_kappa_5p0_ray_sign_flip": bool(slope_k05 < -45.0 and slope_k50 > +4.0),
        "must_fail_pure_sine_cross_slab": abs(m_c["cross_slab_residual_sine_fan"]) > 1e-4,
        "must_fail_pure_sine_negative_mirror_gram": m_c["sine_fan_min_eig"] < -1e-4,
        "must_fail_mismatched_shift_negative_sym": m_c["mismatched_min_eig_sym"] < -1e-4 and m_c["mismatched_asym"] > 0.5,
    }
    return {
        "pass": all(checks.values()),
        "checks": checks,
        "bordered_vs_reduced_min4_max_rel_err": float(max_bordered_rel),
        "spike_slope_kap050": slope_k05,
        "spike_slope_kap500": slope_k50,
    }


def main() -> None:
    t0 = time.time()
    mesh = s16n.StarFanMesh()
    g1a = run_gate1a_mirrorcheck()
    t1 = time.time()
    g1b, g2 = run_gate1b_and_gate2_curved_tube(mesh)
    t2 = time.time()
    g1c = run_gate1c_spike_and_interval(mesh)
    t3 = time.time()
    g3 = run_gate3_bounded_spike_packing_and_nonlinear_mirror(mesh)
    t4 = time.time()
    g4 = run_gate4_controls(g1a, g1c, g3)
    t5 = time.time()

    all_pass = bool(g1a["pass"] and g1b["pass"] and g1c["pass"] and g2["pass"] and g3["pass"] and g4["pass"])
    report = {
        "sprint": "Tier-1 Sprint 17N",
        "elapsed_s": t5 - t0,
        "timings_s": {
            "gate1a_mirrorcheck": t1 - t0,
            "gate1b_and_gate2_curved_tube": t2 - t1,
            "gate1c_spike_interval": t3 - t2,
            "gate3_bounded_packing_nonlinear_mirror": t4 - t3,
            "gate4_controls": t5 - t4,
        },
        "all_pass": all_pass,
        "gate1a_mirrorcheck": g1a,
        "gate1b_tube": g1b,
        "gate1c_spike": g1c,
        "gate2_curved_interior": g2,
        "gate3_bounded_packing_and_nonlinear_mirror": g3,
        "gate4_controls": g4,
    }
    RESULTS_PATH.parent.mkdir(parents=True, exist_ok=True)
    RESULTS_PATH.write_text(json.dumps(report, indent=2) + "\n")
    print(f"S17N ALL_PASS={all_pass} elapsed={t5 - t0:.2f}s")
    print(
        f"  G1A={g1a['pass']} (min4={g1a['exact_min4']:.3e})"
        f" G1B={g1b['pass']} (s_max_pin={g1b['curved_pinned']['0.004']['s_max']:.4f})"
        f" G1C={g1c['pass']} (spike={g1c['interval_R_plus_05F']['lo_outward']:.6f})"
    )
    print(
        f"  G2={g2['pass']} (1col_unp_slide={g2['gate2b_unpinned_1col']['0.004']['max_abs_dL_free_vs_pin']:.5f},"
        f" s_max_1col={g2['gate2b_unpinned_1col']['0.004']['s_max']:.4f},"
        f" s_max_2col={g2['gate2c_widened_2col_unpinned']['by_eps']['0.004']['s_max_top3'][0]:.4f})"
    )
    print(
        f"  G3={g3['pass']} (c2_crit_gamma5={g3['gate3b_packing_nogo']['quad_edge_eh_by_q']['q_0p01']['c2_crit_0p3706']['gamma_5']:.4f},"
        f" quad_err={g3['gate3a_cutoff_collapse']['max_gl32_vs_gl64_err']:.2e},"
        f" K4_lin_err={g3['gate3c_nonlinear_4layer_mirror']['lin_fan_gram_err']:.2e},"
        f" K4_sine_min={g3['gate3c_nonlinear_4layer_mirror']['sine_fan_min_eig']:+.2e})"
        f" G4={g4['pass']}"
    )
    if not all_pass:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
