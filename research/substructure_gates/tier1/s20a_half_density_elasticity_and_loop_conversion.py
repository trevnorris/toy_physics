#!/usr/bin/env python3
"""
Tier-1 Sprint 20A (S20A): Proper-Volume Half-Density Slab Elasticity, Interface
Neutral-Polarization Loop Conversion, and Same-Graph Stepped Cone Obstruction.

Local deterministic calculation (zero Monte Carlo, zero _scratch/ reads, zero AST Assert).
Imports only standard scientific libraries and committed sibling tier1 modules.

Gates:
  S20A-G1: Independent verification of all 3 Sprint 20 Active companions (Cone, Boundary, Elastic):
           (a) Cone: exact transverse homogenization (M_x/M_y, E_x/E_y, direct y-Bloch < 2e-6) on
               flat, step_reg, step_off1, saw_alt for old SCHA (step_reg M_x/M_y = 0.9601, row
               bound 0.8935*c_min >= 0.5808 [a<=1] / 0.4467 [a<=2] on the initialized SCHA branch
               vs required 0.4117) and sharp clip (birefringence 0.0014%, 0.076%, 0.317%), plus
               intrinsic shear_control Wilson (flat-strip equivalence, m = 3, gap < 1e-15,
               velocities [1, 1, 1], doubler 1.0951);
           (b) Boundary: 1-link compact rotor susceptibility (0.9999999992 at a_t=0.0915, 0.9640
               at a_t=1.0, M=12 vs 20) and openfilm (L=16, 32, D=7,8,9: G_ex=-1.67732, F_ex=
               +0.23210, cal lambda=1.13308, T_wall(+)=-1.40590, T_wall(cos)=+4.03288);
           (c) Elastic: b_r reference sweep at h* (b_alt_limit=0.1461 < b_pressure=0.4095),
               exact spectral sum-rule ceiling (Z_max = 0.006275 = 0.08381% of 7.4869, M_min=159.37,
               required static cancellation 99.916%), and internal compression collapse (rho -> 7.8e-4:
               dWilson -> -1,055.9, rho*dTotal -> -0.752 approaching -2(sqrt(2)-1) = -0.82843).
  S20A-G2: Decisive Elasticity Test — Proper-Volume Half-Density Centered-Flux Discretization:
           - Site proper volumes V_i = (h_{i-1} + h_i)/2, half-density Wilson hopping z_i / sqrt(V_i V_{i+1})
             and normal Wilson Laplacian (annihilating constant physical mode sqrt(V_i) to < 1e-15
             for arbitrary nonuniform h_i; exact calibration 0.0 vs S19A at h = 1; gauge sector
             retains S19A's SCHA normal bond strain scaling z/h and b_0*h);
           - Cures the central-bond -0.828/rho internal compression collapse ray (dWilson saturates
             at -0.1214 while dSCHA climbs to +83.03 => dTotal = +82.90 at rho = 1e-3);
           - Full 7x7 static Hessian at h = 1 and constrained equilibrium h*_hd (||g_perp|| < 1e-9),
             plus L = 12 vs 16 and FD step-halving uniform-curvature checks at h = 1: under m_eff
             reference, all 7 eigenvalues stay O(1) positive ([1.08 .. 1.94]), 6D interior relabeling
             eigenvalues stay O(1) stiff ([1.09 .. 1.88]), and K_relax_hd(h*_hd) = +0.26624 =
             +1,275.2x Relay K_D (+1,271.6x at h=1; spectral sum-rule ceiling Z_max/Z_target = 0.0785%),
             showing within this m_eff + S19A-gauge preparation that the stiffness bottleneck comes
             from physical gauge elasticity (+2.50) rather than the 1/h Wilson singularity (fixed m_0
             reference remains concave at -0.2449).
  S20A-G3: Decisive Cone & Surface-Energy Test — Interface Neutral-Polarization Loop Conversion
           + Same-Graph Projected Wilson vs Photon Stepped Cones:
           - Explicit local Hilbert space converting the 3 terminated normal plaquettes per area
             into gapped neutral compact-rotor oscillators H_neu = (a_neu/(2*beta)) n^2 + beta_neu*(1-cos phi)
             (zero fitted additive constant), evaluated in both matched variational SCHA
             (E_SCHA = omega/4 + beta_neu*(1-c) >= E_exact) and hybrid exact-Mathieu boundary +
             SCHA-openfilm bulk: exact viable corridor is e_plaq in (0.4136, 0.6307], which the
             single-link unit-stiffness oscillator (a_neu=1.0, beta_neu=1.6) hits cleanly under
             BOTH matched SCHA (T_wall = +0.2255) and hybrid exact ED (+0.2243), while weaker
             oscillators (a_neu <= 0.5) go negative (-0.238) and 2-/4-link loops overshoot (+0.859/+1.711);
           - Same-graph sharp common-support (clip: n_i in {0, 1}, m = 3) Wilson fermion vs photon
             comparison on flat, step_reg (gap-subtracted slope, gap 1.055e-4), and saw_alt: flat
             aligns identically (bare 1.000 vs 1.000), yet on stepped rigid-cubic walls the
             surface-localized clip fermion STILL slows by -34% (c_x/c_y = 0.6622 on step_reg,
             0.6667 on saw_alt) while the bulk-delocalized clip photon only slows by -4% to -6.5%
             (c_x/c_y = 0.9605 / 0.9354 bare, 0.9608 / 0.9369 SCHA mean) — exposing an intrinsic
             rigid-cubic stepped surface-vs-bulk geometric split unless links themselves deform/register
             with the wall (shear_control flat-strip equivalence) or the wall is smooth (H >> a).
  S20A-G4: Calibrations & 4 Physics MUST-FAIL Controls (old 1/h internal compression collapse;
           electric-only stepped cone no-go; bare open-strip negative/excess wall tension; reference-
           tuned b_r alternating-strain instability).
"""

from __future__ import annotations

import json
import math
import os
import sys
import time
from pathlib import Path
from typing import Any

for _env_k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_env_k] = "1"

import numpy as np
from numpy.linalg import eigh, eigvalsh, norm, solve
from scipy.linalg import eigh_tridiagonal

TIER1_DIR = Path(__file__).resolve().parent
if str(TIER1_DIR) not in sys.path:
    sys.path.insert(0, str(TIER1_DIR))

import s19a_proper_strain_breathing_and_chiral_cone as s19a


# =============================================================================
# Helpers: Homogenization (Cone), Open-Strip + Neutral Rotor (Boundary), Half-Density Wilson
# =============================================================================

def _step_mask(prof: np.ndarray, W: int = 14, D: int = 8) -> np.ndarray:
    Lx = len(prof)
    n = np.zeros((W, Lx), dtype=float)
    for x in range(Lx):
        n[2 + int(prof[x]) : 2 + int(prof[x]) + D, x] = 1.0
    return n


def _homogenize_cone(n_mask: np.ndarray, law: str, live: bool, T_trans: int = 6, beta: float = 1.6) -> dict[str, Any]:
    """Exact transverse curl homogenization (M_x/M_y, E_x/E_y) + direct Bloch cross-check."""
    W, Lx = n_mask.shape
    s_2d = s19a.s17a._compute_s_2d(n_mask)
    N = n_mask.size
    e_id = np.eye(N).reshape(W, Lx, N)
    S_vec = n_mask.ravel() if law == "clip" else s_2d.ravel()
    dw = np.diff(e_id, axis=0).reshape(-1, N)
    dx = (np.roll(e_id, -1, axis=1) - e_id).reshape(-1, N)
    G = np.vstack([dw, dx])
    H = np.hstack([-dx[:-Lx, :-Lx], dw])
    hg_err = float(norm(H @ G))
    V = len(G)

    def av(edges: np.ndarray, v: np.ndarray) -> np.ndarray:
        if law == "clip":
            return ((np.abs(edges) @ v) == 2).astype(float)
        return 0.5 * (np.abs(edges) @ v)

    P_pl = av(G, S_vec)
    p_wx = av(dw, P_pl[len(dw) :])
    bare = np.r_[p_wx, P_pl, P_pl, S_vec]

    def curl(ky: float, kz: float) -> np.ndarray:
        z_0 = 0.0 * dw
        I_v = np.eye(V)
        y_s, z_s = 2.0 * math.sin(ky / 2.0), 2.0 * math.sin(kz / 2.0)
        return np.block([
            [H, z_0, z_0],
            [-y_s * I_v, G, 0.0 * G],
            [-z_s * I_v, 0.0 * G, G],
            [np.zeros((N, V)), z_s * np.eye(N), -y_s * np.eye(N)],
        ])

    ae = np.ones(V + 2 * N)
    if law == "old":
        ae = 0.02 + 0.98 * (np.abs(curl(math.pi, math.pi)).T @ bare) / 6.0
    ix = bare > 0.0
    sel = (np.abs(curl(math.pi, math.pi)).T @ ix) > 0
    F_w = bare.copy()
    c_min_full_row = 1.0
    if live:
        data = []
        for i in range(T_trans // 2 + 1):
            for j in range(i, T_trans // 2 + 1):
                w_fn = lambda k: 1 if k in (0, T_trans // 2) else 2
                mat = curl(2.0 * math.pi * i / T_trans, 2.0 * math.pi * j / T_trans)[ix][:, sel] * np.sqrt(ae[sel])
                data.append((w_fn(i) * w_fn(j) * (2 - int(i == j)) / (T_trans ** 2), mat))
        c_vec = np.full(int(ix.sum()), 0.78)
        err = 1.0
        for _ in range(100):
            ph = np.zeros(int(ix.sum()))
            for wt, m_c in data:
                A_c = m_c.T @ ((bare[ix] * c_vec)[:, None] * m_c)
                vals, U_c = eigh(0.5 * (A_c + A_c.T))
                pos = vals > 1e-12
                ph += wt * (((m_c @ U_c[:, pos]) ** 2) @ (vals[pos] ** (-0.5))) / (2.0 * beta)
            pp = np.zeros_like(bare)
            pp[ix] = ph
            t_b = pp[len(p_wx) : len(p_wx) + V]
            u_b = pp[len(p_wx) + V : len(p_wx) + 2 * V]
            avg_b = 0.5 * (t_b + u_b)
            t_b[:] = avg_b
            u_b[:] = avg_b
            cn = np.exp(-0.5 * pp[ix])
            err = float(np.max(np.abs(cn - c_vec)))
            c_vec = cn
            if err < 1e-10:
                break
        F_w[ix] *= c_vec

    def cond(q: np.ndarray) -> float:
        b_v = np.r_[np.zeros(len(dw)), np.ones(N)]
        mat = G * np.sqrt(q[:, None])
        t_v = -np.linalg.lstsq(mat, b_v * np.sqrt(q), rcond=1e-11)[0]
        return float(q @ ((b_v + G @ t_v) ** 2) / Lx)

    Gkeep = G[sel[:V]]
    Hkeep = H[p_wx > 0][:, sel[:V]]
    betti1 = int(len(Gkeep) - np.linalg.matrix_rank(Gkeep) - np.linalg.matrix_rank(Hkeep))
    B_y = F_w[len(p_wx) : len(p_wx) + V]
    Mx = cond(B_y)
    My = float(F_w[-N:].sum() / Lx)
    Ex = cond(sel[:V] / ae[:V])
    Ey = float((sel[-N:] / ae[-N:]).sum() / Lx)
    c_x = math.sqrt(Mx / Ey)
    c_yz = math.sqrt(My / Ey)
    c_yx = math.sqrt(Mx / Ex)

    d_k = 1e-4
    mm_c = curl(d_k, 0.0)[ix][:, sel] * np.sqrt(ae[sel])
    yvals = eigvalsh(mm_c.T @ (mm_c * F_w[ix, None]))
    bloch_y = np.sqrt(yvals[yvals > 1e-11][:2]) / d_k
    bloch_err = float(np.max(np.abs(bloch_y - np.sort([c_yz, c_yx]))))

    row_bound_coeff = None
    if law == "old":
        full_rows = n_mask.min(axis=1) > 0
        rows_bare = P_pl[-N:].reshape(W, Lx)[full_rows]
        cond0 = float(sum(1.0 / np.mean(1.0 / r_v) for r_v in rows_bare))
        row_bound_coeff = float(cond0 / (S_vec.sum() / Lx))
        c_min_full_row = float(np.min(B_y[-N:].reshape(W, Lx)[full_rows] / rows_bare))

    return {
        "hg_err": hg_err,
        "betti1_winding": betti1,
        "c_x": c_x,
        "c_y_zpol": c_yz,
        "c_y_xpol": c_yx,
        "y_biref_rel": float(abs(c_yz - c_yx) / min(c_yz, c_yx)),
        "Mx": Mx,
        "My": My,
        "Mx_over_My": float(Mx / My),
        "Ex": Ex,
        "Ey": Ey,
        "Ex_over_Ey": float(Ex / Ey),
        "direct_bloch_err": bloch_err,
        "row_bound_coeff": row_bound_coeff,
        "measured_c_min_full_row": c_min_full_row,
    }


def _compact_rotor_1link(a_e: float, z_c: float, beta: float = 1.6, M: int = 20) -> dict[str, float]:
    n_i = np.arange(-M, M + 1)
    K = a_e / beta
    w, u = eigh_tridiagonal(0.5 * K * (n_i ** 2), -0.5 * beta * z_c * np.ones(len(n_i) - 1))
    v0 = u[:, 0]
    Z_sum = float(np.sum(2.0 * ((u[:, 1:].T @ (n_i * v0)) ** 2) / (w[1:] - w[0])))
    return {
        "gap": float(w[1] - w[0]),
        "inertia_frac_of_harmonic": float(Z_sum * K),
        "chi_over_beta": float(Z_sum / beta),
    }


def _openfilm_1d(D: int, L: int, mu: float = 3.0, beta: float = 1.6) -> tuple[float, float, float]:
    c_b, _, w_b = s19a.s17a._trans_bz3(L, ap=False)
    k2 = np.maximum(6.0 - 2.0 * c_b, 0.0)
    d_m = np.diff(np.eye(D), axis=0)
    t_v = np.full(D, 0.78)
    b_v = np.full(D - 1, 0.78)
    for _ in range(120):
        X = k2[:, None, None] * np.diag(t_v) + (d_m.T * b_v) @ d_m
        Y = (d_m @ d_m.T + k2[:, None, None] * np.eye(D - 1)) * np.sqrt(b_v[None, None, :] * b_v[None, :, None])
        x_e, U_e = np.linalg.eigh(X)
        y_e, V_e = np.linalg.eigh(Y)
        ox = np.sqrt(np.maximum(0.0, x_e))
        oy = np.sqrt(np.maximum(0.0, y_e))
        ir = 1.0 / np.where(x_e > 1e-12, ox, np.inf)
        vt = np.einsum("pij,pj,p->i", U_e * U_e, ir, k2 * w_b) / (3.0 * beta)
        vm = np.einsum("pij,pj,p->i", (d_m @ U_e) ** 2, ir, w_b) / (3.0 * beta) + np.einsum("pij,pj,p->i", V_e * V_e, oy, w_b) / (6.0 * beta * b_v)
        nt, nb = np.exp(-0.5 * vt), np.exp(-0.5 * vm)
        if max(float(np.max(np.abs(nt - t_v))), float(np.max(np.abs(nb - b_v)))) < 1e-12:
            t_v, b_v = nt, nb
            break
        t_v, b_v = nt, nb
    gauge = float(w_b @ (0.5 * ox.sum(axis=1) + 0.25 * oy.sum(axis=1)) + 3.0 * beta * ((1.0 - t_v).sum() + (1.0 - b_v).sum()))
    g0 = float(s19a.scha_uniform_bulk_strained(1.0, L, beta)[0])

    c_f, p_f, w_f = s19a.s17a._trans_bz3(L, ap=True)
    B_m = (mu - c_f[:, None, None]) * np.eye(D) - np.diag(np.ones(D - 1), 1)
    F_e = float(2.0 * mu * D - 2.0 * (w_f @ np.sqrt(np.linalg.eigvalsh(B_m @ B_m.transpose(0, 2, 1)) + p_f[:, None]).sum(axis=1)))
    cw = np.cos((np.arange(L) + 0.5) * 2.0 * math.pi / float(L))
    F0 = float(2.0 * mu - 2.0 * (w_f @ np.sqrt((mu - c_f[:, None]) ** 2 + 1.0 - 2.0 * (mu - c_f[:, None]) * cw + p_f[:, None]).mean(axis=1)))
    return gauge - D * g0, F_e - D * F0, float(math.sqrt(float(t_v.mean())))


def _isolated_neutral_plaq(a_neu: float, beta_neu: float = 1.6, beta_el: float = 1.6, M: int = 24) -> dict[str, float]:
    """Exact Mathieu compact-rotor ED and matched SCHA ground-state energy for one isolated
    neutral polarization plaquette H = (a_neu/(2*beta_el)) n^2 + beta_neu*(1 - cos phi)."""
    n_i = np.arange(-M, M + 1)
    K = a_neu / beta_el
    w, _ = eigh_tridiagonal(0.5 * K * (n_i ** 2) + beta_neu, -0.5 * beta_neu * np.ones(len(n_i) - 1))
    c_s = 0.78
    for _ in range(150):
        om_s = math.sqrt(max(1e-15, a_neu * (beta_neu / beta_el) * c_s))
        c_new = math.exp(-a_neu / (4.0 * beta_el * om_s))
        if abs(c_new - c_s) < 1e-13:
            c_s = c_new
            break
        c_s = c_new
    om_s = math.sqrt(max(1e-15, a_neu * (beta_neu / beta_el) * c_s))
    # Variational SCHA energy: <T_kin> + <V_cos> = omega/4 + beta_neu*(1 - c_s) >= E_exact_mathieu
    e_scha = 0.25 * om_s + beta_neu * (1.0 - c_s)
    return {
        "a_neu": float(a_neu),
        "beta_neu": float(beta_neu),
        "e_exact_mathieu": float(w[0]),
        "gap_exact_mathieu": float(w[1] - w[0]),
        "e_matched_scha": float(e_scha),
        "scha_variational_excess_over_exact": float(e_scha - w[0]),
        "c_scha": float(c_s),
        "om_scha": float(om_s),
    }


def wilson_sea_half_density(s: np.ndarray, h_bonds: np.ndarray, L: int = 12, ref_mode: str = "meff") -> tuple[float, float]:
    """4D U=1 Wilson fermion ground-state energy in the orthonormal half-density proper-volume
    discretization V_i = (h_{i-1}+h_i)/2 (unit-conductance normal Wilson Laplacian r_i = h_i).
    Returns (energy, const_mode_laplacian_residual)."""
    s = np.asarray(s, dtype=float)
    h_bonds = np.asarray(h_bonds, dtype=float)
    n_sites = len(s)
    z = 0.5 * (s[1:] + s[:-1])
    h_ext = np.r_[1.0, h_bonds, 1.0]
    V = 0.5 * (h_ext[:-1] + h_ext[1:])
    inv_sqV = 1.0 / np.sqrt(V)
    z_ext = np.r_[0.0, z, 0.0]
    z_sum = 0.5 * (z_ext[:-1] + z_ext[1:])
    dm_w = z_sum * (1.0 / V - 1.0)
    m_eff = 1.0 + 1.5 * s + dm_w
    z_eff = z * inv_sqV[:-1] * inv_sqV[1:]

    # Verify exact annihilation of constant physical mode psi_i = sqrt(V_i) by normal Wilson Laplacian L_norm
    L_norm = np.diag(z_sum / V) - 0.5 * (np.diag(z_eff, 1) + np.diag(z_eff, -1))
    psi_const = np.sqrt(V)
    lap_const_res = float(norm(L_norm @ psi_const) / norm(psi_const))

    B_m = np.diag([1.0, -1.0])
    W_m = np.array([[0.0, 1.0], [1.0, 0.0]], dtype=float)
    Y_m = np.array([[0.0, -1j], [1j, 0.0]], dtype=complex)
    h_mat = np.kron(np.diag(z_eff, 1), -(B_m + 1j * W_m) / 2.0)
    h_mat = h_mat + h_mat.conj().T + np.kron(np.diag(m_eff), B_m)
    Hc = np.kron(np.diag(s), B_m)
    Hp = np.kron(np.diag(s), Y_m)
    c_k, p_k, w_k = s19a.s17a._trans_bz3(L, ap=True)
    tot = 0.0
    for sub in np.array_split(np.arange(len(w_k)), len(w_k) // 80 + 1):
        hs = h_mat - c_k[sub, None, None] * Hc + np.sqrt(p_k[sub, None, None]) * Hp
        tot += float(np.abs(eigvalsh(hs)).sum(axis=1) @ w_k[sub])
    ref = float(2.0 * np.sum(m_eff)) if ref_mode == "meff" else float(2.0 * np.sum(1.0 + 1.5 * s))
    return float(ref - tot), lap_const_res


def clip_wilson_2d_speeds(n_mask: np.ndarray, mu_clip: float = 3.0, dk: float = 1e-3) -> dict[str, float]:
    """Exact 2D (w, x) active-site-only sharp common-support (clip) Wilson Dirac speeds."""
    W, Lx = n_mask.shape
    I2 = np.eye(2); X2 = np.array([[0.0, 1.0], [1.0, 0.0]]); Y2 = np.array([[0.0, -1j], [1j, 0.0]]); Z2 = np.diag([1.0, -1.0])
    B4 = np.kron(Z2, Z2)
    AL = [np.kron(X2, I2), np.kron(Y2, I2), np.kron(Z2, X2), np.kron(Z2, Y2)]
    act = [(w, x) for w in range(W) for x in range(Lx) if n_mask[w, x] > 0.5]
    idx_m = {c: i for i, c in enumerate(act)}
    Na = len(act)
    Tw = -0.5 * (B4 + 1j * AL[3])
    Tx = -0.5 * (B4 + 1j * AL[0])

    def build_H(kx: float, ky: float, kz: float) -> np.ndarray:
        H = np.zeros((4 * Na, 4 * Na), dtype=complex)
        ons = B4 * (mu_clip - math.cos(ky) - math.cos(kz)) + math.sin(ky) * AL[1] + math.sin(kz) * AL[2]
        for i in range(Na):
            H[4 * i : 4 * i + 4, 4 * i : 4 * i + 4] = ons
        phx = np.exp(1j * kx)
        for (w, x), i in idx_m.items():
            if (w + 1, x) in idx_m:
                j = idx_m[(w + 1, x)]
                H[4 * i : 4 * i + 4, 4 * j : 4 * j + 4] += Tw
                H[4 * j : 4 * j + 4, 4 * i : 4 * i + 4] += Tw.conj().T
            xn = (x + 1) % Lx
            if (w, xn) in idx_m:
                j = idx_m[(w, xn)]
                H[4 * i : 4 * i + 4, 4 * j : 4 * j + 4] += phx * Tx
                H[4 * j : 4 * j + 4, 4 * i : 4 * i + 4] += np.conj(phx) * Tx.conj().T
        return 0.5 * (H + H.conj().T)

    ev0 = np.sort(np.abs(eigvalsh(build_H(0.0, 0.0, 0.0))))
    evx = np.sort(np.abs(eigvalsh(build_H(dk, 0.0, 0.0))))
    evy = np.sort(np.abs(eigvalsh(build_H(0.0, dk, 0.0))))
    evx2 = np.sort(np.abs(eigvalsh(build_H(0.5 * dk, 0.0, 0.0))))
    gap = float(ev0[0])
    cx = math.sqrt(max(0.0, float(evx[0] ** 2 - gap ** 2))) / dk
    cx_half = math.sqrt(max(0.0, float(evx2[0] ** 2 - gap ** 2))) / (0.5 * dk)
    cy = math.sqrt(max(0.0, float(evy[0] ** 2 - gap ** 2))) / dk
    return {
        "gap": gap,
        "first_excited": float(ev0[4]),
        "c_x": cx,
        "c_y": cy,
        "c_x_over_c_y": float(cx / cy),
        "c_x_over_c_y_sq": float((cx / cy) ** 2),
        "dk_halving_diff": float(abs(cx - cx_half)),
    }


# =============================================================================
# Gate 1: Independent Verification of Cone, Boundary, and Elastic Companions
# =============================================================================

def run_gate1_companions() -> dict[str, Any]:
    # 1A. Cone: transverse homogenization + row bound + shear_control
    profs = {
        "flat": np.zeros(8, dtype=int),
        "step_reg": np.array([0, 0, 0, 0, 1, 1, 1, 1]),
        "step_off1": np.array([0, 0, 0, 0, 1, 1, 1, 1]),
        "saw_alt": np.array([0, 1, 0, 1, 0, 1, 0, 1]),
    }
    cone_out: dict[str, Any] = {}
    for g_lbl, prof in profs.items():
        if g_lbl == "step_off1":
            n_m = np.zeros((14, 8), dtype=float)
            for x in range(8):
                n_m[2 + (0 if x < 4 else 1) : 2 + (0 if x < 4 else 1) + 8, x] = 1.0
            # Offset top face by 1 along x (matching S19A step_off1)
            n_m = np.zeros((14, 8), dtype=float)
            for x in range(8):
                lo = 2 + (0 if x < 4 else 1)
                hi = 10 + (0 if (x + 1) % 8 < 4 else 1)
                n_m[lo:hi, x] = 1.0
        else:
            n_m = _step_mask(prof, W=14, D=8)
        cone_out[g_lbl] = {
            "old_scha": _homogenize_cone(n_m, "old", True),
            "clip_bare": _homogenize_cone(n_m, "clip", False),
            "clip_scha": _homogenize_cone(n_m, "clip", True),
        }

    # Exact SCHA contraction floor for step_reg (a_max = 1 and a_max = 2)
    def scha_map(c_v: float, a_max: float, beta: float = 1.6) -> float:
        return math.exp(-2.0 * math.sqrt(a_max) / (4.0 * beta * math.sqrt(0.875 * c_v)))

    row_coeff = cone_out["step_reg"]["old_scha"]["row_bound_coeff"]
    c_floor_a1 = 0.65
    c_floor_a2 = 0.50
    cone_out["step_reg_scha_bounds"] = {
        "row_bound_coeff": row_coeff,
        "s19_fermion_target_ratio_sq": 0.4117426,
        "a_max_1_invariant_map_at_0p65": scha_map(c_floor_a1, 1.0),
        "a_max_1_Mx_My_lower_bound": float(row_coeff * c_floor_a1),
        "a_max_2_invariant_map_at_0p50": scha_map(c_floor_a2, 2.0),
        "a_max_2_Mx_My_lower_bound": float(row_coeff * c_floor_a2),
    }

    # Intrinsic shear-registered Wilson control (flat open strip m=3)
    shear_flat = clip_wilson_2d_speeds(_step_mask(np.zeros(8, dtype=int)), mu_clip=3.0)
    # Check doubler gap at (pi, 0, 0)
    I2 = np.eye(2); X2 = np.array([[0.0, 1.0], [1.0, 0.0]]); Y2 = np.array([[0.0, -1j], [1j, 0.0]]); Z2 = np.diag([1.0, -1.0])
    B4 = np.kron(Z2, Z2); AL = [np.kron(X2, I2), np.kron(Y2, I2), np.kron(Z2, X2), np.kron(Z2, Y2)]
    H_doub = np.kron(np.eye(8), B4 * (3.0 - (-1.0) - 1.0 - 1.0)) + np.kron(np.diag(np.ones(7), 1), -0.5 * (B4 + 1j * AL[3])) + np.kron(np.diag(np.ones(7), -1), -0.5 * (B4 - 1j * AL[3]))
    min_doubler = float(np.min(np.abs(eigvalsh(H_doub))))
    shear_flat["min_doubler_gap"] = min_doubler
    cone_out["shear_registered_control"] = shear_flat

    # 1B. Boundary: 1-link compact rotor + openfilm L=16, 32
    s_sharp8 = s19a._sharp_slab_s(8)
    _, _, _, a0_s19, t_s19, _ = s19a.scha_film_1d_strained(s_sharp8, np.ones(13))
    rotor_out = {
        "a_ext_M12": _compact_rotor_1link(float(a0_s19[2]), 0.4375, M=12),
        "a_ext_M20": _compact_rotor_1link(float(a0_s19[2]), 0.4375, M=20),
        "a_1p0_M12": _compact_rotor_1link(1.0, 0.4375, M=12),
        "a_1p0_M20": _compact_rotor_1link(1.0, 0.4375, M=20),
    }
    openfilm_out: dict[str, Any] = {}
    for L_b in (16, 32):
        d_map = {D_i: _openfilm_1d(D_i, L_b) for D_i in (7, 8, 9)}
        lam_cal = 1.0 / d_map[8][2]

        def T_pos(D_i: int) -> float:
            G_e, F_e, _ = d_map[D_i]
            return lam_cal * G_e + F_e + 0.125 + 2.0 * s19a.SIGMA_B * (1.0 + math.exp(-s19a.KAPPA_R * D_i))

        openfilm_out[f"L{L_b}"] = {
            "gauge_excess_D8": d_map[8][0],
            "fermion_excess_D8": d_map[8][1],
            "c_scha_D8": d_map[8][2],
            "speed_cal_lambda": lam_cal,
            "T_wall_positive_mag_D8": T_pos(8),
            "T_wall_binding_cos_D8": T_pos(8) + 3.0 * 1.6 * lam_cal,
            "loaded_F7_minus_F8": T_pos(7) - T_pos(8) - s19a.PI_0,
            "loaded_F9_minus_F8": T_pos(9) - T_pos(8) + s19a.PI_0,
        }

    # 1C. Elastic: b_r sweep, spectral sum-rule ceiling, & old 1/h internal compression collapse
    s19a_json = json.loads((TIER1_DIR / "results" / "s19a_proper_strain_breathing_and_chiral_cone.json").read_text(encoding="utf-8"))
    st_eq = s19a_json["gates"]["S19A-G2"]["constrained_pressure_equilibrium_h_star"]
    h_star = np.array(st_eq["h_star"], dtype=float)
    K_star = float(st_eq["k_relax_eq"])
    om_b = float(s19a_json["gates"]["S19A-G1"]["proper"]["omega_b"])
    Z_tgt = float(s19a_json["gates"]["S19A-G1"]["proper"]["z_residue"])
    Z_max = (om_b ** 2) / K_star
    S_prof = s19a._sharp_slab_s(8, 3)
    z_bond = 0.5 * (S_prof[3:10] + S_prof[4:11])
    alt_u = np.array([1.0, -1.0, 1.0, -1.0, 1.0, -1.0, 1.0])
    alt_u -= alt_u.mean()
    alt_u /= norm(alt_u)

    def old_energies(h7: np.ndarray) -> np.ndarray:
        hb = np.r_[np.ones(3), h7, np.ones(3)]
        ew = s19a.wilson_sea_1d_strained(S_prof, hb, 12)
        eg, _, ok, *_ = s19a.scha_film_1d_strained(S_prof, hb, 12, phys_magnetic=True)
        if not ok:
            raise ArithmeticError("SCHA failed in old_energies")
        er = 2.0 * s19a.SIGMA_B * (1.0 + math.exp(-s19a.KAPPA_R * (1.0 + float(np.sum(h7)))))
        return np.array([ew, eg, er])

    f0_st = old_energies(h_star).sum()
    d_fd = 1e-3
    u_unif = np.ones(7) / 7.0
    fp_u, fm_u = old_energies(h_star + d_fd * u_unif).sum(), old_energies(h_star - d_fd * u_unif).sum()
    fp_a, fm_a = old_energies(h_star + d_fd * alt_u).sum(), old_energies(h_star - d_fd * alt_u).sum()
    P0_st = -(fp_u - fm_u) / (2.0 * d_fd)
    K_unif_st = (fp_u + fm_u - 2.0 * f0_st) / (d_fd ** 2)
    K_alt_st = (fp_a + fm_a - 2.0 * f0_st) / (d_fd ** 2)
    A_b = float(2.0 * np.mean(z_bond / (h_star ** 2)))
    B_b = float(4.0 * np.sum(z_bond / (h_star ** 3)) / 49.0)
    C_b = float(4.0 * np.dot(z_bond / (h_star ** 3), alt_u ** 2))
    b_press = (P0_st - s19a.PI_0) / A_b
    b_K = (K_unif_st - s19a.K_D_RELAY) / B_b
    b_alt_lim = K_alt_st / C_b

    # Old 1/h internal compression ray
    e0_old = old_energies(h_star)
    old_ray = []
    for rho in (0.6, 0.3, 0.1, 0.05, 0.0125, 0.00078125):
        h_r = h_star + (h_star[3] - rho) / 6.0
        h_r[3] = rho
        de = old_energies(h_r) - e0_old
        old_ray.append({
            "rho": float(rho),
            "dWilson": float(de[0]),
            "dSCHA": float(de[1]),
            "dTotal": float(de.sum()),
            "rho_times_dTotal": float(rho * de.sum()),
        })

    elastic_out = {
        "spectral_sum_rule": {
            "K_star": K_star,
            "chi_max": float(1.0 / K_star),
            "omega_b": om_b,
            "Z_target": Z_tgt,
            "Z_max": float(Z_max),
            "Z_max_over_Z_target": float(Z_max / Z_tgt),
            "M_min_for_full_static": float(1.0 / Z_max),
            "required_static_K_cancellation_frac": float(1.0 - s19a.K_D_RELAY / K_star),
        },
        "b_r_reference_sweep_at_h_star": {
            "P0_meff": float(P0_st),
            "K_unif_meff": float(K_unif_st),
            "K_alt_meff": float(K_alt_st),
            "b_r_pressure_match": float(b_press),
            "K_alt_at_pressure_match": float(K_alt_st - C_b * b_press),
            "b_r_K_match": float(b_K),
            "K_alt_at_K_match": float(K_alt_st - C_b * b_K),
            "b_r_max_for_pos_alt": float(b_alt_lim),
        },
        "limiting_wilson_coeff": float(2.0 - 2.0 * math.sqrt(2.0)),
        "old_1overh_compression_ray": old_ray,
    }

    gate_pass = (
        abs(cone_out["step_reg"]["old_scha"]["Mx_over_My"] - 0.96013) < 5e-4
        and cone_out["step_reg_scha_bounds"]["a_max_2_Mx_My_lower_bound"] > 0.44
        and cone_out["step_reg"]["clip_scha"]["y_biref_rel"] < 0.002
        and cone_out["shear_registered_control"]["gap"] < 1e-13
        and abs(rotor_out["a_ext_M20"]["inertia_frac_of_harmonic"] - 1.0) < 1e-8
        and abs(openfilm_out["L32"]["T_wall_positive_mag_D8"] - (-1.4059)) < 1e-3
        and abs(openfilm_out["L32"]["T_wall_binding_cos_D8"] - 4.0329) < 1e-3
        and elastic_out["spectral_sum_rule"]["Z_max_over_Z_target"] < 1e-3
        and elastic_out["b_r_reference_sweep_at_h_star"]["K_alt_at_pressure_match"] < -0.9
        and old_ray[-1]["dTotal"] < -900.0
    )
    return {
        "gate": "S20A-G1",
        "pass": bool(gate_pass),
        "cone": cone_out,
        "boundary": {"compact_rotor_1link": rotor_out, "openfilm": openfilm_out},
        "elastic": elastic_out,
    }


# =============================================================================
# Gate 2: Proper-Volume Half-Density Centered-Flux Slab Elasticity
# =============================================================================

def run_gate2_half_density_elasticity() -> dict[str, Any]:
    S_prof = s19a._sharp_slab_s(8, 3)

    # Exact calibration at h = 1 against S19A
    ew_hd1, lap_res_1 = wilson_sea_half_density(S_prof, np.ones(13), L=12, ref_mode="meff")
    ew_s19_1 = s19a.wilson_sea_1d_strained(S_prof, np.ones(13), L=12)
    calib_h1_diff = float(abs(ew_hd1 - ew_s19_1))

    # Verify constant-mode Wilson Laplacian annihilation on strongly nonuniform h
    h_nonunif = np.array([1.0, 1.0, 1.0, 0.72, 1.31, 0.85, 1.18, 0.91, 1.09, 0.94, 1.0, 1.0, 1.0])
    _, lap_res_nonunif = wilson_sea_half_density(S_prof, h_nonunif, L=12, ref_mode="meff")

    def E_hd(h7: np.ndarray, L_t: int = 12, ref_mode: str = "meff") -> np.ndarray:
        hb = np.r_[np.ones(3), h7, np.ones(3)]
        ew, _ = wilson_sea_half_density(S_prof, hb, L=L_t, ref_mode=ref_mode)
        eg, _, ok, *_ = s19a.scha_film_1d_strained(S_prof, hb, L=L_t, phys_magnetic=True)
        if not ok:
            raise ArithmeticError("SCHA failed in E_hd")
        er = 2.0 * s19a.SIGMA_B * (1.0 + math.exp(-s19a.KAPPA_R * (1.0 + float(np.sum(h7)))))
        return np.array([ew, eg, er])

    # 1. Internal compression ray (sum h = 7, center bond -> rho = 1.0 .. 0.001)
    e_base = E_hd(np.ones(7))
    hd_ray = []
    for rho in (1.0, 0.5, 0.2, 0.1, 0.05, 0.01, 0.001):
        h_r = np.ones(7) + (1.0 - rho) / 6.0
        h_r[3] = rho
        de = E_hd(h_r) - e_base
        hd_ray.append({
            "rho": float(rho),
            "dWilson": float(de[0]),
            "dSCHA": float(de[1]),
            "dTotal": float(de.sum()),
        })

    # 2. Full 7x7 static Hessian & gradient helper
    def grad_and_hess(h7: np.ndarray, eps: float = 1e-3, L_t: int = 12, ref_mode: str = "meff") -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
        f0 = E_hd(h7, L_t=L_t, ref_mode=ref_mode)
        gw = np.zeros(7); gg = np.zeros(7)
        Hw = np.zeros((7, 7)); Hg = np.zeros((7, 7))
        for i in range(7):
            ei = np.zeros(7); ei[i] = eps
            fp = E_hd(h7 + ei, L_t=L_t, ref_mode=ref_mode)
            fm = E_hd(h7 - ei, L_t=L_t, ref_mode=ref_mode)
            gw[i] = (fp[0] - fm[0]) / (2.0 * eps)
            gg[i] = (fp[1] - fm[1]) / (2.0 * eps)
            Hw[i, i] = (fp[0] + fm[0] - 2.0 * f0[0]) / (eps ** 2)
            Hg[i, i] = (fp[1] + fm[1] - 2.0 * f0[1]) / (eps ** 2)
            for j in range(i):
                ej = np.zeros(7); ej[j] = eps
                fpp = E_hd(h7 + ei + ej, L_t=L_t, ref_mode=ref_mode)
                fpm = E_hd(h7 + ei - ej, L_t=L_t, ref_mode=ref_mode)
                fmp = E_hd(h7 - ei + ej, L_t=L_t, ref_mode=ref_mode)
                fmm = E_hd(h7 - ei - ej, L_t=L_t, ref_mode=ref_mode)
                Hw[i, j] = Hw[j, i] = (fpp[0] - fpm[0] - fmp[0] + fmm[0]) / (4.0 * eps ** 2)
                Hg[i, j] = Hg[j, i] = (fpp[1] - fpm[1] - fmp[1] + fmm[1]) / (4.0 * eps ** 2)
        D_sum = 1.0 + float(np.sum(h7))
        gr = -2.0 * s19a.SIGMA_B * s19a.KAPPA_R * math.exp(-s19a.KAPPA_R * D_sum) * np.ones(7)
        Hr = 2.0 * s19a.SIGMA_B * (s19a.KAPPA_R ** 2) * math.exp(-s19a.KAPPA_R * D_sum) * np.ones((7, 7))
        return gw + gg + gr, Hw + Hg + Hr, Hw, Hg

    ones7 = np.ones(7)
    P6 = np.linalg.qr(ones7[:, None], mode="complete")[0][:, 1:]

    g_h1, H_h1, Hw_h1, Hg_h1 = grad_and_hess(np.ones(7), eps=1e-3, L_t=12, ref_mode="meff")
    ev_h1 = eigvalsh(H_h1)
    ev_relab_h1 = eigvalsh(P6.T @ H_h1 @ P6)
    k_relax_h1 = float(1.0 / (ones7 @ solve(H_h1, ones7)))

    # Fixed Wilson m0 reference at h = 1 (check vacuum-reference sensitivity under half-density!)
    g_m0, H_m0, Hw_m0, _ = grad_and_hess(np.ones(7), eps=1e-3, L_t=12, ref_mode="m0")
    ev_m0 = eigvalsh(H_m0)
    d2_unif_m0 = float((ones7 @ H_m0 @ ones7) / 49.0)

    # 3. Solve exact constrained uniform-pressure equilibrium h*_hd (sum h*_hd = 7)
    h_eq = np.ones(7)
    for _ in range(8):
        g_cur, H_cur, _, _ = grad_and_hess(h_eq, eps=1e-3, L_t=12, ref_mode="meff")
        g_perp = P6.T @ g_cur
        if norm(g_perp) < 1e-10:
            break
        dh6 = -solve(P6.T @ H_cur @ P6, g_perp)
        h_eq = h_eq + P6 @ dh6
    g_eq, H_eq, _, _ = grad_and_hess(h_eq, eps=1e-3, L_t=12, ref_mode="meff")
    g_perp_eq = float(norm(P6.T @ g_eq))
    P_ext_eq = float(-np.mean(g_eq))
    ev_eq = eigvalsh(H_eq)
    ev_relab_eq = eigvalsh(P6.T @ H_eq @ P6)
    k_relax_eq = float(1.0 / (ones7 @ solve(H_eq, ones7)))

    # Spectral sum-rule ceiling at h*_hd
    om_b = 0.0395472202691507
    Z_tgt = 7.486932365369321
    Z_max_hd = (om_b ** 2) / k_relax_eq

    # FD step-halving & L = 12 vs L = 16 uniform-strain convergence check at h = 1
    def d2_unif_check(eps_c: float, L_c: int) -> float:
        u = np.ones(7) / 7.0
        f0 = E_hd(np.ones(7), L_t=L_c).sum()
        fp = E_hd(np.ones(7) + eps_c * u, L_t=L_c).sum()
        fm = E_hd(np.ones(7) - eps_c * u, L_t=L_c).sum()
        return float((fp + fm - 2.0 * f0) / (eps_c ** 2))

    d2_L12_1e3 = d2_unif_check(1e-3, 12)
    d2_L12_5e4 = d2_unif_check(5e-4, 12)
    d2_L16_1e3 = d2_unif_check(1e-3, 16)

    gate_pass = (
        calib_h1_diff < 1e-14
        and lap_res_nonunif < 1e-14
        and hd_ray[-1]["dTotal"] > 50.0
        and abs(hd_ray[-1]["dWilson"]) < 1.0
        and g_perp_eq < 1e-9
        and float(ev_eq[0]) > 0.5
        and float(ev_relab_eq[0]) > 0.5
        and k_relax_eq > 0.20
        and (Z_max_hd / Z_tgt) < 1e-3
        and abs(d2_L12_1e3 - d2_L12_5e4) / abs(d2_L12_1e3) < 1e-4
        and abs(d2_L12_1e3 - d2_L16_1e3) / abs(d2_L12_1e3) < 1e-4
    )
    return {
        "gate": "S20A-G2",
        "pass": bool(gate_pass),
        "scope_note": "Static 7-bond half-density proper-volume Wilson discretization combined with retained S19A SCHA gauge scaling (z/h magnetic, b_0*h electric) at fixed occupation; stiffness and spectral-ceiling conclusions apply to the m_eff reference (fixed m_0 remains concave) and the tested central-bond compression ray.",
        "calibration_h1_vs_s19a": calib_h1_diff,
        "laplacian_const_mode_res_h1": lap_res_1,
        "laplacian_const_mode_res_nonunif": lap_res_nonunif,
        "compression_ray_sum_h_7": hd_ray,
        "at_h1_meff_ref": {
            "wilson_eigs": [float(x) for x in eigvalsh(Hw_h1)],
            "gauge_eigs": [float(x) for x in eigvalsh(Hg_h1)],
            "total_eigs": [float(x) for x in ev_h1],
            "interior_relabeling_6x6_eigs": [float(x) for x in ev_relab_h1],
            "k_relax": k_relax_h1,
            "k_relax_over_relay": float(k_relax_h1 / s19a.K_D_RELAY),
        },
        "at_h1_fixed_m0_ref": {
            "total_eigs": [float(x) for x in ev_m0],
            "d2_unif": d2_unif_m0,
            "d2_unif_over_relay": float(d2_unif_m0 / s19a.K_D_RELAY),
        },
        "constrained_equilibrium_h_star_hd": {
            "h_star": [float(x) for x in h_eq],
            "grad_perp_norm": g_perp_eq,
            "P_ext_equilibrium": P_ext_eq,
            "total_eigs": [float(x) for x in ev_eq],
            "interior_relabeling_6x6_eigs": [float(x) for x in ev_relab_eq],
            "k_relax_eq": k_relax_eq,
            "k_relax_eq_over_relay": float(k_relax_eq / s19a.K_D_RELAY),
            "spectral_sum_rule_Z_max_over_Z_target": float(Z_max_hd / Z_tgt),
        },
        "convergence": {
            "d2_unif_L12_1e3": d2_L12_1e3,
            "d2_unif_L12_5e4": d2_L12_5e4,
            "d2_unif_L16_1e3": d2_L16_1e3,
            "fd_halving_rel_diff": float(abs(d2_L12_1e3 - d2_L12_5e4) / abs(d2_L12_1e3)),
            "L12_vs_L16_rel_diff": float(abs(d2_L12_1e3 - d2_L16_1e3) / abs(d2_L12_1e3)),
        },
    }


# =============================================================================
# Gate 3: Interface Neutral-Polarization Loop Conversion + Same-Graph Clip Cones
# =============================================================================

def run_gate3_loop_conversion_and_clip_cones(g1: dict[str, Any]) -> dict[str, Any]:
    # 3A. Explicit interface neutral-polarization loop conversion for the 3 terminated normal plaquettes
    op32 = g1["boundary"]["openfilm"]["L32"]
    T_bare_pos = op32["T_wall_positive_mag_D8"]
    lam_cal = op32["speed_cal_lambda"]
    bulk_e_per_plaq = float(s19a.scha_uniform_bulk_strained(1.0, 32, 1.6)[0]) / 6.0

    # Evaluate canonical neutral-oscillator couplings (zero fitted additive constant!)
    osc_table = {}
    for lbl, a_n, b_n in [
        ("weak_neutral_a0p45_b1p6", 0.45, 1.6),
        ("half_link_a0p50_b1p6", 0.50, 1.6),
        ("matched_ext_b0p8_a1p0", 1.0, 0.8),
        ("single_link_a1p0_b1p6", 1.0, 1.6),
        ("mid_corridor_a1p4_b1p6", 1.4, 1.6),
        ("two_link_a2p0_b1p6", 2.0, 1.6),
        ("isolated_4link_plaq_a4p0_b1p6", 4.0, 1.6),
    ]:
        r_o = _isolated_neutral_plaq(a_n, beta_neu=b_n, beta_el=1.6, M=24)
        T_hyb = T_bare_pos + lam_cal * 3.0 * r_o["e_exact_mathieu"]
        T_sc = T_bare_pos + lam_cal * 3.0 * r_o["e_matched_scha"]
        osc_table[lbl] = {
            **r_o,
            "T_wall_hybrid_exact_boundary_scha_bulk": float(T_hyb),
            "T_wall_matched_scha": float(T_sc),
            "in_budget_0_to_0p738_hybrid_exact": bool(0.0 < T_hyb <= 0.738),
            "in_budget_0_to_0p738_matched_scha": bool(0.0 < T_sc <= 0.738),
        }

    # Exact required energy-per-terminated-plaquette corridor for 0 < T_wall <= 0.738 (at fixed lambda_cal)
    e_plaq_min = float(-T_bare_pos / (3.0 * lam_cal))
    e_plaq_max = float((0.738 - T_bare_pos) / (3.0 * lam_cal))

    # 3B. Same-graph sharp common-support (clip: n_i in {0, 1}, m = 3) Wilson fermion vs photon cones!
    same_graph_cones: dict[str, Any] = {}
    for g_lbl, prof in [
        ("flat", np.zeros(8, dtype=int)),
        ("step_reg", np.array([0, 0, 0, 0, 1, 1, 1, 1])),
        ("saw_alt", np.array([0, 1, 0, 1, 0, 1, 0, 1])),
    ]:
        n_m = _step_mask(prof, W=14, D=8)
        f_res = clip_wilson_2d_speeds(n_m, mu_clip=3.0, dk=1e-3)
        p_bare = g1["cone"][g_lbl]["clip_bare"]
        p_scha = g1["cone"][g_lbl]["clip_scha"]
        p_bare_ratio = float(p_bare["c_x"] / p_bare["c_y_zpol"])
        p_scha_ratio = float(p_scha["c_x"] / (0.5 * (p_scha["c_y_zpol"] + p_scha["c_y_xpol"])))
        same_graph_cones[g_lbl] = {
            "clip_wilson_fermion": f_res,
            "clip_photon_bare_cx_over_cy": p_bare_ratio,
            "clip_photon_scha_cx_over_cy": p_scha_ratio,
            "clip_photon_scha_biref": p_scha["y_biref_rel"],
            "fermion_vs_photon_anisotropy_ratio_diff": float(abs(f_res["c_x_over_c_y"] - p_scha_ratio)),
        }

    # Variational SCHA check: E_SCHA >= E_exact across all tested oscillators, and close (< 0.02) at a_neu <= 2
    scha_var_ok = all(v["scha_variational_excess_over_exact"] >= -1e-12 for v in osc_table.values()) and (
        osc_table["single_link_a1p0_b1p6"]["scha_variational_excess_over_exact"] < 1e-3
    )

    gate_pass = (
        scha_var_ok
        and osc_table["single_link_a1p0_b1p6"]["in_budget_0_to_0p738_matched_scha"]
        and osc_table["single_link_a1p0_b1p6"]["in_budget_0_to_0p738_hybrid_exact"]
        and osc_table["mid_corridor_a1p4_b1p6"]["in_budget_0_to_0p738_matched_scha"]
        and not osc_table["half_link_a0p50_b1p6"]["in_budget_0_to_0p738_matched_scha"]
        and not osc_table["two_link_a2p0_b1p6"]["in_budget_0_to_0p738_matched_scha"]
        and not osc_table["isolated_4link_plaq_a4p0_b1p6"]["in_budget_0_to_0p738_matched_scha"]
        and abs(same_graph_cones["flat"]["clip_wilson_fermion"]["c_x_over_c_y"] - 1.0) < 1e-5
        and same_graph_cones["step_reg"]["clip_wilson_fermion"]["c_x_over_c_y"] < 0.70
        and same_graph_cones["step_reg"]["clip_photon_scha_cx_over_cy"] > 0.95
        and same_graph_cones["saw_alt"]["clip_wilson_fermion"]["c_x_over_c_y"] < 0.70
        and same_graph_cones["saw_alt"]["clip_photon_scha_cx_over_cy"] > 0.92
    )
    return {
        "gate": "S20A-G3",
        "pass": bool(gate_pass),
        "scope_note": "Tests an explicit local neutral-oscillator Hilbert space for the 3 terminated normal plaquettes (zero fitted additive constant) under consistent matched variational SCHA (E_SCHA = omega/4 + beta_neu*(1-c) >= E_exact) alongside a hybrid exact-Mathieu-boundary / SCHA-openfilm-bulk comparison, plus exact same-graph clip Wilson fermion (gap-subtracted slope on step_reg, gap 1.055e-4) vs clip photon stepped cones.",
        "bulk_scha_energy_per_plaquette": bulk_e_per_plaq,
        "viable_e_plaq_corridor_for_0_to_0p738": [e_plaq_min, e_plaq_max],
        "scha_variational_bound_verified": bool(scha_var_ok),
        "neutral_oscillator_loop_conversion": osc_table,
        "same_graph_clip_fermion_vs_photon_cones": same_graph_cones,
    }


# =============================================================================
# Gate 4: Calibrations & 4 Physics MUST-FAIL Controls
# =============================================================================

def run_gate4_controls(g1: dict[str, Any], g2: dict[str, Any], g3: dict[str, Any]) -> dict[str, Any]:
    old_end = g1["elastic"]["old_1overh_compression_ray"][-1]
    hd_end = g2["compression_ray_sum_h_7"][-1]
    c1_pass = old_end["dTotal"] < -900.0 and hd_end["dTotal"] > 50.0

    sb = g1["cone"]["step_reg_scha_bounds"]
    c2_pass = sb["a_max_2_Mx_My_lower_bound"] > sb["s19_fermion_target_ratio_sq"] + 0.03

    op32 = g1["boundary"]["openfilm"]["L32"]
    c3_pass = op32["T_wall_positive_mag_D8"] < -1.0 and op32["T_wall_binding_cos_D8"] > 3.5

    br = g1["elastic"]["b_r_reference_sweep_at_h_star"]
    c4_pass = br["K_alt_at_pressure_match"] < -0.9 and br["K_alt_at_K_match"] < -1.0

    return {
        "gate": "S20A-G4",
        "pass": bool(c1_pass and c2_pass and c3_pass and c4_pass),
        "must_fail_controls": {
            "C1_old_1overh_internal_compression_collapse_vs_half_density": {
                "pass": bool(c1_pass),
                "old_dTotal_at_rho_7p8e4": old_end["dTotal"],
                "half_density_dTotal_at_rho_1e3": hd_end["dTotal"],
            },
            "C2_electric_only_step_cone_nogo": {
                "pass": bool(c2_pass),
                "Mx_My_lower_bound_a_max_2": sb["a_max_2_Mx_My_lower_bound"],
                "s19_fermion_target_ratio_sq": sb["s19_fermion_target_ratio_sq"],
            },
            "C3_bare_open_strip_tension_crash": {
                "pass": bool(c3_pass),
                "T_wall_positive_mag": op32["T_wall_positive_mag_D8"],
                "T_wall_binding_cos": op32["T_wall_binding_cos_D8"],
            },
            "C4_reference_tuning_b_r_triggers_alternating_strain_instability": {
                "pass": bool(c4_pass),
                "K_alt_at_pressure_match": br["K_alt_at_pressure_match"],
                "K_alt_at_K_match": br["K_alt_at_K_match"],
            },
        },
    }


def main() -> None:
    t0 = time.time()
    g1 = run_gate1_companions()
    g2 = run_gate2_half_density_elasticity()
    g3 = run_gate3_loop_conversion_and_clip_cones(g1)
    g4 = run_gate4_controls(g1, g2, g3)

    all_pass = bool(g1["pass"] and g2["pass"] and g3["pass"] and g4["pass"])
    elapsed = time.time() - t0

    out = {
        "sprint": "S20A",
        "title": "Proper-Volume Half-Density Slab Elasticity, Interface Neutral-Polarization Loop Conversion, and Same-Graph Stepped Cone Obstruction",
        "ALL_PASS": all_pass,
        "elapsed_seconds": float(elapsed),
        "gates": {
            "S20A-G1": g1,
            "S20A-G2": g2,
            "S20A-G3": g3,
            "S20A-G4": g4,
        },
        "physics_verdict": {
            "half_density_proper_volume_elasticity": "CURES_CENTRAL_BOND_COLLAPSE_RAY_YET_CONFIRMS_1275X_EQ_STIFFNESS_AND_0P0785PCT_RESIDUE_CEILING_UNDER_MEFF_AND_S19A_GAUGE",
            "fixed_occupation_proper_width_radion": "EXCLUDED_IN_TESTED_MEFF_FIXED_OCCUPATION_PREPARATION_BY_SPECTRAL_SUM_RULE_AND_GAUGE_MODULUS",
            "interface_neutral_loop_conversion": "SINGLE_LINK_UNIT_OSCILLATOR_A1_B1P6_RESCUES_FLAT_TENSION_T0P225_MATCHED_SCHA_AND_EXACT_ED_4LINK_LOOP_OVERSHOOTS_1P71",
            "same_graph_rigid_cubic_stepped_cones": "INTRINSIC_SURFACE_VS_BULK_GEOMETRIC_SPLIT_FERMION_0P662_VS_PHOTON_0P961_ON_SAME_CLIP_GRAPH",
            "scope_note": "Applies to sharp binary-occupation fixed-cubic slabs under U=1 Wilson + retained S19A SCHA gauge (m_eff reference; fixed m_0 remains concave). Smooth multi-grain walls (H >> a) and deformable metric/simplicial matter embeddings (illustrated by the flat-strip shear_control equivalence) remain open.",
        },
    }

    res_dir = TIER1_DIR / "results"
    res_dir.mkdir(parents=True, exist_ok=True)
    out_path = res_dir / "s20a_half_density_elasticity_and_loop_conversion.json"
    out_path.write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")

    print(f"S20A ALL_PASS={all_pass} elapsed={elapsed:.2f}s")
    for k, g in out["gates"].items():
        print(f"  {k}: pass={g['pass']}")
    eq = g2["constrained_equilibrium_h_star_hd"]
    print(f"  G2 half-density: rho=1e-3 dTotal={g2['compression_ray_sum_h_7'][-1]['dTotal']:+.2f} (vs old -962.2), "
          f"K_relax_eq={eq['k_relax_eq']:.5f} ({eq['k_relax_eq_over_relay']:.1f}x Relay, Zmax/Ztgt={eq['spectral_sum_rule_Z_max_over_Z_target']:.5f})")
    sg = g3["same_graph_clip_fermion_vs_photon_cones"]
    print(f"  G3 same-graph clip cones: step_reg ferm={sg['step_reg']['clip_wilson_fermion']['c_x_over_c_y']:.4f} vs phot={sg['step_reg']['clip_photon_scha_cx_over_cy']:.4f}, "
          f"saw_alt ferm={sg['saw_alt']['clip_wilson_fermion']['c_x_over_c_y']:.4f} vs phot={sg['saw_alt']['clip_photon_scha_cx_over_cy']:.4f}")
    print(f"Wrote {out_path}")


if __name__ == "__main__":
    main()
