#!/usr/bin/env python3
"""
Tier-1 Sprint 19N (S19N): Boundary-Free Periodic IR Torus Scaling, Two-Realization
Equivalence Principle Test, Coupled S19A Face Traction, and Lorentzian A_5* Regge +
SO(2,1) Separate-Side Fan Prerequisite Gate.

Local deterministic calculation (zero Monte Carlo, zero _scratch/ reads, zero AST Assert).
Imports only standard scientific libraries and committed sibling tier1 modules.

Gates:
  S19N-G1: Independent verification of the Sprint 19 Neutral benchmarks & S19A coupling:
           (a) Torus N=2 UV periodic counterexample (exact Bloch calibration: A0=-0.06297045,
               C0=+0.00599018, hard gap 0.25626508, W spectrum, -2 b^T W^{-1} b = -0.29785);
           (b) Packets boundary-smearing determinant count (fixed 5n-3 = 2,7,12,17 vs
               Gaussian-smeared 5(n-1) = 0,5,10,15 vs periodic 5n = 10,20 for n=1..4; eta invariance);
           (c) Residue off-support transfer pole isolation (compact Laurent pulse, flat Ward
               <1e-14, transfer eigenvalue z_*=0.011774, consecutive lag ratio match);
           (d) Coupled Face test feeding actual S19A microscopic strained-slab compressibility
               (c = 0.0, 0.10583 [S19A K_relax], 0.5, 0.7799 [S19A K_bulk]) into the curved
               PeriodicWeylTube (static ~+0.0365%, q=0.83 ~+0.124-0.126%, flat Ward <1e-14).
  S19N-G2: Boundary-free periodic IR continuum scaling (N = 4, 8, 16, 32, 64) & Two-Realization
           Equivalence Principle test on 5D skew A_5* linear Regge + separate-side Fan:
           - Exact Bloch Hellmann-Feynman / envelope perturbation using the translation-invariant
             incoherent equal-weight quadrature background (A'(0) = 0 identically at all nonzero q_t;
             single-cosine background is calibrated at N=2, while continuum single-cosine 2*q_ell
             forcing and support-matter backreaction remain outside this scope), true joint
             step-halving on both 1st and 2nd derivatives, and BOTH mixed momenta q_+ and q_-;
           - Realization 1 (5-simplex scalar stress) vs Realization 2 (3-hinge barycenter
             non-minimal Regge-curvature stress I^(2) = +(1/k^2) sum_h Phi_bary(h) V3(h) D_h,
             a momentum-normalized curvature improvement): both satisfy exact flat-orbit Ward
             (<1e-14), match in both sign and amplitude (mixed C12/C11 -> +1.0000 and C22/C11 ->
             with explicit reporting of finite-N W eigenvalue zero-crossings in hinge q_+ and scalar q_-,
             plus 3-step (1.2e-3, 8e-4, 4e-4) N=64 Richardson verification confirming the O(h^2)
             truncation regime above roundoff (scalar q_+: R_abs ~ a^2.012 -> 3.24e-5 [Rich 3.16e-5];
             hinge q_-: 3.93x drop -> 1.57e-4).
  S19N-G3: Lorentzian A_5* Regge + Real SO(2,1) Separate-Side Fan Prerequisite (Steps 1-2)
           and Exact Finite-Torus Periodic Bloch Euclidean Conformal Control:
           - Causal phase diagram: isotropic ct=1.0 hits 288 interior / 576 total exact null
             3-hinges, while ct > sqrt(2) (ct = 1.5, 2.0, 3.0) has zero null simplices;
           - Real Lorentzian Regge (Euclidean timelike 3-hinges + real hyperbolic spacelike
             boosts) + real SO(2,1) separate-side Fan at ct=2.0 with exact A_2/(2k) Fan Hessian
             (directly calibrated against d^2 S_fan / ds^2 to <1e-9!): exact Lorentzian Schlafli
             (<1e-9 across all 720 5-simplices), flat deficit (<1e-13), flat one-sided boosts
             (<1e-13), flat Ward (<1e-7), exact inside-lightcone inertia (neg=1, pos=25 at true
             kap=+0.50), and brentq-refined 5-graviton dispersion roots omega_a(k)/|k| in [0.995, 1.005]
             (eigenvalue residuals <1e-12, tight sign brackets, and 5D continuum TT-graviton
             subspace principal cosines >0.9999) along BOTH axis (0.1,0,0,0) and diagonal (0.08,0.08,0,0);
           - Curved 4D static Ricci-flat Weyl 2-slab bare vertex-0 lapse/shift test at ct=2.0:
             exact O(eps^2) lifting of all 5 bare vertex-0 modes (full hard-relaxed 62x62 Lorentzian
             Schur complement left to Sprint 20);
           - Exact lattice-commensurate finite N=8, 16 periodic torus Bloch Euclidean conformal
             control (zero frozen exterior, periodicity err <1e-14): smooth conformal wave has
             strictly negative Euclidean Rayleigh quotient (vs strictly positive TT-graviton
             Rayleigh quotient, n_neg=1) while arbitrarily small amplitudes stay strictly inside
             any local Gram floor < 0.26795 (site-RP reflected kernel is not numerically evaluated).
  S19N-G4: Calibrations & MUST-FAIL controls (artificial static-pin order-of-limits masking;
           ct=1.0 null-hinge singularity; kap=0 / kap=-0.5 inside-lightcone extra negative modes
           at exact A_2/(2k) normalization; periodic Euclidean conformal-negative vs TT-positive).
"""

from __future__ import annotations

import json
import math
import os
import sys
import time
from itertools import combinations, permutations, product
from math import factorial
from pathlib import Path
from typing import Any

for _env_k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_env_k] = "1"

import numpy as np
from numpy.linalg import det, eigh, eigvalsh, inv, norm, qr, solve, svd
from scipy.linalg import null_space
from scipy.optimize import brentq

TIER1_DIR = Path(__file__).resolve().parent
if str(TIER1_DIR) not in sys.path:
    sys.path.insert(0, str(TIER1_DIR))

import s18n_finite_freq_constrained_transfer_and_matter as s18n


# =============================================================================
# Shared Bloch Periodic Engine (Linear Regge + Separate-Side Fan on A_5*)
# =============================================================================

class PeriodicA5BlochEngine:
    """Exact 31-edge-type Bloch Fourier engine for 5D A_5* linear Regge + separate-side Fan."""

    def __init__(self, mesh: Any, kap: float = 0.5) -> None:
        self.m = mesh
        self.B = mesh.B.copy()
        self.kap = float(kap)
        self.vec = np.array([i for i in product(range(2), repeat=5) if sum(i)], dtype=int)
        self.vec_idx = {tuple(v): i for i, v in enumerate(self.vec)}
        self.star_pts = np.array(
            [[s18n.s16n._decode_vertex(u), s18n.s16n._decode_vertex(v)] for u, v in mesh.allE],
            dtype=int,
        )
        self.star_g = np.minimum(self.star_pts[:, 0, :], self.star_pts[:, 1, :])
        self.star_v = np.abs(self.star_pts[:, 1, :] - self.star_pts[:, 0, :])
        self.star_etype = np.array([self.vec_idx[tuple(v)] for v in self.star_v], dtype=int)
        sel0 = np.where(np.all(self.star_g == 0, axis=1))[0]
        self.sel0_ordered = np.zeros(31, dtype=int)
        for idx in sel0:
            self.sel0_ordered[self.star_etype[idx]] = idx

        self.simp0 = np.array(
            [
                np.concatenate((np.zeros((1, 5), dtype=int), np.cumsum(np.eye(5, dtype=int)[list(perm)], axis=0)))
                for perm in permutations(range(5))
            ],
            dtype=int,
        )
        self.ij5 = np.array(list(combinations(range(6), 2)), dtype=int)
        simp_e_pts = self.simp0[:, self.ij5, :]
        self.simp_g = np.minimum(simp_e_pts[:, :, 0, :], simp_e_pts[:, :, 1, :])
        simp_v = np.abs(simp_e_pts[:, :, 1, :] - simp_e_pts[:, :, 0, :])
        self.simp_etype = np.array([[self.vec_idx[tuple(v)] for v in row] for row in simp_v], dtype=int)
        self.h_verts = np.array([[k for k in range(6) if k not in (p, q)] for p, q in self.ij5], dtype=int)

        self.x0_star = self.star_pts @ self.B
        ss0 = ((self.x0_star[:, 0] - self.x0_star[:, 1]) ** 2).sum(1)
        g0, D0 = s18n.local_star_grad_and_hess(mesh, ss0, np.arange(len(ss0)), kap=self.kap)
        self.flat_grad_norm = float(norm(g0))
        self.D0_sub = D0[self.sel0_ordered]

    @staticmethod
    def mod2pi_same(k1: np.ndarray, k2: np.ndarray) -> bool:
        d = (k1 - k2) % (2.0 * math.pi)
        d = np.minimum(d, 2.0 * math.pi - d)
        return bool(norm(d) < 1e-11)

    @staticmethod
    def expmean(x: np.ndarray, order: int = 44) -> np.ndarray:
        dp1 = x.shape[1]
        r = x.mean(1)
        y = 1j * (x - r[:, None])
        d = np.zeros((len(y), order + 1), dtype=complex)
        d[:, 0] = 1.0
        for v_col in y.T:
            for j in range(1, order + 1):
                d[:, j] += v_col * d[:, j - 1]
        f = np.r_[1.0, np.cumprod(1.0 / np.arange(dp1, dp1 + order))]
        return np.exp(1j * r) * (d @ f)

    def H_bloch(self, k: np.ndarray) -> np.ndarray:
        ph = np.exp(1j * (self.star_g @ k))
        H = np.zeros((31, 31), dtype=complex)
        for b in range(31):
            mask = self.star_etype == b
            H[:, b] = self.D0_sub[:, mask] @ ph[mask]
        return 0.5 * (H + H.conj().T)

    def V_bloch(self, k: np.ndarray) -> np.ndarray:
        dx0 = self.vec @ self.B
        ph = np.exp(1j * (self.vec @ k)) - 1.0
        return 2.0 * dx0 * ph[:, None]

    def solve_bloch(self, k: np.ndarray, rhs: np.ndarray) -> tuple[np.ndarray, float, float, float]:
        H = self.H_bloch(k)
        V = self.V_bloch(k)
        P = null_space(V.conj().T, rcond=1e-10)
        Hr = P.conj().T @ H @ P
        Hr = 0.5 * (Hr + Hr.conj().T)
        u = P @ solve(Hr, P.conj().T @ rhs)
        return u, float(norm(H @ u - rhs)), float(norm(V.conj().T @ rhs)), float(np.min(np.abs(eigvalsh(Hr))))

    def star_D_at(self, t_vec: np.ndarray, q_t: np.ndarray, theta: float) -> np.ndarray:
        ph0 = np.cos(theta + self.star_pts[:, 0, :] @ q_t)
        ph1 = np.cos(theta + self.star_pts[:, 1, :] @ q_t)
        x0 = self.x0_star[:, 0, :] + ph0[:, None] * t_vec[None, :]
        x1 = self.x0_star[:, 1, :] + ph1[:, None] * t_vec[None, :]
        ss = ((x0 - x1) ** 2).sum(1)
        _, D = s18n.local_star_grad_and_hess(self.m, ss, np.arange(len(ss)), kap=self.kap)
        return D[self.sel0_ordered]

    def simp_d_at(self, t_vec: np.ndarray, q_t: np.ndarray, theta: float, a_cart: np.ndarray, kind: str = "scalar") -> np.ndarray:
        ph = np.cos(theta + self.simp0 @ q_t)
        u = self.simp0 @ self.B + ph[:, :, None] * t_vec[None, None, :]
        v = u[:, 1:] - u[:, :1]
        _, T = self.m.dd[5]
        if kind == "scalar":
            M = inv(v)
            vol = np.abs(det(v)) / 120.0
            G = 0.5 * ((M.swapaxes(1, 2) @ M).reshape(-1, 25) @ T.reshape(15, 25).T)
            n_u = a_cart / norm(a_cart)
            R = M.swapaxes(1, 2) @ n_u
            P = G - 0.5 * np.einsum("ai,pij,aj->ap", R, T, R, optimize=True)
            w = self.expmean(u @ a_cart)
            return vol[:, None] * P * w[:, None]
        # Realization 2: 3-hinge barycenter Regge-curvature stress I^(2) = +(1/k^2) sum_h Phi_bary(h) V3(h) D_h
        # Since D_h = 2*pi - sum theta_h, dI^(2)/ds = -(1/k^2) sum Phi_bary(h) V3(h) (d theta_h / ds),
        # matching the positive sign of Realization 1's transverse scalar stress (verified via C12/C11 -> +1).
        k2 = float(np.dot(a_cart, a_cart))
        u_h = u[:, self.h_verts, :]
        vh = u_h[:, :, 1:, :] - u_h[:, :, :1, :]
        V3 = np.sqrt(det(np.einsum("shai,shbi->shab", vh, vh))) / 6.0
        Phi_bary = np.exp(1j * np.mean(u_h @ a_cart, axis=2))
        G5 = np.einsum("sai,sbi->sab", v, v)
        G5inv = inv(G5)
        N5 = np.zeros((120, 6, 6))
        N5[:, 1:, 1:] = G5inv
        N5[:, 0, 1:] = -G5inv.sum(axis=1)
        N5[:, 1:, 0] = N5[:, 0, 1:]
        N5[:, 0, 0] = G5inv.sum(axis=(1, 2))
        dI_dG = np.zeros((120, 5, 5), dtype=complex)
        for hi, (p, q_v) in enumerate(self.ij5):
            npp, nqq, npq = N5[:, p, p], N5[:, q_v, q_v], N5[:, p, q_v]
            denom = np.sqrt(npp * nqq)
            sth = np.sqrt(np.maximum(1e-30, 1.0 - (npq / denom) ** 2))
            np_vec = N5[:, p, 1:]
            nq_vec = N5[:, q_v, 1:]
            wt = (-Phi_bary[:, hi] * V3[:, hi]) / (sth * denom)
            term = (
                -0.5 * (np_vec[:, :, None] * nq_vec[:, None, :] + nq_vec[:, :, None] * np_vec[:, None, :])
                + 0.5 * npq[:, None, None] * (
                    np_vec[:, :, None] * np_vec[:, None, :] / npp[:, None, None]
                    + nq_vec[:, :, None] * nq_vec[:, None, :] / nqq[:, None, None]
                )
            )
            dI_dG += wt[:, None, None] * term
        return np.einsum("sab,eab->se", dI_dG, T) / k2

    def assemble_H_op(self, D_harm: np.ndarray, k_in: np.ndarray) -> np.ndarray:
        ph = np.exp(1j * (self.star_g @ k_in))
        M = np.zeros((31, 31), dtype=complex)
        for b in range(31):
            mask = self.star_etype == b
            M[:, b] = D_harm[:, mask] @ ph[mask]
        return M

    def assemble_J_vec(self, d_harm: np.ndarray, k_out: np.ndarray) -> np.ndarray:
        fac = np.exp(-1j * (self.simp_g @ k_out))
        J = np.zeros(31, dtype=complex)
        np.add.at(J, self.simp_etype, d_harm * fac)
        return J

    def evaluate_N(
        self,
        N: int,
        ell: np.ndarray,
        mm: np.ndarray,
        q_t_int: np.ndarray,
        strain_step: float = 3e-4,
        bg_mode: str = "quad",
        kinds: tuple[str, ...] = ("scalar", "hinge_bary"),
    ) -> dict[str, dict[str, Any]]:
        """Exact per-unit-cell A0, C0, 5x5 W=A''(0), 5-vec b=B'(0), signed & abs soft exchange
        for one or more stress realizations sharing the exact same star_D_at evaluations."""
        eps_fd2 = strain_step * (N / 2.0)
        eps_fd1 = 0.5 * strain_step * (N / 2.0)
        scale = 2.0 * math.pi / float(N)
        q_ell = scale * ell
        q_m = scale * mm
        q_t = scale * q_t_int
        k_cart_ell = scale * solve(self.B, ell)
        k_cart_m = scale * solve(self.B, mm)
        is_n2 = self.mod2pi_same(2.0 * q_t, np.zeros(5))

        D1_p, D1_m = [], []
        for mu in range(5):
            e = np.zeros(5)
            e[mu] = eps_fd1
            D_0 = (self.star_D_at(e, q_t, 0.0) - self.star_D_at(-e, q_t, 0.0)) / (2.0 * eps_fd1)
            D_90 = np.zeros_like(D_0) if is_n2 else (
                self.star_D_at(e, q_t, 0.5 * math.pi) - self.star_D_at(-e, q_t, 0.5 * math.pi)
            ) / (2.0 * eps_fd1)
            D1_p.append(0.5 * (D_0 - 1j * D_90))
            D1_m.append(0.5 * (D_0 + 1j * D_90))

        D2_cache: dict[tuple[int, ...], np.ndarray] = {}

        def get_D2(vk: tuple[int, ...], v: np.ndarray) -> np.ndarray:
            if vk not in D2_cache:
                if is_n2:
                    D2_cache[vk] = (self.star_D_at(v, q_t, 0.0) + self.star_D_at(-v, q_t, 0.0) - 2.0 * self.D0_sub) / (eps_fd2 ** 2)
                else:
                    D2_cache[vk] = 0.5 * (
                        (self.star_D_at(v, q_t, 0.0) + self.star_D_at(-v, q_t, 0.0) - 2.0 * self.D0_sub)
                        + (self.star_D_at(v, q_t, 0.5 * math.pi) + self.star_D_at(-v, q_t, 0.5 * math.pi) - 2.0 * self.D0_sub)
                    ) / (eps_fd2 ** 2)
            return D2_cache[vk]

        def collect(kl: list[tuple[np.ndarray, np.ndarray, complex]]) -> list[list[Any]]:
            gs: list[list[Any]] = []
            for qv, kc, cf in kl:
                for g in gs:
                    if self.mod2pi_same(g[0], qv):
                        g[1].append((kc, cf))
                        break
                else:
                    gs.append([qv, [(kc, cf)]])
            return gs

        bg_ch = [collect([(q_ell, k_cart_ell, 0.5), (-q_ell, -k_cart_ell, 0.5)])]
        if bg_mode == "quad":
            bg_ch.append(collect([(q_ell, k_cart_ell, -0.5j), (-q_ell, -k_cart_ell, 0.5j)]))
        bg_wt = 1.0 if bg_mode == "cos" else 0.5
        pr_sin = collect([(q_m, k_cart_m, -0.5j), (-q_m, -k_cart_m, 0.5j)])

        out_all: dict[str, dict[str, Any]] = {}
        for kind in kinds:
            def eval_d(t_vec: np.ndarray, th: float, g: list[Any], kd: str = kind) -> np.ndarray:
                d = np.zeros((120, 15), dtype=complex)
                for kc, cf in g[1]:
                    d += cf * self.simp_d_at(t_vec, q_t, th, kc, kind=kd)
                return d

            max_flat_ward = 0.0
            min_hard_gap = 1e9
            bg0 = []
            for ch in bg_ch:
                row = []
                for g in ch:
                    qv = g[0]
                    J0 = self.assemble_J_vec(eval_d(np.zeros(5), 0.0, g), qv)
                    u0, _, wd, mg = self.solve_bloch(qv, J0)
                    max_flat_ward = max(max_flat_ward, wd)
                    min_hard_gap = min(min_hard_gap, mg)
                    row.append((qv, g, J0, u0))
                bg0.append(row)
            pr0 = []
            for g in pr_sin:
                qv = g[0]
                J0 = self.assemble_J_vec(eval_d(np.zeros(5), 0.0, g), qv)
                u0, _, wd, mg = self.solve_bloch(qv, J0)
                max_flat_ward = max(max_flat_ward, wd)
                min_hard_gap = min(min_hard_gap, mg)
                pr0.append((qv, g, J0, u0))

            A0 = bg_wt * sum(float(np.real(np.vdot(J0, u0))) for ch in bg0 for (_, _, J0, u0) in ch)
            C0 = sum(float(np.real(np.vdot(J0, u0))) for (_, _, J0, u0) in pr0)

            def d1_h(g: list[Any], mu: int) -> tuple[np.ndarray, np.ndarray]:
                e = np.zeros(5)
                e[mu] = eps_fd1
                d_0 = (eval_d(e, 0.0, g) - eval_d(-e, 0.0, g)) / (2.0 * eps_fd1)
                d_90 = np.zeros_like(d_0) if is_n2 else (
                    eval_d(e, 0.5 * math.pi, g) - eval_d(-e, 0.5 * math.pi, g)
                ) / (2.0 * eps_fd1)
                return 0.5 * (d_0 - 1j * d_90), 0.5 * (d_0 + 1j * d_90)

            b_vec = np.zeros(5, dtype=float)
            for mu in range(5):
                val = 0.0 + 0.0j
                for (qa, ga, _, u0a) in bg0[0]:
                    dap, dam = d1_h(ga, mu)
                    for (qb, gb, _, u0b) in pr0:
                        dbp, dbm = d1_h(gb, mu)
                        if self.mod2pi_same(qa + q_t, qb):
                            val += np.vdot(self.assemble_J_vec(dap, qb), u0b)
                        if self.mod2pi_same(qa - q_t, qb):
                            val += np.vdot(self.assemble_J_vec(dam, qb), u0b)
                        if self.mod2pi_same(qb + q_t, qa):
                            val += np.vdot(u0a, self.assemble_J_vec(dbp, qa)) - np.vdot(u0a, self.assemble_H_op(D1_p[mu], qb) @ u0b)
                        if self.mod2pi_same(qb - q_t, qa):
                            val += np.vdot(u0a, self.assemble_J_vec(dbm, qa)) - np.vdot(u0a, self.assemble_H_op(D1_m[mu], qb) @ u0b)
                b_vec[mu] = float(np.real(val)) * math.sqrt(bg_wt)

            R1_all, u1_all = [], []
            max_r1_ward = 0.0
            for ch in bg0:
                r_ch, u_ch = [], []
                for mu in range(5):
                    bks: list[list[Any]] = []

                    def add_bk(kv: np.ndarray, rv: np.ndarray) -> None:
                        for bk in bks:
                            if self.mod2pi_same(bk[0], kv):
                                bk[1] = bk[1] + rv
                                return
                        bks.append([kv, rv.copy()])

                    for (qa, ga, _, u0a) in ch:
                        dap, dam = d1_h(ga, mu)
                        add_bk(qa + q_t, self.assemble_J_vec(dap, qa + q_t) - self.assemble_H_op(D1_p[mu], qa) @ u0a)
                        add_bk(qa - q_t, self.assemble_J_vec(dam, qa - q_t) - self.assemble_H_op(D1_m[mu], qa) @ u0a)
                    r_ch.append(bks)
                    u_bks = []
                    for kv, rv in bks:
                        uv, _, wd_r1, _ = self.solve_bloch(kv, rv)
                        max_r1_ward = max(max_r1_ward, wd_r1)
                        u_bks.append((kv, uv))
                    u_ch.append(u_bks)
                R1_all.append(r_ch)
                u1_all.append(u_ch)

            def d2_dir(vk: tuple[int, ...], v: np.ndarray) -> float:
                D2_0 = get_D2(vk, v)
                tot = 0.0
                for ch in bg0:
                    val = 0.0 + 0.0j
                    for (qa, ga, _, u0a) in ch:
                        d0r = eval_d(np.zeros(5), 0.0, ga)
                        if is_n2:
                            d2_0 = (eval_d(v, 0.0, ga) + eval_d(-v, 0.0, ga) - 2.0 * d0r) / (eps_fd2 ** 2)
                        else:
                            d2_0 = 0.5 * (
                                (eval_d(v, 0.0, ga) + eval_d(-v, 0.0, ga) - 2.0 * d0r)
                                + (eval_d(v, 0.5 * math.pi, ga) + eval_d(-v, 0.5 * math.pi, ga) - 2.0 * d0r)
                            ) / (eps_fd2 ** 2)
                        for (qb, _, _, u0b) in ch:
                            if self.mod2pi_same(qa, qb):
                                val += 2.0 * np.vdot(u0b, self.assemble_J_vec(d2_0, qb)) - np.vdot(u0b, self.assemble_H_op(D2_0, qa) @ u0a)
                    tot += float(np.real(val))
                return tot

            W_dir = np.zeros((5, 5), dtype=float)
            for mu in range(5):
                e = np.zeros(5)
                e[mu] = eps_fd2
                W_dir[mu, mu] = d2_dir((mu,), e)
                for nu in range(mu):
                    e2 = np.zeros(5)
                    e2[mu] = eps_fd2
                    e2[nu] = eps_fd2
                    W_dir[mu, nu] = W_dir[nu, mu] = 0.5 * (d2_dir((mu, nu), e2) - W_dir[mu, mu] - W_dir[nu, nu])

            W_ind = np.zeros((5, 5), dtype=float)
            for ci in range(len(bg0)):
                for mu in range(5):
                    for nu in range(mu + 1):
                        sv = sum(
                            np.vdot(rm, un)
                            for km, rm in R1_all[ci][mu]
                            for kn, un in u1_all[ci][nu]
                            if self.mod2pi_same(km, kn)
                        )
                        W_ind[mu, nu] += 2.0 * float(np.real(sv))
                        if mu != nu:
                            W_ind[nu, mu] += 2.0 * float(np.real(sv))

            W_mat = bg_wt * (W_dir + W_ind)
            ev_W, U_W = eigh(W_mat)
            signed_corr = float(-2.0 * (b_vec @ solve(W_mat, b_vec)))
            abs_corr = float(2.0 * np.sum(((U_W.T @ b_vec) ** 2) / np.abs(ev_W)))
            out_all[kind] = {
                "N": N,
                "bg_mode": bg_mode,
                "A0": float(A0),
                "C0": float(C0),
                "min_hard_gap": float(min_hard_gap),
                "max_flat_ward": float(max_flat_ward),
                "max_r1_ward": float(max_r1_ward),
                "b_norm": float(norm(b_vec)),
                "b_vec": [float(x) for x in b_vec],
                "W_eigs": [float(x) for x in ev_W],
                "W_mat": W_mat.tolist(),
                "signed_corr": signed_corr,
                "abs_corr": abs_corr,
                "signed_over_C0": float(signed_corr / C0),
                "R_abs": float(abs_corr / abs(C0)),
            }
        return out_all


# =============================================================================
# Gate 1: Benchmarks (Torus N=2, Packets, Residue, Coupled Face with S19A c)
# =============================================================================

def _run_face_coupled_test(tube: Any, P_pin: np.ndarray, c_values: dict[str, float], eps_curv: float = 0.001) -> dict[str, Any]:
    """Curved PeriodicWeylTube planar-face stress excitation at S19A microscopic compressibilities."""
    mu = 0.75
    v_p = 0.625
    k_r = 2.0 * math.asinh(mu / 2.0)
    d_r = math.exp(-8.0 * k_r)
    sigma_b = (mu ** 2) * (v_p ** 2) / (4.0 * math.sinh(k_r))
    sig0 = 0.1996014714988883

    def avg_profile(y_arr: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        x = y_arr.astype(np.clongdouble if np.iscomplexobj(y_arr) else np.longdouble)
        e_m = x.real > 0
        a_c = (1.0 + d_r) ** 2
        c_k = k_r * sigma_b
        f_v = np.zeros_like(x)
        g_v = np.zeros_like(x)
        for l_i in range(32, -1, -1):
            b_v = c_k * 120.0 * ((2.0 * k_r) ** l_i) / float(factorial(l_i + 5)) * np.where(
                e_m, ((-1) ** l_i) + 2.0 * d_r * (l_i == 0) + d_r * d_r, a_c
            )
            f_v = f_v * x + b_v
            g_v = g_v * x + (5 + l_i) * b_v
        f_v = (f_v * x + 5.0 * sig0 * e_m) * (x ** 4)
        g_v = (g_v * x + 20.0 * sig0 * e_m) * (x ** 3)
        B_diff = x[:, :, None] - x[:, None, :] + np.eye(6)[None]
        R_inv = 1.0 / B_diff
        prod_r = np.prod(R_inv, axis=2)
        M_val = f_v * prod_r
        grad_v = g_v * prod_r - M_val * R_inv.sum(2) + (M_val[:, :, None] * R_inv).sum(1)
        return M_val.sum(1).astype(y_arr.dtype), grad_v.astype(y_arr.dtype)

    def setup_geom(a_vec: np.ndarray, e_val: float) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        I_e = tube.simp_edge_idx
        g_e = tube.simp_flat_lens + e_val * tube.simp_weyl_lens
        g_e[I_e < tube.n] = a_vec[I_e[I_e < tube.n]]
        G = (g_e @ tube.T5.reshape(15, 25)).reshape(-1, 5, 5)
        V = np.sqrt(det(G)) / 120.0
        W = inv(G)
        dv = 0.5 * W.reshape(-1, 25) @ tube.T5.reshape(15, 25).T
        return V, W, dv

    def local_eval(U_g: tuple[np.ndarray, np.ndarray, np.ndarray], y_v: np.ndarray, c_v: float) -> tuple[Any, np.ndarray, np.ndarray]:
        V, W, dv = U_g
        A_v, Ay = avg_profile(y_v)
        R_v = y_v @ tube.F5
        Y_v = (W @ R_v[:, :, None])[:, :, 0]
        X_v = (Y_v * R_v).sum(1)
        Xy = 2.0 * Y_v @ tube.F5.T
        Xg = -np.einsum("si,pij,sj->sp", Y_v, tube.T5, Y_v, optimize=True)
        F_v = 0.5 * (1.0 + X_v) + c_v * ((X_v - 1.0) ** 2)
        fp = 0.5 + 2.0 * c_v * (X_v - 1.0)
        gY = V[:, None] * (F_v[:, None] * Ay + (A_v * fp)[:, None] * Xy)
        gG = (V * A_v)[:, None] * (F_v[:, None] * dv + fp[:, None] * Xg)
        return np.sum(V * A_v * F_v), gY, gG

    def derivs(U_g: tuple[np.ndarray, np.ndarray, np.ndarray], y_v: np.ndarray, c_v: float) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
        _, G_v, J_v = local_eval(U_g, y_v, c_v)
        H_l, L_l = [], []
        for i in range(6):
            _, w_v, u_v = local_eval(U_g, y_v + 1j * 1e-15 * np.eye(6)[i], c_v)
            H_l.append(w_v.imag / 1e-15)
            L_l.append(u_v.imag / 1e-15)
        return G_v, J_v, np.stack(H_l, 2), np.stack(L_l, 2)

    def frame_q(q_v: float) -> np.ndarray:
        return np.eye(3)[tube.simp_v_site][:, :, :2] * np.exp(1j * q_v * tube.simp_v_sh)[:, :, None]

    def assemble_q(J_v: np.ndarray, q_v: float) -> np.ndarray:
        f_v = J_v * np.exp(-1j * q_v * tube.simp_edge_sh)
        a_out = np.zeros(tube.n + 1, dtype=complex)
        np.add.at(a_out, tube.simp_edge_idx, f_v)
        return a_out[: tube.n]

    n_hat = np.array([0.0, 1.0, math.sqrt(2.0), math.sqrt(3.0), math.sqrt(5.0)])
    n_hat /= norm(n_hat)

    def solve_wall(a_vec: np.ndarray, e_val: float, c_v: float) -> dict[str, np.ndarray]:
        U_g = setup_geom(a_vec, e_val)
        y_v = tube.simp_raw @ n_hat - 0.1
        Z0 = frame_q(0.0).real
        for _ in range(8):
            G_v, J_v, H_v, L_v = derivs(U_g, y_v, c_v)
            g_r = (Z0.swapaxes(1, 2) @ G_v[:, :, None]).sum(0)[:, 0]
            if norm(g_r) < 5e-14:
                break
            K_yy = (Z0.swapaxes(1, 2) @ (H_v @ Z0)).sum(0)
            y_v = y_v - Z0 @ solve(K_yy, g_r)
        res = {"static": assemble_q(J_v, 0.0)}
        q_val = 0.83
        Zq = frame_q(q_val)
        tau = tube.simp_raw[:, :, 0]
        r_v = np.exp(1j * tau * q_val / math.sqrt(2.0))
        r_v[tube.simp_v_site >= 0] = 0.0
        kyy = (Zq.swapaxes(1, 2).conj() @ (H_v @ Zq)).sum(0)
        rhs = (Zq.swapaxes(1, 2).conj() @ (H_v @ r_v[:, :, None])).sum(0)[:, 0]
        r_v = r_v - Zq @ solve(kyy, rhs)
        res["q0p83"] = assemble_q((L_v @ r_v[:, :, None])[:, :, 0], q_val)
        return res

    a_c, _, Z_c, _, _ = tube.solve_free(eps_curv, P_pin)
    fit_f, a_f, _ = tube.fit_flat_recentered(a_c)
    _, Z_f, _ = tube.blocks(a_f, 0.0)

    out_c: dict[str, Any] = {}
    for lbl, c_v in c_values.items():
        jc = solve_wall(a_c, eps_curv, c_v)
        jf = solve_wall(a_f, 0.0, c_v)
        entry: dict[str, Any] = {"c": float(c_v)}
        for key, q_v in [("static", 0.0), ("q0p83", 0.83)]:
            z_ph = np.exp(1j * q_v)
            Hz = Z_c[1] + Z_c[0] / z_ph + Z_c[2] * z_ph
            Hz_f = Z_f[1] + Z_f[0] / z_ph + Z_f[2] * z_ph
            vf = tube.embed(fit_f, z_ph)[1]
            v_null = null_space(vf.conj().T)
            ward_f = float(norm(vf.conj().T @ jf[key]))
            jflat = v_null.conj().T @ jf[key]
            ref_val = float(np.real(np.vdot(jflat, solve(v_null.conj().T @ Hz_f @ v_null, jflat))))
            w_e, u_e = eigh(Hz)
            ix = np.argsort(np.abs(w_e))
            w_e, u_e = w_e[ix], u_e[:, ix]
            proj = u_e.conj().T @ jc[key]
            contrib = (np.abs(proj) ** 2) / w_e
            soft_sum = float(np.sum(contrib[:10]))
            entry[key] = {
                "flat_ward": ward_f,
                "flat_exchange": ref_val,
                "soft_exchange": soft_sum,
                "soft_over_abs_flat": float(soft_sum / abs(ref_val)),
            }
        out_c[lbl] = entry
    return out_c


def _run_packets_and_residue_benchmarks(tube: Any, P_pin: np.ndarray) -> tuple[dict[str, Any], dict[str, Any]]:
    """Independent verification of Packets (5n-3 vs 5(n-1) vs 5n) and Residue (z_*=0.011774 pole)."""
    X_b, Y_b, C_b, F_b = tube.X, tube.Y, tube.C, tube.F

    def assemble_slab(Z_blk: list[np.ndarray], n_slabs: int, kind: str, eta_p: float = 1.0) -> np.ndarray:
        ne = X_b.shape[1]
        nc = C_b.shape[1]
        d_s = ne * (n_slabs + int(kind != "periodic"))
        H = np.zeros((d_s + n_slabs * nc, d_s + n_slabs * nc), dtype=float)
        e_idx = np.arange(ne)
        H0 = Z_blk[1]
        for i in range(n_slabs):
            if i % 2 == 0:
                Lm, Rm, Am, H1 = X_b, Y_b, C_b, H0
            else:
                Lm, Rm, Am, H1 = Y_b, X_b, F_b, Z_blk[2]
            loc_i = (e_idx + ne * i) % d_s
            loc_n = (e_idx + ne * (i + 1)) % d_s
            jj = np.r_[loc_i, loc_n, d_s + i * nc + np.arange(nc)]
            Blk = np.block([
                [0.5 * Lm.T @ H0 @ Lm, Lm.T @ H1 @ Rm, Lm.T @ H0 @ Am],
                [(Lm.T @ H1 @ Rm).T, 0.5 * Rm.T @ H0 @ Rm, (Am.T @ H1 @ Rm).T],
                [Am.T @ H0 @ Lm, Am.T @ H1 @ Rm, Am.T @ H0 @ Am],
            ])
            H[np.ix_(jj, jj)] += Blk
        if kind == "fixed":
            keep = np.delete(np.arange(len(H)), np.r_[e_idx, e_idx + ne * n_slabs])
            H = H[np.ix_(keep, keep)]
        elif kind == "packet":
            H[np.r_[e_idx, e_idx + ne * n_slabs], np.r_[e_idx, e_idx + ne * n_slabs]] += eta_p
        return 0.5 * (H + H.T)

    cases = [
        ("fixed", 1, 1.0), ("packet", 1, 1.0),
        ("fixed", 2, 1.0), ("packet", 2, 1.0), ("periodic", 2, 1.0),
        ("fixed", 3, 1.0), ("packet", 3, 1.0),
        ("fixed", 4, 1.0), ("packet", 4, 1.0), ("periodic", 4, 1.0),
        ("packet", 2, 0.25), ("packet", 2, 4.0),
    ]
    Z_by_eps: dict[float, Any] = {}
    a_by_eps: dict[float, Any] = {}
    for eps_v in (0.002, 0.001):
        a_c, _, Z_c, _, _ = tube.solve_free(eps_v, P_pin)
        a_by_eps[eps_v] = a_c
        Z_by_eps[eps_v] = Z_c

    packets_out: dict[str, Any] = {}
    packets_ok = True
    for kind, n_s, eta_p in cases:
        w2 = eigvalsh(assemble_slab(Z_by_eps[0.002], n_s, kind, eta_p))
        w1 = eigvalsh(assemble_slab(Z_by_eps[0.001], n_s, kind, eta_p))
        n_weak = int(np.sum(np.abs(w1) < 1e-4))
        ld2 = -0.5 * float(np.sum(np.log(np.abs(w2))))
        ld1 = -0.5 * float(np.sum(np.log(np.abs(w1))))
        power = (ld1 - ld2) / math.log(2.0)
        pred = {"fixed": 5 * n_s - 3, "packet": 5 * (n_s - 1), "periodic": 5 * n_s}[kind]
        if n_weak != pred or abs(power - pred) > 0.05:
            packets_ok = False
        packets_out[f"{kind}_N{n_s}_eta{eta_p}"] = {
            "predicted_weak": pred,
            "measured_weak": n_weak,
            "det_scaling_power": float(power),
        }

    # Residue off-support transfer pole isolation at eps = 0.001 (mixed carrier j=0)
    eps_r = 0.001
    a_r = a_by_eps[eps_r]
    H_r = Z_by_eps[eps_r]
    fit_r, a0_r, V_r = tube.fit_flat_recentered(a_r)
    _, H0_r, _ = tube.blocks(a0_r, 0.0)
    s1_r, s2_r, _ = tube.spatial_decomp(H_r[1])
    z_star = float(math.exp(-2.0 * math.acosh(1.0 / s1_r)))

    def build_laurent_pulse(a_v: np.ndarray, e_v: float, j_car: int = 0):
        ns = len(tube.simp_pos)
        lens = tube.simp_flat_lens + e_v * tube.simp_weyl_lens
        mask = tube.simp_edge_idx < tube.n
        lens[mask] = a_v[tube.simp_edge_idx[mask]]
        G = (lens @ tube.T5.reshape(15, 25)).reshape(ns, 5, 5)
        V = np.sqrt(det(G)) / 120.0
        W = inv(G)
        dV = 0.5 * (W.reshape(ns, 25) @ tube.T5.reshape(15, 25).T)
        F_t = tube.F5.T
        u_i, v_i = np.where(tube.simp_v_site >= 0)
        Z_m = np.zeros((ns, 6, 2))
        Z_m[u_i, v_i, tube.simp_v_site[u_i, v_i]] = 1.0

        def ip(R_a: np.ndarray, B_a: np.ndarray) -> np.ndarray:
            return ((R_a.swapaxes(1, 2) @ W @ B_a) * V[:, None, None]).sum(0)

        A_m = F_t @ Z_m
        x_m = F_t @ tube.simp_raw[:, :, j_car, None]
        R_m = x_m - A_m @ solve(ip(A_m, A_m), ip(A_m, x_m))
        d0_val = float(det(ip(A_m, A_m)))

        def J_of_z(z_v: complex) -> np.ndarray:
            ph = z_v ** tube.simp_v_sh
            x0 = F_t @ (Z_m / ph[:, :, None])
            x1 = F_t @ (Z_m * ph[:, :, None])
            m_mat = ip(x0, x1)
            y_m = F_t @ (ph * tube.simp_raw[:, :, 1] * (1 - tube.simp_pos[:, :, 0] % 2))[:, :, None]
            r_m = (y_m - x1 @ solve(m_mat, ip(x0, y_m))) * det(m_mat) / d0_val
            q_m = ((W @ R_m)[:, None, :, 0] * (tube.T5[None] @ (W @ r_m)[:, None])[..., 0]).sum(-1)
            c_m = (R_m.swapaxes(1, 2) @ W @ r_m)[:, 0, 0]
            w_m = (0.5 * V)[:, None] * (dV * c_m[:, None] - q_m) * (z_v ** (-tube.simp_edge_sh))
            f_v = np.zeros(tube.n + 1, dtype=complex)
            np.add.at(f_v, tube.simp_edge_idx, w_m)
            return f_v[:-1]

        L_fft = 16
        k_c = np.fft.fft(np.array([J_of_z(z_v) for z_v in np.exp(2j * math.pi * np.arange(L_fft) / L_fft)]), axis=0).real / L_fft
        coeffs = {i if i < L_fft // 2 else i - L_fft: y for i, y in enumerate(k_c) if norm(y) > 1e-12}
        return lambda z_v: sum(w_c * (z_v ** idx_c) for idx_c, w_c in coeffs.items()), sorted(coeffs.keys())

    J_curv, supp_c = build_laurent_pulse(a_r, eps_r, j_car=0)
    J_flat, _ = build_laurent_pulse(a0_r, 0.0, j_car=0)
    flat_ward_r = float(max(norm(tube.embed(fit_r, z_v)[1].conj().T @ J_flat(z_v)) for z_v in np.exp(2j * math.pi * np.arange(11) / 11)))

    def green_r(z_v: complex, is_flat: bool) -> complex:
        H_u, J_u = (H0_r, J_flat) if is_flat else (H_r, J_curv)
        K_z = H_u[1] + H_u[0] / z_v + H_u[2] * z_v
        if is_flat:
            K_z = K_z + V_r @ V_r.T
        return complex(J_u(1.0 / z_v) @ solve(K_z, J_u(z_v)))

    rings = {}
    for rad in (0.007, 0.020):
        xs = rad * np.exp(2j * math.pi * (np.arange(96) + 0.5) / 96.0)
        wc = np.array([green_r(complex(z_v), False) for z_v in xs])
        wf = np.array([green_r(complex(z_v), True) for z_v in xs])
        rings[rad] = {
            "curved": [float(np.mean(wc * (xs ** n_l)).real) for n_l in (4, 5, 6)],
            "flat": [float(np.mean(wf * (xs ** n_l)).real) for n_l in (4, 5, 6)],
        }
    pole_lags = [rings[0.020]["curved"][i] - rings[0.007]["curved"][i] for i in range(3)]
    lag_ratio_54 = pole_lags[1] / pole_lags[0]
    pole_coeff = pole_lags[0] / (z_star ** 4)
    residue_out = {
        "eps": eps_r,
        "z_star_pencil": z_star,
        "decay_rate_neg_log_z": float(-math.log(z_star)),
        "laurent_support": supp_c,
        "flat_ward": flat_ward_r,
        "lag5_full_curved": rings[0.020]["curved"][1],
        "lag5_full_flat": rings[0.020]["flat"][1],
        "lag5_isolated_pole": pole_lags[1],
        "lag5_over_lag4_ratio": float(lag_ratio_54),
        "ratio_rel_err_vs_z_star": float(abs(lag_ratio_54 / z_star - 1.0)),
        "pole_coefficient": float(pole_coeff),
    }
    return {"pass": packets_ok, "cases": packets_out}, residue_out


def run_gate1_benchmarks(engine: PeriodicA5BlochEngine, tube: Any, P_pin: np.ndarray) -> dict[str, Any]:
    """Verify Torus N=2, Packets, Residue, and Coupled S19A Face traction."""
    ell = np.array([0, 1, -1, 0, 0], dtype=float)
    mm = np.array([0, 1, 0, -1, 0], dtype=float)
    n2_res = engine.evaluate_N(2, ell, mm, ell + mm, strain_step=1e-4, bg_mode="cos", kinds=("scalar",))["scalar"]
    # Convert per-site to Torus.py 4-site motif (factor 4)
    torus_n2 = {
        "A0_motif": 4.0 * n2_res["A0"],
        "C0_motif": 4.0 * n2_res["C0"],
        "min_hard_gap": n2_res["min_hard_gap"],
        "W_eigs_motif": [4.0 * x for x in n2_res["W_eigs"]],
        "signed_corr_motif": 4.0 * n2_res["signed_corr"],
        "signed_over_C0": n2_res["signed_over_C0"],
        "R_abs": n2_res["R_abs"],
        "max_flat_ward": n2_res["max_flat_ward"],
    }

    packets_out, residue_out = _run_packets_and_residue_benchmarks(tube, P_pin)

    # S19A microscopic strained-slab compressibility coupled to curved PeriodicWeylTube:
    # c=0.10583 corresponds to S19A fixed-grain 7-bond K_relax=+0.24884; c=0.7799 corresponds to S19A bulk d2e/dh2=+1.9511.
    face_coupled = _run_face_coupled_test(
        tube,
        P_pin,
        {
            "face_c0p0": 0.0,
            "s19a_krelax_c0p1058": 0.10583,
            "face_c0p5": 0.5,
            "s19a_kbulk_c0p7799": 0.7799,
        },
        eps_curv=0.001,
    )

    gate_pass = (
        abs(torus_n2["A0_motif"] - (-0.06297045)) < 1e-6
        and abs(torus_n2["C0_motif"] - 0.00599018) < 1e-6
        and abs(torus_n2["signed_corr_motif"] - (-0.2978454)) < 5e-5
        and packets_out["pass"]
        and residue_out["flat_ward"] < 1e-13
        and residue_out["ratio_rel_err_vs_z_star"] < 1e-4
        and all(v["q0p83"]["flat_ward"] < 1e-13 for v in face_coupled.values())
        and abs(face_coupled["face_c0p0"]["q0p83"]["soft_over_abs_flat"] - 0.0012620) < 2e-5
    )
    return {
        "gate": "S19N-G1",
        "pass": bool(gate_pass),
        "torus_n2_calibration": torus_n2,
        "packets": packets_out,
        "residue": residue_out,
        "face_coupled_with_s19a_elasticity": face_coupled,
    }


# =============================================================================
# Gate 2: Boundary-Free Periodic IR Scaling & Two-Realization EP Test
# =============================================================================

def run_gate2_ir_torus_and_ep(engine: PeriodicA5BlochEngine) -> dict[str, Any]:
    """Fixed-physical-wavelength periodic IR scaling (N=4..64) comparing Realization 1
    (5-simplex scalar) and Realization 2 (3-hinge Regge barycenter) across both mixed momenta."""
    ell = np.array([0, 1, -1, 0, 0], dtype=float)
    mm = np.array([0, 1, 0, -1, 0], dtype=float)

    # 0. Explicit mixed cross-exchange C12/C11 & C22/C11 between Realization 1 (scalar) and Realization 2 (hinge_bary)
    #    at flat space across N = 4, 8, 16, 32, 64, verifying identical continuum sign AND amplitude!
    cross_exchange_sign_match: dict[str, Any] = {}
    for N_val in (4, 8, 16, 32, 64):
        sc = 2.0 * math.pi / float(N_val)
        qv = sc * ell
        kc = sc * solve(engine.B, ell)
        J1 = engine.assemble_J_vec(engine.simp_d_at(np.zeros(5), np.zeros(5), 0.0, kc, kind="scalar"), qv)
        J2 = engine.assemble_J_vec(engine.simp_d_at(np.zeros(5), np.zeros(5), 0.0, kc, kind="hinge_bary"), qv)
        u1, _, _, _ = engine.solve_bloch(qv, J1)
        u2, _, _, _ = engine.solve_bloch(qv, J2)
        C11 = float(np.real(np.vdot(J1, u1)))
        C22 = float(np.real(np.vdot(J2, u2)))
        C12 = float(np.real(np.vdot(J1, u2)))
        cross_exchange_sign_match[f"N{N_val}"] = {
            "C11": C11,
            "C22": C22,
            "C12": C12,
            "C22_over_C11": float(C22 / C11),
            "C12_over_C11": float(C12 / C11),
            "C12_over_neg_sqrt_abs_C11_C22": float(C12 / (-math.sqrt(abs(C11 * C22)))),  # C11,C22<0 => same sign gives ~+1 (H^+ is indefinite)
        }

    # 1. Main sweep with exact translation-invariant quadrature background (A'(0) = 0 at ALL q_t!)
    #    at q_+ = q_ell + q_m for N = 4, 8, 16, 32, 64, BOTH realizations sharing star_D_at!
    #    Using strain_step=4e-4 keeps eps_edge cleanly above local_star_grad_and_hess roundoff at N=64.
    sweep_quad_plus: dict[str, Any] = {}
    for N_val in (4, 8, 16, 32, 64):
        res = engine.evaluate_N(N_val, ell, mm, ell + mm, strain_step=4e-4, bg_mode="quad", kinds=("scalar", "hinge_bary"))
        sweep_quad_plus[f"N{N_val}"] = {
            k: {fld: v[fld] for fld in ("A0", "C0", "min_hard_gap", "max_flat_ward", "max_r1_ward",
                                        "b_norm", "W_eigs", "signed_corr", "abs_corr", "signed_over_C0", "R_abs")}
            for k, v in res.items()
        }
        if N_val == 64:
            res_64_s4_full = res

    # 2. Second mixed momentum q_- = q_ell - q_m at N = 16, 32, 64 (verify no hidden residual!)
    sweep_quad_minus: dict[str, Any] = {}
    for N_val in (16, 32, 64):
        res = engine.evaluate_N(N_val, ell, mm, ell - mm, strain_step=4e-4, bg_mode="quad", kinds=("scalar", "hinge_bary"))
        sweep_quad_minus[f"N{N_val}"] = {
            k: {fld: v[fld] for fld in ("C0", "b_norm", "W_eigs", "signed_over_C0", "R_abs")}
            for k, v in res.items()
        }

    # 3. Three-step (1.2e-3, 8e-4, 4e-4) joint step-refinement & O(h^2) Richardson verification at N = 64,
    #    independently establishing the O(h^2) truncation regime (ideal step-diff ratio (1.2^2-0.8^2)/(0.8^2-0.4^2) = 5/3 = 1.6667)
    #    above roundoff and verifying exact O(h^2) scaling of differentiated Ward residual max_r1_ward!
    res_64_s12_full = engine.evaluate_N(64, ell, mm, ell + mm, strain_step=1.2e-3, bg_mode="quad", kinds=("scalar", "hinge_bary"))
    res_64_s8_full = engine.evaluate_N(64, ell, mm, ell + mm, strain_step=8.0e-4, bg_mode="quad", kinds=("scalar", "hinge_bary"))
    rich_out: dict[str, Any] = {}
    for k_r in ("scalar", "hinge_bary"):
        W12 = np.array(res_64_s12_full[k_r]["W_mat"])
        W8 = np.array(res_64_s8_full[k_r]["W_mat"])
        W4 = np.array(res_64_s4_full[k_r]["W_mat"])
        b12 = np.array(res_64_s12_full[k_r]["b_vec"])
        b8 = np.array(res_64_s8_full[k_r]["b_vec"])
        b4 = np.array(res_64_s4_full[k_r]["b_vec"])
        W_rich_12_8 = (9.0 * W8 - 4.0 * W12) / 5.0
        b_rich_12_8 = (9.0 * b8 - 4.0 * b12) / 5.0
        W_rich = (4.0 * W4 - W8) / 3.0
        b_rich = (4.0 * b4 - b8) / 3.0
        ev_r128, U_r128 = eigh(W_rich_12_8)
        ev_r, U_r = eigh(W_rich)
        C0_r = res_64_s4_full[k_r]["C0"]
        R_rich_12_8 = float(2.0 * np.sum(((U_r128.T @ b_rich_12_8) ** 2) / np.abs(ev_r128)) / abs(C0_r))
        R_rich = float(2.0 * np.sum(((U_r.T @ b_rich) ** 2) / np.abs(ev_r)) / abs(C0_r))
        signed_rich = float(-2.0 * (b_rich @ solve(W_rich, b_rich)) / C0_r)
        rich_out[k_r] = {
            "R_abs_s12e4": float(res_64_s12_full[k_r]["R_abs"]),
            "R_abs_s8e4": float(res_64_s8_full[k_r]["R_abs"]),
            "R_abs_s4e4": float(res_64_s4_full[k_r]["R_abs"]),
            "R_abs_richardson_12_8": R_rich_12_8,
            "R_abs_richardson_8_4": R_rich,
            "R_abs_richardson": R_rich,
            "rel_diff_rich12_8_vs_rich8_4": float(abs(R_rich_12_8 - R_rich) / abs(R_rich)),
            "signed_over_C0_richardson": signed_rich,
            "W_eigs_richardson": [float(x) for x in ev_r],
            "W_3step_diff_ratio_ideal_5over3": float(norm(W12 - W8) / norm(W8 - W4)),
            "b_3step_diff_ratio_ideal_5over3": float(norm(b12 - b8) / norm(b8 - b4)),
            "max_r1_ward_by_step": {
                "s12e4": float(res_64_s12_full[k_r]["max_r1_ward"]),
                "s8e4": float(res_64_s8_full[k_r]["max_r1_ward"]),
                "s4e4": float(res_64_s4_full[k_r]["max_r1_ward"]),
                "ratio_s8_over_s4_ideal_4": float(res_64_s8_full[k_r]["max_r1_ward"] / res_64_s4_full[k_r]["max_r1_ward"]),
            },
            "rel_diff_s4_vs_rich_R_abs": float(abs(res_64_s4_full[k_r]["R_abs"] - R_rich) / abs(R_rich)),
            "rel_diff_s8_vs_s4_W_eigs": float(norm(np.array(res_64_s8_full[k_r]["W_eigs"]) - np.array(res_64_s4_full[k_r]["W_eigs"])) / norm(np.array(res_64_s4_full[k_r]["W_eigs"]))),
            "rel_diff_s8_vs_s4_b_norm": float(abs(res_64_s8_full[k_r]["b_norm"] - res_64_s4_full[k_r]["b_norm"]) / abs(res_64_s4_full[k_r]["b_norm"])),
        }

    # 4. Compute exact continuum IR scaling exponents from N=32 -> N=64 on Realization 1 (clean asymptotic regime)
    s32 = sweep_quad_plus["N32"]["scalar"]
    s64 = sweep_quad_plus["N64"]["scalar"]
    h32 = sweep_quad_plus["N32"]["hinge_bary"]
    h64 = sweep_quad_plus["N64"]["hinge_bary"]

    exp_C0 = math.log2(abs(s64["C0"] / s32["C0"]))                  # expects +2.0 (C0 ~ N^2)
    exp_b_lat = -math.log2(s64["b_norm"] / s32["b_norm"])           # expects +1.0 (b_lat ~ a^1 => b_phys/C0 ~ a^2, p=2)
    exp_W_lat = -math.log2(max(abs(x) for x in s64["W_eigs"]) / max(abs(x) for x in s32["W_eigs"]))  # expects +2.0 (r=2)
    exp_R_abs_scalar = -math.log2(s64["R_abs"] / s32["R_abs"])      # expects +2.0 (2p - r = +2)
    exp_signed_scalar = -math.log2(abs(s64["signed_over_C0"] / s32["signed_over_C0"]))
    c22_over_c11_64 = h64["C0"] / s64["C0"]

    # Realization 2 also plunges toward zero from N=32 -> N=64 (after its N~28 near-zero W eigenvalue crossing)
    hinge_drop_32_to_64 = h32["R_abs"] / h64["R_abs"]

    # Second mixed channel q_-: hinge_bary drops as exact O(1/N^2) (~3.9x from N=32->64),
    # and scalar is already < 1e-5 at N=64 (even across a small near-zero W eigenvalue crossing).
    q_minus_drop_hinge = sweep_quad_minus["N32"]["hinge_bary"]["R_abs"] / sweep_quad_minus["N64"]["hinge_bary"]["R_abs"]
    q_minus_scalar_64 = sweep_quad_minus["N64"]["scalar"]["R_abs"]

    c12_over_c11_64 = cross_exchange_sign_match["N64"]["C12_over_C11"]
    gate_pass = (
        abs(exp_C0 - 2.0) < 0.02
        and abs(exp_W_lat - 2.0) < 0.10
        and abs(exp_R_abs_scalar - 2.0) < 0.15
        and abs(exp_signed_scalar - 2.0) < 0.15
        and s64["R_abs"] < 5e-5
        and abs(c22_over_c11_64 - 1.0) < 1e-4
        and abs(c12_over_c11_64 - 1.0) < 1e-4
        and hinge_drop_32_to_64 > 5.0
        and h64["R_abs"] < 5e-4
        and q_minus_drop_hinge > 3.5
        and q_minus_scalar_64 < 1e-5
        and rich_out["scalar"]["rel_diff_s8_vs_s4_W_eigs"] < 1e-2
        and rich_out["scalar"]["rel_diff_s8_vs_s4_b_norm"] < 1e-2
        and rich_out["scalar"]["rel_diff_s4_vs_rich_R_abs"] < 0.05
        and rich_out["scalar"]["rel_diff_rich12_8_vs_rich8_4"] < 0.01
        and abs(rich_out["scalar"]["W_3step_diff_ratio_ideal_5over3"] - (5.0 / 3.0)) < 0.15
        and abs(rich_out["scalar"]["b_3step_diff_ratio_ideal_5over3"] - (5.0 / 3.0)) < 0.05
        and rich_out["hinge_bary"]["rel_diff_s8_vs_s4_W_eigs"] < 1e-2
        and rich_out["hinge_bary"]["rel_diff_rich12_8_vs_rich8_4"] < 0.03
        and abs(rich_out["hinge_bary"]["W_3step_diff_ratio_ideal_5over3"] - (5.0 / 3.0)) < 0.15
        and rich_out["hinge_bary"]["R_abs_richardson"] < 4e-4
        and max(sweep_quad_plus[f"N{n}"][k]["max_flat_ward"] for n in (4, 8, 16, 32, 64) for k in ("scalar", "hinge_bary")) < 1e-13
    )
    return {
        "gate": "S19N-G2",
        "pass": bool(gate_pass),
        "scope_note": "Incoherent equal-weight quadrature background (A'(0)=0 exact at all nonzero q_t) probing two conserved lattice stress realizations (scalar 5-simplex vs momentum-normalized 3-hinge curvature improvement). Single-cosine 2*q_ell forcing, support-matter backreaction, and asymptotic behavior beyond N=64 across finite-N W zero-crossings remain open.",
        "two_realization_mixed_cross_exchange": cross_exchange_sign_match,
        "sweep_quad_q_plus": sweep_quad_plus,
        "sweep_quad_q_minus": sweep_quad_minus,
        "N64_joint_step_halving_and_richardson": rich_out,
        "ir_scaling_exponents_N32_to_N64": {
            "C0_N_power": float(exp_C0),
            "b_lat_a_power": float(exp_b_lat),
            "W_lat_a_power": float(exp_W_lat),
            "R_abs_scalar_a_power": float(exp_R_abs_scalar),
            "signed_scalar_a_power": float(exp_signed_scalar),
            "C22_over_C11_at_N64": float(c22_over_c11_64),
            "C12_over_C11_at_N64": float(c12_over_c11_64),
            "hinge_bary_R_abs_drop_N32_to_N64": float(hinge_drop_32_to_64),
            "q_minus_hinge_R_abs_drop_N32_to_N64": float(q_minus_drop_hinge),
            "q_minus_scalar_R_abs_at_N64": float(q_minus_scalar_64),
        },
    }


# =============================================================================
# Gate 3: Lorentzian A_5* Regge + SO(2,1) Fan Prerequisite & Bounded Site-RP
# =============================================================================

def _lorentzian_causal_scan(mesh: Any, ct_vals: tuple[float, ...]) -> dict[str, Any]:
    """Scan causal nondegeneracy across time-stretch ct on A_5* StarFanMesh."""
    B = mesh.B
    eta = np.diag([-1.0, 1.0, 1.0, 1.0, 1.0])
    e_pts = np.array([[s18n.s16n._decode_vertex(u), s18n.s16n._decode_vertex(v)] for u, v in mesh.allE], dtype=float)
    ij3 = list(combinations(range(4), 2))
    ij5 = list(combinations(range(6), 2))
    out: dict[str, Any] = {}
    for ct in ct_vals:
        X_e = e_pts @ B
        X_e[:, :, 0] *= ct
        dX = X_e[:, 1, :] - X_e[:, 0, :]
        s_l = np.einsum("ei,ij,ej->e", dX, eta, dX)
        # Check 3-hinges & 5-simplices
        s3 = s_l[mesh.ix[3]]
        S3 = np.zeros((len(s3), 4, 4))
        for idx, (a, b) in enumerate(ij3):
            S3[:, a, b] = S3[:, b, a] = s3[:, idx]
        det3 = det(0.5 * (S3[:, 0, 1:][:, :, None] + S3[:, 0, 1:][:, None, :] - S3[:, 1:, 1:]))
        n_null_h3_total = int(np.sum(np.abs(det3) < 1e-12))
        n_null_h3_interior = int(np.sum(np.abs(det3[: mesh.nt[3]]) < 1e-12))

        s5 = s_l[mesh.ix[5]]
        S5 = np.zeros((len(s5), 6, 6))
        for idx, (a, b) in enumerate(ij5):
            S5[:, a, b] = S5[:, b, a] = s5[:, idx]
        det5 = det(0.5 * (S5[:, 0, 1:][:, :, None] + S5[:, 0, 1:][:, None, :] - S5[:, 1:, 1:]))
        n_null_s5 = int(np.sum(det5 > -1e-12))
        out[f"ct_{str(ct).replace('.', 'p')}"] = {
            "ct": ct,
            "n_null_interior_3hinges": n_null_h3_interior,
            "n_null_total_3hinges": n_null_h3_total,
            "min_abs_det3": float(np.min(np.abs(det3))),
            "n_nonlorentzian_5simplices": n_null_s5,
            "max_det5": float(np.max(det5)),
            "clean_causal": bool(n_null_h3_total == 0 and n_null_s5 == 0),
        }
    return out


def _lor_geometry_eval(mesh: Any, s_all: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Vectorized real Lorentzian geometry evaluator on StarFanMesh (for strictly causal ct > sqrt(2))."""
    ij5 = list(combinations(range(6), 2))
    ij4 = list(combinations(range(5), 2))
    ij3 = list(combinations(range(4), 2))

    s2 = s_all[mesh.ix[2]]
    g2_01 = 0.5 * (s2[:, 0] + s2[:, 1] - s2[:, 2])
    A2 = 0.5 * np.sqrt(s2[:, 0] * s2[:, 1] - g2_01 ** 2)

    s3 = s_all[mesh.ix[3]]
    S3 = np.zeros((len(s3), 4, 4))
    for idx, (a, b) in enumerate(ij3):
        S3[:, a, b] = S3[:, b, a] = s3[:, idx]
    det3 = det(0.5 * (S3[:, 0, 1:][:, :, None] + S3[:, 0, 1:][:, None, :] - S3[:, 1:, 1:]))
    V3 = np.sqrt(np.abs(det3)) / 6.0
    is_T3 = det3 < 0.0

    s4 = s_all[mesh.ix[4]]
    S4 = np.zeros((len(s4), 5, 5))
    for idx, (a, b) in enumerate(ij4):
        S4[:, a, b] = S4[:, b, a] = s4[:, idx]
    G4inv = inv(0.5 * (S4[:, 0, 1:][:, :, None] + S4[:, 0, 1:][:, None, :] - S4[:, 1:, 1:]))
    N4 = np.zeros((len(s4), 5, 5))
    N4[:, 1:, 1:] = G4inv
    N4[:, 0, 1:] = -G4inv.sum(axis=1)
    N4[:, 1:, 0] = N4[:, 0, 1:]
    N4[:, 0, 0] = G4inv.sum(axis=(1, 2))
    alpha = np.zeros((len(s4), 10))
    for idx, (p, q) in enumerate(ij4):
        alpha[:, idx] = np.arccos(np.clip(-N4[:, p, q] / np.sqrt(N4[:, p, p] * N4[:, q, q]), -1.0, 1.0))

    s5 = s_all[mesh.ix[5]]
    S5 = np.zeros((len(s5), 6, 6))
    for idx, (a, b) in enumerate(ij5):
        S5[:, a, b] = S5[:, b, a] = s5[:, idx]
    G5inv = inv(0.5 * (S5[:, 0, 1:][:, :, None] + S5[:, 0, 1:][:, None, :] - S5[:, 1:, 1:]))
    N5 = np.zeros((len(s5), 6, 6))
    N5[:, 1:, 1:] = G5inv
    N5[:, 0, 1:] = -G5inv.sum(axis=1)
    N5[:, 1:, 0] = N5[:, 0, 1:]
    N5[:, 0, 0] = G5inv.sum(axis=(1, 2))
    ang5 = np.zeros((len(s5), 15))
    for idx, (p, q) in enumerate(ij5):
        npp, nqq, npq = N5[:, p, p], N5[:, q, q], N5[:, p, q]
        detN = npp * nqq - npq ** 2
        mT = detN > 0.0
        mS_pp = (~mT) & (npp > 0.0) & (nqq > 0.0)
        mS_nn = (~mT) & (npp < 0.0) & (nqq < 0.0)
        mS_pn = (~mT) & (npp * nqq < 0.0)
        if np.any(mT):
            ang5[mT, idx] = np.arccos(np.clip(-npq[mT] / np.sqrt(npp[mT] * nqq[mT]), -1.0, 1.0))
        if np.any(mS_pp):
            ang5[mS_pp, idx] = np.where(npq[mS_pp] < 0.0, -1.0, 1.0) * np.arccosh(
                np.maximum(1.0, np.abs(npq[mS_pp]) / np.sqrt(npp[mS_pp] * nqq[mS_pp]))
            )
        if np.any(mS_nn):
            ang5[mS_nn, idx] = np.where(npq[mS_nn] > 0.0, 1.0, -1.0) * np.arccosh(
                np.maximum(1.0, np.abs(npq[mS_nn]) / np.sqrt(npp[mS_nn] * nqq[mS_nn]))
            )
        if np.any(mS_pn):
            ang5[mS_pn, idx] = np.arcsinh(npq[mS_pn] / np.sqrt(-npp[mS_pn] * nqq[mS_pn]))
    return A2, V3, is_T3, alpha, ang5


def _lor_defects_and_action(mesh: Any, s_all: np.ndarray, kappa: float = 0.5) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, float, float]:
    """Evaluate Lorentzian Regge + SO(2,1) separate-side Fan defects, weights, and actions."""
    A2, V3, is_T3, alpha, ang5 = _lor_geometry_eval(mesh, s_all)
    H = np.zeros(len(V3) + 1)
    np.add.at(H, mesh.hidx, ang5)
    D_def = np.where(is_T3, 2.0 * math.pi - H[:-1], -H[:-1])
    S_regge = float(V3 @ D_def)

    K = np.zeros(2 * len(V3) + 1)
    np.add.at(K, mesh.cidx, ang5)
    bend = -K[:-1]
    dfs, wts = [], []
    S_fan = 0.0
    for k, (ii, ia, ib) in mesh.groups.items():
        th = alpha.ravel()[ia]
        be = bend[ib]
        x = np.ones(len(ii))
        y = np.zeros(len(ii))
        z = np.zeros(len(ii))
        for i_s in range(k - 1):
            t_a = th[:, i_s]
            b_a = be[:, i_s] if i_s > 0 else np.zeros(len(ii))
            c_t, s_t = np.cos(t_a), np.sin(t_a)
            c_b, s_b = np.cosh(b_a), np.sinh(b_a)
            u_v = c_b * y + s_b * z
            z = s_b * y + c_b * z
            x, y = c_t * x + s_t * u_v, -s_t * x + c_t * u_v
        df = np.arccos(np.clip(x, -1.0, 1.0)) - th[:, -1]
        dfs.append(df)
        # S_f = (A_2 / (2*k)) * 2*sin^2(df/2) = (A_2 / (4*k)) * df^2 + O(df^4)
        # => exact flat Hessian weight is d^2 S_f / d(df)^2 = A_2 / (2*k)!
        wts.append(A2[ii] / (2.0 * float(k)))
        S_fan += float(np.sum(A2[ii] * (2.0 * np.sin(0.5 * df) ** 2) / (2.0 * k)))
    used_ib = np.unique(np.concatenate([ib.ravel() for (_, _, ib) in mesh.groups.values()]))
    max_onesided_K = float(np.max(np.abs(K[used_ib])))
    return V3, D_def, np.concatenate(dfs), np.concatenate(wts), S_regge, S_fan, max_onesided_K


def run_gate3_lorentzian_and_rp(engine: PeriodicA5BlochEngine) -> dict[str, Any]:
    """Lorentzian A_5* Regge + SO(2,1) Fan (Steps 1-2) and Bounded Euclidean Site-RP control."""
    mesh = engine.m
    causal_scan = _lorentzian_causal_scan(mesh, (1.0, 1.5, 2.0, 3.0))

    ct = 2.0
    eta = np.diag([-1.0, 1.0, 1.0, 1.0, 1.0])
    e_pts = np.array([[s18n.s16n._decode_vertex(u), s18n.s16n._decode_vertex(v)] for u, v in mesh.allE], dtype=float)
    X_e = e_pts @ mesh.B
    X_e[:, :, 0] *= ct
    dX = X_e[:, 1, :] - X_e[:, 0, :]
    s_lor = np.einsum("ei,ij,ej->e", dX, eta, dX)

    # 1. Verify Lorentzian Schlafli identity across ALL 720 5-simplices!
    rng = np.random.default_rng(7)
    eps_sch = 1e-6
    A2_0, V3_0, is_T3_0, _, ang5_0 = _lor_geometry_eval(mesh, s_lor)
    # Perturb all edges simultaneously by independent random noise and check sum_h V3_h * d(ang5) per 5-simplex
    # Build V3 per (5-simplex, 15 hinges) directly from m.hidx[:720]!
    hidx_720 = mesh.hidx[: mesh.nt[5]]
    V3_pad = np.r_[V3_0, 0.0]
    V3_720 = V3_pad[hidx_720]
    ds_rand = rng.normal(size=len(s_lor)) * eps_sch
    _, _, _, _, ang5_p = _lor_geometry_eval(mesh, s_lor + ds_rand)
    _, _, _, _, ang5_m = _lor_geometry_eval(mesh, s_lor - ds_rand)
    dang_720 = (ang5_p[: mesh.nt[5]] - ang5_m[: mesh.nt[5]]) / (2.0 * eps_sch)
    max_schlafli_720 = float(np.max(np.abs(np.sum(V3_720 * dang_720, axis=1))))

    # 2. Flat deficit, flat one-sided boosts, and direct A_2/(2k) Fan Hessian normalization calibration!
    V3_f, D_f, df_f, wt_f, S_R0, S_F0, flat_max_K = _lor_defects_and_action(mesh, s_lor, kappa=0.5)
    flat_max_D = float(np.max(np.abs(D_f)))
    flat_max_df = float(np.max(np.abs(df_f)))
    eps_cal = 1e-5
    eid0 = engine.sel0_ordered[0]
    sp0 = s_lor.copy(); sp0[eid0] += eps_cal
    sm0 = s_lor.copy(); sm0[eid0] -= eps_cal
    _, _, dfp0, _, _, sf_p0, _ = _lor_defects_and_action(mesh, sp0)
    _, _, dfm0, _, _, sf_m0, _ = _lor_defects_and_action(mesh, sm0)
    d2_sf_direct = (sf_p0 + sf_m0 - 2.0 * S_F0) / (eps_cal ** 2)
    ddf0 = (dfp0 - dfm0) / (2.0 * eps_cal)
    d2_sf_hess_formula = float(np.sum(wt_f * (ddf0 ** 2)))
    fan_hess_norm_rel_err = float(abs(d2_sf_direct - d2_sf_hess_formula) / abs(d2_sf_direct))

    # 3. Exact 31x31 flat Lorentzian Bloch Hessian H_R(k) and H_F(k) across lightcone!
    eps_h = 1e-6
    dV3_da = np.zeros((len(V3_f), 31), dtype=float)
    ddf_da = np.zeros((len(df_f), 31), dtype=float)
    for a in range(31):
        eid = engine.sel0_ordered[a]
        sp = s_lor.copy()
        sp[eid] += eps_h
        sm = s_lor.copy()
        sm[eid] -= eps_h
        V3p, _, dfp, _, _, _, _ = _lor_defects_and_action(mesh, sp)
        V3m, _, dfm, _, _, _, _ = _lor_defects_and_action(mesh, sm)
        dV3_da[:, a] = (V3p - V3m) / (2.0 * eps_h)
        ddf_da[:, a] = (dfp - dfm) / (2.0 * eps_h)

    B_lor = mesh.B.copy()
    B_lor[:, 0] *= ct

    def bloch_HR_HF(k_cart: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        k_lat = B_lor @ k_cart
        dD_db = np.zeros((len(V3_f), 31), dtype=complex)
        ddf_db = np.zeros((len(df_f), 31), dtype=complex)
        c_ph = np.cos(engine.star_g @ k_lat)
        s_ph = np.sin(engine.star_g @ k_lat)
        for b in range(31):
            mask = engine.star_etype == b
            dc = np.zeros_like(s_lor)
            dc[mask] = eps_h * c_ph[mask]
            ds = np.zeros_like(s_lor)
            ds[mask] = eps_h * s_ph[mask]
            _, Dcp, dfcp, _, _, _, _ = _lor_defects_and_action(mesh, s_lor + dc)
            _, Dcm, dfcm, _, _, _, _ = _lor_defects_and_action(mesh, s_lor - dc)
            _, Dsp, dfsp, _, _, _, _ = _lor_defects_and_action(mesh, s_lor + ds)
            _, Dsm, dfsm, _, _, _, _ = _lor_defects_and_action(mesh, s_lor - ds)
            dD_db[:, b] = ((Dcp - Dcm) + 1j * (Dsp - Dsm)) / (2.0 * eps_h)
            ddf_db[:, b] = ((dfcp - dfcm) + 1j * (dfsp - dfsm)) / (2.0 * eps_h)
        HR = dV3_da.T @ dD_db
        HF = (ddf_da.T * wt_f[None, :]) @ ddf_db
        dx0 = engine.vec @ B_lor
        ph = np.exp(1j * (engine.vec @ k_lat)) - 1.0
        V_k = 2.0 * (dx0 @ eta) * ph[:, None]
        return HR, HF, V_k

    dispersion_out: dict[str, Any] = {}
    for lbl, k_c in [
        ("timelike_0p2_0", np.array([0.2, 0.0, 0.0, 0.0, 0.0])),
        ("timelike_0p25_0p2", np.array([0.25, 0.2, 0.0, 0.0, 0.0])),
        ("null_0p2_0p2", np.array([0.2, 0.2, 0.0, 0.0, 0.0])),
        ("null_0p1_0p1", np.array([0.1, 0.1, 0.0, 0.0, 0.0])),
        ("spacelike_0_0p2", np.array([0.0, 0.2, 0.0, 0.0, 0.0])),
    ]:
        HR, HF, V_k = bloch_HR_HF(k_c)
        P_k = null_space(V_k.conj().T, rcond=1e-10)
        entry: dict[str, Any] = {
            "k_cart": k_c.tolist(),
            "ward_HR": float(norm(HR @ V_k)),
            "ward_HF": float(norm(HF @ V_k)),
            "herm_HR": float(norm(HR - HR.conj().T)),
            "herm_HF": float(norm(HF - HF.conj().T)),
            "by_kappa": {},
        }
        for kap_v in (0.0, 0.5, -0.5):
            Ht = 0.5 * ((HR + kap_v * HF) + (HR + kap_v * HF).conj().T)
            ev = eigvalsh(P_k.conj().T @ Ht @ P_k)
            ix = np.argsort(np.abs(ev))[:6]
            entry["by_kappa"][f"kap_{kap_v:+.1f}"] = {
                "n_neg": int(np.sum(ev < -1e-9)),
                "n_pos": int(np.sum(ev > 1e-9)),
                "smallest6_by_abs": [float(x) for x in ev[ix]],
                "max_5_graviton_abs": float(np.max(np.abs(ev[ix[:5]]))),
            }
        dispersion_out[lbl] = entry

    # 3b. Explicitly refine all 5 graviton dispersion roots omega_a(k)/|k| at true kap=+0.50
    #     via exact time-lag decomposition + brentq on ordered projected eigenvalues inside
    #     [0.99, 1.01] and verify 5D continuum TT-graviton polarization subspace overlap!
    b0_lor = B_lor[:, 0]
    t_lags = engine.star_g @ b0_lor
    uniq_t = np.unique(np.round(t_lags, 12))
    dx0_lor = engine.vec @ B_lor
    dx_sp = dx0_lor[:, 1:]
    graviton_roots_out: dict[str, Any] = {}
    for d_lbl, k_sp in [
        ("axis_0p1_0_0_0", np.array([0.1, 0.0, 0.0, 0.0])),
        ("diag_0p08_0p08_0_0", np.array([0.08, 0.08, 0.0, 0.0])),
    ]:
        kmag = float(norm(k_sp))
        sp_phase = engine.star_g @ (B_lor[:, 1:] @ k_sp)
        HR_lag = np.zeros((len(uniq_t), 31, 31), dtype=complex)
        HF_lag = np.zeros((len(uniq_t), 31, 31), dtype=complex)
        for u_i, t_val in enumerate(uniq_t):
            dD_u = np.zeros((len(V3_f), 31), dtype=complex)
            ddf_u = np.zeros((len(df_f), 31), dtype=complex)
            for b in range(31):
                mask = (engine.star_etype == b) & (np.abs(t_lags - t_val) < 1e-9)
                if not np.any(mask):
                    continue
                dc = np.zeros_like(s_lor)
                dc[mask] = eps_h * np.cos(sp_phase[mask])
                ds = np.zeros_like(s_lor)
                ds[mask] = eps_h * np.sin(sp_phase[mask])
                _, Dcp, dfcp, _, _, _, _ = _lor_defects_and_action(mesh, s_lor + dc)
                _, Dcm, dfcm, _, _, _, _ = _lor_defects_and_action(mesh, s_lor - dc)
                _, Dsp, dfsp, _, _, _, _ = _lor_defects_and_action(mesh, s_lor + ds)
                _, Dsm, dfsm, _, _, _, _ = _lor_defects_and_action(mesh, s_lor - ds)
                dD_u[:, b] = ((Dcp - Dcm) + 1j * (Dsp - Dsm)) / (2.0 * eps_h)
                ddf_u[:, b] = ((dfcp - dfcm) + 1j * (dfsp - dfsm)) / (2.0 * eps_h)
            HR_lag[u_i] = dV3_da.T @ dD_u
            HF_lag[u_i] = (ddf_da.T * wt_f[None, :]) @ ddf_u

        # Cross-check exact time-lag decomposition against direct bloch_HR_HF at null cone
        HR_dir_n, HF_dir_n, _ = bloch_HR_HF(np.r_[kmag, k_sp])
        ph_null = np.exp(1j * kmag * uniq_t)
        lag_decomp_err = float(max(
            norm(np.tensordot(ph_null, HR_lag, axes=(0, 0)) - HR_dir_n),
            norm(np.tensordot(ph_null, HF_lag, axes=(0, 0)) - HF_dir_n),
        ))
        H_tot_lag = HR_lag + 0.5 * HF_lag

        def eval_Hr(c_val: float) -> tuple[np.ndarray, np.ndarray]:
            om_v = c_val * kmag
            ph_t = np.exp(1j * om_v * uniq_t)
            Ht_v = np.tensordot(ph_t, H_tot_lag, axes=(0, 0))
            Ht_v = 0.5 * (Ht_v + Ht_v.conj().T)
            k_lat_v = B_lor @ np.r_[om_v, k_sp]
            V_v = 2.0 * (dx0_lor @ eta) * (np.exp(1j * (engine.vec @ k_lat_v)) - 1.0)[:, None]
            P_v = null_space(V_v.conj().T, rcond=1e-10)
            Hr_v = P_v.conj().T @ Ht_v @ P_v
            return 0.5 * (Hr_v + Hr_v.conj().T), P_v

        c_lo, c_hi = 0.99, 1.01
        ev_lo = eigvalsh(eval_Hr(c_lo)[0])
        ev_hi = eigvalsh(eval_Hr(c_hi)[0])
        Hr_null, P_null = eval_Hr(1.0)
        ev_null = eigvalsh(Hr_null)
        n_neg_lo = int(np.sum(ev_lo < -1e-12))
        n_neg_hi = int(np.sum(ev_hi < -1e-12))

        # Exact 5D continuum spatial TT-graviton basis perpendicular to k_sp at null cone
        k_lat_null = B_lor @ np.r_[kmag, k_sp]
        ph_mid_n = np.exp(0.5j * (engine.vec @ k_lat_null))
        e_perp = null_space(k_sp[None, :])
        e1, e2, e3 = e_perp[:, 0], e_perp[:, 1], e_perp[:, 2]
        H_tt = [
            np.outer(e1, e1) - np.outer(e2, e2),
            np.outer(e1, e1) + np.outer(e2, e2) - 2.0 * np.outer(e3, e3),
            np.outer(e1, e2) + np.outer(e2, e1),
            np.outer(e1, e3) + np.outer(e3, e1),
            np.outer(e2, e3) + np.outer(e3, e2),
        ]
        U_tt_raw = np.column_stack([np.einsum("ei,ij,ej->e", dx_sp, h_m, dx_sp) * ph_mid_n for h_m in H_tt])
        Q_tt, _ = qr(P_null @ (P_null.conj().T @ U_tt_raw))

        speeds_5: list[float] = []
        eigs_at_roots: list[float] = []
        bracket_lo_eigs: list[float] = []
        bracket_hi_eigs: list[float] = []
        tt_overlaps: list[float] = []
        root_vecs: list[np.ndarray] = []
        dc_chk = 1e-8
        for r_idx in range(1, 6):
            c_rt = float(brentq(lambda cv, ri=r_idx: float(eigvalsh(eval_Hr(cv)[0])[ri]), c_lo, c_hi, xtol=1e-13, rtol=1e-13))
            Hr_rt, P_rt = eval_Hr(c_rt)
            ev_rt, U_rt = eigh(Hr_rt)
            u_edge = P_rt @ U_rt[:, r_idx]
            speeds_5.append(c_rt)
            eigs_at_roots.append(float(ev_rt[r_idx]))
            bracket_lo_eigs.append(float(eigvalsh(eval_Hr(c_rt - dc_chk)[0])[r_idx]))
            bracket_hi_eigs.append(float(eigvalsh(eval_Hr(c_rt + dc_chk)[0])[r_idx]))
            tt_overlaps.append(float(norm(Q_tt.conj().T @ u_edge)))
            root_vecs.append(u_edge)

        U_roots_mat = np.column_stack(root_vecs)
        root_vecs_min_sv = float(np.min(svd(U_roots_mat, compute_uv=False)))
        Q_roots_orth, _ = qr(U_roots_mat)
        tt_subspace_cosines = [float(x) for x in svd(Q_tt.conj().T @ Q_roots_orth, compute_uv=False)]

        graviton_roots_out[d_lbl] = {
            "k_space": k_sp.tolist(),
            "k_mag": kmag,
            "n_time_lags": int(len(uniq_t)),
            "lag_decomp_err_vs_direct": lag_decomp_err,
            "bracket_c_interval": [c_lo, c_hi],
            "bracket_n_neg_lo": n_neg_lo,
            "bracket_n_neg_hi": n_neg_hi,
            "conformal_eig_at_null": float(ev_null[0]),
            "grav5_at_0p99k": [float(x) for x in ev_lo[1:6]],
            "grav5_at_1p00k": [float(x) for x in ev_null[1:6]],
            "grav5_at_1p01k": [float(x) for x in ev_hi[1:6]],
            "five_graviton_speeds_omega_over_k": speeds_5,
            "eig_residuals_at_roots": eigs_at_roots,
            "max_abs_eig_at_roots": float(max(abs(x) for x in eigs_at_roots)),
            "tight_bracket_halfwidth_dc": dc_chk,
            "tight_bracket_lo_eigs": bracket_lo_eigs,
            "tight_bracket_hi_eigs": bracket_hi_eigs,
            "individual_tt_subspace_overlaps": tt_overlaps,
            "root_vecs_min_singular_value": root_vecs_min_sv,
            "tt_5d_subspace_principal_cosines": tt_subspace_cosines,
            "min_tt_subspace_principal_cosine": float(min(tt_subspace_cosines)),
            "max_speed_dev_from_1": float(max(abs(c - 1.0) for c in speeds_5)),
        }

    # 4. Step 2: Lorentzian curved 4D static Ricci-flat Weyl 2-slab bare vertex-0 lapse/shift lifting!
    def weyl_spatial_shift(X0: np.ndarray, X1: np.ndarray) -> np.ndarray:
        dx = X1 - X0
        p12 = (dx[:, 1] * X0[:, 2] - dx[:, 2] * X0[:, 1]) ** 2
        p34 = (dx[:, 3] * X0[:, 4] - dx[:, 4] * X0[:, 3]) ** 2
        p13 = (dx[:, 1] * X0[:, 3] - dx[:, 3] * X0[:, 1]) ** 2
        p24 = (dx[:, 2] * X0[:, 4] - dx[:, 4] * X0[:, 2]) ** 2
        return -(1.0 / 3.0) * (p12 + p34 - p13 - p24)

    m0_v = np.all(e_pts[:, 0, :] == 0, axis=1)
    m1_v = np.all(e_pts[:, 1, :] == 0, axis=1)
    lapse_shift_out: dict[str, Any] = {}
    for eps_w in (0.0, 0.002, 0.004):
        def S_v0(dx0: np.ndarray, ew: float = eps_w) -> float:
            Xc = X_e.copy()
            Xc[m0_v, 0, :] += dx0
            Xc[m1_v, 1, :] += dx0
            dXc = Xc[:, 1, :] - Xc[:, 0, :]
            sc = np.einsum("ei,ij,ej->e", dXc, eta, dXc) + ew * weyl_spatial_shift(Xc[:, 0, :], Xc[:, 1, :])
            _, _, _, _, sr, sf, _ = _lor_defects_and_action(mesh, sc, kappa=0.5)
            return sr + 0.5 * sf

        f0_v = S_v0(np.zeros(5))
        h_v = 5e-4
        g5 = np.zeros(5)
        H5 = np.zeros((5, 5))
        for mu in range(5):
            e_m = np.zeros(5)
            e_m[mu] = h_v
            fp, fm = S_v0(e_m), S_v0(-e_m)
            g5[mu] = (fp - fm) / (2.0 * h_v)
            H5[mu, mu] = (fp + fm - 2.0 * f0_v) / (h_v ** 2)
            for nu in range(mu):
                e2 = np.zeros(5)
                e2[mu] = h_v
                e2[nu] = h_v
                H5[mu, nu] = H5[nu, mu] = 0.5 * ((S_v0(e2) + S_v0(-e2) - 2.0 * f0_v) / (h_v ** 2) - H5[mu, mu] - H5[nu, nu])
        ev5 = eigvalsh(H5)
        lapse_shift_out[f"eps_{eps_w:.3f}"] = {
            "eps_weyl": eps_w,
            "grad_v0_norm": float(norm(g5)),
            "lapse_H00": float(H5[0, 0]),
            "eigs_5x5": [float(x) for x in ev5],
        }
    lapse_scale_ratio = lapse_shift_out["eps_0.004"]["lapse_H00"] / lapse_shift_out["eps_0.002"]["lapse_H00"]

    # 5. Exact periodic unit-cell Bloch Euclidean conformal mode vs TT-graviton control (zero frozen exterior!)
    X_eucl = e_pts @ mesh.B
    s_flat_e = ((X_eucl[:, 1, :] - X_eucl[:, 0, :]) ** 2).sum(1)
    ij5 = list(combinations(range(6), 2))
    s5_f = s_flat_e[mesh.ix[5]]
    S5f = np.zeros((len(s5_f), 6, 6))
    for idx, (a, b) in enumerate(ij5):
        S5f[:, a, b] = S5f[:, b, a] = s5_f[:, idx]
    g_min_flat = float(np.min(eigvalsh(0.5 * (S5f[:, 0, 1:][:, :, None] + S5f[:, 0, 1:][:, None, :] - S5f[:, 1:, 1:]))))

    dx0_e = engine.vec @ engine.B
    s0_31 = np.sum(dx0_e ** 2, axis=1)
    ell_c = np.array([0, 1, -1, 0, 0], dtype=float)
    bloch_conformal: dict[str, Any] = {}
    for N_c in (8, 16):
        # Exact lattice-commensurate finite N-periodic torus wavevector: exp(i N k_lat[mu]) = 1 identically!
        k_lat_c = (2.0 * math.pi / float(N_c)) * ell_c
        k_cart_c = solve(engine.B, k_lat_c)
        torus_per_err = float(np.max(np.abs(np.exp(1j * float(N_c) * k_lat_c) - 1.0)))
        Hk_c = engine.H_bloch(k_lat_c)
        Vk_c = engine.V_bloch(k_lat_c)
        Pk_c = null_space(Vk_c.conj().T, rcond=1e-10)
        ev_c = eigvalsh(0.5 * (Pk_c.conj().T @ Hk_c @ Pk_c + (Pk_c.conj().T @ Hk_c @ Pk_c).conj().T))
        ph_mid = np.exp(0.5j * (engine.vec @ k_lat_c))
        u_conf = s0_31 * ph_mid
        u_conf_p = Pk_c @ (Pk_c.conj().T @ u_conf)
        ray_conf = float(np.real(np.vdot(u_conf, Hk_c @ u_conf)) / np.real(np.vdot(u_conf_p, u_conf_p)))
        perp_basis = null_space(k_cart_c[None, :])
        e_a, e_b = perp_basis[:, 0], perp_basis[:, 1]
        u_tt = ((dx0_e @ e_a) ** 2 - (dx0_e @ e_b) ** 2) * ph_mid
        u_tt_p = Pk_c @ (Pk_c.conj().T @ u_tt)
        ray_tt = float(np.real(np.vdot(u_tt, Hk_c @ u_tt)) / np.real(np.vdot(u_tt_p, u_tt_p)))
        bloch_conformal[f"N{N_c}"] = {
            "ell_int": [int(x) for x in ell_c],
            "k_cart_norm": float(norm(k_cart_c)),
            "max_torus_periodicity_err": torus_per_err,
            "conformal_rayleigh_S_E": ray_conf,
            "tt_graviton_rayleigh_S_E": ray_tt,
            "min_hard_eig": float(ev_c[0]),
            "n_neg_hard_eigs": int(np.sum(ev_c < -1e-10)),
        }

    null_drop_ratio = (
        dispersion_out["null_0p2_0p2"]["by_kappa"]["kap_+0.5"]["max_5_graviton_abs"]
        / dispersion_out["null_0p1_0p1"]["by_kappa"]["kap_+0.5"]["max_5_graviton_abs"]
    )

    gate_pass = (
        causal_scan["ct_1p0"]["n_null_interior_3hinges"] == 288
        and causal_scan["ct_1p0"]["n_null_total_3hinges"] == 576
        and causal_scan["ct_1p5"]["clean_causal"]
        and causal_scan["ct_2p0"]["clean_causal"]
        and causal_scan["ct_3p0"]["clean_causal"]
        and max_schlafli_720 < 1e-8
        and flat_max_D < 1e-13
        and flat_max_df < 1e-13
        and flat_max_K < 1e-13
        and fan_hess_norm_rel_err < 1e-8
        and dispersion_out["timelike_0p2_0"]["by_kappa"]["kap_+0.5"]["n_neg"] == 1
        and dispersion_out["timelike_0p25_0p2"]["by_kappa"]["kap_+0.5"]["n_neg"] == 1
        and dispersion_out["spacelike_0_0p2"]["by_kappa"]["kap_+0.5"]["n_neg"] == 6
        and all(
            v["bracket_n_neg_lo"] == 6
            and v["bracket_n_neg_hi"] == 1
            and v["lag_decomp_err_vs_direct"] < 1e-7
            and v["max_abs_eig_at_roots"] < 1e-10
            and all(x < 0.0 for x in v["tight_bracket_lo_eigs"])
            and all(x > 0.0 for x in v["tight_bracket_hi_eigs"])
            and v["root_vecs_min_singular_value"] > 0.80
            and v["min_tt_subspace_principal_cosine"] > 0.999
            and v["max_speed_dev_from_1"] < 5e-3
            for v in graviton_roots_out.values()
        )
        and null_drop_ratio > 12.0
        and max(v["ward_HR"] for v in dispersion_out.values()) < 1e-7
        and max(v["ward_HF"] for v in dispersion_out.values()) < 1e-7
        and abs(lapse_scale_ratio - 4.0) < 0.35
        and all(v["max_torus_periodicity_err"] < 1e-13 for v in bloch_conformal.values())
        and bloch_conformal["N8"]["conformal_rayleigh_S_E"] < -0.04
        and bloch_conformal["N8"]["tt_graviton_rayleigh_S_E"] > 0.03
        and bloch_conformal["N8"]["n_neg_hard_eigs"] == 1
    )
    return {
        "gate": "S19N-G3",
        "pass": bool(gate_pass),
        "causal_phase_scan": causal_scan,
        "ct_2p0_geometry": {
            "max_schlafli_720": max_schlafli_720,
            "flat_max_abs_deficit": flat_max_D,
            "flat_max_abs_onesided_boost_K": flat_max_K,
            "flat_max_abs_fan_df": flat_max_df,
            "fan_hess_A2_over_2k_direct_action_rel_err": fan_hess_norm_rel_err,
            "n_timelike_3hinges": int(np.sum(is_T3_0)),
            "n_spacelike_3hinges": int(np.sum(~is_T3_0)),
        },
        "lorentzian_dispersion_ct_2p0": dispersion_out,
        "explicit_5_graviton_roots_kap_pos0p5": graviton_roots_out,
        "null_graviton_O_k4_drop_0p2_to_0p1": float(null_drop_ratio),
        "curved_weyl_2slab_lapse_shift_ct_2p0": {
            "scope_note": "Bare 5-coordinate vertex-0 lapse/shift curvature along the analytical static 4D Ricci-flat Weyl embedding (holding the other 57 interior edges on the analytical Weyl profile; full hard-relaxed 62x62 Lorentzian Schur complement left to Sprint 20).",
            "runs": lapse_shift_out,
            "lapse_H00_scale_0p004_over_0p002": float(lapse_scale_ratio),
        },
        "periodic_bloch_euclidean_conformal_control": {
            "scope_note": "Exact lattice-commensurate finite N=8, 16 periodic skew-torus Bloch Hessian test (k_lat = (2pi/N)*[0,1,-1,0,0], exp(i N k_lat)=1 to <1e-15, zero frozen exterior) showing the smooth GHP conformal mode lowers S_E quadratically while small amplitudes remain strictly inside any local Gram floor < flat_min_gram. No reflected-kernel site-RP proof is performed here.",
            "flat_min_gram": g_min_flat,
            "bloch_conformal_vs_tt": bloch_conformal,
        },
    }


# =============================================================================
# Gate 4: Calibrations & MUST-FAIL Controls
# =============================================================================

def run_gate4_controls(engine: PeriodicA5BlochEngine, g1: dict[str, Any], g3: dict[str, Any]) -> dict[str, Any]:
    """Four physics MUST-FAIL controls for Sprint 19N."""
    # Control 1: Artificial static pin P = p0*I_5 masks the N=2 Torus anomaly as eps -> 0 at fixed p0,
    # whereas taking p0 -> 0 first at fixed curvature restores the exact -0.29785 anomaly.
    ell = np.array([0, 1, -1, 0, 0], dtype=float)
    mm = np.array([0, 1, 0, -1, 0], dtype=float)
    n2 = engine.evaluate_N(2, ell, mm, ell + mm, strain_step=1e-4, bg_mode="cos", kinds=("scalar",))["scalar"]
    W_m = 4.0 * np.array(n2["W_mat"])
    b_m = 4.0 * np.array(n2["b_vec"])
    unpinned_corr = float(-2.0 * (b_m @ solve(W_m, b_m)))
    p0 = 1.0
    eps_small = 1e-3
    # Reduced correction with pin t^T P t / 2 is +2 * eps^2 * b^T (P - eps^2 W / 2)^{-1} b (Wait: S_red = -(1/2)(eps^2 W/2 -> +t^T P t/2):
    # Effective quadratic form is (P - eps^2 W / 2)? Check GPT Pro line 351: eps^2 b^T (P - eps^2 W / 2)^{-1} b -> O(eps^2) = 1e-6!)
    # Exact sign: S_red = -0.5*(eps^2 A + 2 eps j B + j^2 C) + 0.5 t^T P t = 0.5 t^T (P - 0.5 eps^2 W) t - eps j b^T t
    # Minimizing in t gives -0.5 eps^2 j^2 b^T (P - 0.5 eps^2 W)^{-1} b => -d^2 S/dj^2 extra term = +eps^2 b^T (P - 0.5 eps^2 W)^{-1} b!
    pinned_small_eps = float((eps_small ** 2) * (b_m @ solve(p0 * np.eye(5) - 0.5 * (eps_small ** 2) * W_m, b_m)))
    pin_zero_first = float((eps_small ** 2) * (b_m @ solve(1e-14 * np.eye(5) - 0.5 * (eps_small ** 2) * W_m, b_m)))
    c1_pass = abs(pinned_small_eps) < 1e-5 * abs(unpinned_corr) and abs(pin_zero_first - unpinned_corr) / abs(unpinned_corr) < 1e-4

    # Control 2: Isotropic ct = 1.0 FAILS causal nondegeneracy (288 interior / 576 total exact null 3-hinges)
    c2_pass = (
        g3["causal_phase_scan"]["ct_1p0"]["n_null_interior_3hinges"] == 288
        and g3["causal_phase_scan"]["ct_1p0"]["n_null_total_3hinges"] == 576
        and not g3["causal_phase_scan"]["ct_1p0"]["clean_causal"]
    )

    # Control 3: Unstabilized (kap=0.0) and wrong-sign (kap=-0.5) Lorentzian Regge FAIL inside-lightcone stability
    n_neg_k0 = g3["lorentzian_dispersion_ct_2p0"]["timelike_0p2_0"]["by_kappa"]["kap_+0.0"]["n_neg"]
    n_neg_km = g3["lorentzian_dispersion_ct_2p0"]["timelike_0p2_0"]["by_kappa"]["kap_-0.5"]["n_neg"]
    n_neg_kp = g3["lorentzian_dispersion_ct_2p0"]["timelike_0p2_0"]["by_kappa"]["kap_+0.5"]["n_neg"]
    c3_pass = n_neg_k0 == 6 and n_neg_km == 6 and n_neg_kp == 1

    # Control 4 (non-tautological): Periodic Euclidean Bloch conformal mode is strictly negative while TT graviton is strictly positive
    bc8 = g3["periodic_bloch_euclidean_conformal_control"]["bloch_conformal_vs_tt"]["N8"]
    c4_pass = bc8["conformal_rayleigh_S_E"] < -0.02 and bc8["tt_graviton_rayleigh_S_E"] > 0.02 and bc8["n_neg_hard_eigs"] == 1

    gate_pass = c1_pass and c2_pass and c3_pass and c4_pass
    return {
        "gate": "S19N-G4",
        "pass": bool(gate_pass),
        "must_fail_controls": {
            "C1_artificial_pin_masks_anomaly_order_of_limits": {
                "pass": bool(c1_pass),
                "unpinned_corr": unpinned_corr,
                "pinned_fixed_p0_small_eps": pinned_small_eps,
                "p0_to_zero_first": pin_zero_first,
            },
            "C2_isotropic_ct1_null_3hinge_singularity": {
                "pass": bool(c2_pass),
                "n_null_interior_3hinges_ct1": int(g3["causal_phase_scan"]["ct_1p0"]["n_null_interior_3hinges"]),
                "n_null_total_3hinges_ct1": int(g3["causal_phase_scan"]["ct_1p0"]["n_null_total_3hinges"]),
            },
            "C3_lorentzian_regge_without_positive_fan_has_5_extra_negative_modes": {
                "pass": bool(c3_pass),
                "n_neg_kap0": n_neg_k0,
                "n_neg_kap_neg0p5": n_neg_km,
                "n_neg_kap_pos0p5": n_neg_kp,
            },
            "C4_periodic_euclidean_conformal_negative_vs_tt_positive": {
                "pass": bool(c4_pass),
                "N8_conformal_rayleigh": float(bc8["conformal_rayleigh_S_E"]),
                "N8_tt_graviton_rayleigh": float(bc8["tt_graviton_rayleigh_S_E"]),
                "N8_n_neg_hard_eigs": int(bc8["n_neg_hard_eigs"]),
            },
        },
    }


def main() -> None:
    t0 = time.time()
    mesh = s18n.s16n.StarFanMesh()
    engine = PeriodicA5BlochEngine(mesh, kap=0.5)
    tube = s18n.PeriodicWeylTube(mesh, [np.zeros(5, dtype=int)])
    _, V_t = tube.embed()
    B_n = null_space(V_t.T)
    H0_t = sum(tube.blocks(tube.zero, 0.0)[1])
    P_pin = B_n @ solve(B_n.T @ H0_t @ B_n, B_n.T)

    g1 = run_gate1_benchmarks(engine, tube, P_pin)
    g2 = run_gate2_ir_torus_and_ep(engine)
    g3 = run_gate3_lorentzian_and_rp(engine)
    g4 = run_gate4_controls(engine, g1, g3)

    all_pass = bool(g1["pass"] and g2["pass"] and g3["pass"] and g4["pass"])
    elapsed = time.time() - t0

    out = {
        "sprint": "S19N",
        "title": "Boundary-Free Periodic IR Torus Scaling, Two-Realization EP Test, Coupled S19A Face Traction, and Lorentzian A_5* Regge + SO(2,1) Fan",
        "ALL_PASS": all_pass,
        "elapsed_seconds": float(elapsed),
        "gates": {
            "S19N-G1": g1,
            "S19N-G2": g2,
            "S19N-G3": g3,
            "S19N-G4": g4,
        },
        "physics_verdict": {
            "periodic_ir_weak_orbit_remnant": "O_A2_SUPPRESSION_IN_QUADRATURE_SCALAR_QPLUS_AND_HINGE_QMINUS_WITH_FINITE_N_W_CROSSINGS",
            "two_realization_ep_continuum": "MATCHED_CONTINUUM_EXCHANGE_AND_SIGN_SINGLE_COSINE_AND_BACKREACTION_OPEN",
            "lorentzian_a5_regge_plus_so21_fan_step1": "CLEAN_CAUSAL_5_UNIT_SPEED_GRAVITON_ROOTS_AT_TRUE_KAP_POS0P5_CT_2P0",
            "lorentzian_curved_lapse_shift_step2": "BARE_WEYL_VERTEX0_LIFTED_AT_O_EPS2_HARD_SCHUR_OPEN",
            "euclidean_conformal_mode_inside_gram_floor": "GHP_NEGATIVE_CONFORMAL_MODE_INTACT_ON_PERIODIC_BLOCH_TORUS_SITE_RP_NOT_NUMERICALLY_PROVED",
        },
    }

    res_dir = TIER1_DIR / "results"
    res_dir.mkdir(parents=True, exist_ok=True)
    out_path = res_dir / "s19n_ir_torus_scaling_and_lorentzian_fan.json"
    out_path.write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")

    print(f"S19N ALL_PASS={all_pass} elapsed={elapsed:.2f}s")
    for k, g in out["gates"].items():
        print(f"  {k}: pass={g['pass']}")
    ir_e = g2["ir_scaling_exponents_N32_to_N64"]
    print(f"  G2 IR scaling (N=32->64): C0~N^{ir_e['C0_N_power']:.3f}, W~a^{ir_e['W_lat_a_power']:.3f}, "
          f"R_abs_scalar~a^{ir_e['R_abs_scalar_a_power']:.3f} (N=64: {g2['sweep_quad_q_plus']['N64']['scalar']['R_abs']:.3e}), "
          f"C22/C11={ir_e['C22_over_C11_at_N64']:.6f}, hinge_bary drop={ir_e['hinge_bary_R_abs_drop_N32_to_N64']:.2f}x")
    print(f"  G3 Lorentzian ct=2.0: Schlafli={g3['ct_2p0_geometry']['max_schlafli_720']:.2e}, "
          f"timelike n_neg(kap=+0.5)={g3['lorentzian_dispersion_ct_2p0']['timelike_0p2_0']['by_kappa']['kap_+0.5']['n_neg']}, "
          f"null O(k^4) drop={g3['null_graviton_O_k4_drop_0p2_to_0p1']:.2f}x, "
          f"lapse_H00 0.004/0.002={g3['curved_weyl_2slab_lapse_shift_ct_2p0']['lapse_H00_scale_0p004_over_0p002']:.3f}")
    ax_rt = g3["explicit_5_graviton_roots_kap_pos0p5"]["axis_0p1_0_0_0"]
    dg_rt = g3["explicit_5_graviton_roots_kap_pos0p5"]["diag_0p08_0p08_0_0"]
    print(f"  G3 5-graviton brentq roots: axis max_dev={ax_rt['max_speed_dev_from_1']:.4f} "
          f"(res={ax_rt['max_abs_eig_at_roots']:.2e}, min_TT_cos={ax_rt['min_tt_subspace_principal_cosine']:.6f}), "
          f"diag max_dev={dg_rt['max_speed_dev_from_1']:.4f} "
          f"(res={dg_rt['max_abs_eig_at_roots']:.2e}, min_TT_cos={dg_rt['min_tt_subspace_principal_cosine']:.6f})")
    print(f"Wrote {out_path}")


if __name__ == "__main__":
    main()
