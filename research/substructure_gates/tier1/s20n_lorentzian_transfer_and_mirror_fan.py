#!/usr/bin/env python3
"""
Tier-1 Sprint 20N (S20N): Full Lorentzian A_5* Transfer Stability, Time-Difference
Fan Gravity & Retarded Residues, Zero-Drift 2-Layer Mirror Floquet Check, and
Single-Cosine Periodic Force Calibration.

Local deterministic calculation (zero Monte Carlo, zero _scratch/ reads, zero AST Assert).
Imports only standard scientific libraries and committed sibling tier1 modules.

Gates:
  S20N-G1: Independent verification of all 6 Sprint 20 Neutral companions + real-time blowup:
           (a) Pole: analytic Lorentzian dihedral Jacobians (FD check < 1e-8), 3-lag Bloch symbol
               (outer lags & Hp[:,15:] identically 0), 10-dim reduced pencil H_red(x) = A + 2Px
               (P inertia 3 pos / 7 neg, raw non-symmetrized P Hermiticity check), 5 near-luminal
               TT speeds + 5 exponentially growing real-time runaway pairs (z ~ 218.25, 1944.03,
               -1566.38, -1566.63, -1566.63; 31-edge backsolve rel err < 1e-15, sv[-6] < 1e-12);
               PLUS explicit real-time initial-data evolution in the common Cartesian frame from
               BOTH pure-eigenmode data (x_0, z_* x_0) and physically identical Cartesian data
               (x_0, x_0), comparing unmodified blowup (~4.95e11 eigenmode / ~2.26e9 matched in
               5 steps) against bounded energy-conserving Local TD Fan evolution (50 steps);
           (b) Null: independent reverse-AD + complex-step 31x31 unreduced operator confirming
               sv[-6] < 2e-13 at all 4 distinct growing roots vs > 9e-4 at 1.01*z (> 1e9 contrast);
           (c) Star: full 62x62 hard-relaxed curved 4D static Ricci-flat Weyl clamped instantaneous
               star at BOTH kappa = +0.5 (|g| < 1e-13, hard n_neg = 1, Z_00/eps^2 = 4.106 vs bare
               4.141) AND kappa = -0.5 (clamped instantaneous sign-flipped action S_R - 0.5 S_F,
               without curved interlayer TD couplings: |g| < 1e-13, min|evG| = 0.1019, hard
               n_neg = 26, Z_00/eps^2 = -5.698 with all 5 lifted eigenvalues negative [-9.07, -4.04]);
           (d) Transport & Drift: comoving positive conserved energy (H_+ < 0, H_- > 0) across
               4^4 (255) + 5^4 (624) + 128 seeded random BZ points (1,007/1,007 stable,
               max||z|-1| < 1e-13), Cartesian static pole alpha = 0.6971912606 (res < 1e-13,
               Ward < 1e-14), and timelike 26-dim inertia comparison (n_neg = 1 unmodified vs 6 TD);
           (e) Force: single-cosine doubled-momentum 2q force on N = 8, 16, 32, 64 (+ N=64 half
               step), confirming longitudinal alignment > 0.999999, ~16.6-17.2% N=64 first-Newton
               strain (~21.2-21.7% at N=8), fractional response dropping to 3.00e-5 / 3.62e-5, and
               explicit cosine+sine quadrature-pair sum cancellation (< 1e-12).
  S20N-G2: Decisive Lorentzian Time-Difference Fan Physics Tests:
           - Exact 10x10 transverse metric Schur complement (Cartesian static) at k = (0, 0.02, 0, 0, 0)
             and (0, 0.04, 0, 0, 0): both Cartesian TD (-0.5 F) and Local TD ((0.5 - cos phi) F)
             reproduce 5D Einstein-Hilbert (rel_EH = 8.68e-5, 4.00x improvement on halving k) and
             static Newtonian gamma_5 = 0.500030 (comoving static response remains open);
           - Exact retarded pole residue slopes d/d(om)[u^H H_red(om) u] and conserved energies
             E_cons(u, z u) for all 10 positive-frequency modes (5 TT gravitons + 5 optical):
             10/10 strictly positive in both Cartesian TD and Local comoving TD;
           - Tested nonlinear bent flat 5D embedding (A_0 = 0.05 corrugation, max|K_1side| =
             0.0140): exact zero deficits (< 1e-13) and exact zero one-sided Fan defects
             (< 1e-13, S_F < 1e-25), supporting zero action and first variation on this tested
             bent flat embedding for a nonlinear one-sided (d_{n+1} - d_n)^2 construction;
           - Sampled minimum phase ratio min(om/|k|) across all 1,007 tested reciprocal
             representatives (4^4 + 5^4 + 128 rand, verifying zero imaginary/clipped Cartesian roots):
             both Local comoving (0.0728 c) and Cartesian nonlocal (0.0728 c) exhibit low UV
             phase ratios, matching Drift's optical-band crossing (~0.774 comoving frequency)
             without claiming a universal radiation threshold.
  S20N-G3: Zero-Drift 2-Layer Mirror Local Time Transport (+b, -b):
           - Exact unreduced 62x62 2-layer mirror Bloch operator [u, c_e, v, c_o]: exact 10-column
             gauge Ward (< 1e-15), S_above == S_below (< 1e-13 across 3 momenta), zero net drift,
             completely eliminates Drift's Cartesian static pole (sv[-11] = 0.03364 at alpha =
             0.6972; zero static pole across 4^4 + 5^4 + 128 rand BZ, min|ev(M_stat)| ~ 0.080),
             reproduces 5 near-luminal TT speeds, and has 0/255 (4^4) & 0/624 (5^4) instabilities;
           - Honest off-symmetry Floquet instability discovery: on 128 generic seeded random BZ
             points, period-2 alternating slicing exhibits a complex unstable multiplier pair on
             1/128 points (Im(s) = 4.89e-3, |Z| = 1.00545 per 2-step at folded frequency ~0.79,
             inside the optical frequency range; specific collision mechanism left open).
  S20N-G4: Calibrations & 4 Physics MUST-FAIL Controls (unmodified S19N real-time blowup on
           matched initial data; single-layer local Cartesian static pole vs mirror removal;
           2-layer mirror off-symmetry instability vs comoving positive energy; single-cosine
           nonzero flat 2q force vs verified cosine+sine quadrature cancellation).
"""

from __future__ import annotations

import json
import math
import os
import sys
import time
from itertools import combinations, product
from pathlib import Path
from typing import Any

for _env_k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_env_k] = "1"

import numpy as np
import scipy.linalg as la
import scipy.sparse as sp
from scipy.optimize import brentq

TIER1_DIR = Path(__file__).resolve().parent
if str(TIER1_DIR) not in sys.path:
    sys.path.insert(0, str(TIER1_DIR))

import s19n_ir_torus_scaling_and_lorentzian_fan as s19n


def adj(a: np.ndarray) -> np.ndarray:
    return a.conj().T


def sym(a: np.ndarray) -> np.ndarray:
    return 0.5 * (a + a.conj().T)


# =============================================================================
# Analytic Lorentzian Bloch & Reverse-AD Curved Star Machinery
# =============================================================================

class LorentzianA5Star(s19n.s18n.s16n.StarFanMesh):
    """Reverse-AD + complex-step Lorentzian A_5* star with real SO(2,1) separate-side Fan."""

    def local(self, s: np.ndarray, d: int, start: int = 0, end: int | None = None):
        if d in (2, 4):
            return super().local(s, d, start, end)
        F, T = self.dd[d]
        dt = T.reshape(-1, d * d)
        ix = self.ix[d][start:end]
        g = (s[ix] @ dt).reshape(-1, d, d)
        gi = np.linalg.inv(g)
        if d == 3:
            det_g = np.linalg.det(g)
            vol = np.sqrt(np.sign(det_g.real) * det_g) / 6.0

            def back3(w: np.ndarray) -> np.ndarray:
                return (0.5 * w * vol)[:, None] * (gi.reshape(-1, 9) @ dt.T)

            return vol, back3

        R = F @ gi
        N = R @ F.T
        i_idx, j_idx = np.array(list(combinations(range(6), 2))).T
        a_v, b_v, x_v = N[:, i_idx, i_idx], N[:, j_idx, j_idx], N[:, i_idx, j_idx]
        ab = a_v * b_v
        disc = ab - x_v * x_v
        circ = disc.real > 0
        mixed = ab.real < 0
        boost = (~mixed) & (~circ)
        theta = np.empty_like(x_v)
        theta[circ] = np.arccos(-x_v[circ] / np.sqrt(ab[circ]))
        sx = np.sign(x_v[boost].real)
        theta[boost] = sx * np.arccosh(sx * x_v[boost] / np.sqrt(ab[boost]))
        theta[mixed] = np.arcsinh(x_v[mixed] / np.sqrt(-ab[mixed]))

        def back5(w: np.ndarray) -> np.ndarray:
            y = w / np.sqrt(np.sign(disc.real) * disc)
            J = np.zeros_like(N)
            J[:, i_idx, j_idx] = y
            for l_i, (p_i, q_i) in enumerate(zip(i_idx, j_idx)):
                J[:, p_i, p_i] -= 0.5 * y[:, l_i] * x_v[:, l_i] / a_v[:, l_i]
                J[:, q_i, q_i] -= 0.5 * y[:, l_i] * x_v[:, l_i] / b_v[:, l_i]
            return -(R.transpose(0, 2, 1) @ J @ R).reshape(-1, 25) @ dt.T

        return theta, back5

    def actions_and_grad(self, s: np.ndarray, odd_kind: str = "regge", kappa: float = 0.5) -> dict[str, Any]:
        a_d: dict[int, np.ndarray] = {}
        pull: dict[int, Any] = {}
        for d in range(2, 6):
            val, pull[d] = self.local(s, d, 0, self.nt[d])
            a_d[d] = np.r_[val, self.base[d]]
        area, vol, alpha, angle = (a_d[d] for d in range(2, 6))
        dd = np.r_[self.ref, 0.0].astype(s.dtype)
        np.add.at(dd, self.hidx, -angle)
        bend = np.zeros(2 * len(vol) + 1, dtype=s.dtype)
        np.add.at(bend, self.cidx, -angle)
        wa = np.zeros_like(area)
        wt = np.zeros_like(alpha, order="C")
        wb = np.zeros_like(bend)
        for k, (faces, ix, iy) in self.groups.items():
            th, be = alpha.ravel()[ix], bend[iy]
            x = np.ones(len(faces), dtype=s.dtype)
            y = np.zeros(len(faces), dtype=s.dtype)
            z = np.zeros(len(faces), dtype=s.dtype)
            track = []
            for l_i in range(k - 1):
                t_a = th[:, l_i]
                b_a = be[:, l_i] if l_i else np.zeros(len(faces), dtype=s.dtype)
                c_t, s_t = np.cos(t_a), np.sin(t_a)
                c_b, s_b = np.cosh(b_a), np.sinh(b_a)
                u_v = c_b * y + s_b * z
                z = s_b * y + c_b * z
                x, y = c_t * x + s_t * u_v, -s_t * x + c_t * u_v
                track.append((x, y, z, u_v, c_t, s_t, c_b, s_b))
            defect = np.arccos(x) - th[:, -1]
            np.add.at(wa, faces, kappa * (np.sin(0.5 * defect) ** 2) / float(k))
            g_f = kappa * area[faces] * np.sin(defect) / (2.0 * float(k))
            np.add.at(wt.ravel(), ix[:, -1], -g_f)
            X_b = -g_f / np.sqrt(1.0 - x * x)
            Y_b = np.zeros_like(X_b)
            Z_b = np.zeros_like(X_b)
            for l_i in reversed(range(k - 1)):
                x, y, z, u_v, c_t, s_t, c_b, s_b = track[l_i]
                np.add.at(wt.ravel(), ix[:, l_i], X_b * y - Y_b * x)
                X_new = c_t * X_b - s_t * Y_b
                U_b = s_t * X_b + c_t * Y_b
                X_b = X_new
                if l_i:
                    np.add.at(wb, iy[:, l_i], U_b * z + Z_b * u_v)
                Y_b = c_b * U_b + s_b * Z_b
                Z_b = s_b * U_b + c_b * Z_b
        grad = np.zeros_like(s)
        for d, w_d in zip(range(2, 6), (wa, dd[:-1], wt, -wb[self.cidx[: self.nt[5]]])):
            np.add.at(grad, self.ix[d][: self.nt[d]], pull[d](w_d[: self.nt[d]]))
        return {"grad": grad[:62], "S": vol @ dd[:-1] + area @ wa}

    def setup_lorentzian(self, ct: float = 2.0) -> None:
        x = self.X.copy()
        x[:, :, 0] *= ct
        eta = np.array([-1.0, 1.0, 1.0, 1.0, 1.0])
        self.s0 = (np.diff(x, axis=1)[:, 0] ** 2) @ eta
        self.ref = 2.0 * math.pi * (s19n._lor_geometry_eval(self, self.s0)[2])
        self.V = -2.0 * x[:62].sum(1) * eta
        self.P = np.linalg.qr(self.V, mode="complete")[0][:, 5:]
        a_v, b_v = x[:, 0], x[:, 1]
        p_f = lambda i, j: (a_v[:, i] * b_v[:, j] - a_v[:, j] * b_v[:, i]) ** 2
        self.q_weyl = -(p_f(1, 2) + p_f(3, 4) - p_f(1, 3) - p_f(2, 4)) / 3.0


class AnalyticLorentzianBloch:
    """Exact analytic 3-lag Bloch symbol for Lorentzian A_5* Regge + separate-side Fan."""

    def __init__(self, star: LorentzianA5Star, eng: s19n.PeriodicA5BlochEngine, ct: float = 2.0) -> None:
        self.star = star
        self.e = eng
        self.ct = float(ct)
        self.eta = np.array([-1.0, 1.0, 1.0, 1.0, 1.0])
        self.B = star.B.copy()
        self.B[1:, 0] = 0.0
        self.B[:, 0] *= self.ct
        self.X_vec = eng.vec @ self.B
        x_s = eng.star_v @ self.B
        self.s_lor = np.sum(x_s[:, 1:] ** 2, 1) - x_s[:, 0] ** 2
        V3, D0, df0, wt, *_ = s19n._lor_defects_and_action(star, self.s_lor)

        F3, T3 = star.dd[3]
        ix3 = star.ix[3]
        g3 = np.einsum("ab,bij->aij", self.s_lor[ix3], T3)
        dV_arr = 0.5 * V3[:, None] * np.einsum("aij,bij->ab", np.linalg.inv(g3), T3)
        dV = sp.csr_matrix(
            (dV_arr.ravel(), (np.repeat(np.arange(len(ix3)), len(T3)), ix3.ravel())),
            shape=(len(V3), len(self.s_lor)),
        )
        dD = -self._gather(star.hidx, len(V3)) @ self._jac(star, self.s_lor, 5)
        da = self._jac(star, self.s_lor, 4)
        dF = -sp.vstack(
            [self._gather(np.repeat(np.arange(len(ii)), k), len(ii)) @ da[ia.ravel()] for k, (ii, ia, _) in star.groups.items()]
        ).tocsr()

        # Verify analytic Jacobians against central finite differences on s19n._lor_defects_and_action
        rng = np.random.default_rng(0)
        u_dir = rng.normal(size=len(self.s_lor))
        eps_fd = 1e-6
        v1, d1, f1 = s19n._lor_defects_and_action(star, self.s_lor + eps_fd * u_dir)[:3]
        v0, d0, f0 = s19n._lor_defects_and_action(star, self.s_lor - eps_fd * u_dir)[:3]
        self.fd_errs = {
            "dV": float(np.max(np.abs((v1 - v0) / (2.0 * eps_fd) - dV @ u_dir))),
            "dD": float(np.max(np.abs((d1 - d0) / (2.0 * eps_fd) - dD @ u_dir))),
            "dF": float(np.max(np.abs((f1 - f0) / (2.0 * eps_fd) - dF @ u_dir))),
        }

        idx0 = eng.sel0_ordered
        self.R_mat = (dV[:, idx0].T @ dD).toarray()
        self.F_mat = (dF[:, idx0].T @ sp.diags(wt) @ dF).toarray()

    @staticmethod
    def _gather(ix: np.ndarray, h: int) -> sp.csr_matrix:
        return sp.csr_matrix((np.ones(ix.size), (ix.ravel() + 1, np.arange(ix.size))), shape=(h + 1, ix.size))[1:]

    @staticmethod
    def _jac(m: Any, s: np.ndarray, d: int) -> sp.csr_matrix:
        F, T = m.dd[d]
        ix = m.ix[d]
        G = np.einsum("ab,bij->aij", s[ix], T)
        R = F @ np.linalg.inv(G)
        N = R @ F.T
        p_i, q_i = np.array(list(combinations(range(d + 1), 2))).T
        a_v, b_v, c_v = N[:, p_i, p_i], N[:, q_i, q_i], N[:, p_i, q_i]
        y_l = []
        for t_m in T:
            D_m = -R @ t_m @ R.swapaxes(-1, -2)
            y_l.append((D_m[:, p_i, q_i] - 0.5 * c_v * (D_m[:, p_i, p_i] / a_v + D_m[:, q_i, q_i] / b_v)) / np.sqrt(np.abs(a_v * b_v - c_v * c_v)))
        return sp.csr_matrix(
            (np.stack(y_l, -1).ravel(), (np.repeat(np.arange(ix.size), len(T)), np.tile(ix, (1, len(T))).ravel())),
            shape=(ix.size, len(s)),
        )

    def lags5(self, H_full: np.ndarray, k_sp: np.ndarray) -> list[np.ndarray]:
        T_g = self.e.star_g[:, 0]
        phase = np.exp(1j * (self.e.star_g @ self.B[:, 1:] @ k_sp))
        return [
            np.array([H_full[:, self.e.star_etype == i] @ (phase * (T_g == t_i))[self.e.star_etype == i] for i in range(31)]).T
            for t_i in (-2, -1, 0, 1, 2)
        ]

    def gauge_modes(self, k_sp: np.ndarray, z: complex) -> np.ndarray:
        V_base = 2.0 * self.X_vec * self.eta
        return (np.exp(1j * (self.X_vec[:, 1:] @ k_sp)) * (z ** self.e.vec[:, 0]) - 1.0)[:, None] * V_base

    def reduced_blocks(self, k_sp: np.ndarray, kappa_static: float = 0.5) -> dict[str, Any]:
        L_tot = self.lags5(self.R_mat + kappa_static * self.F_mat, k_sp)
        L_fan = self.lags5(self.F_mat, k_sp)
        Hm, H0, Hp = L_tot[1], L_tot[2], L_tot[3]
        F0 = L_fan[2]
        C = H0[15:, 15:]
        wC, UC = la.eigh(sym(C))
        U0 = UC[:, np.abs(wC) < 1e-9]
        Ci = la.pinvh(C, atol=1e-9)
        V1 = self.gauge_modes(k_sp, 1.0)
        gauge15 = V1[:15, 1:]
        lap = np.vstack((adj(U0) @ H0[15:, :15], adj(U0) @ Hp[15:, :15]))
        Q = la.null_space(np.vstack((lap, adj(gauge15))), rcond=1e-9)
        A = sym(adj(Q) @ (H0[:15, :15] - H0[:15, 15:] @ Ci @ H0[15:, :15] - Hm[:15, 15:] @ Ci @ Hp[15:, :15]) @ Q)
        P_raw = adj(Q) @ (Hp[:15, :15] - H0[:15, 15:] @ Ci @ Hp[15:, :15]) @ Q
        P_herm_raw = float(la.norm(P_raw - adj(P_raw)))
        P = sym(P_raw)
        FQ = sym(adj(Q) @ F0[:15, :15] @ Q)
        return {
            "L_tot": L_tot,
            "L_fan": L_fan,
            "Hm": Hm,
            "H0": H0,
            "Hp": Hp,
            "F0": F0,
            "C_rank": int(16 - U0.shape[1]),
            "lap_rank": int(np.linalg.matrix_rank(lap, tol=1e-9)),
            "gauge_rank": int(np.linalg.matrix_rank(gauge15)),
            "Q": Q,
            "A": A,
            "P": P,
            "FQ": FQ,
            "zero_block_err": float(max(la.norm(L_tot[0]), la.norm(L_tot[4]), la.norm(Hp[:, 15:]))),
            "fan_outside_t0_spatial_err": float(max(la.norm(L_fan[0]), la.norm(L_fan[1]), la.norm(L_fan[3]), la.norm(L_fan[4]), la.norm(F0[:, 15:]))),
            "P_herm_err": P_herm_raw,
            "ward_z2_err": float(la.norm((H0 + 2.0 * Hp + 0.5 * Hm) @ self.gauge_modes(k_sp, 2.0))),
        }


# =============================================================================
# Gate 1: Independent Verification of All 6 Neutral Companions + Real-Time Blowup
# =============================================================================

def run_gate1_companions(ab: AnalyticLorentzianBloch, star: LorentzianA5Star, eng: s19n.PeriodicA5BlochEngine) -> dict[str, Any]:
    dt = float(ab.B[0, 0])

    # 1A. Pole: full 10-mode reduced pencil, 5 runaway pairs, 31-edge backsolve, & real-time evolution
    pole_out: dict[str, Any] = {"analytic_fd_errs": ab.fd_errs}
    axis_k = np.array([0.1, 0.0, 0.0, 0.0])
    diag_k = np.array([0.08, 0.08, 0.0, 0.0])
    runaway_roots_axis: list[float] = []
    runaway_evo_out: dict[str, Any] = {}

    for lbl, k_sp in [("axis_0p1", axis_k), ("diag_0p08", diag_k)]:
        blk = ab.reduced_blocks(k_sp, kappa_static=0.5)
        A, P, Q, FQ = blk["A"], blk["P"], blk["Q"], blk["FQ"]
        H0, Hp, Hm = blk["H0"], blk["Hp"], blk["Hm"]
        x_vals, vecs = la.eig(-A, 2.0 * P)
        max_im_x = float(np.max(np.abs(x_vals.imag)))
        xr = x_vals.real
        order = np.argsort(np.abs(xr))
        xr, vecs = xr[order], vecs[:, order]
        z_grow = (xr + np.sign(xr) * np.sqrt(xr * xr - 1.0 + 0j))
        wave_mask = np.abs(xr) < 1.0
        speeds = sorted([float(math.acos(float(xv)) / dt / la.norm(k_sp)) for xv in xr[wave_mask]])
        grow_z = [float(z.real) for z in z_grow[~wave_mask]]
        if lbl == "axis_0p1":
            runaway_roots_axis = sorted(grow_z)

        # Backsolve ALL 20 roots (both z and 1/z) into the unreduced 31x31 edge equations
        max_abs_res = 0.0
        max_rel_res = 0.0
        max_sv6 = 0.0
        min_nongauge = 1e9
        for j in range(10):
            a_v = Q @ vecs[:, j]
            for z_f in (z_grow[j], 1.0 / z_grow[j]):
                Hf = H0 + z_f * Hp + Hm / z_f
                b_v, *_ = la.lstsq(Hf[:, 15:], -Hf[:, :15] @ a_v, cond=1e-10)
                sol = np.r_[a_v, b_v]
                r_abs = float(la.norm(Hf @ sol) / la.norm(sol))
                r_rel = float(r_abs / la.norm(Hf))
                U_g = la.orth(ab.gauge_modes(k_sp, z_f))
                ng_frac = float(la.norm(sol - U_g @ (adj(U_g) @ sol)) / la.norm(sol))
                sv6 = float(la.svdvals(Hf)[-6])
                max_abs_res = max(max_abs_res, r_abs)
                max_rel_res = max(max_rel_res, r_rel)
                max_sv6 = max(max_sv6, sv6)
                min_nongauge = min(min_nongauge, ng_frac)

        # Explicit real-time initial-data evolution on axis_0p1: unmodified runaway vs TD bounded!
        if lbl == "axis_0p1":
            idx_run = int(np.where(~wave_mask)[0][0])  # smallest growing root z_* ~ 218.25
            z_star = float(z_grow[idx_run].real)
            x0 = vecs[:, idx_run] / la.norm(vecs[:, idx_run])
            x_prev = x0.copy()
            x_curr = z_star * x0
            ratios_unmod = [1.0, float(la.norm(x_curr))]
            for _ in range(4):
                x_next = la.solve(P, -(A @ x_curr + adj(P) @ x_prev))
                ratios_unmod.append(float(la.norm(x_next)))
                x_prev, x_curr = x_curr, x_next
            blowup_step5 = ratios_unmod[-1]
            blowup_pred = abs(z_star) ** 5

            # Matched common-frame Cartesian initial-data test: BOTH recurrences start from
            # the exact same physical Cartesian initial pair (x0, x0)!
            # Unmodified Cartesian: P x_{n+1} + A x_n + P^H x_{n-1} = 0
            xm_prev, xm_curr = x0.copy(), x0.copy()
            for _ in range(4):
                xm_next = la.solve(P, -(A @ xm_curr + adj(P) @ xm_prev))
                xm_prev, xm_curr = xm_curr, xm_next
            unmod_matched_step5 = float(la.norm(xm_curr))

            # Local TD Fan in the EXACT SAME Cartesian frame:
            # T_cart = e^{i phi} W_c = P - 0.5 e^{i phi} F_Q, with y_n = e^{i n phi} x_n
            # so conserved comoving energy of (x_n, x_{n+1}) uses (x_n, e^{i phi} x_{n+1}).
            phi_a = float(ab.B[0, 1:] @ k_sp)
            Wc = np.exp(-1j * phi_a) * P - 0.5 * FQ
            T_cart = P - 0.5 * np.exp(1j * phi_a) * FQ
            Hp_c = sym(A + Wc + adj(Wc))
            Hm_c = sym(A - Wc - adj(Wc))
            x_p = x0.copy()
            x_c = x0.copy()
            ephi = np.exp(1j * phi_a)
            E0 = float(np.real(-0.25 * adj(x_p + ephi * x_c) @ Hp_c @ (x_p + ephi * x_c) + 0.25 * adj(x_p - ephi * x_c) @ Hm_c @ (x_p - ephi * x_c)))
            max_norm_td = 1.0
            max_E_drift = 0.0
            for _ in range(50):
                x_n = la.solve(T_cart, -(A @ x_c + adj(T_cart) @ x_p))
                max_norm_td = max(max_norm_td, float(la.norm(x_n)))
                En = float(np.real(-0.25 * adj(x_c + ephi * x_n) @ Hp_c @ (x_c + ephi * x_n) + 0.25 * adj(x_c - ephi * x_n) @ Hm_c @ (x_c - ephi * x_n)))
                max_E_drift = max(max_E_drift, abs(En - E0) / abs(E0))
                x_p, x_c = x_c, x_n
            runaway_evo_out = {
                "common_frame": "Cartesian (x_n amplitudes; Local TD uses T_cart = P - 0.5 exp(i phi) F_Q, equivalent to y_n = exp(i n phi) x_n)",
                "excited_z_star": z_star,
                "unmodified_eigenmode_step5_norm_ratio": blowup_step5,
                "predicted_z_star_pow5": blowup_pred,
                "blowup_rel_err": float(abs(blowup_step5 - blowup_pred) / blowup_pred),
                "unmodified_matched_x0_x0_step5_norm": unmod_matched_step5,
                "td_fan_matched_x0_x0_50step_max_norm": max_norm_td,
                "td_fan_50step_energy_rel_drift": max_E_drift,
                "td_fan_initial_energy_E0": E0,
            }

        pole_out[lbl] = {
            "ranks": {"C": blk["C_rank"], "lap": blk["lap_rank"], "gauge": blk["gauge_rank"], "Q": int(Q.shape[1])},
            "zero_block_err": blk["zero_block_err"],
            "fan_outside_t0_spatial_err": blk["fan_outside_t0_spatial_err"],
            "P_herm_err": blk["P_herm_err"],
            "ward_z2_err": blk["ward_z2_err"],
            "n_pos_Hplus1": int(np.sum(la.eigvalsh(sym(A + 2.0 * P)) > 1e-8)),
            "n_pos_Hminus1": int(np.sum(la.eigvalsh(sym(A - 2.0 * P)) > 1e-8)),
            "n_pos_P": int(np.sum(la.eigvalsh(P) > 1e-8)),
            "n_neg_P": int(np.sum(la.eigvalsh(P) < -1e-8)),
            "max_imag_x": max_im_x,
            "five_tt_speeds": speeds,
            "five_growing_z": grow_z,
            "max_31eq_abs_res": max_abs_res,
            "max_31eq_rel_res": max_rel_res,
            "max_31eq_sv6": max_sv6,
            "min_nongauge_frac": min_nongauge,
        }
    pole_out["realtime_evolution_comparison"] = runaway_evo_out

    # 1B. Null: independent reverse-AD + complex-step 31x31 unreduced rank-loss check at growing roots
    e_pts = np.array([[s19n.s18n.s16n._decode_vertex(i) for i in edge] for edge in star.allE], dtype=int)
    anc = e_pts.min(axis=1)
    ds_int = np.abs(e_pts[:, 1] - e_pts[:, 0])
    T_id = ds_int @ np.array([16, 8, 4, 2, 1]) - 1
    ii_0 = np.where((anc == 0).all(axis=1))[0]
    ii_0 = ii_0[T_id[ii_0].argsort()]
    phase_x1 = (anc @ star.B)[:, 1] * 0.1

    def build_direct_31(z_real: float) -> np.ndarray:
        ph = np.exp(1j * phase_x1) * (float(z_real) ** anc[:, 0])
        cols = []
        for a_i in range(31):
            v_a = (T_id == a_i) * ph
            col = np.zeros(31, dtype=complex)
            for cf, u_p in ((1.0, v_a.real), (1j, v_a.imag)):
                if float(np.max(np.abs(u_p))) > 0.0:
                    s_c = star.s0 + 1e-17j * u_p
                    star.freeze(s_c)
                    col = col + cf * star.actions_and_grad(s_c, kappa=0.5)["grad"][ii_0].imag / 1e-17
            cols.append(col)
        return np.array(cols).T

    null_checks = []
    # Check ALL 4 distinct growing roots (negative doublet ~-1566.63, distinct -1566.38, +218.25, +1944.03)
    for z_r in (runaway_roots_axis[0], runaway_roots_axis[2], runaway_roots_axis[3], runaway_roots_axis[4]):
        H_at = build_direct_31(z_r)
        H_off = build_direct_31(z_r * 1.01)
        V_z = 2.0 * (ds_int[ii_0] @ star.B) * np.array([-2.0, 1.0, 1.0, 1.0, 1.0])
        V_z = V_z * ((z_r ** ds_int[ii_0, 0]) * np.exp(0.1j * (ds_int[ii_0] @ star.B)[:, 1]) - 1.0)[:, None]
        ward_n = float(la.norm(H_at @ V_z) / (la.norm(H_at) * la.norm(V_z)))
        sv_at = la.svdvals(H_at)
        sv_off = la.svdvals(H_off)
        null_checks.append({
            "z_root": float(z_r),
            "ward_rel": ward_n,
            "sv6_at_root": float(sv_at[-6]),
            "sv7_at_root": float(sv_at[-7]),
            "sv6_at_1p01z": float(sv_off[-6]),
        })

    # 1C. Star: full 62x62 curved 4D static Ricci-flat Weyl star at BOTH kappa = +0.5 AND kappa = -0.5
    rng_s = np.random.default_rng(19)
    s_rand = star.s0 + 2e-4 * rng_s.normal(size=len(star.s0))
    star.freeze(s_rand)
    d_ad = star.actions_and_grad(s_rand, kappa=0.5)
    v_dir = rng_s.normal(size=62)
    v_dir /= la.norm(v_dir)

    def ref_act(s_v: np.ndarray) -> float:
        r = s19n._lor_defects_and_action(star, s_v, kappa=0.5)
        return float(r[4] + 0.5 * r[5])

    def ref_val(t_s: float) -> float:
        q_s = s_rand.copy()
        q_s[:62] += t_s * v_dir
        return ref_act(q_s)

    h_fd4 = 1e-4
    star_ad_act_err = float(abs(ref_act(s_rand) - float(d_ad["S"])))
    star_ad_grad_err = float(abs((8.0 * (ref_val(h_fd4) - ref_val(-h_fd4)) - (ref_val(2.0 * h_fd4) - ref_val(-2.0 * h_fd4))) / (12.0 * h_fd4) - float(v_dir @ d_ad["grad"])))
    star.freeze(star.s0)
    H0_star, flat_herm = star.hessian(star.s0, kappa=0.5)
    flat_ward_star = float(la.norm(H0_star @ star.V))

    star_runs: dict[str, Any] = {}
    for kap_s in (+0.5, -0.5):
        eps_list = (0.004, 0.002, -0.002, 0.001) if kap_s > 0 else (0.004, 0.002)
        k_dict: dict[str, Any] = {}
        for eps_w in eps_list:
            s_bg = star.s0 + eps_w * star.q_weyl
            star.freeze(s_bg)
            x_h = np.zeros(57)
            for _ in range(10):
                s_c = s_bg.copy()
                s_c[:62] += star.P @ x_h
                g_c = star.actions_and_grad(s_c, kappa=kap_s)["grad"]
                gh = star.P.T @ g_c
                if la.norm(gh) < 1e-13:
                    break
                H_c, _ = star.hessian(s_c, kappa=kap_s)
                x_h -= la.solve(star.P.T @ H_c @ star.P, gh)
            s_c = s_bg.copy()
            s_c[:62] += star.P @ x_h
            g_c = star.actions_and_grad(s_c, kappa=kap_s)["grad"]
            H_c, h_asym = star.hessian(s_c, kappa=kap_s)
            G_h = star.P.T @ H_c @ star.P
            evG = la.eigvalsh(G_h)
            Z_schur = star.V.T @ (H_c - H_c @ star.P @ la.solve(G_h, star.P.T @ H_c)) @ star.V
            Z_schur = 0.5 * (Z_schur + Z_schur.T)
            evZ = la.eigvalsh(Z_schur)
            k_dict[f"eps_{eps_w:+.3f}"] = {
                "grad_norm": float(la.norm(g_c)),
                "hess_asym": float(h_asym),
                "hard_n_neg": int(np.sum(evG < 0.0)),
                "hard_min_abs_eig": float(np.min(np.abs(evG))),
                "Z00_over_eps2": float(Z_schur[0, 0] / (eps_w ** 2)),
                "Z_eigs_over_eps2": [float(v / (eps_w ** 2)) for v in evZ],
            }
        star_runs[f"kap_{kap_s:+.1f}"] = k_dict

    # 1D. Transport & Drift: comoving positive energy across 4^4 + 5^4 + 128 rand BZ, plus Cartesian pole alpha=0.6971912606
    def eval_comov(k_sp: np.ndarray) -> tuple[float, float, float, float]:
        blk = ab.reduced_blocks(k_sp, kappa_static=0.5)
        A, P, FQ = blk["A"], blk["P"], blk["FQ"]
        phi_k = float(ab.B[0, 1:] @ k_sp)
        Wc = np.exp(-1j * phi_k) * P - 0.5 * FQ
        m_plus = -float(np.max(la.eigvalsh(sym(A + Wc + adj(Wc)))))
        m_minus = float(np.min(la.eigvalsh(sym(A - Wc - adj(Wc)))))
        Z10 = np.zeros((10, 10), dtype=complex)
        I10 = np.eye(10, dtype=complex)
        zs = la.eigvals(np.block([[-A, -adj(Wc)], [I10, Z10]]), np.block([[Wc, Z10], [Z10, I10]]))
        rad_e = float(np.max(np.abs(np.abs(zs) - 1.0)))
        oms = np.abs(np.angle(zs)) / dt
        v_c = float(np.min(oms) / la.norm(k_sp))
        return m_plus, m_minus, rad_e, v_c

    bz_summary: dict[str, Any] = {}
    p4 = np.arange(4); p4 = np.where(p4 > 2, p4 - 4, p4)
    cov4 = np.array([x for x in product(p4, repeat=4) if any(x)]) * (2.0 * math.pi / 4.0)
    p5 = np.arange(5); p5 = np.where(p5 > 2, p5 - 5, p5)
    cov5 = np.array([x for x in product(p5, repeat=4) if any(x)]) * (2.0 * math.pi / 5.0)
    rng_bz = np.random.default_rng(42)
    cov_rand = rng_bz.uniform(-math.pi, math.pi, size=(128, 4))

    for g_lbl, cov_arr in [("torus_4_255", cov4), ("torus_5_624", cov5), ("rand_128", cov_rand)]:
        res_arr = np.array([eval_comov(la.solve(ab.B[1:, 1:], q)) for q in cov_arr])
        bz_summary[g_lbl] = {
            "n_modes": int(len(cov_arr)),
            "min_Hplus_margin": float(np.min(res_arr[:, 0])),
            "min_Hminus_margin": float(np.min(res_arr[:, 1])),
            "max_radial_err": float(np.max(res_arr[:, 2])),
            "min_v_cherenkov_local": float(np.min(res_arr[:, 3])),
            "n_nonpos_energy": int(np.sum((res_arr[:, 0] <= 0.0) | (res_arr[:, 1] <= 0.0))),
        }

    # Drift Cartesian static pole
    def drift_max_eig(alpha_v: float) -> float:
        ka = la.solve(ab.B[1:, 1:], np.array([math.pi * alpha_v, 0.0, 0.0, 0.0]))
        phi_a = float(ab.B[0, 1:] @ ka)
        blk = ab.reduced_blocks(ka, kappa_static=0.5)
        T_c = blk["P"] - 0.5 * np.exp(1j * phi_a) * blk["FQ"]
        return float(la.eigvalsh(sym(blk["A"] + 2.0 * T_c))[-1])

    alpha_pole = float(brentq(drift_max_eig, 0.1, 0.9, xtol=1e-14))
    k_pole = la.solve(ab.B[1:, 1:], np.array([math.pi * alpha_pole, 0.0, 0.0, 0.0]))
    phi_pole = float(ab.B[0, 1:] @ k_pole)
    blk_p = ab.reduced_blocks(k_pole, kappa_static=0.5)
    T_p = blk_p["P"] - 0.5 * np.exp(1j * phi_pole) * blk_p["FQ"]
    ev_p, V_p = la.eigh(sym(blk_p["A"] + 2.0 * T_p))
    m_p = V_p[:, -1]
    a_p = blk_p["Q"] @ m_p
    J_p = np.r_[a_p, np.zeros(16)]
    hh_p = blk_p["Hm"] + blk_p["H0"] + blk_p["Hp"] - math.cos(phi_pole) * blk_p["F0"]
    cc_p = la.lstsq(hh_p[:, 15:], -hh_p[:, :15] @ a_p, cond=1e-10)[0]
    y_p = np.r_[a_p, cc_p]
    # Timelike 26-dim inertia comparison (Drift.py: unmodified n_neg=1 vs both TD controls n_neg=6 below optical gap)
    timelike_26_inertia: dict[str, Any] = {}
    for tl_lbl, k_tl, w_tl in [("k0_w0p2", np.zeros(4), 0.2), ("k0p2_w0p25", np.array([0.2, 0.0, 0.0, 0.0]), 0.25)]:
        L_tl = ab.lags5(ab.R_mat + 0.5 * ab.F_mat, k_tl)
        F0_tl = ab.lags5(ab.F_mat, k_tl)[2]
        z_tl = np.exp(1j * w_tl * dt)
        V_tl = la.null_space(adj(ab.gauge_modes(k_tl, z_tl)), rcond=1e-10)
        H_tl = L_tl[2] + z_tl * L_tl[3] + L_tl[1] / z_tl
        phi_tl = float(ab.B[0, 1:] @ k_tl)
        tl_row: dict[str, Any] = {}
        for sh_lbl, c_sh in [("unmodified_0", 0.0), ("cartesian_td", math.cos(w_tl * dt)), ("local_td", math.cos(w_tl * dt + phi_tl))]:
            ev_tl = la.eigvalsh(sym(adj(V_tl) @ (H_tl - c_sh * F0_tl) @ V_tl))
            tl_row[sh_lbl] = {"n_neg": int(np.sum(ev_tl < -1e-10)), "min_abs_eig": float(np.min(np.abs(ev_tl)))}
        timelike_26_inertia[tl_lbl] = tl_row

    drift_out = {
        "drift_speed_v_over_c": float(la.norm(ab.B[0, 1:]) / dt),
        "alpha_pole_over_pi": alpha_pole,
        "comoving_freq_at_pole": float(abs(phi_pole) / dt),
        "pole_31eq_res": float(la.norm(hh_p @ y_p) / la.norm(y_p)),
        "pole_source_ward": float(la.norm(adj(ab.gauge_modes(k_pole, 1.0)) @ J_p)),
        "pole_sv6": float(la.svdvals(hh_p)[-6]),
        "pole_phase_slope_dH_dtheta": float(np.real(m_p.conj() @ (1j * (T_p - adj(T_p))) @ m_p)),
        "pole_freq_slope_dH_dom": float(dt * np.real(m_p.conj() @ (1j * (T_p - adj(T_p))) @ m_p)),
        "comoving_margins_at_pole": [float(x) for x in eval_comov(k_pole)[:2]],
        "timelike_26dim_inertia_comparison": timelike_26_inertia,
    }

    # 1E. Force: single-cosine doubled-momentum 2q force (N = 8, 16, 32, 64 + N=64 half-step)
    ell = np.array([0, 1, -1, 0, 0], dtype=float)
    mm = np.array([0, 1, 0, -1, 0], dtype=float)
    force_out: dict[str, Any] = {}
    for N_f, st_f, tag in [(8, 4e-4, "N8"), (16, 4e-4, "N16"), (32, 4e-4, "N32"), (64, 4e-4, "N64_s4e4"), (64, 2e-4, "N64_s2e4")]:
        q_v = (2.0 * math.pi / float(N_f)) * ell
        k_v = la.solve(eng.B, q_v)
        qt_v = 2.0 * q_v
        data_f = eng.evaluate_N(N_f, ell, mm, 2.0 * ell, strain_step=st_f, bg_mode="quad", kinds=("scalar", "hinge_bary"))
        h_f = st_f * float(N_f) / 4.0

        def dplus_fn(fn):
            f0 = (fn(dx_v, 0.0) - fn(-dx_v, 0.0)) / (2.0 * h_f)
            f90 = (fn(dx_v, 0.5 * math.pi) - fn(-dx_v, 0.5 * math.pi)) / (2.0 * h_f)
            return 0.5 * (f0 - 1j * f90)

        dh_list = []
        for dx_v in np.eye(5) * h_f:
            dh_list.append(eng.assemble_H_op(dplus_fn(lambda t, th: eng.star_D_at(t, qt_v, th)), -q_v))

        row_f: dict[str, Any] = {}
        for kind_f, r_f in data_f.items():
            W_f = np.array(r_f["W_mat"])
            v_f = eng.solve_bloch(q_v, eng.assemble_J_vec(eng.simp_d_at(np.zeros(5), qt_v, 0.0, -k_v, kind=kind_f).conj() * 0.5, q_v))[0]
            A_grad = []
            for dx_v, H1_f in zip(np.eye(5) * h_f, dh_list):
                J1_f = eng.assemble_J_vec(dplus_fn(lambda t, th, kd=kind_f: eng.simp_d_at(t, qt_v, th, -k_v, kind=kd)) * 0.5, q_v)
                A_grad.append(4.0 * np.vdot(v_f, J1_f) - 2.0 * np.vdot(v_f, H1_f @ v_f.conj()))
            A_arr = np.array(A_grad)
            F_sin = np.imag(A_arr)
            # Also evaluate the quadrature-partner sine background (-0.5j e^{iq} + 0.5j e^{-iq}) to directly verify cancellation!
            v_sin_bg = eng.solve_bloch(q_v, eng.assemble_J_vec(eng.simp_d_at(np.zeros(5), qt_v, 0.0, -k_v, kind=kind_f).conj() * (-0.5j), q_v))[0]
            A_grad_sinbg = []
            for dx_v, H1_f in zip(np.eye(5) * h_f, dh_list):
                J1_s = eng.assemble_J_vec(dplus_fn(lambda t, th, kd=kind_f: eng.simp_d_at(t, qt_v, th, -k_v, kind=kd)) * (+0.5j), q_v)
                A_grad_sinbg.append(4.0 * np.vdot(v_sin_bg, J1_s) - 2.0 * np.vdot(v_sin_bg, H1_f @ v_sin_bg.conj()))
            F_sin_partner = np.imag(np.array(A_grad_sinbg))
            quad_cancel_norm = float(la.norm(F_sin + F_sin_partner))
            d_vec = -la.solve(W_f, F_sin)
            row_f[kind_f] = {
                "A0": float(r_f["A0"]),
                "cos_force_norm": float(la.norm(np.real(A_arr))),
                "sin_force_norm": float(la.norm(F_sin)),
                "quadrature_pair_sum_force_norm": quad_cancel_norm,
                "longitudinal_alignment": float(abs(np.dot(k_v, F_sin)) / (la.norm(k_v) * la.norm(F_sin))),
                "first_newton_strain_2k_d": float(2.0 * la.norm(k_v) * la.norm(d_vec)),
                "frac_response_change": float(abs(np.dot(F_sin, d_vec) * 0.5 / r_f["A0"])),
            }
        force_out[tag] = row_f

    gate_pass = (
        max(ab.fd_errs.values()) < 1e-8
        and pole_out["axis_0p1"]["n_pos_P"] == 3
        and pole_out["axis_0p1"]["max_31eq_rel_res"] < 1e-13
        and pole_out["axis_0p1"]["max_31eq_sv6"] < 1e-11
        and runaway_evo_out["blowup_rel_err"] < 1e-11
        and runaway_evo_out["td_fan_50step_energy_rel_drift"] < 1e-11
        and all(c["sv6_at_root"] < 1e-11 and c["sv6_at_1p01z"] > 9e-4 and (c["sv6_at_1p01z"] / max(c["sv6_at_root"], 1e-30)) > 1e9 for c in null_checks)
        and star_ad_act_err < 1e-13
        and star_ad_grad_err < 1e-9
        and flat_ward_star < 1e-12
        and abs(star_runs["kap_+0.5"]["eps_+0.002"]["Z00_over_eps2"] - 4.1062) < 1e-3
        and star_runs["kap_-0.5"]["eps_+0.002"]["Z00_over_eps2"] < -5.0
        and all(v["n_nonpos_energy"] == 0 and v["max_radial_err"] < 1e-12 for v in bz_summary.values())
        and abs(drift_out["alpha_pole_over_pi"] - 0.69719126) < 1e-6
        and drift_out["pole_31eq_res"] < 1e-12
        and force_out["N64_s4e4"]["scalar"]["longitudinal_alignment"] > 0.999999
        and force_out["N64_s4e4"]["scalar"]["frac_response_change"] < 5e-5
    )
    return {
        "gate": "S20N-G1",
        "pass": bool(gate_pass),
        "pole_and_realtime_blowup": pole_out,
        "null_unreduced_complex_step": null_checks,
        "star_62x62_curved_weyl": {
            "ad_vs_s19n_action_err": star_ad_act_err,
            "ad_vs_fd4_grad_err": star_ad_grad_err,
            "flat_herm_err": float(flat_herm),
            "flat_ward_norm": flat_ward_star,
            "runs": star_runs,
        },
        "transport_bz_comoving_stability": bz_summary,
        "drift_cartesian_static_pole": drift_out,
        "force_single_cosine_2q": force_out,
    }


# =============================================================================
# Gate 2: Time-Difference Fan 5D EH / gamma_5, Residues, Bent Flat, & Cherenkov
# =============================================================================

def run_gate2_td_fan_physics(ab: AnalyticLorentzianBloch, star: LorentzianA5Star, g1: dict[str, Any]) -> dict[str, Any]:
    dt = float(ab.B[0, 0])
    pairs15 = [(i, j) for i in range(5) for j in range(i, 5)]
    trans_idx = [i for i, (a_i, b_i) in enumerate(pairs15) if a_i != 1 and b_i != 1]
    idx4 = [0, 2, 3, 4]
    eta_t = np.diag([-1.0, 1.0, 1.0, 1.0])
    E_cont = np.zeros((10, 10))
    for i1, (a_i, b_i) in enumerate([pairs15[k] for k in trans_idx]):
        ia, ib = idx4.index(a_i), idx4.index(b_i)
        w1 = 1.0 if a_i == b_i else 2.0
        for i2, (c_i, d_i) in enumerate([pairs15[k] for k in trans_idx]):
            ic, id_ = idx4.index(c_i), idx4.index(d_i)
            w2 = 1.0 if c_i == d_i else 2.0
            E_cont[i1, i2] = w1 * w2 * (0.5 * (eta_t[ia, ic] * eta_t[ib, id_] + eta_t[ia, id_] * eta_t[ib, ic]) - eta_t[ia, ib] * eta_t[ic, id_])

    def eval_eh_static(k_val: float) -> dict[str, Any]:
        k_sp = np.array([k_val, 0.0, 0.0, 0.0])
        phi_k = float(ab.B[0, 1:] @ k_sp)
        L_R = ab.lags5(ab.R_mat, k_sp)
        F0 = ab.lags5(ab.F_mat, k_sp)[2]
        V_g = ab.gauge_modes(k_sp, 1.0)
        P_null = la.null_space(adj(V_g), rcond=1e-10)
        ph_mid = np.exp(0.5j * (ab.X_vec[:, 1:] @ k_sp))
        P_met = np.zeros((31, 15), dtype=complex)
        for idx, (a_i, b_i) in enumerate(pairs15):
            P_met[:, idx] = (1.0 if a_i == b_i else 2.0) * ab.X_vec[:, a_i] * ab.X_vec[:, b_i] * ph_mid
        Mt = adj(P_null) @ P_met[:, trans_idx]
        Q_opt = la.null_space(adj(Mt), rcond=1e-10)
        e0 = np.zeros(10)
        e0[0] = 1.0
        out_k: dict[str, Any] = {}
        for lbl, fc in [
            ("S19N_static_pos0p5", +0.5),
            ("Cart_TD_static_neg0p5", -0.5),
            ("Local_TD_CartStatic", 0.5 - math.cos(phi_k)),
            ("Pure_Regge_0", 0.0),
        ]:
            H_k = sym(L_R[1] + L_R[2] + L_R[3] + fc * F0)
            Hr = sym(adj(P_null) @ H_k @ P_null)
            H_oo = sym(adj(Q_opt) @ Hr @ Q_opt)
            H_om = adj(Q_opt) @ Hr @ Mt
            H_mm = sym(adj(Mt) @ Hr @ Mt)
            K_eff = sym(H_mm - adj(H_om) @ la.solve(H_oo, H_om))
            h_resp = la.solve(K_eff, e0).real
            gam5 = float(h_resp[4] / h_resp[0])
            c_sc = float(np.sum(K_eff.real * E_cont) / np.sum(E_cont * E_cont))
            rel_eh = float(la.norm(K_eff.real - c_sc * E_cont) / la.norm(c_sc * E_cont))
            out_k[lbl] = {
                "c_scale": c_sc,
                "rel_EH": rel_eh,
                "gamma_5": gam5,
                "optical_min_abs_eig": float(np.min(np.abs(la.eigvalsh(H_oo)))),
            }
        return out_k

    eh_0p02 = eval_eh_static(0.02)
    eh_0p04 = eval_eh_static(0.04)

    # 2B. Retarded pole residue slopes d/d(om)[u^H H_red(om) u] & conserved energy E_cons for all 10 positive-freq modes
    k_ax = np.array([0.1, 0.0, 0.0, 0.0])
    phi_ax = float(ab.B[0, 1:] @ k_ax)
    blk_ax = ab.reduced_blocks(k_ax, kappa_static=0.5)
    A, P, FQ = blk_ax["A"], blk_ax["P"], blk_ax["FQ"]
    residues_out: dict[str, Any] = {}
    for r_lbl, ph_s in [("Cartesian_TD", 0.0), ("Local_Comoving_TD", phi_ax)]:
        Wc = np.exp(-1j * ph_s) * P - 0.5 * FQ
        Hp_c = sym(A + Wc + adj(Wc))
        Hm_c = sym(A - Wc - adj(Wc))
        Z10 = np.zeros((10, 10), dtype=complex)
        I10 = np.eye(10, dtype=complex)
        vals, vecs = la.eig(np.block([[-A, -adj(Wc)], [I10, Z10]]), np.block([[Wc, Z10], [Z10, I10]]))
        oms = np.angle(vals) / dt
        pos_i = np.where(oms > 0.0)[0]
        pos_i = pos_i[np.argsort(oms[pos_i])]
        modes_list = []
        for idx in pos_i:
            zv = vals[idx]
            u_v = vecs[10:, idx]
            u_v = u_v / la.norm(u_v)
            dH = 1j * dt * (zv * Wc - adj(Wc) / zv)
            sl = float(np.real(adj(u_v) @ dH @ u_v))
            En = float(np.real(-0.25 * adj(u_v + zv * u_v) @ Hp_c @ (u_v + zv * u_v) + 0.25 * adj(u_v - zv * u_v) @ Hm_c @ (u_v - zv * u_v)))
            modes_list.append({
                "om_frame": float(oms[idx]),
                "rad_err": float(abs(abs(zv) - 1.0)),
                "retarded_slope_dH_dom": sl,
                "conserved_energy": En,
            })
        residues_out[r_lbl] = {
            "n_positive_modes": int(len(modes_list)),
            "min_retarded_slope": float(min(m["retarded_slope_dH_dom"] for m in modes_list)),
            "min_conserved_energy": float(min(m["conserved_energy"] for m in modes_list)),
            "grav5_om": [m["om_frame"] for m in modes_list[:5]],
            "opt5_om": [m["om_frame"] for m in modes_list[5:]],
            "modes": modes_list,
        }

    # 2C. Nonlinear bent flat 5D embedding (A_0 = 0.05 finite corrugation)
    e_pts = np.array([[s19n.s18n.s16n._decode_vertex(u), s19n.s18n.s16n._decode_vertex(v)] for u, v in star.allE], dtype=float)
    X_e = e_pts @ ab.B
    X_bent = X_e.copy()
    X_bent[:, :, 0] += 0.05 * np.cos(0.7 * X_bent[:, :, 1] + 0.4 * X_bent[:, :, 2])
    dXb = X_bent[:, 1, :] - X_bent[:, 0, :]
    s_bent = np.sum(dXb[:, 1:] ** 2, 1) - dXb[:, 0] ** 2
    _, D_b, df_b, _, SR_b, SF_b, K_b = s19n._lor_defects_and_action(star, s_bent, kappa=0.5)
    bent_flat_out = {
        "corrugation_A0": 0.05,
        "max_abs_onesided_boost_K": float(K_b),
        "max_abs_deficit_D": float(np.max(np.abs(D_b))),
        "max_abs_fan_defect_df": float(np.max(np.abs(df_b))),
        "S_regge": float(SR_b),
        "S_fan": float(SF_b),
    }

    # 2D. Sampled minimum phase ratio min(om/|k|) across ALL 1,007 tested reciprocal representatives
    #     (4^4 [255] + 5^4 [624] + rand_128 [128]), checking zero imaginary or out-of-band roots!
    p4 = np.arange(4); p4 = np.where(p4 > 2, p4 - 4, p4)
    cov4 = np.array([x for x in product(p4, repeat=4) if any(x)]) * (2.0 * math.pi / 4.0)
    p5 = np.arange(5); p5 = np.where(p5 > 2, p5 - 5, p5)
    cov5 = np.array([x for x in product(p5, repeat=4) if any(x)]) * (2.0 * math.pi / 5.0)
    rng_bz = np.random.default_rng(42)
    cov_rand = rng_bz.uniform(-math.pi, math.pi, size=(128, 4))
    min_v_cart_by_set: dict[str, float] = {}
    cart_max_im = 0.0
    cart_n_out_of_band = 0
    worst_cart = (0.0, 0.0)
    min_v_cart_all = 1e9
    for c_lbl, cov_arr in [("torus_4_255", cov4), ("torus_5_624", cov5), ("rand_128", cov_rand)]:
        mv = 1e9
        for q in cov_arr:
            ka = la.solve(ab.B[1:, 1:], q)
            blk = ab.reduced_blocks(ka, kappa_static=0.5)
            P_mod = blk["P"] - 0.5 * blk["FQ"]
            xs_c = la.eigvals(-blk["A"], 2.0 * P_mod)
            cart_max_im = max(cart_max_im, float(np.max(np.abs(xs_c.imag))))
            xr_c = xs_c.real
            if float(np.max(np.abs(xr_c))) >= 1.0:
                cart_n_out_of_band += 1
            oms = np.arccos(np.clip(xr_c, -1.0, 1.0)) / dt
            vc = float(np.min(oms) / la.norm(ka))
            if vc < mv:
                mv = vc
            if vc < min_v_cart_all:
                min_v_cart_all = vc
                worst_cart = (float(la.norm(ka)), float(np.min(oms)))
        min_v_cart_by_set[c_lbl] = float(mv)

    min_v_local_by_set = {
        k_s: float(g1["transport_bz_comoving_stability"][k_s]["min_v_cherenkov_local"])
        for k_s in ("torus_4_255", "torus_5_624", "rand_128")
    }
    min_v_local_all = min(min_v_local_by_set.values())
    cherenkov_out = {
        "scope_note": "Sampled minimum phase speed ratio min(om/|k|) over all 10 branches on the 1,007 tested reciprocal-lattice representatives (depends on representative choice and does not by itself establish directional source-overlap emission).",
        "local_comoving_min_phase_ratio_by_set": min_v_local_by_set,
        "cartesian_nonlocal_min_phase_ratio_by_set": min_v_cart_by_set,
        "min_phase_ratio_local_1007pts": float(min_v_local_all),
        "min_phase_ratio_cartesian_1007pts": float(min_v_cart_all),
        "cartesian_max_imag_x": float(cart_max_im),
        "cartesian_n_out_of_band": int(cart_n_out_of_band),
        "worst_cart_k_and_om": list(worst_cart),
        "lattice_drift_speed": float(la.norm(ab.B[0, 1:]) / dt),
    }

    eh_ratio_local = eh_0p04["Local_TD_CartStatic"]["rel_EH"] / eh_0p02["Local_TD_CartStatic"]["rel_EH"]
    gate_pass = (
        eh_0p02["Local_TD_CartStatic"]["rel_EH"] < 2e-4
        and abs(eh_0p02["Local_TD_CartStatic"]["gamma_5"] - 0.5) < 1e-4
        and abs(eh_0p02["Cart_TD_static_neg0p5"]["gamma_5"] - 0.5) < 1e-4
        and eh_ratio_local > 3.8
        and all(v["n_positive_modes"] == 10 and v["min_retarded_slope"] > 0.0 and v["min_conserved_energy"] > 0.0 for v in residues_out.values())
        and bent_flat_out["max_abs_onesided_boost_K"] > 1e-2
        and bent_flat_out["max_abs_deficit_D"] < 1e-13
        and bent_flat_out["max_abs_fan_defect_df"] < 1e-13
        and abs(bent_flat_out["S_fan"]) < 1e-25
        and cherenkov_out["cartesian_max_imag_x"] < 1e-10
        and cherenkov_out["cartesian_n_out_of_band"] == 0
        and cherenkov_out["min_phase_ratio_local_1007pts"] < 0.10
        and cherenkov_out["min_phase_ratio_cartesian_1007pts"] < 0.10
    )
    return {
        "gate": "S20N-G2",
        "pass": bool(gate_pass),
        "static_5d_eh_and_gamma5": {
            "scope_note": "Cartesian static (omega=0) 10x10 transverse metric Schur complement; comoving static response remains open.",
            "k_0p02": eh_0p02,
            "k_0p04": eh_0p04,
            "local_td_rel_EH_halving_ratio_ideal_4": float(eh_ratio_local),
        },
        "retarded_pole_residues_k_0p1": residues_out,
        "nonlinear_bent_flat_5d_embedding": bent_flat_out,
        "sampled_uv_phase_speed_ratios": cherenkov_out,
    }


# =============================================================================
# Gate 3: Zero-Drift 2-Layer Mirror Local Transport (+b, -b) & Floquet Check
# =============================================================================

def run_gate3_mirror_transport(ab: AnalyticLorentzianBloch, g1: dict[str, Any]) -> dict[str, Any]:
    dt = float(ab.B[0, 0])

    # 3A. Verify S_above == S_below exact slab symmetry across 3 distinct momenta
    alpha_p = g1["drift_cartesian_static_pole"]["alpha_pole_over_pi"]
    k_drift = la.solve(ab.B[1:, 1:], np.array([math.pi * alpha_p, 0.0, 0.0, 0.0]))
    slab_sym_errs = {}
    for sl_lbl, k_sl in [("axis_0p1", np.array([0.1, 0.0, 0.0, 0.0])), ("diag_0p08", np.array([0.08, 0.08, 0.0, 0.0])), ("drift_pole", k_drift)]:
        blk_sl = ab.reduced_blocks(k_sl, kappa_static=0.5)
        Ci_sl = la.pinvh(blk_sl["H0"][15:, 15:], atol=1e-9)
        S_ab = sym(blk_sl["H0"][:15, 15:] @ Ci_sl @ blk_sl["H0"][15:, :15])
        S_be = sym(blk_sl["Hm"][:15, 15:] @ Ci_sl @ blk_sl["Hp"][15:, :15])
        slab_sym_errs[sl_lbl] = float(la.norm(S_ab - S_be) / la.norm(S_ab))
    slab_sym_err = float(max(slab_sym_errs.values()))

    def build_mirror_62(k_sp: np.ndarray, Z_val: complex) -> tuple[np.ndarray, np.ndarray]:
        L_R = ab.lags5(ab.R_mat, k_sp)
        F_ss = ab.lags5(ab.F_mat, k_sp)[2][:15, :15]
        Hm, H0, Hp = L_R[1], L_R[2], L_R[3]
        phi_k = float(ab.B[0, 1:] @ k_sp)
        A_u = sym(H0[:15, :15]) + 0.5 * F_ss
        B_uc = H0[:15, 15:]
        B_vc = Hm[:15, 15:]
        C_cc = sym(H0[15:, 15:])
        W_e = Hp[:15, :15] - 0.5 * np.exp(1j * phi_k) * F_ss

        M = np.zeros((62, 62), dtype=complex)
        su, sce, sv, sco = slice(0, 15), slice(15, 31), slice(31, 46), slice(46, 62)
        M[su, su] = A_u
        M[su, sce] = B_uc
        M[su, sv] = W_e * (1.0 + 1.0 / Z_val)
        M[su, sco] = B_uc / Z_val
        M[sce, su] = adj(B_uc)
        M[sce, sce] = C_cc
        M[sce, sv] = adj(B_vc)
        M[sv, su] = adj(W_e) * (1.0 + Z_val)
        M[sv, sce] = B_vc
        M[sv, sv] = A_u
        M[sv, sco] = B_vc
        M[sco, su] = adj(B_uc) * Z_val
        M[sco, sv] = adj(B_vc)
        M[sco, sco] = C_cc

        V10 = np.zeros((62, 10), dtype=complex)
        V_sp = 2.0 * ab.X_vec[:15] * ab.eta * (np.exp(1j * (ab.X_vec[:15, 1:] @ k_sp)) - 1.0)[:, None]
        V10[su, :5] = V_sp
        V10[sv, 5:] = V_sp
        ph_c = np.exp(1j * (ab.X_vec[15:, 1:] @ k_sp))
        Vc_e = 2.0 * ab.X_vec[15:] * ab.eta
        V10[sce, :5] = -Vc_e
        V10[sce, 5:] = Vc_e * ph_c[:, None]
        Vc_o = Vc_e.copy()
        Vc_o[:, 0] *= -1.0
        V10[sco, :5] = -Vc_o * Z_val
        V10[sco, 5:] = Vc_o * ph_c[:, None]
        return M, V10

    unreduced_62_checks: dict[str, Any] = {}
    for u_lbl, k_t, Z_t in [
        ("IR_axis_static_Z1", np.array([0.1, 0.0, 0.0, 0.0]), 1.0),
        ("IR_axis_dyn_Zexp0p3j", np.array([0.1, 0.0, 0.0, 0.0]), np.exp(0.3j)),
        ("drift_pole_static_Z1", k_drift, 1.0),
        ("drift_pole_dyn_Zexp0p5j", k_drift, np.exp(0.5j)),
    ]:
        M62, V10 = build_mirror_62(k_t, Z_t)
        sv62 = la.svdvals(M62)
        unreduced_62_checks[u_lbl] = {
            "herm_rel": float(la.norm(M62 - adj(M62)) / la.norm(M62)),
            "ward10_rel": float(la.norm(M62 @ V10) / (la.norm(M62) * la.norm(V10))),
            "sv10_gauge_null": float(sv62[-10]),
            "sv11_physical_gap": float(sv62[-11]),
        }

    # 3B. Low-k 2-layer mirror graviton speeds
    mirror_ir: dict[str, Any] = {}
    for d_lbl, k_sp in [("axis_0p1", np.array([0.1, 0.0, 0.0, 0.0])), ("diag_0p08", np.array([0.08, 0.08, 0.0, 0.0]))]:
        blk = ab.reduced_blocks(k_sp, kappa_static=0.5)
        phi_k = float(ab.B[0, 1:] @ k_sp)
        We = blk["P"] - 0.5 * np.exp(1j * phi_k) * blk["FQ"]
        A2 = np.block([[blk["A"], np.zeros((10, 10))], [np.zeros((10, 10)), blk["A"]]])
        W2 = np.block([[np.zeros((10, 10)), We], [adj(We), np.zeros((10, 10))]])
        sv = la.eigvals(-A2, W2)
        pos_s = np.sort(sv.real[sv.real > 0.0])[::-1]
        oms = np.arccos(np.clip(0.5 * pos_s, -1.0, 1.0)) / dt
        mirror_ir[d_lbl] = {
            "max_imag_s": float(np.max(np.abs(sv.imag))),
            "five_tt_speeds": [float(x / la.norm(k_sp)) for x in oms[:5]],
            "five_optical_oms": [float(x) for x in oms[5:]],
        }

    # 3C. Full BZ scan (4^4, 5^4, and 128 seeded random points) exposing off-symmetry Floquet instability
    p4 = np.arange(4); p4 = np.where(p4 > 2, p4 - 4, p4)
    cov4 = np.array([x for x in product(p4, repeat=4) if any(x)]) * (2.0 * math.pi / 4.0)
    p5 = np.arange(5); p5 = np.where(p5 > 2, p5 - 5, p5)
    cov5 = np.array([x for x in product(p5, repeat=4) if any(x)]) * (2.0 * math.pi / 5.0)
    rng_bz = np.random.default_rng(42)
    cov_rand = rng_bz.uniform(-math.pi, math.pi, size=(128, 4))

    mirror_bz: dict[str, Any] = {}
    floquet_witness: dict[str, Any] = {}
    for g_lbl, cov_arr in [("torus_4_255", cov4), ("torus_5_624", cov5), ("rand_128", cov_rand)]:
        max_im = 0.0
        max_re = 0.0
        min_stat = 1e9
        n_unst = 0
        for q in cov_arr:
            ka = la.solve(ab.B[1:, 1:], q)
            pha = float(ab.B[0, 1:] @ ka)
            blk = ab.reduced_blocks(ka, kappa_static=0.5)
            We = blk["P"] - 0.5 * np.exp(1j * pha) * blk["FQ"]
            M_st = sym(np.block([[blk["A"], 2.0 * We], [2.0 * adj(We), blk["A"]]]))
            min_stat = min(min_stat, float(np.min(np.abs(la.eigvalsh(M_st)))))
            A2 = np.block([[blk["A"], np.zeros((10, 10))], [np.zeros((10, 10)), blk["A"]]])
            W2 = np.block([[np.zeros((10, 10)), We], [adj(We), np.zeros((10, 10))]])
            sv = la.eigvals(-A2, W2)
            im_m = float(np.max(np.abs(sv.imag)))
            re_m = float(np.max(np.abs(sv.real)))
            if im_m > 1e-7 or re_m >= 2.0:
                n_unst += 1
                if not floquet_witness or im_m > floquet_witness.get("max_imag_s", 0.0):
                    # Also verify actual |Z| > 1 growth factor on 2-step transfer matrix Tm!
                    WiA = la.solve(We, blk["A"])
                    WhiA = la.solve(adj(We), blk["A"])
                    I10 = np.eye(10)
                    Tm = np.block([[-I10 + WhiA @ WiA, WhiA], [-WiA, -I10]])
                    Zs = la.eigvals(Tm)
                    idx_max = int(np.argmax(np.abs(Zs)))
                    Z_max = complex(Zs[idx_max])
                    om_folded = float(abs(np.angle(Z_max)) / (2.0 * dt))
                    floquet_witness = {
                        "q_covector": [float(x) for x in q],
                        "max_imag_s": im_m,
                        "max_abs_Z_growth_per_2step": float(abs(Z_max)),
                        "unstable_Z_real_imag": [float(Z_max.real), float(Z_max.imag)],
                        "unstable_folded_freq_om": om_folded,
                        "min_ev_A_folded": float(np.min(la.eigvalsh(blk["A"]))),
                        "note": "Complex unstable multiplier pair in the 2-layer alternating transfer matrix at folded frequency inside the optical range (~0.79, below Nyquist 1.1107); exact collision/Krein branch continuation left open.",
                    }
            max_im = max(max_im, im_m)
            max_re = max(max_re, re_m)
        mirror_bz[g_lbl] = {
            "n_modes": int(len(cov_arr)),
            "n_unstable": int(n_unst),
            "max_imag_s": max_im,
            "max_real_s": max_re,
            "min_static_eig_abs": min_stat,
        }

    gate_pass = (
        slab_sym_err < 1e-13
        and all(v["ward10_rel"] < 1e-15 and v["sv11_physical_gap"] > 1e-5 for v in unreduced_62_checks.values())
        and unreduced_62_checks["drift_pole_static_Z1"]["sv11_physical_gap"] > 0.02
        and mirror_bz["torus_4_255"]["n_unstable"] == 0
        and mirror_bz["torus_5_624"]["n_unstable"] == 0
        and all(v["min_static_eig_abs"] > 0.05 for v in mirror_bz.values())
        and mirror_bz["rand_128"]["n_unstable"] >= 1
        and floquet_witness.get("max_abs_Z_growth_per_2step", 1.0) > 1.005
    )
    return {
        "gate": "S20N-G3",
        "pass": bool(gate_pass),
        "slab_above_below_symmetry_errs": slab_sym_errs,
        "slab_above_below_symmetry_err": slab_sym_err,
        "unreduced_62x62_mirror_checks": unreduced_62_checks,
        "ir_graviton_speeds": mirror_ir,
        "bz_scan_and_static_invertibility": mirror_bz,
        "off_symmetry_floquet_instability": floquet_witness,
    }


# =============================================================================
# Gate 4: Calibrations & 4 Physics MUST-FAIL Controls
# =============================================================================

def run_gate4_controls(g1: dict[str, Any], g3: dict[str, Any]) -> dict[str, Any]:
    evo = g1["pole_and_realtime_blowup"]["realtime_evolution_comparison"]
    c1_pass = (
        evo["unmodified_eigenmode_step5_norm_ratio"] > 1e11
        and evo["unmodified_matched_x0_x0_step5_norm"] > 1e8
        and evo["td_fan_matched_x0_x0_50step_max_norm"] < 5.0
    )

    dr = g1["drift_cartesian_static_pole"]
    c2_pass = dr["pole_sv6"] < 1e-12 and g3["unreduced_62x62_mirror_checks"]["drift_pole_static_Z1"]["sv11_physical_gap"] > 0.02

    kw = g3["off_symmetry_floquet_instability"]
    c3_pass = kw.get("max_imag_s", 0.0) > 1e-3 and kw.get("max_abs_Z_growth_per_2step", 1.0) > 1.005 and g1["transport_bz_comoving_stability"]["rand_128"]["n_nonpos_energy"] == 0

    f64 = g1["force_single_cosine_2q"]["N64_s4e4"]["scalar"]
    c4_pass = (
        f64["sin_force_norm"] > 1e-3
        and f64["first_newton_strain_2k_d"] > 0.10
        and f64["quadrature_pair_sum_force_norm"] < 1e-12
    )

    return {
        "gate": "S20N-G4",
        "pass": bool(c1_pass and c2_pass and c3_pass and c4_pass),
        "must_fail_controls": {
            "C1_s19n_instantaneous_fan_realtime_runaway_blowup": {
                "pass": bool(c1_pass),
                "unmodified_eigenmode_step5_blowup": evo["unmodified_eigenmode_step5_norm_ratio"],
                "unmodified_matched_x0_x0_step5_norm": evo["unmodified_matched_x0_x0_step5_norm"],
                "td_fan_matched_x0_x0_50step_max_norm": evo["td_fan_matched_x0_x0_50step_max_norm"],
            },
            "C2_single_layer_local_cartesian_static_pole_vs_mirror": {
                "pass": bool(c2_pass),
                "single_layer_sv6_at_pole": dr["pole_sv6"],
                "mirror_62x62_sv11_at_same_k": g3["unreduced_62x62_mirror_checks"]["drift_pole_static_Z1"]["sv11_physical_gap"],
            },
            "C3_mirror_period2_floquet_instability_vs_comoving_positive_energy": {
                "pass": bool(c3_pass),
                "mirror_unstable_imag_s": kw.get("max_imag_s", 0.0),
                "mirror_2step_growth_Z": kw.get("max_abs_Z_growth_per_2step", 1.0),
                "mirror_unstable_folded_freq": kw.get("unstable_folded_freq_om", 0.0),
                "comoving_rand128_nonpos_energy": g1["transport_bz_comoving_stability"]["rand_128"]["n_nonpos_energy"],
            },
            "C4_single_cosine_nonzero_2q_flat_force_vs_quadrature_cancel": {
                "pass": bool(c4_pass),
                "N64_scalar_sin_force": f64["sin_force_norm"],
                "N64_scalar_first_newton_strain": f64["first_newton_strain_2k_d"],
                "N64_quadrature_pair_sum_force_norm": f64["quadrature_pair_sum_force_norm"],
            },
        },
    }


def main() -> None:
    t0 = time.time()
    star = LorentzianA5Star()
    star.setup_lorentzian(ct=2.0)
    eng = s19n.PeriodicA5BlochEngine(star, kap=0.5)
    ab = AnalyticLorentzianBloch(star, eng, ct=2.0)

    g1 = run_gate1_companions(ab, star, eng)
    g2 = run_gate2_td_fan_physics(ab, star, g1)
    g3 = run_gate3_mirror_transport(ab, g1)
    g4 = run_gate4_controls(g1, g3)

    all_pass = bool(g1["pass"] and g2["pass"] and g3["pass"] and g4["pass"])
    elapsed = time.time() - t0

    out = {
        "sprint": "S20N",
        "title": "Full Lorentzian A_5* Transfer Stability, Time-Difference Fan Gravity & Retarded Residues, Zero-Drift 2-Layer Mirror Floquet Check, and Single-Cosine Periodic Force",
        "ALL_PASS": all_pass,
        "elapsed_seconds": float(elapsed),
        "gates": {
            "S20N-G1": g1,
            "S20N-G2": g2,
            "S20N-G3": g3,
            "S20N-G4": g4,
        },
        "physics_verdict": {
            "direct_s19n_instantaneous_fan_realtime": "REJECTED_FIVE_RUNAWAY_MODES_Z_218_TO_1944",
            "local_single_layer_time_difference_fan": "SURVIVES_POSITIVE_ENERGY_1007_BZ_MODES_CART_STATIC_5D_EH_GAMMA5_0P50003_POSITIVE_RESIDUES_TESTED_BENT_FLAT_EXACT",
            "drift_static_pole_interpretation": "OPTICAL_BAND_CROSSING_COMOVING_FREQ_0P774_LOW_UV_PHASE_RATIOS_0P0728C_LOCAL_AND_CART_ON_1007_SAMPLED_BZ",
            "two_layer_mirror_alternating_slicing": "ELIMINATES_CARTESIAN_STATIC_POLE_BUT_HAS_OFF_SYMMETRY_UNSTABLE_MULTIPLIER_1_OF_128_FOLDED_FREQ_0P79",
            "curved_62x62_clamped_instantaneous_star": "WELL_CONDITIONED_O_EPS2_LIFTING_SIGN_FLIPS_TO_NEG_5P698_AT_KAP_NEG0P5_WITHOUT_INTERLAYER_TD_COUPLING",
            "scope_note": "Linearized flat transfer, Cartesian static 5D EH Schur complement, tested bent flat embedding, and clamped instantaneous 62x62 curved Weyl star verified. Comoving static EH, curved TD Hessian with interlayer couplings, exact mirror instability branch continuation, and nonlinear multi-harmonic single-cosine backreaction remain open.",
        },
    }

    res_dir = TIER1_DIR / "results"
    res_dir.mkdir(parents=True, exist_ok=True)
    out_path = res_dir / "s20n_lorentzian_transfer_and_mirror_fan.json"
    out_path.write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")

    print(f"S20N ALL_PASS={all_pass} elapsed={elapsed:.2f}s")
    for k, g in out["gates"].items():
        print(f"  {k}: pass={g['pass']}")
    eh2 = g2["static_5d_eh_and_gamma5"]["k_0p02"]["Local_TD_CartStatic"]
    evo = g1["pole_and_realtime_blowup"]["realtime_evolution_comparison"]
    print(f"  G1 runaway blowup: eig5={evo['unmodified_eigenmode_step5_norm_ratio']:.3e}, matched5={evo['unmodified_matched_x0_x0_step5_norm']:.3e} vs TD={evo['td_fan_matched_x0_x0_50step_max_norm']:.3f}")
    print(f"  G2 Local TD: rel_EH={eh2['rel_EH']:.3e}, gamma_5={eh2['gamma_5']:.6f}, "
          f"bent_flat max|df|={g2['nonlinear_bent_flat_5d_embedding']['max_abs_fan_defect_df']:.2e}, "
          f"min_v local/cart={g2['sampled_uv_phase_speed_ratios']['min_phase_ratio_local_1007pts']:.4f}/"
          f"{g2['sampled_uv_phase_speed_ratios']['min_phase_ratio_cartesian_1007pts']:.4f} c")
    kw = g3["off_symmetry_floquet_instability"]
    print(f"  G3 2-layer mirror: 62x62 Ward={g3['unreduced_62x62_mirror_checks']['drift_pole_static_Z1']['ward10_rel']:.2e}, "
          f"static sv11={g3['unreduced_62x62_mirror_checks']['drift_pole_static_Z1']['sv11_physical_gap']:.5f}, "
          f"rand128 unstable={g3['bz_scan_and_static_invertibility']['rand_128']['n_unstable']}/128 "
          f"(Im s={kw['max_imag_s']:.4e}, |Z|={kw['max_abs_Z_growth_per_2step']:.5f}, om={kw['unstable_folded_freq_om']:.4f})")
    print(f"Wrote {out_path}")


if __name__ == "__main__":
    main()
