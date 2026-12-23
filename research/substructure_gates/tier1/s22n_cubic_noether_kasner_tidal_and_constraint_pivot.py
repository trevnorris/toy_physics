#!/usr/bin/env python3
"""
Tier-1 Sprint 22N (S22N): Source-Free Equal & Mixed-Wave Cubic Noether Audit,
Exact S3-Symmetry Tidal Decomposition on the 4+1D Kasner Vacuum, 2-Slab
Stationary Blocking Structural & Nonlinear Interior Compatibility Audit, and
Constraint-Reduced 5D Canonical Einstein-Hilbert Positive Control.

Local deterministic calculation (zero Monte Carlo, zero _scratch/ reads, zero AST Assert).
Imports only standard scientific libraries (numpy, scipy, mpmath) and the pinned S21N
PeriodicA5ToroidalSlab class without modifying S21N.

Gates:
  S22N-G1: Source-Free Equal- and Mixed-Wave Cubic Noether Identity, Clock-Family
           Exclusion, and S21N First-Order TT Load Cancellation Audit:
           - Reproduces and independently verifies the equal-wave vacuum TT graviton
             cubic Noether obstruction B(p, v) = U(2p)^H C(v, v) on the pinned S21N
             Regge + TD Fan action (periods N = 16, 32, 64, 128; exact S3-labeled
             nondegenerate branch-4 S3-singlet TT mode and degenerate branch-2 S3-doublet
             TT mode; pure bare Regge on its own vacuum shell; exact flat displacement
             2nd-order control; gauge-addition invariance; independent commensurate
             16x1x1x1 direct scalar-action cubic Taylor extraction);
           - Records both fixed-pitch violation (||B|| > 0, ruling out exact fixed-pitch
             nonlinear displacement symmetry and smooth 1-parameter permutation-symmetric
             clock repairs with 35.2%..36.8% irreducible floor) and numerical evidence across
             N = 16..128 for q^4 scaling of the orthonormal-gauge-projected obstruction
             (||B||/q^4 -> 0.0238, ||B||/||S|| -> 9.28e-5 at N = 128);
           - Mixed-wave cubic Noether identity U(p1+p2)^H C(v1, v2) across non-equal
             momenta and distinct S3 eigenbranches (b4_S3sing + b2_S3dub), symmetry check
             C(v1,v2) = C(v2,v1), joint 5-pair stacked clock-repair exclusion floor (38.7%),
             and full 5-column gauge-leg null check of linearized hinge deficits;
           - Verifies S21N G2 first-order TT/cross load exact S3 cancellation
             (||j . s''||_F ~ 1e-14 vs trace control 1.9365 at z = 2) and slide-invariant
             order-2 homogeneous reaction j2 (||j2 . s''||_F = 8.4597 at z = 2).
  S22N-G2: Source-Free 4+1D Kasner Vacuum Trajectory & Exact S3-Symmetry
           Singlet vs Odd-Doublet Tidal Audit:
           - Reproduces the 4-interval source-free S4-reduced Kasner vacuum (proper &
             frozen clocks, full interior residual < 1e-12, simplex signatures preserved,
             max|D_cross| = 4.53e-5 proper / 3.36e-5 frozen);
           - Verifies unrestricted q = pi forward perturbation blowup using a strictly real
             q = pi Bloch basis (4.86e6x proper / 1.67e8x frozen raw edge norm; 1252.92 proper /
             7838.94 frozen final full-operator crossing deficit, with MP50 1252.92 / 7839.08
             linear-solve verification on double-precision Hessians);
           - Exact S3 transverse-axis permutation decomposition (commutation error < 2e-14
             on curved Hessians) at q = pi (Nx = 2) and q = pi/2 (Nx = 4), using the exact
             2 <-> 3 transposition-odd doublet projector aligned with the shear functional
             ds2 - ds3, tracking all 5 spatial slices (including the final upper slice) and
             physical fractional shear |dL2 - dL3| / L_bar = |ds2 - ds3| / (2 s_bar).
             Explicitly notes that under S3, Sym^2_0(V_perp) = 1 (+) 2 (+) 2, so:
             (a) the S3-singlet block (which contains clock/lapse/scalar modes AND the 1D
                 S3-singlet TT polarization) carries the entire 1252.92 (proper) / 7838.93
                 (frozen) crossing-deficit blowup (dropping 8.9x proper / 2.58x frozen at
                 q = pi/2) and leaves a residual ~35x variation in delta(XY) for proper clock
                 (-0.76 -> -28.2; frozen 0.74 -> 66.8) after heavy cancellation;
             (b) in the symmetry-aligned (2 <-> 3)-odd doublet block, raw non-invariant edges
                 still amplify 1.53e5x..2.26e5x (min_sv ~ 1e-10, 99.999% flat-gauge overlap),
                 while the continuum-5-diffeo-invariant odd-doublet shear |ds2 - ds3| (and
                 fractional |dL2 - dL3|/L_bar) and odd-doublet crossing deficits remain O(1)
                 across the 4-slab segment. Bounded finite-segment norms do NOT exclude a
                 physical ghost.
  S22N-G3: 2-Slab Stationary Blocking Structural, Nonlinear Interior Compatibility &
           3-Leg Harmonic Extension Audit:
           - Audits the exact halo 2-slab block [x0, x2 | c0, x1, c1] at q = 2*pi/16 and
             2*pi/32: proves the 47x47 interior Hessian has exact nullity 7 = 5 interior
             vertex translations at n = 1 PLUS 2 boundary time-shift constraints (t0, t2)
             (||H_int @ V_int_7|| < 1e-13), while the 40x40 gauge-fixed interior block is
             invertible (min_sv = 2.94e-3 at N = 16, 7.37e-4 at N = 32; ratio consistent
             with q^2 across the two sampled periods);
           - Directly evaluates at BOTH N = 16 and N = 32: (a) the unified orthonormalized
             7D nonlinear interior compatibility norm ||U_int7(2q)^H C_int(Lv, Lv)|| plus
             its 5-vertex and 2-boundary-time subspace norms, AND tests representative
             sensitivity under adding interior 5-vertex and 2-boundary-time kernel shifts
             u_int = Lv + V_int_7 a; (b) the genuine 3-leg harmonic-extension contraction
             S'''_fine[L_q v, L_q v, L_2q Q_sp] vs fine spatial-4 contraction in the EXACT
             SAME QR boundary basis Q_sp; and (c) the fine-gauge third-leg comparison.
  S22N-G4: Constraint-Reduced 5D Canonical Einstein-Hilbert Positive Control:
           - Full 5D ADM canonical system at general 4-momentum k: verifies spatial diffeo
             invariance (< 1e-15), first-class constraint algebra {C_H, C_M} = 0 and time
             preservation (< 1e-14), nonsingular 10x10 Dirac constraint+gauge bracket matrix
             (rank 10, min_sv = 3.24) for longitudinal metric + trace-pi gauge, exact 5D
             physical TT Hamiltonian H_TT = pi_TT^2 + (k^2/4) h_TT^2 (rescaling to
             H_2 = (1/2) sum(|P_a|^2 + k^2|Q_a|^2)) with unitary symplectic step |eig| = 1;
           - Full 30x30 static conserved-source KKT exchange including eliminated scalar
             and gravitomagnetic vector responses: matches (T1_ab T2^ab - T1 T2/3)/(2k^2)
             to < 1e-15 across mass-mass, mass-null, gravitomagnetic vector, pure TT,
             and mixed sources — recovering exact 5D clock 2/3 and PPN gamma_5 = 1/2;
           - Noncollinear mixed-wave 5D Einstein cubic vertex check across 3 noncollinear
             and 3D mixed-polarization triads (spectral gauge contraction < 1e-14 with
             nonzero off-shell third-leg vertex components vs broken centered-sine control).
"""

from __future__ import annotations

import itertools
import json
import math
import os
import time
from contextlib import contextmanager
from pathlib import Path
from typing import Any

for _env_k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_env_k] = "1"

import mpmath
import numpy as np
import scipy.linalg as la
from scipy.optimize import brentq

import s21n_curved_td_fan_periodic_bulk_and_clock as s21n

TIER1_DIR = Path(__file__).resolve().parent


def adj(v: np.ndarray) -> np.ndarray:
    return v.conj().T


@contextmanager
def select_law(slab: s21n.PeriodicA5ToroidalSlab, law: str):
    saved = slab.groups_np
    if law == "Regge":
        slab.groups_np = {}
    try:
        yield
    finally:
        slab.groups_np = saved


# =============================================================================
# Part 1 (G1): Source-Free Equal & Mixed-Wave Cubic Noether + Support Audit
# =============================================================================

class VacuumHaloNoether:
    """Exact 5-cell halo Bloch operator for the pinned S21N Regge + TD Fan action."""

    def __init__(self, N: int = 5, build_hessian: bool = True):
        self.o = o = s21n.PeriodicA5ToroidalSlab(N)
        self.N = N
        pts = np.array(o.E_ord)
        self.x = (pts[:, 0, 1] + N // 2) % N - N // 2
        self.t = pts[:, 0, 0]
        d = pts[:, 1] - pts[:, 0]
        self.a, idx = np.unique(d, axis=0, return_inverse=True)
        self.idx = idx.ravel()
        self.dx = self.a @ o.B
        self.e_mat = np.eye(31)[self.idx]

        # Exact S3 transverse-axis (2,3,4) permutation representation on the 31 edge displacements
        a_map = {tuple(row.tolist()): i for i, row in enumerate(self.a)}
        self.s3_mats = []
        for pm in itertools.permutations([0, 1, 2]):
            Pm = np.zeros((31, 31))
            for i, row in enumerate(self.a):
                prow = (int(row[0]), int(row[1]), int(row[2 + pm[0]]), int(row[2 + pm[1]]), int(row[2 + pm[2]]))
                Pm[a_map[prow], i] = 1.0
            self.s3_mats.append(Pm)
        self.P_s3_sing = sum(self.s3_mats) / 6.0
        signs = [1, -1, -1, 1, 1, -1]
        self.P_s3_alt = sum(sg * Pm for sg, Pm in zip(signs, self.s3_mats)) / 6.0
        self.P_s3_dub = np.eye(31) - self.P_s3_sing - self.P_s3_alt

        self.H: dict[str, np.ndarray] = {}
        self.hess_asym: dict[str, float] = {}
        if build_hessian:
            for law in ("TD", "Regge"):
                with select_law(o, law):
                    H_mat, err = o.hess_grav(o.s0)
                    self.H[law] = H_mat
                    self.hess_asym[law] = float(err)
            self.H["Frozen"] = self.H["TD"]

    def col(self, q: float, w: float) -> np.ndarray:
        return (np.exp(1j * (q * self.x + w * self.t)))[:, None] * self.e_mat

    def row(self, w: float) -> np.ndarray:
        return adj((self.x == 0)[:, None] * self.col(0.0, w))

    def gauge(self, q: float, w: float) -> np.ndarray:
        return 2.0 * self.dx * self.o.eta * np.expm1(1j * (w * self.a[:, 0] + q * self.a[:, 1]))[:, None]

    def symbol(self, q: float, w: float, law: str = "TD") -> np.ndarray:
        return self.row(w) @ self.H[law] @ self.col(q, w)

    def physical(self, q: float, w: float, law: str = "TD") -> tuple[np.ndarray, np.ndarray]:
        V = self.gauge(q, w)
        U = la.null_space(adj(V))
        H = self.symbol(q, w, law)
        return U, adj(U) @ H @ U

    def mode(
        self, q: float, law: str = "TD", branch: int = 4, template: str = "plus"
    ) -> tuple[float, np.ndarray, dict[str, Any]]:
        w0 = (math.sqrt(3.0) - 0.5) * q

        def f(w: float) -> float:
            return float(la.eigvalsh(self.physical(q, w, law)[1])[branch + 6])

        w = float(brentq(f, 0.83 * w0, 1.20 * w0, xtol=2e-15))
        U, M = self.physical(q, w, law)
        ev, W = la.eigh(M)
        K = U @ W[:, np.abs(ev) < 1e-10]
        if template == "plus":
            out = (self.dx @ self.o.eA) ** 2 - (self.dx @ self.o.eB) ** 2
        elif template == "cross":
            out = 2.0 * (self.dx @ self.o.eA) * (self.dx @ self.o.eB)
        else:
            out = (self.dx @ self.o.eA) ** 2 + (self.dx @ self.o.eB) ** 2
        out = out / la.norm(out)
        v = K @ (adj(K) @ out)
        tmpl_proj_before_fallback = float(la.norm(v))
        used_fallback = False
        if tmpl_proj_before_fallback < 1e-3:
            used_fallback = True
            v = K @ K[np.abs(K).max(axis=1).argmax()].conj()
        v = v / la.norm(v)
        sing_norm = float(la.norm(self.P_s3_sing @ v))
        dub_norm = float(la.norm(self.P_s3_dub @ v))
        irrep = "S3_singlet" if sing_norm > 0.999 else ("S3_doublet" if dub_norm > 0.999 else "mixed")
        meta = {
            "branch": branch,
            "multiplicity": int(K.shape[1]),
            "s3_irrep": irrep,
            "s3_singlet_norm": sing_norm,
            "s3_doublet_norm": dub_norm,
            "template_name": template,
            "template_proj_before_fallback": tmpl_proj_before_fallback,
            "used_fallback": used_fallback,
        }
        return w, v, meta

    def tt_overlap(self, q: float, w: float, v: np.ndarray) -> float:
        k = la.solve(self.o.B[1:, 1:], np.array([q, 0.0, 0.0, 0.0]))
        g = la.orth(self.gauge(q, w))
        y = self.dx[:, 1:] @ la.null_space(k[None, :])
        phase = w * self.a[:, 0] + q * self.a[:, 1]
        cols = [y[:, i] * y[:, j] for i in range(3) for j in range(i)] + [y[:, i] ** 2 - y[:, 2] ** 2 for i in range(2)]
        x = np.stack(cols, axis=1) * (np.exp(0.5j * phase) * np.sinc(phase / (2.0 * np.pi)))[:, None]
        return float(la.norm(adj(la.orth(x - g @ (adj(g) @ x))) @ v))

    def bilinear_source(
        self,
        q1: float,
        w1: float,
        v1: np.ndarray,
        q2: float,
        w2: float,
        v2: np.ndarray,
        law: str = "TD",
        h: float = 5e-4,
    ) -> tuple[np.ndarray, float]:
        """Exact Richardson-extrapolated bilinear cubic source C(v1, v2) at (q1+q2, w1+w2)."""
        o = self.o
        u1 = self.col(q1, w1) @ v1
        u2 = self.col(q2, w2) @ v2
        proper = law != "Frozen"

        def eval_h(hh: float) -> np.ndarray:
            def d_real(a_vec: np.ndarray, b_vec: np.ndarray) -> np.ndarray:
                def J(t_val: float) -> np.ndarray:
                    return o.eval_grav(o.s0 + t_val * a_vec + 1e-18j * b_vec, proper)[0].imag * 1e18

                return (J(hh) - J(-hh)) / (2.0 * hh)

            r1, i1 = u1.real, u1.imag
            r2, i2 = u2.real, u2.imag
            with select_law(o, law):
                grad = (d_real(r1, r2) - d_real(i1, i2)) + 1j * (d_real(r1, i2) + d_real(i1, r2))
            return self.row(w1 + w2) @ grad

        s_coarse = eval_h(2.0 * h)
        s_fine = eval_h(h)
        return (4.0 * s_fine - s_coarse) / 3.0, float(la.norm(s_coarse - s_fine) / 3.0)

    def direct_scalar_action_cubic(
        self, q: float, w: float, v: np.ndarray, T_vec: np.ndarray, law: str = "TD", h: float = 0.012
    ) -> complex:
        """Independent scalar-action complex-circle cubic extraction on commensurate N-cell torus."""
        u = self.col(q, w) @ v
        back = self.col(-2.0 * q, -2.0 * w) @ T_vec.conj()
        o = self.o
        proper = law != "Frozen"
        with select_law(o, law):
            t_pts = np.exp(2j * np.pi * np.arange(12) / 12)
            vals = np.array([o.eval_grav(o.s0 + h * z * (u + back), proper)[1] for z in t_pts])
            return complex(2.0 * (vals @ (t_pts ** -3)) / len(t_pts) / (h ** 3) / self.N)

    def flat_displacement_control(self, q: float, w: float, d_vec: np.ndarray) -> dict[str, Any]:
        dg = self.gauge(q, w) @ d_vec
        d2 = 2.0 * (d_vec ** 2 @ self.o.eta) * np.expm1(1j * (w * self.a[:, 0] + q * self.a[:, 1])) ** 2
        s_src, _ = self.bilinear_source(q, w, dg, q, w, dg, law="TD")
        V2 = la.orth(self.gauge(2.0 * q, 2.0 * w))
        full_res = self.symbol(2.0 * q, 2.0 * w, "TD") @ d2 + s_src
        return {
            "dg_norm": float(la.norm(dg)),
            "source_norm": float(la.norm(s_src)),
            "projected_norm": float(la.norm(adj(V2) @ s_src)),
            "full_second_order_residual": float(la.norm(full_res)),
            "dg": dg,
        }


def run_support_audit() -> dict[str, Any]:
    """Audit S21N G2 first-order TT/cross load cancellation and order-2 C15 reaction."""
    o = s21n.PeriodicA5ToroidalSlab(4)
    ee = np.array(o.sp0 + o.cr)
    X = (ee[:, 1] - ee[:, 0]) @ o.B
    P = o.proj_grav(1.0)
    phase = np.cos((np.pi / 4.0) * ee[:, :, 1].sum(axis=1))
    keys = np.unique(ee[:, :, [0, 1]].reshape(len(ee), 4), axis=0, return_inverse=True)[1].ravel()

    def diff_mat(z: float) -> np.ndarray:
        left, right = ee[:, 0, 1] % 4, ee[:, 1, 1] % 4
        return np.eye(4)[right] * np.power(z, ee[:, 1, 0])[:, None] - np.eye(4)[left]

    def contact(z: float, load: np.ndarray) -> np.ndarray:
        return 2.0 * np.kron(diff_mat(1.0 / z).T @ (load[:, None] * diff_mat(z)), np.diag(o.eta))

    def Hv(s: np.ndarray, u: np.ndarray, proper: bool = True) -> np.ndarray:
        return o.eval_grav(s + 1e-17j * u, proper)[0].imag * 1e17

    def cubic_dir(d_vec: np.ndarray, proper: bool = True) -> np.ndarray:
        def der(hh: float) -> np.ndarray:
            return (Hv(o.s0 + hh * d_vec, d_vec, proper) - Hv(o.s0 - hh * d_vec, d_vec, proper)) / (2.0 * hh)

        return (4.0 * der(5e-4) - der(1e-3)) / 3.0

    choices = {
        "TT": (X @ o.eA) ** 2 - (X @ o.eB) ** 2,
        "cross": 2.0 * (X @ o.eA) * (X @ o.eB),
        "trace": (X @ o.eA) ** 2 + (X @ o.eB) ** 2,
    }
    loads_summary: dict[str, Any] = {}
    rng = np.random.default_rng(22)
    r_test = rng.normal(size=20)
    r_test /= la.norm(r_test)

    for name, amp in choices.items():
        d = P @ (phase * amp)
        J = -P.T @ Hv(o.s0, d, True)
        ward = float(la.norm(o.gauge_per(1.0).T @ J))
        max_orbit = float(np.max(np.abs(np.bincount(keys, weights=J))))
        z_contractions = {str(z): float(la.norm(contact(z, J))) for z in (1.0, -1.0, 2.0, 112.67)}
        entry: dict[str, Any] = {
            "J_norm": float(la.norm(J)),
            "flat_ward_norm": ward,
            "max_orbit_sum": max_orbit,
            "J_s2_frobenius_by_z": z_contractions,
        }
        if name in ("TT", "trace"):
            v_z = o.proj_grav(2.0) @ o.gauge_per(2.0) @ r_test
            U_z = o.proj_grav(0.5) @ o.gauge_per(0.5)
            ref_vec = contact(2.0, J) @ r_test
            direct_check = {}
            for clock_name, prop in (("proper", True), ("frozen", False)):
                def der_d(hh: float) -> np.ndarray:
                    return (
                        U_z.T @ Hv(o.s0 + hh * d, v_z, prop) - U_z.T @ Hv(o.s0 - hh * d, v_z, prop)
                    ) / (2.0 * hh)

                est = (4.0 * der_d(5e-4) - der_d(1e-3)) / 3.0
                direct_check[clock_name] = {
                    "direct_norm": float(la.norm(est)),
                    "ref_norm": float(la.norm(ref_vec)),
                    "residual": float(la.norm(est - ref_vec)),
                }
            entry["direct_diff_z2"] = direct_check

        if name == "TT":
            g2 = P.T @ cubic_dir(d, True) / 2.0
            j2 = -o.C15 @ la.lstsq(o.C15, g2)[0]
            f_rng = np.random.default_rng(23).normal(size=20)
            slide = o.gauge_per(1.0) @ f_rng
            slide *= la.norm(d) / la.norm(slide)
            slide_inv = {}
            for clock_name, prop in (("proper", True), ("frozen", False)):
                g_base = P.T @ cubic_dir(d, prop) / 2.0
                j_base = -o.C15 @ la.lstsq(o.C15, g_base)[0]
                g_sl = P.T @ cubic_dir(d + P @ slide, prop) / 2.0
                j_sl = -o.C15 @ la.lstsq(o.C15, g_sl)[0]
                slide_inv[clock_name] = {
                    "j2_norm": float(la.norm(j_base)),
                    "slide_change": float(la.norm(j_sl - j_base)),
                }
            entry["order2_reaction"] = {
                "j2_norm": float(la.norm(j2)),
                "orth_rest_norm": float(la.norm(j2 + g2)),
                "j2_s2_frobenius_z2": float(la.norm(contact(2.0, j2))),
                "j2_s2_frobenius_z112p67": float(la.norm(contact(112.67, j2))),
                "slide_invariance": slide_inv,
            }
        loads_summary[name] = entry
    return loads_summary


def run_g1() -> dict[str, Any]:
    vac = VacuumHaloNoether(N=5, build_hessian=True)
    equal_rows = []
    cached_modes: dict[tuple[int, str, int], tuple[float, np.ndarray, dict[str, Any]]] = {}

    for N_per in (16, 32, 64, 128):
        q = 2.0 * math.pi / N_per
        # Branch 4 is the nondegenerate S3-singlet TT graviton; Branch 2 is in the degenerate S3-doublet TT pair
        w_b4, v_b4, m_b4 = vac.mode(q, "TD", branch=4, template="singlet_trace")
        cached_modes[(N_per, "TD", 4)] = (w_b4, v_b4, m_b4)
        w_b2, v_b2, m_b2 = vac.mode(q, "TD", branch=2, template="cross")
        cached_modes[(N_per, "TD", 2)] = (w_b2, v_b2, m_b2)
        w_reg, v_reg, m_reg = vac.mode(q, "Regge", branch=4, template="singlet_trace")

        V2_b4 = la.orth(vac.gauge(2.0 * q, 2.0 * w_b4))
        V2_b2 = la.orth(vac.gauge(2.0 * q, 2.0 * w_b2))
        V2_reg = la.orth(vac.gauge(2.0 * q, 2.0 * w_reg))

        S_prop, err_prop = vac.bilinear_source(q, w_b4, v_b4, q, w_b4, v_b4, "TD")
        S_froz, _ = vac.bilinear_source(q, w_b4, v_b4, q, w_b4, v_b4, "Frozen")
        S_reg_on_td, _ = vac.bilinear_source(q, w_b4, v_b4, q, w_b4, v_b4, "Regge")
        S_b2, _ = vac.bilinear_source(q, w_b2, v_b2, q, w_b2, v_b2, "TD")
        S_reg_own, _ = vac.bilinear_source(q, w_reg, v_reg, q, w_reg, v_reg, "Regge")

        B_prop = adj(V2_b4) @ S_prop
        B_froz = adj(V2_b4) @ S_froz
        X = B_froz
        Y = B_prop - B_froz
        alpha_opt = float(-np.vdot(Y, X).real / (la.norm(Y) ** 2))
        clock_floor = float(la.norm(X + alpha_opt * Y))
        clock_frac_floor = float(clock_floor / la.norm(B_prop))

        row = {
            "period": N_per,
            "q": q,
            "Omega_TD_b4": w_b4,
            "phase_ratio": float((w_b4 + 0.5 * q) / (math.sqrt(3.0) * q)),
            "TT_overlap_b4": vac.tt_overlap(q, w_b4, v_b4),
            "TT_overlap_b2": vac.tt_overlap(q, w_b2, v_b2),
            "b4_mode_meta": m_b4,
            "b2_mode_meta": m_b2,
            "Hv_norm": float(la.norm(vac.symbol(q, w_b4, "TD") @ v_b4)),
            "Ward_2p_norm": float(la.norm(vac.symbol(2.0 * q, 2.0 * w_b4, "TD") @ V2_b4)),
            "source_norm": float(la.norm(S_prop)),
            "B_proper": float(la.norm(B_prop)),
            "B_over_q4": float(la.norm(B_prop) / (q ** 4)),
            "B_over_source": float(la.norm(B_prop) / la.norm(S_prop)),
            "B_frozen": float(la.norm(B_froz)),
            "B_regge_piece_on_td": float(la.norm(adj(V2_b4) @ S_reg_on_td)),
            "B_td_piece_on_td": float(la.norm(adj(V2_b4) @ (S_prop - S_reg_on_td))),
            "B_b2_S3doublet": float(la.norm(adj(V2_b2) @ S_b2)),
            "B_pure_regge_own_shell": float(la.norm(adj(V2_reg) @ S_reg_own)),
            "B_pure_regge_over_q4": float(la.norm(adj(V2_reg) @ S_reg_own) / (q ** 4)),
            "clock_alpha_opt": alpha_opt,
            "clock_floor": clock_floor,
            "clock_fractional_floor": clock_frac_floor,
            "richardson_err": err_prop,
        }
        equal_rows.append(row)

    # Commensurate N = 16 direct scalar-action cross-check, gauge-addition invariance,
    # and ALL 5 gauge columns tested on the linearized hinge-deficit Jacobian.
    q16 = 2.0 * math.pi / 16.0
    w16, v16, _ = cached_modes[(16, "TD", 4)]
    S16, _ = vac.bilinear_source(q16, w16, v16, q16, w16, v16, "TD")
    V16 = la.orth(vac.gauge(2.0 * q16, 2.0 * w16))
    d_test = np.array([0.21 - 0.18j, 0.09, -0.24, 0.08j, 0.29])
    flat_ctrl = vac.flat_displacement_control(q16, w16, d_test)
    S16_add, _ = vac.bilinear_source(q16, w16, v16 + flat_ctrl["dg"], q16, w16, v16 + flat_ctrl["dg"], "TD")
    gauge_add_change = float(la.norm(adj(V16) @ (S16_add - S16)))

    torus16 = VacuumHaloNoether(N=16, build_hessian=False)
    c16 = torus16.col(q16, w16) @ v16
    p0 = torus16.o.s0
    Hv_full = (
        torus16.o.eval_grav(p0 + 1e-17j * c16.real)[0].imag
        + 1j * torus16.o.eval_grav(p0 + 1e-17j * c16.imag)[0].imag
    ) * 1e17
    full_torus_Hv = float(la.norm(adj(torus16.o.proj_grav(np.exp(1j * w16))) @ Hv_full))
    T16 = V16 @ (adj(V16) @ S16)
    T16 = T16 / la.norm(T16)
    grad_pred = complex(np.vdot(T16, S16))
    direct_checks = {}
    for hh in (0.012, 0.006):
        val = torus16.direct_scalar_action_cubic(q16, w16, v16, T16, "TD", h=hh)
        direct_checks[str(hh)] = {
            "real": float(val.real),
            "imag": float(val.imag),
            "rel_err_vs_grad": float(abs(val - grad_pred) / abs(grad_pred)),
        }

    # Check ALL 5 orthonormal gauge columns of V(2p) on the linearized hinge-deficit Jacobian
    dD_cross_5cols = []
    dD_sp_5cols = []
    for col_i in range(5):
        g_col = torus16.col(2.0 * q16, 2.0 * w16) @ V16[:, col_i]
        _, _, d_re = torus16.o.eval_grav(p0 + 1e-17j * g_col.real, True)
        _, _, d_im = torus16.o.eval_grav(p0 + 1e-17j * g_col.imag, True)
        dD_c = (d_re.imag + 1j * d_im.imag) * 1e17
        dD_cross_5cols.append(float(la.norm(dD_c[torus16.o.cross_h_idx])))
        dD_sp_5cols.append(float(la.norm(dD_c[torus16.o.sp0_h_idx] + np.exp(-2j * w16) * dD_c[torus16.o.sp1_h_idx])))

    # Mixed-wave cubic Noether pairs labeled accurately by eigenbranch & S3 representation
    q32 = 2.0 * math.pi / 32.0
    w32, v32, _ = cached_modes[(32, "TD", 4)]
    w16_d, v16_d, _ = cached_modes[(16, "TD", 2)]
    w32_d, v32_d, _ = cached_modes[(32, "TD", 2)]

    mixed_specs = [
        ("equal_16_b4sing_16_b4sing", q16, w16, v16, q16, w16, v16),
        ("mixed_16_b4sing_32_b4sing", q16, w16, v16, q32, w32, v32),
        ("mixed_16_b4sing_m32_b4sing", q16, w16, v16, -q32, -w32, v32.conj()),
        ("mixed_16_b4sing_16_b2dub", q16, w16, v16, q16, w16_d, v16_d),
        ("mixed_16_b4sing_32_b2dub", q16, w16, v16, q32, w32_d, v32_d),
    ]
    mixed_rows = []
    X_stack, Y_stack = [], []
    for label, qa, wa, va, qb, wb, vb in mixed_specs:
        Sp, err_m = vac.bilinear_source(qa, wa, va, qb, wb, vb, "TD")
        Sf, _ = vac.bilinear_source(qa, wa, va, qb, wb, vb, "Frozen")
        Sp_swap, _ = vac.bilinear_source(qb, wb, vb, qa, wa, va, "TD")
        V12 = la.orth(vac.gauge(qa + qb, wa + wb))
        Bp = adj(V12) @ Sp
        Bf = adj(V12) @ Sf
        X_stack.append(np.r_[Bf.real, Bf.imag])
        Y_stack.append(np.r_[(Bp - Bf).real, (Bp - Bf).imag])
        mixed_rows.append(
            {
                "label": label,
                "source_norm": float(la.norm(Sp)),
                "B_proper": float(la.norm(Bp)),
                "B_frozen": float(la.norm(Bf)),
                "B_over_source": float(la.norm(Bp) / la.norm(Sp)),
                "swap_symmetry_err": float(la.norm(Sp - Sp_swap)),
                "richardson_err": err_m,
            }
        )
    X_all = np.concatenate(X_stack)
    Y_all = np.concatenate(Y_stack)
    alpha_joint = float(-np.dot(Y_all, X_all) / np.dot(Y_all, Y_all))
    joint_clock_floor = float(la.norm(X_all + alpha_joint * Y_all) / la.norm(X_all + Y_all))

    support = run_support_audit()

    checks = {
        "hessian_symmetric": max(vac.hess_asym.values()) < 1e-12,
        "branch_s3_irreps_verified": all(
            r["b4_mode_meta"]["s3_irrep"] == "S3_singlet"
            and r["b2_mode_meta"]["s3_irrep"] == "S3_doublet"
            and not r["b2_mode_meta"]["used_fallback"]
            for r in equal_rows
        ),
        "equal_wave_on_shell_and_ward": all(r["Hv_norm"] < 1e-12 and r["Ward_2p_norm"] < 1e-12 for r in equal_rows),
        "direct_scalar_action_agrees": all(v["rel_err_vs_grad"] < 1e-5 for v in direct_checks.values()),
        "flat_displacement_control_clean": (
            flat_ctrl["projected_norm"] < 1e-11
            and flat_ctrl["full_second_order_residual"] < 1e-10
            and gauge_add_change < 1e-11
        ),
        "equal_wave_obstructed_at_fixed_pitch": all(
            r["B_proper"] > 1e-7 and r["B_pure_regge_own_shell"] > 1e-8 for r in equal_rows
        ),
        "ir_orthonormal_proj_trends_q4": (
            0.015 < equal_rows[0]["B_over_q4"] < 0.025
            and 0.020 < equal_rows[-1]["B_over_q4"] < 0.026
            and equal_rows[-1]["B_over_source"] < 1e-4
        ),
        "clock_family_excluded": all(0.34 < r["clock_fractional_floor"] < 0.38 for r in equal_rows) and joint_clock_floor > 0.35,
        "mixed_wave_obstructed_and_symmetric": all(
            r["B_proper"] > 5e-6 and r["swap_symmetry_err"] < 1e-9 for r in mixed_rows
        ),
        "all5_gauge_cols_annihilate_linearized_deficits": max(dD_cross_5cols) < 1e-12 and max(dD_sp_5cols) < 1e-12,
        "support_first_order_TT_cancels_vs_trace": (
            support["TT"]["J_s2_frobenius_by_z"]["2.0"] < 1e-13
            and support["cross"]["J_s2_frobenius_by_z"]["2.0"] < 1e-13
            and support["trace"]["J_s2_frobenius_by_z"]["2.0"] > 1.9
            and support["TT"]["order2_reaction"]["slide_invariance"]["proper"]["slide_change"] < 1e-10
        ),
    }

    return {
        "equal_wave_table": equal_rows,
        "commensurate_16_checks": {
            "full_torus_Hv": full_torus_Hv,
            "grad_prediction_real": float(grad_pred.real),
            "grad_prediction_imag": float(grad_pred.imag),
            "direct_scalar_action": direct_checks,
            "flat_displacement_control": {k: v for k, v in flat_ctrl.items() if k != "dg"},
            "gauge_addition_change": gauge_add_change,
            "all5_gauge_cols_dD_cross_max": max(dD_cross_5cols),
            "all5_gauge_cols_dD_sp_max": max(dD_sp_5cols),
        },
        "mixed_wave_table": mixed_rows,
        "joint_5pair_clock_exclusion": {
            "alpha_opt": alpha_joint,
            "fractional_floor": joint_clock_floor,
        },
        "s21n_support_audit": support,
        "checks": checks,
        "PASS": all(checks.values()),
        "physics_scope_note": (
            "Nonzero B rules out exact fixed-pitch nonlinear displacement symmetry and pure smooth "
            "permutation-symmetric clock repairs on S21N's Regge+TD action across equal and mixed "
            "free TT waves (branch-4 S3-singlet TT and branch-2 S3-doublet TT). Across N = 16..128 "
            "the orthonormal-gauge-projected obstruction trends numerically as ~0.0238 q^4 with "
            "||B||/||S|| falling to 9.28e-5 (the unnormalized displacement generator scales as O(q)); "
            "this fixed-pitch obstruction alone does not exclude a continuum limit."
        ),
    }


# =============================================================================
# Part 2 (G2): Source-Free 4+1D Kasner Vacuum & Exact S3 Singlet/Doublet Tidal
# =============================================================================

def solve_kasner_vacuum(eta: float = 0.02, N_int: int = 4, proper: bool = True) -> dict[str, Any]:
    """Solve S4-symmetric 4-interval source-free Kasner vacuum on S21N topology."""
    m = s21n.PeriodicA5ToroidalSlab(1)
    weights = np.array([sum(e[1][1:]) for e in m.E_ord])
    A = la.block_diag(
        np.eye(4)[weights[:15] - 1],
        np.eye(4)[weights[15:30] - 1],
        np.eye(5)[weights[30:]],
    )
    k = np.arange(5)
    t_arr = 1.0 + eta * (np.arange(N_int + 1) - N_int / 2.0)
    sp = t_arr[:, None] * (k - k ** 2 / 4.0) + (1.0 / t_arr[:, None]) * (k * k / 12.0)
    tc = 0.5 * (t_arr[1:] + t_arr[:-1])
    cr = -2.0 + tc[:, None] * (k - k ** 2 / 4.0) + (1.0 / tc[:, None]) * ((k - 2) ** 2 / 12.0)
    y_seed = np.c_[sp[:-1, 1:], sp[1:, 1:], cr]

    P = np.zeros((N_int, 13, (N_int + 1) * 4 + 5 * N_int))
    for i in range(N_int):
        P[i, :8, i * 4 : i * 4 + 8] = np.eye(8)
        P[i, 8:, 4 * (N_int + 1) + 5 * i : 4 * (N_int + 1) + 5 * i + 5] = np.eye(5)
    keep_cols = [i for i in range(4, P.shape[2]) if i not in range(4 * N_int, 4 * N_int + 3)]
    F = P[:, :, keep_cols]
    clock_row = (F[:, 8, :] + F[:, 12, :]).mean(axis=0) / 2.0
    mats = np.stack((clock_row,))

    def eval_chain(s_chain: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
        out, hs, ds = [], [], []
        for s_row in s_chain:
            g, _, d_h = m.eval_grav(s_row, proper)
            out.append(g)
            ds.append(d_h)
            T = np.array([m.eval_grav(s_row.astype(complex) + 1e-17j * v, proper)[0].imag * 1e17 for v in A.T])
            hs.append(A.T @ T.T)
        G = np.array(out)
        r_vec = np.r_[G[:, :15][1:].ravel() + G[:, 15:30][:-1].ravel(), G[:, 30:].ravel()]
        return G, np.array(hs), np.array(ds), r_vec

    y = y_seed.copy()
    for _ in range(25):
        G, B, D, r_vec = eval_chain(y @ A.T)
        if la.norm(r_vec) < 1e-13:
            break
        g_red = np.einsum("jka,jk->a", F, G @ A)
        H_red = np.einsum("jia,jik,jkb->ab", F, B, F)
        T_mat = np.vstack((np.delete(H_red, 4 * (N_int - 1), axis=0), mats))
        rhs = np.r_[np.delete(g_red, 4 * (N_int - 1)), 0.0]
        du = la.lstsq(T_mat, -rhs, cond=1e-13)[0]
        dy = F @ du
        y += dy / max(1.0, float(la.norm(dy)) / 0.12)
    G, B, D, r_vec = eval_chain(y @ A.T)
    ss = y @ A.T

    def inert(s_row: np.ndarray, dim: int) -> np.ndarray:
        return np.linalg.eigvalsh((s_row[m.ix[dim]] @ m.dd[dim][1].reshape(-1, dim * dim)).reshape(-1, dim, dim))

    sig_changes = {}
    min_gram = {}
    for dim in m.ix:
        ref = inert(m.s0, dim)
        vals = np.stack([inert(s_row, dim) for s_row in ss])
        sig_changes[str(dim)] = int(np.max(np.abs(np.sign(ref) - np.sign(vals))))
        min_gram[str(dim)] = float(np.min(np.abs(vals)))

    return {
        "m": m,
        "ss": ss,
        "interior_residual": float(la.norm(r_vec)),
        "seed_offset": float(la.norm(y - y_seed)),
        "max_D_cross": float(np.max(np.abs(D[:, m.cross_h_idx]))),
        "max_D_sp_assembled": float(np.max(np.abs(D[1:, m.sp0_h_idx] + D[:-1, m.sp1_h_idx]))),
        "signature_changes": sig_changes,
        "min_abs_gram_eig": min_gram,
        "min_abs_edge": float(np.min(np.abs(ss))),
    }


def analyze_kasner_tidal_s3(
    m: s21n.PeriodicA5ToroidalSlab, ss: np.ndarray, proper: bool, Nx: int, q_phase: float, mp_check: bool = False
) -> dict[str, Any]:
    """Exact S3-symmetry singlet vs odd-doublet forward perturbation audit on the Kasner vacuum.
    Uses a strictly real Bloch representation at q = pi (Nx = 2) so singular vectors are real."""
    is_real_q = abs(q_phase - math.pi) < 1e-12
    t = s21n.PeriodicA5ToroidalSlab(Nx)
    lift = np.array([m.ie[m.canon_pts(e)] for e in t.E_ord])
    S = ss[:, lift].copy()
    if is_real_q:
        phase_vec = np.array([(-1.0) ** e[0][1] for e in t.E_ord], dtype=float)
        F = np.eye(46, dtype=float)[lift] * phase_vec[:, None] / math.sqrt(Nx)
    else:
        phase_vec = np.array([np.exp(1j * q_phase * e[0][1]) for e in t.E_ord], dtype=complex)
        F = np.eye(46, dtype=complex)[lift] * phase_vec[:, None] / math.sqrt(Nx)

    gs = [t.eval_grav(s_row, proper)[0] for s_row in S]
    g_arr = np.array(gs)
    full_rep_res = float(
        la.norm(np.r_[g_arr[:, 30 * Nx :].ravel(), (g_arr[:-1, 15 * Nx : 30 * Nx] + g_arr[1:, : 15 * Nx]).ravel()])
    )

    h_list = []
    d_list = []
    hess_asym = 0.0
    for s_row in S:
        cols, dcols = [], []
        for j in range(46):
            vj = F[:, j]
            gr, _, dr = t.eval_grav(s_row.astype(complex) + 1e-17j * vj.real, proper)
            if not is_real_q and la.norm(vj.imag) > 0.0:
                gi, _, di = t.eval_grav(s_row.astype(complex) + 1e-17j * vj.imag, proper)
                gv = gr.imag * 1e17 + 1j * gi.imag * 1e17
                dv = dr.imag * 1e17 + 1j * di.imag * 1e17
            else:
                gv = gr.imag * 1e17
                dv = dr.imag * 1e17
            cols.append(adj(F) @ gv)
            dcols.append(dv)
        H_blk = np.array(cols).T
        hess_asym = max(hess_asym, float(la.norm(H_blk - adj(H_blk))))
        h_list.append(0.5 * (H_blk + adj(H_blk)))
        d_list.append(np.array(dcols).T)

    # Matched affine flat control: 10D flat-reference displacement subspace + flat forward-block ranks
    C5 = m.C15[:, :5]
    scoef = la.lstsq(C5, (np.c_[ss[:, :15], ss[:, 30:]] - np.r_[m.s0[:15], m.s0[30:]]).T)[0]
    S_ctrl = t.s0[None, :] + (t.proj_grav(1.0) @ t.C15[:, :5] @ scoef).T
    DX = (np.asarray(t.E_ord)[:, 1, :] - np.asarray(t.E_ord)[:, 0, :]) @ t.B
    delta = la.lstsq(DX[30 * Nx :, 1:] * 2.0, (S_ctrl[0] - t.s0)[30 * Nx :] - np.mean((S_ctrl[0] - t.s0)[30 * Nx :]))[0]
    DX[30 * Nx :, 1:] += delta
    DX[30 * Nx :, 0] = np.sqrt(np.sum(DX[30 * Nx :, 1:] ** 2, axis=1) - S_ctrl[0, 30 * Nx :])
    V_full = np.zeros((t.n_slab, 10), dtype=float if is_real_q else complex)
    for l_i, e in enumerate(t.E_ord):
        for kk, p in enumerate(e):
            ph = ((-1.0) ** p[1]) if is_real_q else np.exp(1j * q_phase * p[1])
            V_full[l_i, p[0] * 5 : p[0] * 5 + 5] += (2 * kk - 1) * ph * 2.0 * DX[l_i] * t.eta
    G10 = la.orth(adj(F) @ V_full)

    flat_next_ranks = []
    for s_row in S_ctrl:
        cols = []
        for j in range(46):
            vj = F[:, j]
            gr, _, _ = t.eval_grav(s_row.astype(complex) + 1e-17j * vj.real, proper)
            if not is_real_q and la.norm(vj.imag) > 0.0:
                gi, _, _ = t.eval_grav(s_row.astype(complex) + 1e-17j * vj.imag, proper)
                gv = gr.imag * 1e17 + 1j * gi.imag * 1e17
            else:
                gv = gr.imag * 1e17
            cols.append(adj(F) @ gv)
        H_fl = np.array(cols).T
        H_fl = 0.5 * (H_fl + adj(H_fl))
        flat_next_ranks.append(int(np.linalg.matrix_rank(H_fl[np.r_[0:15, 30:46], 15:], tol=1e-10)))

    # Exact S3 transverse-axis (2,3,4) permutation representation on the 46 Bloch variables
    def perm_edge(e, perm3):
        def pe(p):
            return (p[0], p[1], p[2 + perm3[0]], p[2 + perm3[1]], p[2 + perm3[2]])

        return m.canon_pts((pe(e[0]), pe(e[1])))

    perms = list(itertools.permutations([0, 1, 2]))
    P_mats = []
    for pm in perms:
        Pm = np.zeros((46, 46))
        for j, e in enumerate(m.E_ord):
            Pm[m.ie[perm_edge(e, pm)], j] = 1.0
        P_mats.append(Pm)
    s3_comm = float(max(la.norm(Pm @ H - H @ Pm) for Pm in P_mats for H in h_list))
    P_sing = sum(P_mats) / 6.0
    signs = [1, -1, -1, 1, 1, -1]
    P_alt = sum(sg * Pm for sg, Pm in zip(signs, P_mats)) / 6.0
    P_dub = np.eye(46) - P_sing - P_alt
    # Explicitly select the 2 <-> 3 transposition (perm (1, 0, 2) on axes (2, 3, 4))
    # so the odd-doublet projector aligns identically with the shear functional ds2 - ds3!
    P_swap23 = P_mats[perms.index((1, 0, 2))]
    P_dub_odd = 0.5 * (np.eye(46) - P_swap23) @ P_dub

    trans_idx_lo = [i for i, e in enumerate(m.sp0) if e[1][1] == 0]
    trans_idx_hi = [15 + i for i in trans_idx_lo]
    e2_idx = [i for i, e in enumerate(m.sp0) if e[1] == (0, 0, 1, 0, 0)][0]
    e3_idx = [i for i, e in enumerate(m.sp0) if e[1] == (0, 0, 0, 1, 0)][0]
    shear_lo = np.zeros(46)
    shear_lo[e2_idx] = 1.0
    shear_lo[e3_idx] = -1.0
    shear_hi = np.zeros(46)
    shear_hi[15 + e2_idx] = 1.0
    shear_hi[15 + e3_idx] = -1.0
    # Background 1-bit transverse squared length s_bar on all 5 slices (slices 0..4)
    s_bar_slices = [float(ss[i, e2_idx]) for i in range(4)] + [float(ss[3, 15 + e2_idx])]

    # Linearly reconstructed transverse Kasner clock X and inverse scale Y (X*Y = 1 on seed)
    rows_k = []
    for k_bits in (1, 2, 3):
        w = np.array([float(sum(e[1][1:]) == k_bits and e[1][1] == 0) for e in m.sp0])
        rows_k.append(w / np.sum(w))
    aa, bb, _ = rows_k
    scale_v = 2.0 * aa - 0.5 * bb
    inv_v = 3.0 * (bb - scale_v)
    grid = np.vstack([ss[:, :15], ss[-1, 15:30]])
    ts = grid @ scale_v
    qs = grid @ inv_v
    bg_kasner_prod_err = float(np.max(np.abs(ts * qs - 1.0)))

    sector_results: dict[str, Any] = {}
    for sname, P_sec in (
        ("full_46", np.eye(46)),
        ("S3_singlet", P_sing),
        ("S3_doublet_odd", P_dub_odd),
    ):
        Qx = la.orth(P_sec[:15, :15])
        Qu = la.orth(P_sec[15:30, 15:30])
        Qc = la.orth(P_sec[30:, 30:])
        nx_s, nu_s, nc_s = Qx.shape[1], Qu.shape[1], Qc.shape[1]
        Bsec = la.block_diag(Qx, Qu, Qc)
        hs = [adj(Bsec) @ H @ Bsec for H in h_list]
        G_sec = adj(Bsec) @ G10
        ug, sg, _ = la.svd(G_sec, full_matrices=False)
        G_sec = ug[:, sg > 1e-8]
        n_tot = nx_s + nu_s + nc_s
        x_s = np.zeros((nx_s, n_tot))
        x_s[:, :nx_s] = np.eye(nx_s)
        u_s = np.zeros((nu_s, n_tot))
        u_s[:, nx_s : nx_s + nu_s] = np.eye(nu_s)
        cc_s = np.zeros((nc_s, n_tot))
        cc_s[:, nx_s + nu_s :] = np.eye(nc_s)

        W = la.null_space(np.vstack([cc_s @ hs[0], adj(G_sec)]), rcond=1e-10)
        bags = [W]
        step_min_svs = []
        step_rel_eq = []
        for i in range(1, len(hs)):
            prev = bags[-1]
            xx = u_s @ prev
            block = np.vstack([x_s, cc_s]) @ hs[i]
            rhs = -np.vstack([u_s @ hs[i - 1] @ prev, np.zeros((nc_s, prev.shape[1]))]) - block[:, :nx_s] @ xx
            A_mat = block[:, nx_s:]
            step_min_svs.append(float(la.svdvals(A_mat)[-1]))
            y_sol = la.solve(A_mat, rhs)
            Y_sl = np.vstack([xx, y_sol])
            rel_eq = float(
                la.norm(np.vstack([cc_s @ hs[i] @ Y_sl, x_s @ hs[i] @ Y_sl + u_s @ hs[i - 1] @ prev])) / la.norm(Y_sl)
            )
            step_rel_eq.append(rel_eq)
            bags.append(Y_sl)

        s_norms = [float(la.norm(p, 2)) for p in bags]
        dc_mats = [d_list[i][t.cross_h_idx] @ (Bsec @ bags[i]) for i in range(len(bags))]
        dc_norms = [float(la.norm(M, 2)) for M in dc_mats]
        # Track ALL 5 spatial slices (slices 0..3 from lower edges of slabs 0..3, slice 4 from upper edges of slab 3!)
        tr_norms_5 = [float(la.norm((Bsec @ bags[i])[trans_idx_lo], 2)) for i in range(4)] + [
            float(la.norm((Bsec @ bags[3])[trans_idx_hi], 2))
        ]
        ds_shear_5 = [float(la.norm((shear_lo @ Bsec) @ bags[i], 2)) for i in range(4)] + [
            float(la.norm((shear_hi @ Bsec) @ bags[3], 2))
        ]
        # Physical fractional length shear |dL2 - dL3| / L_bar = |ds2 - ds3| / (2 s_bar)
        frac_shear_5 = [float(ds_shear_5[k] / (2.0 * s_bar_slices[k])) for k in range(5)]

        # Overlap of the dominant final-slab edge singular vector with the sector's flat-reference gauge space G_sec
        u_end, _, _ = la.svd(bags[-1], full_matrices=False)
        final_top_vec = u_end[:, 0]
        final_flat_gauge_overlap = float(la.norm(adj(G_sec) @ final_top_vec))

        sec_entry: dict[str, Any] = {
            "dims": {"x": nx_s, "c": nc_s, "flat_gauge": int(G_sec.shape[1]), "initial_nonflat": int(W.shape[1])},
            "step_min_svs": step_min_svs,
            "step_rel_eq": step_rel_eq,
            "edge_norms": s_norms,
            "Dcross_norms": dc_norms,
            "transverse_norms_5slices": tr_norms_5,
            "shear_ds2_minus_ds3_5slices": ds_shear_5,
            "frac_length_shear_5slices": frac_shear_5,
            "final_top_edge_flat_gauge_overlap": final_flat_gauge_overlap,
        }

        # Exact real-vector 50-digit mpmath linear-solve check on the SAME double-precision Hessians at q = pi
        if mp_check and sname == "full_46" and is_real_q:
            mpmath.mp.dps = 50
            _, _, vh = la.svd(dc_mats[-1], full_matrices=False)
            v0_vec = vh[0]  # strictly real unit vector because dc_mats[-1] and bags are real!
            y_mp = mpmath.matrix(list(bags[0] @ v0_vec))
            mp_slabs = []
            for i in range(len(hs)):
                if i > 0:
                    prev_mp = y_mp
                    mat_mp = mpmath.matrix(hs[i].tolist())
                    op_mp = mpmath.matrix(np.vstack([x_s, cc_s]).tolist()) * mat_mp
                    rhs_mp = mpmath.matrix(nx_s + nc_s, 1)
                    rhs_mp[:nx_s, :] = -mpmath.matrix((u_s @ hs[i - 1]).tolist()) * prev_mp
                    y_mp = mpmath.matrix(n_tot, 1)
                    y_mp[:nx_s, :] = prev_mp[nx_s : nx_s + nu_s, :]
                    y_mp[nx_s:, :] = mpmath.lu_solve(op_mp[:, nx_s:], rhs_mp - op_mp[:, :nx_s] * y_mp[:nx_s, :])
                yh = np.array(y_mp.tolist(), dtype=float).ravel()
                s1 = bags[i] @ v0_vec
                f_mat = d_list[i][t.cross_h_idx]
                da = float(scale_v @ yh[:15])
                db = float(inv_v @ yh[:15])
                mp_slabs.append(
                    {
                        "slab": i,
                        "edge_norm": float(la.norm(yh)),
                        "Dcross_norm": float(la.norm(f_mat @ yh)),
                        "transverse_norm": float(la.norm(yh[trans_idx_lo])),
                        "mp_vs_f64_Dcross_rel": float(la.norm(f_mat @ (yh - s1)) / la.norm(f_mat @ yh)),
                        "delta_X": da,
                        "delta_Y": db,
                        "delta_XY": float(qs[i] * da + ts[i] * db),
                    }
                )
            sec_entry["worst_vector_mp50_trace"] = mp_slabs

        sector_results[sname] = sec_entry

    return {
        "Nx": Nx,
        "q": q_phase,
        "proper": proper,
        "real_bloch_basis": is_real_q,
        "full_replicated_residual": full_rep_res,
        "hess_asym": hess_asym,
        "s3_commutation_err": s3_comm,
        "flat_affine_next_ranks": flat_next_ranks,
        "bg_kasner_product_max_err": bg_kasner_prod_err,
        "sectors": sector_results,
    }


def run_g2() -> dict[str, Any]:
    kasner_out = {}
    tidal_out = {}
    for cname, prop in (("proper", True), ("frozen", False)):
        kres = solve_kasner_vacuum(eta=0.02, N_int=4, proper=prop)
        kasner_out[cname] = {k: v for k, v in kres.items() if k not in ("m", "ss")}
        tidal_out[cname] = {
            "q_pi": analyze_kasner_tidal_s3(kres["m"], kres["ss"], prop, Nx=2, q_phase=math.pi, mp_check=True),
            "q_pi_over_2": analyze_kasner_tidal_s3(kres["m"], kres["ss"], prop, Nx=4, q_phase=0.5 * math.pi, mp_check=False),
        }

    p_qpi = tidal_out["proper"]["q_pi"]
    p_qpi2 = tidal_out["proper"]["q_pi_over_2"]
    f_qpi = tidal_out["frozen"]["q_pi"]
    f_qpi2 = tidal_out["frozen"]["q_pi_over_2"]
    mp_prop = p_qpi["sectors"]["full_46"]["worst_vector_mp50_trace"]
    mp_froz = f_qpi["sectors"]["full_46"]["worst_vector_mp50_trace"]

    checks = {
        "kasner_vacuum_stationary": all(
            kasner_out[c]["interior_residual"] < 1e-12
            and max(kasner_out[c]["signature_changes"].values()) == 0
            and kasner_out[c]["max_D_cross"] > 1e-5
            for c in ("proper", "frozen")
        ),
        "flat_affine_control_rank26": (
            p_qpi["flat_affine_next_ranks"] == [26, 26, 26, 26]
            and f_qpi["flat_affine_next_ranks"] == [26, 26, 26, 26]
        ),
        "s3_exact_commutation": (
            p_qpi["s3_commutation_err"] < 1e-12
            and p_qpi2["s3_commutation_err"] < 1e-12
            and f_qpi["s3_commutation_err"] < 1e-12
        ),
        "mp50_exact_worst_vector_matched": (
            abs(mp_prop[0]["edge_norm"] - 1.0) < 1e-12
            and abs(mp_prop[-1]["Dcross_norm"] - p_qpi["sectors"]["full_46"]["Dcross_norms"][-1]) < 1e-2
            and max(r["mp_vs_f64_Dcross_rel"] for r in mp_prop) < 5e-6
            and abs(mp_froz[0]["edge_norm"] - 1.0) < 1e-12
            and abs(mp_froz[-1]["Dcross_norm"] - f_qpi["sectors"]["full_46"]["Dcross_norms"][-1]) < 1.0
            and max(r["mp_vs_f64_Dcross_rel"] for r in mp_froz) < 5e-5
        ),
        "singlet_carries_Dcross_blowup": (
            p_qpi["sectors"]["S3_singlet"]["Dcross_norms"][-1] > 1000.0
            and abs(p_qpi["sectors"]["S3_singlet"]["Dcross_norms"][-1] - p_qpi["sectors"]["full_46"]["Dcross_norms"][-1]) < 1.0
            and f_qpi["sectors"]["S3_singlet"]["Dcross_norms"][-1] > 7000.0
        ),
        "odd_doublet_shear_bounded_across_all_5_slices": (
            max(p_qpi["sectors"]["S3_doublet_odd"]["frac_length_shear_5slices"]) < 1.1
            and abs(
                p_qpi["sectors"]["S3_doublet_odd"]["frac_length_shear_5slices"][-1]
                - p_qpi["sectors"]["full_46"]["frac_length_shear_5slices"][-1]
            )
            < 1e-6
            and max(p_qpi["sectors"]["S3_doublet_odd"]["transverse_norms_5slices"]) < 2.0
            and max(p_qpi["sectors"]["S3_doublet_odd"]["Dcross_norms"]) < 20.0
            and max(p_qpi2["sectors"]["S3_doublet_odd"]["frac_length_shear_5slices"]) < 1.4
            and max(f_qpi["sectors"]["S3_doublet_odd"]["frac_length_shear_5slices"]) < 1.1
        ),
        "odd_doublet_raw_edges_still_amplify_severely": (
            p_qpi["sectors"]["S3_doublet_odd"]["edge_norms"][-1] > 1e5
            and min(p_qpi["sectors"]["S3_doublet_odd"]["step_min_svs"]) < 1e-9
        ),
        "singlet_blowup_drops_from_qpi_to_qpi2": (
            p_qpi2["sectors"]["S3_singlet"]["Dcross_norms"][-1] < 0.15 * p_qpi["sectors"]["S3_singlet"]["Dcross_norms"][-1]
            and f_qpi2["sectors"]["S3_singlet"]["Dcross_norms"][-1] < 0.45 * f_qpi["sectors"]["S3_singlet"]["Dcross_norms"][-1]
        ),
        "kasner_XY_cancellation_confirmed": (
            abs(mp_prop[-1]["delta_X"]) > 1000.0
            and abs(mp_prop[-1]["delta_Y"]) > 1000.0
            and abs(mp_prop[-1]["delta_XY"]) < 0.05 * abs(mp_prop[-1]["delta_X"])
        ),
    }

    return {
        "kasner_vacua": kasner_out,
        "tidal_s3_decomposition": tidal_out,
        "checks": checks,
        "PASS": all(checks.values()),
        "physics_scope_note": (
            "Exact S3 symmetry cleanly separates the 4-interval Kasner vacuum perturbation into "
            "the S3-singlet block (which contains clock/lapse/scalar perturbations AND the 1D "
            "S3-singlet TT polarization from Sym^2_0(V_perp) = 1 (+) 2 (+) 2) and the (2 <-> 3)-odd "
            "S3-doublet block aligned with the shear observable ds2 - ds3. The singlet carries 100% "
            "of the 1252.92 (proper) / 7838.93 (frozen) crossing-deficit blowup (falling 8.9x proper "
            "/ 2.58x frozen at q = pi/2) and for proper clock exhibits ~130x cancellation in "
            "delta(XY) yet leaves a ~35x residual (-0.76 -> -28.2; frozen 0.74 -> 66.8). In the "
            "aligned (2 <-> 3)-odd doublet block, the continuum-5-diffeo-invariant shear |ds2 - ds3| "
            "(matching full_46 shear identically; fractional |dL2 - dL3|/L_bar < 1.0 at q = pi "
            "across all 5 slices) and odd-doublet crossing deficits stay O(1) across the 4-slab "
            "segment, while raw edges still amplify 1.53e5x..2.26e5x (99.999% aligned with flat-"
            "reference shifts; full edges reach 4.86e6x proper / 1.67e8x frozen) due to min_sv ~ 1e-10 "
            "conditioning. Bounded 4-slab norms do not prove positive kinetic energy or exclude a "
            "physical ghost, and whether the singlet blowup contains physical singlet TT shear "
            "remains open without a curved relational invariant."
        ),
    }


# =============================================================================
# Part 3 (G3): 2-Slab Stationary Blocking Structural & Nonlinear Compatibility
# =============================================================================

def run_g3() -> dict[str, Any]:
    """Audit exact halo 2-slab stationary elimination H_int, 7D interior nullspace,
    7D nonlinear interior stationarity compatibility V_int_7(2q)^H C_int(Lv, Lv),
    genuine 3-leg harmonic extension on spatial boundary translations, and fine-gauge
    third-leg comparison."""
    o = s21n.PeriodicA5ToroidalSlab(5)
    m1 = s21n.PeriodicA5ToroidalSlab(1)
    pts = np.array(o.E_ord)
    cell_x = (pts[:, 0, 1] + 5 // 2) % 5 - 5 // 2
    lift = np.array([m1.ie[m1.canon_pts(e)] for e in o.E_ord])
    d_46 = np.zeros((46, 5), dtype=int)
    for e in o.E_ord:
        d_46[m1.ie[m1.canon_pts(e)]] = np.array(e[1]) - np.array(e[0])
    H_full, _ = o.hess_grav(o.s0)
    vac = VacuumHaloNoether(N=5, build_hessian=True)

    d31_map = {tuple(row.tolist()): idx for idx, row in enumerate(vac.a)}
    slab_to_31 = [d31_map[tuple(d_46[k].tolist())] for k in range(46)]

    def build_2slab_operators(q_val: float):
        F_col = np.eye(46, dtype=complex)[lift] * np.exp(1j * q_val * cell_x)[:, None]
        F_row = adj((cell_x == 0)[:, None] * np.eye(46, dtype=complex)[lift])
        H1_halo = F_row @ H_full @ F_col

        idx0 = list(range(0, 15)) + list(range(46, 61)) + list(range(30, 46))
        idx1 = list(range(46, 61)) + list(range(15, 30)) + list(range(61, 77))
        H2 = np.zeros((77, 77), dtype=complex)
        for a_i, A_i in enumerate(idx0):
            for b_i, B_i in enumerate(idx0):
                H2[A_i, B_i] += H1_halo[a_i, b_i]
        for a_i, A_i in enumerate(idx1):
            for b_i, B_i in enumerate(idx1):
                H2[A_i, B_i] += H1_halo[a_i, b_i]

        H_int = H2[30:, 30:]
        V_int_7 = np.zeros((47, 7), dtype=complex)
        for k in range(46):
            dx = d_46[k] @ o.B
            gvec = 2.0 * dx * o.eta
            if k >= 30:
                V_int_7[k - 30, 0:5] = np.exp(1j * q_val * d_46[k, 1]) * gvec
                V_int_7[31 + (k - 30), 0:5] = -1.0 * gvec
                V_int_7[k - 30, 5] = -1.0 * gvec[0]
                V_int_7[31 + (k - 30), 6] = np.exp(1j * q_val * d_46[k, 1]) * gvec[0]
            elif k < 15:
                V_int_7[16 + k, 0:5] = np.expm1(1j * q_val * d_46[k, 1]) * gvec

        Q_40 = la.null_space(adj(V_int_7))
        H_int_40 = adj(Q_40) @ H_int @ Q_40
        L_40 = -Q_40 @ la.solve(H_int_40, adj(Q_40) @ H2[30:, :30])
        return F_col, F_row, H2, H_int, V_int_7, Q_40, H_int_40, L_40

    rows = []
    for N_per in (16, 32):
        q = 2.0 * math.pi / N_per
        F_col, F_row, H2, H_int, V_int_7, Q_40, H_int_40, L_40 = build_2slab_operators(q)
        sv_int = la.svdvals(H_int)
        nullity_int = int(np.sum(sv_int < 1e-10))
        ward_7 = float(la.norm(H_int @ V_int_7))
        min_sv_40 = float(la.svdvals(H_int_40)[-1])

        w_td, v_td, _ = vac.mode(q, "TD", branch=4, template="singlet_trace")
        v_x0 = np.array([v_td[slab_to_31[k]] for k in range(15)], dtype=complex)
        v_c0 = np.array([v_td[slab_to_31[30 + k]] for k in range(16)], dtype=complex)
        v_out = np.r_[v_x0, np.exp(2j * w_td) * v_x0]
        v_int_true = np.r_[v_c0, np.exp(1j * w_td) * v_x0, np.exp(1j * w_td) * v_c0]
        v_int_rec = L_40 @ v_out
        diff_int = v_int_rec - v_int_true
        phys_rec_err = float(la.norm(adj(Q_40) @ diff_int) / la.norm(adj(Q_40) @ v_int_true))
        bdy_ham_res = float(la.norm(adj(V_int_7[:, 5:]) @ (H2[30:, :30] @ v_out)))

        V2_td = la.orth(vac.gauge(2.0 * q, 2.0 * w_td))
        S_fine, _ = vac.bilinear_source(q, w_td, v_td, q, w_td, v_td, "TD")
        B_fine = float(la.norm(adj(V2_td) @ S_fine))

        # Direct 2-slab cubic audit at BOTH N = 16 and N = 32!
        _, _, _, _, V_int_7_2q, _, _, L_40_2q = build_2slab_operators(2.0 * q)

        def eval_2slab_cubic_77(v_out_vec: np.ndarray, v_int_vec: np.ndarray) -> np.ndarray:
            """Return assembled 77-component 2-slab cubic source [x0, x2, c0, x1, c1] at 2q."""
            s0_46 = np.r_[v_out_vec[:15], v_int_vec[16:31], v_int_vec[:16]]
            s1_46 = np.r_[v_int_vec[16:31], v_out_vec[15:30], v_int_vec[31:47]]

            def slab_cubic_grad(v46: np.ndarray, hh: float = 5e-4) -> np.ndarray:
                u = F_col @ v46

                def d_r(a_v: np.ndarray, b_v: np.ndarray, h_step: float) -> np.ndarray:
                    def J(tv: float) -> np.ndarray:
                        return o.eval_grav(o.s0 + tv * a_v + 1e-18j * b_v, True)[0].imag * 1e18

                    return (J(h_step) - J(-h_step)) / (2.0 * h_step)

                def d_rich(a_v: np.ndarray, b_v: np.ndarray) -> np.ndarray:
                    return (4.0 * d_r(a_v, b_v, hh) - d_r(a_v, b_v, 2.0 * hh)) / 3.0

                r, im = u.real, u.imag
                g_full = (d_rich(r, r) - d_rich(im, im)) + 1j * (d_rich(r, im) + d_rich(im, r))
                return F_row @ g_full

            g0 = slab_cubic_grad(s0_46)
            g1 = slab_cubic_grad(s1_46)
            g77 = np.zeros(77, dtype=complex)
            g77[0:15] = g0[0:15]
            g77[15:30] = g1[15:30]
            g77[30:46] = g0[30:46]
            g77[46:61] = g0[15:30] + g1[0:15]
            g77[61:77] = g1[30:46]
            return g77

        g77_true = eval_2slab_cubic_77(v_out, v_int_true)
        g77_rec = eval_2slab_cubic_77(v_out, v_int_rec)

        # 1. Unified 7D orthonormalized nonlinear interior compatibility projection plus
        #    separate orthonormalized 5-vertex and 2-boundary-time subspace projections
        U_int7_2q = la.orth(V_int_7_2q)
        U_int5_2q = la.orth(V_int_7_2q[:, :5])
        U_bdy2_2q = la.orth(V_int_7_2q[:, 5:])
        int7_obstr = float(la.norm(adj(U_int7_2q) @ g77_rec[30:]))
        int5_obstr = float(la.norm(adj(U_int5_2q) @ g77_rec[30:]))
        bdy2_obstr = float(la.norm(adj(U_bdy2_2q) @ g77_rec[30:]))

        # Test representative sensitivity under u_int = Lv + V_int_7 @ a (separately for interior-5
        # vertex shifts and boundary-2 time shifts at N = 16)
        rep_sensitivity = None
        if N_per == 16:
            rng_rep = np.random.default_rng(911)
            a5 = rng_rep.normal(size=5) + 1j * rng_rep.normal(size=5)
            shift5 = V_int_7[:, :5] @ a5
            shift5 *= 0.25 / la.norm(shift5)
            g77_s5 = eval_2slab_cubic_77(v_out, v_int_rec + shift5)
            a2 = rng_rep.normal(size=2) + 1j * rng_rep.normal(size=2)
            shift2 = V_int_7[:, 5:] @ a2
            shift2 *= 0.25 / la.norm(shift2)
            g77_s2 = eval_2slab_cubic_77(v_out, v_int_rec + shift2)
            rep_sensitivity = {
                "shift_norm": 0.25,
                "int5_shift_delta_U5_proj": float(la.norm(adj(U_int5_2q) @ (g77_s5[30:] - g77_rec[30:]))),
                "int5_shift_delta_U7_proj": float(la.norm(adj(U_int7_2q) @ (g77_s5[30:] - g77_rec[30:]))),
                "bdy2_shift_delta_U5_proj": float(la.norm(adj(U_int5_2q) @ (g77_s2[30:] - g77_rec[30:]))),
                "bdy2_shift_delta_U7_proj": float(la.norm(adj(U_int7_2q) @ (g77_s2[30:] - g77_rec[30:]))),
            }

        # 2. Fine-gauge third-leg comparison: S'''_fine[Lv, Lv, V_2p^fine] vs S'''_fine[v, v, V_2p^fine]
        V2_x0 = np.array([V2_td[slab_to_31[k]] for k in range(15)], dtype=complex)
        V2_c0 = np.array([V2_td[slab_to_31[30 + k]] for k in range(16)], dtype=complex)
        V2_77_fine = np.vstack(
            [
                V2_x0,
                np.exp(4j * w_td) * V2_x0,
                V2_c0,
                np.exp(2j * w_td) * V2_x0,
                np.exp(2j * w_td) * V2_c0,
            ]
        )
        B_2slab_true = 0.5 * (adj(V2_77_fine) @ g77_true)
        B_2slab_rec = 0.5 * (adj(V2_77_fine) @ g77_rec)

        # 3. Genuine 3-leg harmonic extension vs matched fine spatial-4 contraction in the EXACT
        #    SAME QR orthonormal boundary basis Q_sp (zero basis mismatch!)
        V2_sp_fine = vac.gauge(2.0 * q, 2.0 * w_td)[:, 1:]
        V2_sp_x0 = np.array([V2_sp_fine[slab_to_31[k]] for k in range(15)], dtype=complex)
        V2_sp_c0 = np.array([V2_sp_fine[slab_to_31[30 + k]] for k in range(16)], dtype=complex)
        Q_sp, R_sp = la.qr(np.vstack([V2_sp_x0, np.exp(4j * w_td) * V2_sp_x0]), mode="economic")
        V_77_3leg = np.vstack([Q_sp, L_40_2q @ Q_sp])
        V_77_sp_fine = (
            np.vstack(
                [
                    V2_sp_x0,
                    np.exp(4j * w_td) * V2_sp_x0,
                    V2_sp_c0,
                    np.exp(2j * w_td) * V2_sp_x0,
                    np.exp(2j * w_td) * V2_sp_c0,
                ]
            )
            @ la.inv(R_sp)
        )
        B_3leg_sp = 0.5 * (adj(V_77_3leg) @ g77_rec)
        B_sp_fine_matched = 0.5 * (adj(V_77_sp_fine) @ g77_rec)

        direct_2slab_detail = {
            "unified_7D_nonlinear_compat_norm": int7_obstr,
            "subspace_5_vertex_nonlinear_compat_norm": int5_obstr,
            "subspace_2_bdy_time_nonlinear_compat_norm": bdy2_obstr,
            "representative_sensitivity_N16": rep_sensitivity,
            "fine_3rd_leg_rec_vs_true_rel_diff": float(la.norm(B_2slab_rec - B_2slab_true) / la.norm(B_2slab_true)),
            "fine_3rd_leg_rec_vs_fine_B_rel_diff": float(abs(la.norm(B_2slab_rec) - B_fine) / B_fine),
            "genuine_3leg_L_spatial4_norm": float(la.norm(B_3leg_sp)),
            "matched_fine_spatial4_norm": float(la.norm(B_sp_fine_matched)),
            "basis_matched_3leg_vs_fine_spatial4_diff": float(la.norm(B_3leg_sp - B_sp_fine_matched)),
        }

        rows.append(
            {
                "fine_period": N_per,
                "q": q,
                "H_int_dim": 47,
                "H_int_nullity": nullity_int,
                "V_int_7_ward_norm": ward_7,
                "H_int_40_min_sv": min_sv_40,
                "H_int_40_min_sv_over_q2": float(min_sv_40 / (q * q)),
                "on_shell_bdy_hamiltonian_constraint_res": bdy_ham_res,
                "harmonic_ext_phys_err": phys_rec_err,
                "fine_B_proper": B_fine,
                "direct_2slab_cubic_audit": direct_2slab_detail,
            }
        )

    ratio_fine_B = rows[0]["fine_B_proper"] / rows[1]["fine_B_proper"]
    d16 = rows[0]["direct_2slab_cubic_audit"]
    d32 = rows[1]["direct_2slab_cubic_audit"]
    ratio_int5 = d16["subspace_5_vertex_nonlinear_compat_norm"] / d32["subspace_5_vertex_nonlinear_compat_norm"]
    ratio_3leg = d16["genuine_3leg_L_spatial4_norm"] / d32["genuine_3leg_L_spatial4_norm"]
    checks = {
        "interior_nullity_is_exact_7": all(r["H_int_nullity"] == 7 and r["V_int_7_ward_norm"] < 1e-12 for r in rows),
        "gauge_fixed_40x40_invertible_both_periods": all(r["H_int_40_min_sv_over_q2"] > 0.015 for r in rows),
        "on_shell_bdy_constraints_satisfied": all(r["on_shell_bdy_hamiltonian_constraint_res"] < 1e-12 for r in rows),
        "harmonic_ext_reproduces_fine_wave_mod_gauge": all(r["harmonic_ext_phys_err"] < 2e-12 for r in rows),
        "interior_nonlinear_stationarity_obstructed_both_periods": (
            d16["subspace_5_vertex_nonlinear_compat_norm"] > 1e-4
            and d32["subspace_5_vertex_nonlinear_compat_norm"] > 1e-5
            and d16["unified_7D_nonlinear_compat_norm"] > 1e-3
        ),
        "fine_3rd_leg_contraction_preserved_mod_gauge": all(
            r["direct_2slab_cubic_audit"]["fine_3rd_leg_rec_vs_true_rel_diff"] < 1e-7
            and r["direct_2slab_cubic_audit"]["fine_3rd_leg_rec_vs_fine_B_rel_diff"] < 1e-7
            for r in rows
        ),
        "genuine_3leg_spatial4_nonvanishing_both_periods": (
            d16["genuine_3leg_L_spatial4_norm"] > 1e-4 and d32["genuine_3leg_L_spatial4_norm"] > 1e-5
        ),
        "fine_refinement_ratio_matches_q4": 12.0 < ratio_fine_B < 16.5,
    }
    return {
        "two_slab_blocking_table": rows,
        "fine_pitch_halving_B_reduction_factor": float(ratio_fine_B),
        "two_slab_int5_compat_reduction_factor": float(ratio_int5),
        "two_slab_genuine_3leg_spatial4_reduction_factor": float(ratio_3leg),
        "checks": checks,
        "PASS": all(checks.values()),
        "physics_scope_note": (
            "Stationary 2-slab elimination on PeriodicA5ToroidalSlab has an exact 7D singular "
            "interior (5 interior vertex translations + 2 boundary time-shift constraints t0, t2) "
            "and an invertible 40x40 complementary block (min_sv = 2.94e-3 at N = 16, 7.37e-4 at "
            "N = 32; ratio consistent with q^2 across these two sampled periods). For the tested "
            "complementary harmonic representative Lv with fixed linear boundary data, the unified "
            "orthonormalized 7D nonlinear interior compatibility norm ||U_int7(2q)^H C_int(Lv, Lv)|| "
            "and its separately orthonormalized 5-vertex and 2-boundary-time subspace norms are "
            "strictly nonzero at BOTH N = 16 and N = 32 (with recorded representative sensitivity "
            "under interior kernel shifts Lv + V_int_7 a). In the shared QR spatial boundary basis "
            "Q_sp, both the genuine 3-leg harmonic extension S'''_fine[L_q v, L_q v, L_2q Q_sp] and "
            "the fine spatial-4 contraction remain nonzero at both periods."
        ),
    }


# =============================================================================
# Part 4 (G4): Constraint-Reduced 5D Canonical Einstein-Hilbert Positive Control
# =============================================================================

def run_g4() -> dict[str, Any]:
    """5D constraint-reduced canonical ADM evolution, full conserved-source static
    exchange (clock 2/3, gamma_5 = 1/2), and mixed-wave cubic Einstein vertex control."""
    k_vec = np.array([1.3, -0.7, 0.5, 0.9])
    k2 = float(k_vec @ k_vec)
    k_norm = math.sqrt(k2)
    pairs = [(i, j) for i in range(4) for j in range(i, 4)]
    basis = []
    for i, j in pairs:
        E = np.zeros((4, 4))
        if i == j:
            E[i, i] = 1.0
        else:
            E[i, j] = E[j, i] = 1.0 / math.sqrt(2.0)
        basis.append(E)

    K_mat = np.zeros((10, 10))
    V_mat = np.zeros((10, 10))
    for a_i, Ea in enumerate(basis):
        tr_a = float(np.trace(Ea))
        ka = Ea @ k_vec
        for b_i, Eb in enumerate(basis):
            tr_b = float(np.trace(Eb))
            kb = Eb @ k_vec
            K_mat[a_i, b_i] = float(np.sum(Ea * Eb)) - (1.0 / 3.0) * tr_a * tr_b
            V_mat[a_i, b_i] = (
                0.25 * k2 * float(np.sum(Ea * Eb))
                - 0.5 * float(ka @ kb)
                + 0.25 * (float(k_vec @ Ea @ k_vec) * tr_b + float(k_vec @ Eb @ k_vec) * tr_a)
                - 0.25 * k2 * tr_a * tr_b
            )

    D_sp = np.zeros((10, 4))
    for mu in range(4):
        xi = np.zeros(4)
        xi[mu] = 1.0
        H_xi = np.outer(k_vec, xi) + np.outer(xi, k_vec)
        D_sp[:, mu] = [float(np.sum(E * H_xi)) for E in basis]
    diffeo_err = float(la.norm(V_mat @ D_sp))

    c_H = np.array([float(k_vec @ E @ k_vec) - k2 * float(np.trace(E)) for E in basis])
    C_M = np.array([[2.0 * float((E @ k_vec)[i]) for E in basis] for i in range(4)])
    fc_err = float(la.norm(c_H @ C_M.T))
    coef_Hdot = la.lstsq(C_M.T, 2.0 * K_mat @ c_H)[0]
    pres_H_err = float(la.norm(2.0 * K_mat @ c_H - C_M.T @ coef_Hdot))
    pres_M_err = float(la.norm(C_M @ V_mat))

    G_L = 0.5 * C_M
    g_T = np.array([float(np.trace(E)) for E in basis])
    A_pb = np.zeros((10, 10))
    B_pb = np.zeros((10, 10))
    A_pb[0, :] = c_H
    B_pb[1:5, :] = C_M
    A_pb[5:9, :] = G_L
    B_pb[9, :] = g_T
    PB = A_pb @ B_pb.T - B_pb @ A_pb.T
    pb_rank = int(np.linalg.matrix_rank(PB, tol=1e-10))
    pb_min_sv = float(la.svdvals(PB)[-1])

    Q_phys = la.null_space(np.vstack([c_H[None, :], G_L]))
    P_phys = la.null_space(np.vstack([C_M, g_T[None, :]]))
    subspace_overlap_err = float(np.max(np.abs(la.svdvals(Q_phys.T @ P_phys) - 1.0)))
    K_TT_eigs = [float(v) for v in la.eigvalsh(Q_phys.T @ K_mat @ Q_phys)]
    V_TT_over_k2_eigs = [float(v) for v in la.eigvalsh(Q_phys.T @ V_mat @ Q_phys) / k2]

    h_dt = 0.3
    M_step = np.array(
        [
            [math.cos(k_norm * h_dt), math.sin(k_norm * h_dt) / k_norm],
            [-k_norm * math.sin(k_norm * h_dt), math.cos(k_norm * h_dt)],
        ]
    )
    step_eig_mags = [float(abs(v)) for v in la.eigvals(M_step)]

    M_KKT = np.zeros((30, 30))
    M_KKT[0:10, 0:10] = -2.0 * V_mat
    M_KKT[10:20, 10:20] = -2.0 * K_mat
    M_KKT[0:10, 20] = -c_H
    M_KKT[20, 0:10] = -c_H
    M_KKT[10:20, 21:25] = C_M.T
    M_KKT[21:25, 10:20] = C_M
    M_KKT[0:10, 25:29] = G_L.T
    M_KKT[25:29, 0:10] = G_L
    M_KKT[10:20, 29] = g_T
    M_KKT[29, 10:20] = g_T
    kkt_rank = int(np.linalg.matrix_rank(M_KKT, tol=1e-10))
    kkt_min_sv = float(la.svdvals(M_KKT)[-1])

    eta5 = np.diag([-1.0, 1.0, 1.0, 1.0, 1.0])

    def eval_exchange(T1: np.ndarray, T2: np.ndarray) -> dict[str, float]:
        def rhs(T: np.ndarray) -> np.ndarray:
            t_vec = np.array([float(np.sum(E * T[1:, 1:])) for E in basis])
            r = np.zeros(30)
            r[0:10] = 0.5 * t_vec
            r[20] = -T[0, 0]
            r[21:25] = -T[0, 1:]
            return r

        r1, r2 = rhs(T1), rhs(T2)
        sol2 = la.solve(M_KKT, -r2)
        amp = float(r1 @ sol2)
        T2_up = eta5 @ T2 @ eta5
        tr1 = float(np.trace(eta5 @ T1))
        tr2 = float(np.trace(eta5 @ T2))
        target = (float(np.sum(T1 * T2_up)) - (1.0 / 3.0) * tr1 * tr2) / (2.0 * k2)
        return {"amp": amp, "target": target, "abs_err": float(abs(amp - target))}

    U_perp = la.null_space(k_vec[None, :])
    e1, e2 = U_perp[:, 0], U_perp[:, 1]
    T_mass = np.zeros((5, 5))
    T_mass[0, 0] = 1.0
    T_null = np.zeros((5, 5))
    T_null[0, 0] = 1.0
    T_null[1:, 1:] = np.outer(e1, e1)
    T_vec = np.zeros((5, 5))
    T_vec[0, 1:] = e1
    T_vec[1:, 0] = e1
    T_tt = np.zeros((5, 5))
    T_tt[1:, 1:] = np.outer(e1, e1) - np.outer(e2, e2)
    T_mix = 1.7 * T_mass - 0.8 * T_null + 1.2 * T_vec + 0.5 * T_tt

    exchange_channels = {
        "mass_mass": eval_exchange(T_mass, T_mass),
        "mass_null": eval_exchange(T_mass, T_null),
        "vec_vec_gravitomagnetic": eval_exchange(T_vec, T_vec),
        "TT_TT": eval_exchange(T_tt, T_tt),
        "mixed_mixed": eval_exchange(T_mix, T_mix),
    }
    clock_5d = float(2.0 * k2 * exchange_channels["mass_mass"]["amp"])
    gamma_5d = float(exchange_channels["mass_null"]["amp"] / exchange_channels["mass_mass"]["amp"] - 1.0)

    I5 = np.eye(5)

    def connection(p: np.ndarray, h: np.ndarray) -> np.ndarray:
        x = 0.5 * (np.einsum("b,ac->abc", p, h) + np.einsum("c,ab->abc", p, h) - np.einsum("a,bc->abc", p, h))
        return np.einsum("ab,bij->aij", eta5, x)

    def match_gg(m_mat: np.ndarray, g1: np.ndarray, g2: np.ndarray) -> float:
        return float(np.einsum("mn,rms,snr", m_mat, g1, g2) - np.einsum("mn,rmn,srs", m_mat, g1, g2))

    def cubic_contract(p_list: list[np.ndarray], h_list: list[np.ndarray]) -> float:
        cs = [connection(x, y) for x, y in zip(p_list, h_list)]
        total = 0.0
        for i, j, k_i in itertools.permutations(range(3)):
            A = eta5 @ h_list[i]
            gi = np.einsum("ab,bij->aij", -A, cs[j])
            total += (
                match_gg((0.5 * np.trace(A) * I5 - A) @ eta5, cs[j], cs[k_i])
                + match_gg(eta5, gi, cs[k_i])
                + match_gg(eta5, cs[k_i], gi)
            )
        return total

    h_plus = (np.outer(I5[3], I5[3]) - np.outer(I5[4], I5[4])) / math.sqrt(2.0)
    u2_vec = np.array([0.0, -0.8, 0.6, 0.0, 0.0])
    h1_3d = (np.outer(I5[2], I5[2]) - np.outer(I5[3], I5[3])) / math.sqrt(2.0)
    h2_3d = (np.outer(u2_vec, I5[3]) + np.outer(I5[3], u2_vec)) / math.sqrt(2.0)

    triad_specs = [
        ("pivot_noncollinear_pp", np.array([[1.0, 1.0, 0.0, 0.0, 0.0], [1.0, 0.6, 0.8, 0.0, 0.0]]), h_plus, h_plus),
        ("mixed_pol_3d_px", np.array([[1.0, 1.0, 0.0, 0.0, 0.0], [1.0, 0.6, 0.8, 0.0, 0.0]]), h1_3d, h2_3d),
        ("oblique_2d_pp", np.array([[1.0, 0.8, -0.6, 0.0, 0.0], [1.0, -0.28, 0.96, 0.0, 0.0]]), h_plus, h_plus),
    ]
    vertex_rows = []
    for tname, dirs, h1, h2 in triad_specs:
        for a_pitch in (0.4, 0.2, 0.1, 0.05, 0.025):
            if tname != "pivot_noncollinear_pp" and a_pitch not in (0.4, 0.1):
                continue
            for method in ("spectral", "central"):
                ks = np.arcsin(a_pitch * dirs) / a_pitch if method == "central" else dirs
                k_all = np.vstack([ks, -ks.sum(axis=0)])
                p_all = np.sin(k_all * a_pitch) / a_pitch if method == "central" else k_all
                p_list = [p_all[0], p_all[1], p_all[2]]
                h_pair = [h1, h2]
                shell_err = float(
                    max(
                        max(abs(x @ eta5 @ x), la.norm(x @ eta5 @ H), abs(np.trace(eta5 @ H)))
                        for x, H in zip(p_list[:2], h_pair)
                    )
                )
                B_vec = [cubic_contract(p_list, h_pair + [np.outer(p_list[2], v) + np.outer(v, p_list[2])]) for v in I5]
                v00 = cubic_contract(p_list, h_pair + [np.outer(I5[0], I5[0])])
                v_probe = cubic_contract(p_list, h_pair + [np.outer(I5[1], I5[3]) + np.outer(I5[3], I5[1])])
                vertex_rows.append(
                    {
                        "triad": tname,
                        "a": a_pitch,
                        "method": method,
                        "shell_err": shell_err,
                        "gauge_vertex_norm": float(la.norm(B_vec)),
                        "derivative_sum_norm": float(la.norm(p_all.sum(axis=0))),
                        "vertex_00": float(v00),
                        "vertex_13": float(v_probe),
                    }
                )

    spec_rows = [r for r in vertex_rows if r["method"] == "spectral"]
    cent_pp_04 = [r for r in vertex_rows if r["triad"] == "pivot_noncollinear_pp" and r["method"] == "central" and r["a"] == 0.4][0]
    cent_pp_0025 = [r for r in vertex_rows if r["triad"] == "pivot_noncollinear_pp" and r["method"] == "central" and r["a"] == 0.025][0]
    cent_px_04 = [r for r in vertex_rows if r["triad"] == "mixed_pol_3d_px" and r["method"] == "central" and r["a"] == 0.4][0]

    checks = {
        "adm_diffeo_and_first_class_exact": (
            diffeo_err < 1e-14 and fc_err < 1e-14 and pres_H_err < 1e-14 and pres_M_err < 1e-14
        ),
        "dirac_10x10_bracket_nonsingular": pb_rank == 10 and pb_min_sv > 1.0,
        "physical_5_TT_modes_exact": (
            subspace_overlap_err < 1e-14
            and max(abs(v - 1.0) for v in K_TT_eigs) < 1e-14
            and max(abs(v - 0.25) for v in V_TT_over_k2_eigs) < 1e-14
            and max(abs(v - 1.0) for v in step_eig_mags) < 1e-14
        ),
        "static_5d_exchange_exact": (
            kkt_rank == 30
            and max(ch["abs_err"] for ch in exchange_channels.values()) < 1e-14
            and abs(clock_5d - 2.0 / 3.0) < 1e-14
            and abs(gamma_5d - 0.5) < 1e-14
        ),
        "spectral_cubic_vertex_gauge_clean": (
            all(r["gauge_vertex_norm"] < 1e-14 and r["shell_err"] < 1e-13 for r in spec_rows)
            and abs(spec_rows[0]["vertex_00"] + 1.2) < 1e-12
            and abs([r for r in spec_rows if r["triad"] == "mixed_pol_3d_px"][0]["vertex_13"]) > 0.1
        ),
        "central_sine_control_broken_and_O_a2": (
            cent_pp_04["gauge_vertex_norm"] > 0.09
            and cent_pp_0025["gauge_vertex_norm"] < 5e-4
            and cent_px_04["gauge_vertex_norm"] > 0.01
        ),
    }

    return {
        "adm_5d_canonical": {
            "k_vec": k_vec.tolist(),
            "spatial_diffeo_err": diffeo_err,
            "first_class_CH_CM_err": fc_err,
            "preserve_CH_err": pres_H_err,
            "preserve_CM_err": pres_M_err,
            "dirac_10x10_rank": pb_rank,
            "dirac_10x10_min_sv": pb_min_sv,
            "Q_P_subspace_overlap_err": subspace_overlap_err,
            "K_TT_eigs": K_TT_eigs,
            "V_TT_over_k2_eigs": V_TT_over_k2_eigs,
            "symplectic_step_eig_mags": step_eig_mags,
            "static_30x30_kkt_rank": kkt_rank,
            "static_30x30_kkt_min_sv": kkt_min_sv,
            "static_exchange_channels": exchange_channels,
            "clock_5d_coeff": clock_5d,
            "gamma_5d_ppn": gamma_5d,
        },
        "mixed_wave_cubic_vertex_table": vertex_rows,
        "checks": checks,
        "PASS": all(checks.values()),
        "physics_scope_note": (
            "Constraint-reduced 5D canonical Einstein-Hilbert supplies a clean positive control "
            "recovering all 5 unitary TT graviton pairs (H_TT = pi_TT^2 + (k^2/4) h_TT^2, rescaling "
            "to H_2 = (1/2)(P^2 + k^2 Q^2)), exact static scalar/vector/tensor exchange (clock 2/3, "
            "PPN gamma_5 = 1/2, gravitomagnetic frame-dragging), and exact machine-precision mixed-wave "
            "cubic Noether compatibility (vs broken centered-sine derivatives)."
        ),
    }


def main() -> None:
    t0 = time.perf_counter()
    print("[S22N] Running G1: Equal & Mixed-Wave Cubic Noether + Support Audit...", flush=True)
    g1 = run_g1()
    print(f"[S22N] G1 PASS={g1['PASS']} (elapsed {time.perf_counter() - t0:.2f}s)", flush=True)

    print("[S22N] Running G2: 4+1D Kasner Vacuum & Exact S3 Singlet/Doublet Tidal Audit...", flush=True)
    g2 = run_g2()
    print(f"[S22N] G2 PASS={g2['PASS']} (elapsed {time.perf_counter() - t0:.2f}s)", flush=True)

    print("[S22N] Running G3: 2-Slab Stationary Blocking Structural & Nonlinear Compat Audit...", flush=True)
    g3 = run_g3()
    print(f"[S22N] G3 PASS={g3['PASS']} (elapsed {time.perf_counter() - t0:.2f}s)", flush=True)

    print("[S22N] Running G4: Constraint-Reduced 5D Canonical GR Positive Control...", flush=True)
    g4 = run_g4()
    print(f"[S22N] G4 PASS={g4['PASS']} (elapsed {time.perf_counter() - t0:.2f}s)", flush=True)

    all_pass = bool(g1["PASS"] and g2["PASS"] and g3["PASS"] and g4["PASS"])
    out = {
        "sprint": "S22N",
        "elapsed_seconds": float(time.perf_counter() - t0),
        "ALL_PASS": all_pass,
        "S22N_G1": g1,
        "S22N_G2": g2,
        "S22N_G3": g3,
        "S22N_G4": g4,
    }
    res_path = TIER1_DIR / "results" / "s22n_cubic_noether_kasner_tidal_and_constraint_pivot.json"
    res_path.parent.mkdir(parents=True, exist_ok=True)
    res_path.write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")
    print(f"[S22N] DONE ALL_PASS={all_pass} -> {res_path} ({out['elapsed_seconds']:.2f}s)", flush=True)


if __name__ == "__main__":
    main()
