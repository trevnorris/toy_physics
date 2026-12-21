"""
Sprint 9 — Track S9N-edge: Covariantly Edge-Closed Scalar Partner Y^edge for P1
& Polar-Slice Real-Time Square Hamiltonian Kill-Screen (Tier 1, Local Guarded)

Independent first-principles verification and stress-testing of GPT Pro's Sprint 9
neutral-gravity leads (Sections 5, Appendices C & D):

  Gate 1 — Fundamental Validity of Y^edge (Zero Inserted Curvature Parameter):
    1A. Genuine non-Abelian local SO(5) frame gauge covariance on a finite-amplitude
        curved TT+ background (eps = 0.05): verify X_P1 and Y^edge spectra are invariant
        under R(x) = R_12(alpha(x)) @ R_23(beta(x)) where [J_12, J_23] = J_13 != 0
        (checking GL2 n_sub=2 vs n_sub=4), while the broken unclosed scalar Y^unclosed
        fails catastrophically.
    1B. Sampled curved-background Euclidean positivity audit: compute minimum non-zero
        eigenvalue of Y^edge and minimum generalized eigenvalue lambda_min(Y^edge, Y_orig)
        on the (N-1)-dimensional complement of constants across flat, strong TT+
        (eps = 0.05..0.50), strong CONF (eps = 0.05..0.30), and periodic warped 5D
        metrics A(x_0) = A_0 cos(q x_0) (A_0 = 0.10, 0.30, 0.60; variable-sign scalar
        curvature, not constant-negative-curvature AdS_5), checking Cartan torsion-free
        residuals. Establishes sampled Euclidean positivity, not general Lorentzian
        ghost freedom.
    1C. Pure-gauge diffeomorphism cancellation tests:
        (i) 1D DIFF (frozen & comoving, where Omega == 0), AND
        (ii) Genuine 2D curved-connection pure diffeomorphism (y_0 = x_0 + eps sin(q_1 x_1)/q_1,
             y_1 = x_1 - eps sin(q_0 x_0)/q_0) in canonical symmetric coframe gauge
             e_sym = (J^T J)^{1/2} where the Levi-Civita spin connection Omega is O(eps)
             NONZERO (frozen & exact Newton-inverted comoving remap).

  Gate 2 — Full 5D Refinement Ladder, Polarization Universality, Controls, & 5D
           Newtonian (phi, psi) Einstein Gear + Prescribed Incremental Centroid Law:
    2A. Direct finite-amplitude (+/-eps) evaluation of P1_orig vs P1+Y^edge across
        N = 144 (s0, s1) -> 240 (s0, s1) -> 320 (s0) on Ls = [6, 2.8^4]:
        - q1: TT+, TT× (all 5), TT_34 & TT_23 (N=144, 240, 320 s0), frozen/compensated
          CONF, BOTH original and switched transverse twists, each normalized against its
          OWN exact matched finite-torus continuum benchmark (plus common orig_tw ratio);
        - q2: N = 144_s0, 240_s0, 320_s0 on BOTH original and switched twists
          (testing whether the negative switched-twist q2 sign cures under refinement);
        - MUST-FAIL scalar controls on N=144_s0: Y^unclosed and Y^trace_all (full
          spin trace of X including diagonal, testing conformal sign inversion).
    2B. Full 2x2 5D Newtonian (phi, psi) metric Hessian (H_pp, H_ps, H_ss, gamma_5D = -H_ps/H_ss
        vs exact flat-5D Einstein gamma_5D = 1/2 and exact matched finite-torus continuum
        benchmark) for P1_orig and P1+Y^edge under frozen, compensated, and a prescribed
        incremental curved Delaunay-star centroid-response law (not an independently derived
        global energy minimum).

  Gate 3 — Square No-Go Bounds & Polar-Slice Real-Time Temporal-TT Screen (4D+1):
    3A. Independent check of GPT Pro's Normal_Square (simple flat scalar spectrum on
        N=144_s0) and Unique_Path (44,314 noncollinear 2-hop paths on 144-site Voronoi,
        twist-averaged RMS spin-variance lower bound).
    3B. Non-normal square real-time Hamiltonian H = [[0, F^dag], [F, 0]] with
        F = polar(m + G + ell B_s / 2) sqrt(X) on the 4D S7N N=96 mesh:
        - F^dag F = X, real-time unitarity exp(-i t H), static SmoothK0 cancellation;
        - Finite-mesh graph-distance concentration (d = 0..3) across m = 0.2, 0.8, 1.6;
        - Temporal-TT (+ and ×) wave response of (-d_tau^2 + H(tau)^2 - dot{H}(tau))
          normalized against BOTH exact matched finite-torus continuum T_tor(6,8,3,3,3)
          and infinite-volume T_inf (cross-checked against direct 3-harmonic truncation
          diagonalization), comparing P = polar(A) vs frozen-W control vs P = I control,
          alongside a separate Euclidean P1 + Y^edge spatial-TT reference on the same 4D mesh.

Scope boundary: Tier-1 Euclidean & 4D+1 static-slice neutral gravity kill-screen.
Does not claim full continuum 5D Einstein recovery or dynamical two-mouth 0PN free fall.
"""
from __future__ import annotations

import os
for _env in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_env] = "1"

import json
import math
import sys
import time
from collections import deque
from pathlib import Path
from typing import Any, Callable

import numpy as np
import scipy.linalg as la
from scipy.special import kv

ROOT = Path(__file__).resolve().parents[3]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from research.substructure_gates.tier1 import s7n_neutral_first_order_ir_density as s7n
from research.substructure_gates.tier1 import s8n_matched_5d_p1_gravity_screen as s8n
from research.substructure_gates.utils import probe58_optics_engine as eng

GAM5 = s7n.GAM5
RESULT_PATH = ROOT / "research" / "substructure_gates" / "results" / "s9n_edge_closed_p1_and_polar_gravity.json"

_USED_SEEDS: list[int] = []


def _make_rng(seed: int) -> np.random.Generator:
    _USED_SEEDS.append(int(seed))
    return np.random.default_rng(int(seed))


# ==============================================================================
# 1. Geometry Helpers & Live Cartan Torsion Verification
# ==============================================================================

def verify_cartan_torsion_free(
    d: int,
    einv_fn: Callable[[np.ndarray], np.ndarray],
    om_fn: Callable[[np.ndarray], np.ndarray],
    pts_test: np.ndarray,
    h: float = 1e-6,
) -> float:
    """
    Numerically check Cartan's torsion-free first structure equation:
      T^a_{mu nu} = (d_mu e^a_nu - d_nu e^a_mu) + (om_{mu}{}^{ab} e_{b nu} - om_{nu}{}^{ab} e_{b mu}) == 0
    where einv[k, a, mu] = e_a^mu => e_co[k, a, mu] = e^a_mu = (einv^{-T})[k, a, mu].
    """
    K = int(len(pts_test))
    einv0 = einv_fn(pts_test)
    # e_a^mu e^b_mu = delta_a^b => e_co = inv(einv)^T
    eco0 = np.swapaxes(np.linalg.inv(einv0), 1, 2)
    om0 = om_fn(pts_test)  # (K, d, d, d): [k, mu, a, b]
    de = np.zeros((K, d, d, d), dtype=np.float64)  # [k, mu, a, nu] = d_mu e^a_nu
    for mu in range(d):
        xp = pts_test.copy()
        xm = pts_test.copy()
        xp[:, mu] += h
        xm[:, mu] -= h
        ecop = np.swapaxes(np.linalg.inv(einv_fn(xp)), 1, 2)
        ecom = np.swapaxes(np.linalg.inv(einv_fn(xm)), 1, 2)
        de[:, mu, :, :] = (ecop - ecom) / (2.0 * h)
    # om_e[k, mu, a, nu] = sum_b om[k, mu, a, b] * eco[k, b, nu]
    om_e = np.einsum("kmab,kbn->kman", om0, eco0)
    # T[k, a, mu, nu] = (de[k, mu, a, nu] - de[k, nu, a, mu]) + (om_e[k, mu, a, nu] - om_e[k, nu, a, mu])
    tot = de + om_e  # (K, mu, a, nu)
    T = np.transpose(tot, (0, 2, 1, 3)) - np.transpose(tot, (0, 2, 3, 1))
    return float(np.max(np.abs(T)))


def make_tt_general_geometry(
    d: int,
    E_mat: np.ndarray,
    eps: float,
    q_vec: np.ndarray,
) -> tuple[Callable, Callable, Callable, Callable]:
    """Exact TT metric g = exp(eps cos(q.x) E) for any symmetric traceless E with E^3 = E."""
    Id = np.eye(d, dtype=np.float64)
    E = np.asarray(E_mat, dtype=np.float64)
    E2 = E @ E
    q2 = float(np.dot(q_vec, q_vec))
    if float(np.max(np.abs(E2 @ E - E))) > 1e-12 or abs(float(np.trace(E))) > 1e-12:
        raise ValueError("E_mat must satisfy symmetric, traceless, and E^3 = E")
    if float(np.max(np.abs(E @ q_vec))) > 1e-12:
        raise ValueError("E_mat must be transverse to q_vec")

    def einv_fn(X: np.ndarray) -> np.ndarray:
        ph = eps * np.cos(X @ q_vec)
        return (
            Id[None, :, :]
            - np.sinh(0.5 * ph)[:, None, None] * E[None, :, :]
            + (np.cosh(0.5 * ph) - 1.0)[:, None, None] * E2[None, :, :]
        )

    def sqrtg_fn(X: np.ndarray) -> np.ndarray:
        return np.ones(len(X), dtype=np.float64)

    def om_fn(X: np.ndarray) -> np.ndarray:
        u = X @ q_vec
        ph = eps * np.cos(u)
        dph = -eps * np.sin(u)
        Ee = np.cosh(0.5 * ph)[:, None, None] * E[None, :, :] + np.sinh(0.5 * ph)[:, None, None] * E2[None, :, :]
        return -0.5 * dph[:, None, None, None] * (
            q_vec[None, None, :, None] * Ee[:, :, None, :] - q_vec[None, None, None, :] * Ee[:, :, :, None]
        )

    def R_fn(X: np.ndarray) -> np.ndarray:
        return -0.5 * (eps * eps) * q2 * (np.sin(X @ q_vec) ** 2)

    return einv_fn, sqrtg_fn, om_fn, R_fn


def make_diagonal_1d_wave_geometry(
    d: int,
    a_coeffs: np.ndarray,
    q0: float,
) -> tuple[Callable, Callable, Callable, Callable]:
    """
    Exact diagonal metric g_{mu mu}(x_0) = exp(2 * a_coeffs[mu] * cos(q0 * x_0))
    in canonical diagonal coframe e^a_mu = exp(a_a(x_0)) delta^a_mu.
    Covers periodic warped metrics (a=[0, A0, A0, A0, A0]; variable-sign R = -8A'' - 20(A')^2,
    not constant-negative-curvature AdS_5), Newtonian (phi, psi), CONF, and 1D DIFF.
    """
    ac = np.asarray(a_coeffs, dtype=np.float64)
    if ac.shape != (d,):
        raise ValueError("a_coeffs must have length d")

    def einv_fn(X: np.ndarray) -> np.ndarray:
        c = np.cos(q0 * X[:, 0])
        ex = np.exp(-c[:, None] * ac[None, :])
        out = np.zeros((len(X), d, d), dtype=np.float64)
        idx = np.arange(d)
        out[:, idx, idx] = ex
        return out

    def sqrtg_fn(X: np.ndarray) -> np.ndarray:
        return np.exp(float(np.sum(ac)) * np.cos(q0 * X[:, 0]))

    def om_fn(X: np.ndarray) -> np.ndarray:
        u = q0 * X[:, 0]
        c = np.cos(u)
        da = (-q0 * np.sin(u))[:, None] * ac[None, :]
        a_val = c[:, None] * ac[None, :]
        out = np.zeros((len(X), d, d, d), dtype=np.float64)
        for b in range(1, d):
            val = da[:, b] * np.exp(a_val[:, b] - a_val[:, 0])
            out[:, b, b, 0] = val
            out[:, b, 0, b] = -val
        return out

    def R_fn(X: np.ndarray) -> np.ndarray:
        u = q0 * X[:, 0]
        c = np.cos(u)
        s = np.sin(u)
        a0 = c * ac[0]
        da0 = -q0 * s * ac[0]
        da_p = (-q0 * s)[:, None] * ac[None, 1:]
        dda_p = (-q0 * q0 * c)[:, None] * ac[None, 1:]
        s1 = np.sum(da_p, axis=1)
        s2 = np.sum(dda_p, axis=1)
        sq = np.sum(da_p * da_p, axis=1)
        return np.exp(-2.0 * a0) * (-2.0 * s2 + 2.0 * da0 * s1 - sq - s1 * s1)

    return einv_fn, sqrtg_fn, om_fn, R_fn


def wrap_local_so5_frame_rotation(
    einv_fn: Callable,
    sqrtg_fn: Callable,
    om_fn: Callable,
    Ls: np.ndarray,
) -> tuple[Callable, Callable, Callable, Callable, float]:
    """
    Apply a genuinely NON-ABELIAN smooth local SO(5) frame rotation
      R(x) = R_12(alpha(x)) @ R_23(beta(x))
    whose generators satisfy [J_12, J_23] = J_13 != 0:
      e'_a^mu = R_a^b e_b^mu,
      om'_mu = R om_mu R^T - (d_mu R) R^T,
      (d_mu R) R^T = (d_mu R_12) R_12^T + R_12 [(d_mu R_23) R_23^T] R_12^T.
    """
    k0 = 2.0 * math.pi / float(Ls[0])
    k1 = 2.0 * math.pi / float(Ls[1])
    k2 = 2.0 * math.pi / float(Ls[2])
    k3 = 2.0 * math.pi / float(Ls[3])

    def _R_and_dR(X: np.ndarray) -> tuple[np.ndarray, np.ndarray, float]:
        K = int(len(X))
        a = 0.35 * np.sin(k0 * X[:, 0]) + 0.22 * np.cos(k1 * X[:, 1])
        b = 0.28 * np.cos(k2 * X[:, 2]) - 0.19 * np.sin(k3 * X[:, 3])
        da = np.zeros((K, 5), dtype=np.float64)
        db = np.zeros((K, 5), dtype=np.float64)
        da[:, 0] = 0.35 * k0 * np.cos(k0 * X[:, 0])
        da[:, 1] = -0.22 * k1 * np.sin(k1 * X[:, 1])
        db[:, 2] = -0.28 * k2 * np.sin(k2 * X[:, 2])
        db[:, 3] = -0.19 * k3 * np.cos(k3 * X[:, 3])

        ca, sa = np.cos(a), np.sin(a)
        cb, sb = np.cos(b), np.sin(b)
        R12 = np.broadcast_to(np.eye(5, dtype=np.float64), (K, 5, 5)).copy()
        R12[:, 1, 1], R12[:, 1, 2], R12[:, 2, 1], R12[:, 2, 2] = ca, sa, -sa, ca
        R23 = np.broadcast_to(np.eye(5, dtype=np.float64), (K, 5, 5)).copy()
        R23[:, 2, 2], R23[:, 2, 3], R23[:, 3, 2], R23[:, 3, 3] = cb, sb, -sb, cb
        R = np.einsum("kab,kbc->kac", R12, R23)

        # (d_mu R_12) R_12^T = da_mu * J_12; (d_mu R_23) R_23^T = db_mu * J_23
        # Conjugating J_23 by R_12 yields cos(a) J_23 + sin(a) J_13!
        dR_Rt = np.zeros((K, 5, 5, 5), dtype=np.float64)
        for mu in range(5):
            # da_mu J_12
            dR_Rt[:, mu, 1, 2] += da[:, mu]
            dR_Rt[:, mu, 2, 1] -= da[:, mu]
            # R_12 (db_mu J_23) R_12^T: check R12 @ J23 @ R12^T:
            # (R12)_{12} = +sa, (R12)_{22} = ca, (R12)_{33} = 1
            # => (1,3) = +sa * db, (3,1) = -sa * db, (2,3) = +ca * db, (3,2) = -ca * db
            dR_Rt[:, mu, 1, 3] += sa * db[:, mu]
            dR_Rt[:, mu, 3, 1] -= sa * db[:, mu]
            dR_Rt[:, mu, 2, 3] += ca * db[:, mu]
            dR_Rt[:, mu, 3, 2] -= ca * db[:, mu]
        # Verify commutator [R12, R23] != 0 directly
        comm = np.einsum("kab,kbc->kac", R12, R23) - np.einsum("kab,kbc->kac", R23, R12)
        max_comm = float(np.max(np.linalg.norm(comm, axis=(1, 2))))
        return R, dR_Rt, max_comm

    def einv_rot(X: np.ndarray) -> np.ndarray:
        R, _, _ = _R_and_dR(X)
        return np.einsum("kab,kbm->kam", R, einv_fn(X))

    def om_rot(X: np.ndarray) -> np.ndarray:
        R, dR_Rt, _ = _R_and_dR(X)
        om = om_fn(X)
        return np.einsum("kac,kmcd,kbd->kmab", R, om, R) - dR_Rt

    # Sample commutator magnitude on a test point
    _, _, comm_sample = _R_and_dR(np.array([[0.7, 0.5, 0.4, 0.9, 0.2]], dtype=np.float64))
    return einv_rot, sqrtg_fn, om_rot, lambda X: np.zeros(len(X), dtype=np.float64), comm_sample


def make_2d_curved_connection_diff(
    Ls: np.ndarray,
    eps: float,
) -> tuple[Callable, Callable, Callable, Callable, Callable]:
    """
    Genuine 2D pure diffeomorphism of flat 5D Euclidean space:
      y_0(x) = x_0 + (eps / q_1) * sin(q_1 * x_1)
      y_1(x) = x_1 - (eps / q_0) * sin(q_0 * x_0)
      y_{2,3,4} = x_{2,3,4}
    with metric g = J^T J (identically Riemann-flat!) in the CANONICAL SYMMETRIC
    coframe gauge e_sym = (J^T J)^{1/2} = R(x) J.
    Because J has an O(eps) antisymmetric rotation part, R(x) = e_sym J^{-1} in SO(2)
    is spatially varying at O(eps) and the Levi-Civita spin connection
      om_mu = -(d_mu R) R^T
    is GENUINELY NONZERO at O(eps)!
    Also returns exact Newton inverse map x_new = y^{-1}(x_old) for comoving remap.
    """
    q0 = 2.0 * math.pi / float(Ls[0])
    q1 = 2.0 * math.pi / float(Ls[1])

    def _sym_2x2_and_angle(X: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
        u = eps * np.cos(q1 * X[:, 1])  # dy_0 / dx_1
        v = -eps * np.cos(q0 * X[:, 0])  # dy_1 / dx_0
        du_dx1 = -eps * q1 * np.sin(q1 * X[:, 1])
        dv_dx0 = eps * q0 * np.sin(q0 * X[:, 0])
        # J = [[1, u], [v, 1]], det J = 1 - u v > 0 for small eps.
        # Polar decomposition of 2x2 J with det > 0: J = R_J @ S where S = e_sym symmetric pos def!
        # For 2x2 matrix [[a, b], [c, d]] with a=d=1, b=u, c=v:
        #   R_J has angle phi satisfying tan(phi) = (c - b) / (a + d) = (v - u) / 2!
        # Let's check: R_J^T J = [[cos phi, sin phi], [-sin phi, cos phi]] [[1, u], [v, 1]]
        #   off-diag entries: (u cos + sin) and (v cos - sin) => equal iff (u - v) cos = -2 sin => tan(phi) = (v - u)/2!
        # Wait: R_sym = R_J^T so e_sym = R_sym J! Check:
        #   R_sym = [[cos phi, sin phi], [-sin phi, cos phi]] with tan(phi) = (v - u)/2!
        #   Then -(d_mu R_sym) R_sym^T has (0, 1) entry = -(d_mu phi)!
        t = 0.5 * (v - u)
        phi = np.arctan(t)
        dphi_dx0 = (0.5 * dv_dx0) / (1.0 + t * t)
        dphi_dx1 = (-0.5 * du_dx1) / (1.0 + t * t)
        cp, sp = np.cos(phi), np.sin(phi)
        # e_sym = R_sym @ J:
        #   e00 = cp + sp * v
        #   e01 = cp * u + sp
        #   e10 = -sp + cp * v  (equals e01 identically!)
        #   e11 = -sp * u + cp
        e00 = cp + sp * v
        e01 = cp * u + sp
        e11 = cp - sp * u
        det = 1.0 - u * v
        return e00, e01, e11, det, np.stack([dphi_dx0, dphi_dx1], axis=-1)

    def einv_fn(X: np.ndarray) -> np.ndarray:
        e00, e01, e11, det, _ = _sym_2x2_and_angle(X)
        out = np.broadcast_to(np.eye(5, dtype=np.float64), (len(X), 5, 5)).copy()
        inv_d = 1.0 / det
        # Symmetric 2x2 inverse
        out[:, 0, 0] = e11 * inv_d
        out[:, 0, 1] = -e01 * inv_d
        out[:, 1, 0] = -e01 * inv_d
        out[:, 1, 1] = e00 * inv_d
        return out

    def sqrtg_fn(X: np.ndarray) -> np.ndarray:
        _, _, _, det, _ = _sym_2x2_and_angle(X)
        return det

    def om_fn(X: np.ndarray) -> np.ndarray:
        _, _, _, _, dphi = _sym_2x2_and_angle(X)
        out = np.zeros((len(X), 5, 5, 5), dtype=np.float64)
        # R_sym = [[cos phi, sin phi], [-sin phi, cos phi]] => -(d_mu R_sym) R_sym^T has (0,1) = -dphi_mu
        out[:, 0, 0, 1] = -dphi[:, 0]
        out[:, 0, 1, 0] = dphi[:, 0]
        out[:, 1, 0, 1] = -dphi[:, 1]
        out[:, 1, 1, 0] = dphi[:, 1]
        return out

    def invert_map(X_old: np.ndarray) -> np.ndarray:
        # Solve y(X_new) = X_old by exact 2D Newton iteration
        X_new = X_old.copy()
        for _ in range(15):
            r0 = X_new[..., 0] + (eps / q1) * np.sin(q1 * X_new[..., 1]) - X_old[..., 0]
            r1 = X_new[..., 1] - (eps / q0) * np.sin(q0 * X_new[..., 0]) - X_old[..., 1]
            if float(np.max(np.abs(r0))) < 1e-14 and float(np.max(np.abs(r1))) < 1e-14:
                break
            j01 = eps * np.cos(q1 * X_new[..., 1])
            j10 = -eps * np.cos(q0 * X_new[..., 0])
            det = 1.0 - j01 * j10
            X_new[..., 0] -= (r0 - j01 * r1) / det
            X_new[..., 1] -= (-j10 * r0 + r1) / det
        return X_new

    return einv_fn, sqrtg_fn, om_fn, lambda X: np.zeros(len(X), dtype=np.float64), invert_map


def remap_mesh_general(mesh: dict[str, Any], map_fn: Callable[[np.ndarray], np.ndarray]) -> tuple[dict[str, Any], float]:
    """Apply an arbitrary smooth coordinate map x -> map_fn(x) preserving simplex topology."""
    d = int(mesh["d"])
    x = map_fn(mesh["coords"].copy())
    e_new = x[:, 1:, :] - x[:, 0:1, :]
    e_old = mesh["coords"][:, 1:, :] - mesh["coords"][:, 0:1, :]
    jac = np.linalg.det(e_new) / np.linalg.det(e_old)
    min_jac = float(np.min(jac))
    if min_jac < 0.50:
        raise ArithmeticError(f"General remapped simplex inverted: min_jac={min_jac:.4f}")
    vols_new = mesh["vols0"] * jac
    dlam_new = np.zeros_like(mesh["dlam"])
    dlam_new[:, 1:, :] = np.swapaxes(np.linalg.inv(e_new), 1, 2)
    dlam_new[:, 0, :] = -np.sum(dlam_new[:, 1:, :], axis=1)
    cents_new = np.mean(x, axis=1)
    m_new = dict(
        mesh,
        coords=x,
        cents=cents_new,
        vols0=vols_new,
        dlam=dlam_new,
        x0_v2c=x.reshape(-1, d),
        x1_v2c=np.repeat(cents_new, d + 1, axis=0),
    )
    return m_new, min_jac


# ==============================================================================
# 2. Covariantly Edge-Closed Scalar Partner Y^edge + Controls
# ==============================================================================

def precompute_lifted_edges(mesh: dict[str, Any]) -> dict[str, Any]:
    """Precompute unique lifted edges (i < j, t_j - t_i) for fast Y^edge assembly."""
    d = int(mesh["d"])
    nv = d + 1
    s = mesh["sids"]
    tvec = mesh["tvecs"]
    a, b = np.triu_indices(nv, 1)
    n_pairs = len(a)
    i_all = s[:, a].ravel()
    j_all = s[:, b].ravel()
    if not bool(np.all(i_all < j_all)):
        raise ArithmeticError("Mesh contains repeated-site simplices; Y^edge requires distinct vertices per simplex")
    dt_all = (tvec[:, b] - tvec[:, a]).reshape(-1, d)
    key = np.c_[i_all, j_all, dt_all]
    un, first, inv = np.unique(key, axis=0, return_index=True, return_inverse=True)
    inv = inv.reshape(-1)
    rows = first // n_pairs
    a0 = a[first % n_pairs]
    b0 = b[first % n_pairs]
    return {
        "a_idx": a,
        "b_idx": b,
        "n_pairs": n_pairs,
        "inv": inv,
        "rows": rows,
        "a0": a0,
        "b0": b0,
        "ei": un[:, 0],
        "ej": un[:, 1],
        "et": un[:, 2:],
        "n_lifted": int(len(un)),
    }


def assemble_p1_and_scalars(
    mesh: dict[str, Any],
    edge_info: dict[str, Any],
    einv_fn: Callable,
    sqrtg_fn: Callable,
    om_fn: Callable | None,
    *,
    n_sub: int = 2,
) -> dict[str, Any]:
    """
    Assemble twist-independent lifted-edge blocks for:
      - X_P1 = D_{P1}^dag D_{P1} (4x4 per lifted edge, exact vertex diagonal),
      - Y_orig (standard P1 scalar Laplacian),
      - Y_edge (covariantly edge-closed scalar partner: tr_s(F_e U_{j<-i})/4, row-sum diagonal),
      - Y_unclosed (MUST-FAIL control: tr_s(F_e)/4 without edge spin closure),
      - Y_trace_all (MUST-FAIL control: tr_s(X)/4 keeping X diagonal directly).
    """
    d = int(mesh["d"])
    nv = d + 1
    n = int(mesh["n_sites"])
    s = mesh["sids"]
    v = mesh["vols0"] * sqrtg_fn(mesh["cents"])
    V = np.bincount(s.ravel(), weights=np.repeat(v / float(nv), nv), minlength=n)
    einv_c = einv_fn(mesh["cents"])
    l_fr = np.einsum("mku,mau->mak", einv_c, mesh["dlam"])  # (M, nv, d)
    gam_d = GAM5[:d]

    if om_fn is None:
        U_v2c = np.broadcast_to(np.eye(4, dtype=np.complex128), (len(v), nv, 4, 4))
        E_edge = np.broadcast_to(np.eye(4, dtype=np.complex128), (edge_info["n_lifted"], 4, 4))
    else:
        U_v2c = s7n.transport_spin_nd_gl2(d, om_fn, mesh["x0_v2c"], mesh["x1_v2c"], n_sub=n_sub).reshape(-1, nv, 4, 4)
        x_start = mesh["coords"][edge_info["rows"], edge_info["a0"]]
        x_end = mesh["coords"][edge_info["rows"], edge_info["b0"]]
        # Parallel transport from vertex j (x_end) -> vertex i (x_start) closes F_{ij} = A_i^dag A_j
        # Wait: A_i maps spinor at i -> centroid; A_i^dag A_j maps spinor at j -> i!
        # So U_{j<-i} maps spinor at i -> j, making tr_s(F_{ij} U_{j<-i}) gauge-invariant!
        E_edge = s7n.transport_spin_nd_gl2(d, om_fn, x_start, x_end, n_sub=n_sub)

    A = np.einsum("mak,krc->marc", l_fr, gam_d) @ U_v2c  # (M, nv, 4, 4)

    n_lifted = edge_info["n_lifted"]
    n_pairs = edge_info["n_pairs"]
    inv = edge_info["inv"]
    F_e = np.zeros((n_lifted, 4, 4), dtype=np.complex128)
    B_e = np.zeros(n_lifted, dtype=np.float64)
    for k, (aa, bb) in enumerate(zip(edge_info["a_idx"], edge_info["b_idx"])):
        idx = inv[k::n_pairs]
        Aa_d = np.swapaxes(A[:, aa].conj(), 1, 2)
        np.add.at(F_e, idx, v[:, None, None] * (Aa_d @ A[:, bb]))
        np.add.at(B_e, idx, v * np.sum(l_fr[:, aa] * l_fr[:, bb], axis=1))

    # Diagonal of X_P1: sum_{T, a} V_T * A_{T,a}^dag A_{T,a} = sum_{T,a} V_T |l_{T,a}|^2 I_4
    diag_orig = np.zeros(n, dtype=np.float64)
    for aa in range(nv):
        np.add.at(diag_orig, s[:, aa], v * np.sum(l_fr[:, aa] ** 2, axis=1))
    # Verify exact row-sum identity on B_e
    ei, ej = edge_info["ei"], edge_info["ej"]
    diag_from_B = -np.bincount(np.r_[ei, ej], weights=np.r_[B_e, B_e], minlength=n)
    row_sum_err = float(np.max(np.abs(diag_orig - diag_from_B))) / max(float(np.max(diag_orig)), 1.0)
    if row_sum_err > 1e-11:
        raise ArithmeticError(f"Scalar P1 row-sum identity violated: {row_sum_err:.2e}")

    closed_c = np.einsum("eij,eji->e", F_e, E_edge) / 4.0
    max_imag_closed = float(np.max(np.abs(closed_c.imag)))
    if max_imag_closed > 1e-9:
        raise ArithmeticError(f"Closed-edge trace has non-negligible imaginary part: {max_imag_closed:.2e}")
    C_edge = closed_c.real

    unclosed_c = np.einsum("eii->e", F_e) / 4.0
    C_unclosed = unclosed_c.real

    return {
        "n": n,
        "V": V,
        "ei": ei,
        "ej": ej,
        "et": edge_info["et"],
        "F_e": F_e,
        "B_e": B_e,
        "C_edge": C_edge,
        "C_unclosed": C_unclosed,
        "diag_orig": diag_orig,
        "max_imag_closed": max_imag_closed,
    }


def build_twisted_matrices(
    assembled: dict[str, Any],
    twist_vec: np.ndarray,
    *,
    include_controls: bool = False,
) -> dict[str, np.ndarray]:
    """Form whitened twisted Hermitian matrices (X_P1, Y_orig, Y_edge, optional controls)."""
    n = assembled["n"]
    V = assembled["V"]
    ei, ej, et = assembled["ei"], assembled["ej"], assembled["et"]
    ph = np.exp(1.0j * (et @ twist_vec)) / np.sqrt(V[ei] * V[ej])

    def _mk_scalar(w_off: np.ndarray, diag_unwh: np.ndarray | None = None) -> np.ndarray:
        if diag_unwh is None:
            diag_unwh = -np.bincount(np.r_[ei, ej], weights=np.r_[w_off, w_off], minlength=n)
        Y = np.zeros((n, n), dtype=np.complex128)
        np.add.at(Y, (ei, ej), w_off * ph)
        Y = Y + Y.conj().T + np.diag(diag_unwh / V)
        return 0.5 * (Y + Y.conj().T)

    X_blk = np.zeros((n, n, 4, 4), dtype=np.complex128)
    np.add.at(X_blk, (ei, ej), assembled["F_e"] * ph[:, None, None])
    X = X_blk.transpose(0, 2, 1, 3).reshape(4 * n, 4 * n)
    X = X + X.conj().T + np.diag(np.repeat(assembled["diag_orig"] / V, 4))
    X = 0.5 * (X + X.conj().T)

    out = {
        "X": X,
        "Y_orig": _mk_scalar(assembled["B_e"], assembled["diag_orig"]),
        "Y_edge": _mk_scalar(assembled["C_edge"], None),
    }
    if include_controls:
        out["Y_unclosed"] = _mk_scalar(assembled["C_unclosed"], None)
        out["Y_trace_all"] = _mk_scalar(assembled["C_unclosed"], assembled["diag_orig"])
    return out


def eval_paired_actions(
    assembled: dict[str, Any],
    twists: list[np.ndarray],
    a_m_pairs: list[tuple[float, float]],
    *,
    include_controls: bool = False,
) -> dict[str, Any]:
    """Compute twist-averaged SmoothK0 paired effective action Gamma = f(X)/4 - f(Y)."""
    keys = ["orig", "edge"] + (["unclosed", "trace_all"] if include_controls else [])
    acc = {k: {am: [] for am in a_m_pairs} for k in keys}
    min_eigs = {k: float("inf") for k in ["X", "orig", "edge"] + (["unclosed", "trace_all"] if include_controls else [])}
    for tw in twists:
        mats = build_twisted_matrices(assembled, tw, include_controls=include_controls)
        ef = la.eigvalsh(mats["X"])
        e_orig = la.eigvalsh(mats["Y_orig"])
        e_edge = la.eigvalsh(mats["Y_edge"])
        min_eigs["X"] = min(min_eigs["X"], float(ef[0]))
        min_eigs["orig"] = min(min_eigs["orig"], float(e_orig[0]))
        min_eigs["edge"] = min(min_eigs["edge"], float(e_edge[0]))
        if include_controls:
            e_unc = la.eigvalsh(mats["Y_unclosed"])
            e_tr = la.eigvalsh(mats["Y_trace_all"])
            min_eigs["unclosed"] = min(min_eigs["unclosed"], float(e_unc[0]))
            min_eigs["trace_all"] = min(min_eigs["trace_all"], float(e_tr[0]))
        for ac, ms in a_m_pairs:
            m2 = ms * ms
            if min_eigs["X"] + m2 <= 0.0 or min_eigs["orig"] + m2 <= 0.0 or min_eigs["edge"] + m2 <= 0.0:
                raise ArithmeticError(f"Non-positive shifted spectrum for (a={ac}, m={ms}): {min_eigs}")
            fx = float(np.sum(s7n.smooth_k0(m2 + ef, ac))) / 4.0
            acc["orig"][(ac, ms)].append(fx - float(np.sum(s7n.smooth_k0(m2 + e_orig, ac))))
            acc["edge"][(ac, ms)].append(fx - float(np.sum(s7n.smooth_k0(m2 + e_edge, ac))))
            if include_controls:
                acc["unclosed"][(ac, ms)].append(fx - float(np.sum(s7n.smooth_k0(m2 + e_unc, ac))))
                acc["trace_all"][(ac, ms)].append(fx - float(np.sum(s7n.smooth_k0(m2 + e_tr, ac))))
    means = {k: {am: float(np.mean(acc[k][am])) for am in a_m_pairs} for k in keys}
    return {"means": means, "min_eigs": min_eigs}


# ==============================================================================
# 3. Gate 1: Local SO(5) Covariance, Positivity / No-Ghost, & 1D/2D DIFF Ward
# ==============================================================================

def run_gate1_validity(
    mesh144: dict[str, Any],
    edge144: dict[str, Any],
    a_m_pairs: list[tuple[float, float]],
) -> dict[str, Any]:
    d = 5
    Ls = mesh144["Ls"]
    vol = float(mesh144["volume"])
    q0 = 2.0 * math.pi / float(Ls[0])
    q_vec = np.array([q0, 0.0, 0.0, 0.0, 0.0], dtype=np.float64)
    tw_orig = [
        np.pi * np.array([1.0, 1.0, 1.0, 1.0, 1.0]),
        np.pi * np.array([0.0, 1.0, 1.0, 1.0, 1.0]),
    ]
    pts_check = mesh144["cents"][:128]

    # --- 1A. Genuine non-Abelian local SO(5) frame rotation R_12(a) @ R_23(b) on curved TT+ (eps = 0.05) ---
    einv_tt, sqrtg_tt, om_tt, _ = s7n.make_wave_geometry(5, "TT_plus", 0.05, q_vec)
    tors_tt = verify_cartan_torsion_free(5, einv_tt, om_tt, pts_check)
    einv_rot, sqrtg_rot, om_rot, _, comm_norm = wrap_local_so5_frame_rotation(einv_tt, sqrtg_tt, om_tt, Ls)
    tors_rot = verify_cartan_torsion_free(5, einv_rot, om_rot, pts_check)

    so5_res: dict[str, Any] = {
        "rotation_generators": "R_12(alpha) @ R_23(beta) with [J_12, J_23] = J_13 != 0",
        "sample_commutator_frob_norm": float(comm_norm),
        "cartan_torsion_tt": tors_tt,
        "cartan_torsion_tt_rotated": tors_rot,
    }
    for n_sub in (2, 4):
        asm_0 = assemble_p1_and_scalars(mesh144, edge144, einv_tt, sqrtg_tt, om_tt, n_sub=n_sub)
        asm_r = assemble_p1_and_scalars(mesh144, edge144, einv_rot, sqrtg_rot, om_rot, n_sub=n_sub)
        m0 = build_twisted_matrices(asm_0, tw_orig[0], include_controls=True)
        mr = build_twisted_matrices(asm_r, tw_orig[0], include_controls=True)
        eX0, eXr = la.eigvalsh(m0["X"]), la.eigvalsh(mr["X"])
        eE0, eEr = la.eigvalsh(m0["Y_edge"]), la.eigvalsh(mr["Y_edge"])
        eU0, eUr = la.eigvalsh(m0["Y_unclosed"]), la.eigvalsh(mr["Y_unclosed"])
        so5_res[f"n_sub_{n_sub}"] = {
            "X_spec_max_abs_diff": float(np.max(np.abs(eX0 - eXr))),
            "Y_edge_spec_max_abs_diff": float(np.max(np.abs(eE0 - eEr))),
            "Y_unclosed_must_fail_max_abs_diff": float(np.max(np.abs(eU0 - eUr))),
            "max_imag_closed_rot": float(asm_r["max_imag_closed"]),
        }

    # --- 1B. Curved-background positivity / no-ghost audit (untwisted complement + twisted) ---
    pos_cases: list[tuple[str, Callable, Callable, Callable]] = []
    Id = np.eye(5, dtype=np.float64)
    pos_cases.append(("flat", lambda X: np.broadcast_to(Id, (len(X), 5, 5)).copy(), lambda X: np.ones(len(X)), lambda X: np.zeros((len(X), 5, 5, 5))))
    for ep in (0.05, 0.15, 0.30, 0.50):
        e1, s1, o1, _ = s7n.make_wave_geometry(5, "TT_plus", ep, q_vec)
        pos_cases.append((f"TT_plus_eps{ep:.2f}", e1, s1, o1))
    for ep in (0.05, 0.15, 0.30):
        e1, s1, o1, _ = s7n.make_wave_geometry(5, "CONF", ep, q_vec)
        pos_cases.append((f"CONF_eps{ep:.2f}", e1, s1, o1))
    for A0 in (0.10, 0.30, 0.60):
        e1, s1, o1, _ = make_diagonal_1d_wave_geometry(5, np.array([0.0, A0, A0, A0, A0]), q0)
        pos_cases.append((f"Periodic_Warp_A0_{A0:.2f}", e1, s1, o1))

    pos_audit: list[dict[str, Any]] = []
    tw_zero = np.zeros(5, dtype=np.float64)
    for cname, efn, sfn, ofn in pos_cases:
        tors = verify_cartan_torsion_free(5, efn, ofn, pts_check[:64])
        asm = assemble_p1_and_scalars(mesh144, edge144, efn, sfn, ofn, n_sub=2)
        m0 = build_twisted_matrices(asm, tw_zero, include_controls=False)
        mt = build_twisted_matrices(asm, tw_orig[0], include_controls=False)
        # Complement of constant vector u0 = sqrt(V) / ||sqrt(V)|| in whitened basis
        u0 = np.sqrt(asm["V"])
        u0 = u0 / la.norm(u0)
        # Orthonormal basis Q for u0^\perp (shape n x (n-1))
        Q, _ = la.qr(np.c_[u0, np.eye(asm["n"])], mode="economic")
        Qp = Q[:, 1:]
        # Check kernel residual on constant vector
        ker_orig = float(la.norm(m0["Y_orig"] @ u0))
        ker_edge = float(la.norm(m0["Y_edge"] @ u0))
        Y0_red = (Qp.T @ m0["Y_orig"].real @ Qp)
        Ye_red = (Qp.T @ m0["Y_edge"].real @ Qp)
        Y0_red = 0.5 * (Y0_red + Y0_red.T)
        Ye_red = 0.5 * (Ye_red + Ye_red.T)
        eig_orig_nz = la.eigvalsh(Y0_red)
        eig_edge_nz = la.eigvalsh(Ye_red)
        gen_eigs = la.eigvalsh(Ye_red, Y0_red)
        eig_edge_tw = la.eigvalsh(mt["Y_edge"])
        pos_audit.append({
            "case": cname,
            "cartan_torsion": tors,
            "const_kernel_orig": ker_orig,
            "const_kernel_edge": ker_edge,
            "min_nz_eig_Y_orig": float(eig_orig_nz[0]),
            "min_nz_eig_Y_edge": float(eig_edge_nz[0]),
            "min_gen_eig_Yedge_over_Yorig": float(gen_eigs[0]),
            "max_gen_eig_Yedge_over_Yorig": float(gen_eigs[-1]),
            "min_twisted_eig_Y_edge": float(eig_edge_tw[0]),
            "positive_definite_on_complement": bool(eig_edge_nz[0] > 0.0 and gen_eigs[0] > 0.0),
        })

    # --- 1C(i). 1D Pure-Gauge DIFF (Omega == 0) ---
    eps_d1 = 0.004
    diff1_res: dict[str, Any] = {}
    for mode in ("frozen", "comoving"):
        acc_g = {"orig": {am: 0.0 for am in a_m_pairs}, "edge": {am: 0.0 for am in a_m_pairs}}
        acc_b = {am: 0.0 for am in a_m_pairs}
        min_j = 1.0
        for sgn in (-1.0, 1.0):
            ep = sgn * eps_d1
            if mode == "comoving":
                def inv1d(X_old: np.ndarray, _ep: float = ep) -> np.ndarray:
                    Xn = X_old.copy()
                    for _ in range(15):
                        r = Xn[..., 0] + (_ep / q0) * np.sin(q0 * Xn[..., 0]) - X_old[..., 0]
                        if float(np.max(np.abs(r))) < 1e-14:
                            break
                        Xn[..., 0] -= r / (1.0 + _ep * np.cos(q0 * Xn[..., 0]))
                    return Xn
                mcur, mj = remap_mesh_general(mesh144, inv1d)
                min_j = min(min_j, mj)
            else:
                mcur = mesh144
            def einv_1d(X: np.ndarray, _ep: float = ep) -> np.ndarray:
                out = np.broadcast_to(Id, (len(X), 5, 5)).copy()
                out[:, 0, 0] = 1.0 / (1.0 + _ep * np.cos(q0 * X[:, 0]))
                return out
            def sg_1d(X: np.ndarray, _ep: float = ep) -> np.ndarray:
                return 1.0 + _ep * np.cos(q0 * X[:, 0])
            asm = assemble_p1_and_scalars(mcur, edge144, einv_1d, sg_1d, None, n_sub=2)
            ev = eval_paired_actions(asm, tw_orig, a_m_pairs)
            # Also bare scalar response B for cancel ratio
            mats0 = build_twisted_matrices(asm, tw_orig[0])
            eb0 = la.eigvalsh(mats0["Y_orig"])
            mats1 = build_twisted_matrices(asm, tw_orig[1])
            eb1 = la.eigvalsh(mats1["Y_orig"])
            for am in a_m_pairs:
                acc_g["orig"][am] += ev["means"]["orig"][am]
                acc_g["edge"][am] += ev["means"]["edge"][am]
                ac, ms = am
                acc_b[am] += 0.5 * (
                    float(np.sum(s7n.smooth_k0(ms * ms + eb0, ac)))
                    + float(np.sum(s7n.smooth_k0(ms * ms + eb1, ac)))
                )
        # Subtract flat scalar baseline for M_B
        asm_fl = assemble_p1_and_scalars(mesh144, edge144, lambda X: np.broadcast_to(Id, (len(X), 5, 5)).copy(), lambda X: np.ones(len(X)), None)
        b_fl = {}
        ef0 = la.eigvalsh(build_twisted_matrices(asm_fl, tw_orig[0])["Y_orig"])
        ef1 = la.eigvalsh(build_twisted_matrices(asm_fl, tw_orig[1])["Y_orig"])
        for ac, ms in a_m_pairs:
            b_fl[(ac, ms)] = 0.5 * (
                float(np.sum(s7n.smooth_k0(ms * ms + ef0, ac)))
                + float(np.sum(s7n.smooth_k0(ms * ms + ef1, ac)))
            )
        norm_d1 = 1.0 / (eps_d1 * eps_d1 * q0 * q0 * vol)
        diff1_res[mode] = {
            "min_jac": min_j,
            "by_am": {
                f"a{am[0]:.2f}_m{am[1]:.2f}": {
                    "M_P1_orig": float(acc_g["orig"][am] * norm_d1),
                    "M_P1_edge": float(acc_g["edge"][am] * norm_d1),
                    "M_B_scalar": float((acc_b[am] - 2.0 * b_fl[am]) * norm_d1),
                    "cancel_ratio_edge": float(abs(acc_g["edge"][am]) / max(abs(acc_b[am] - 2.0 * b_fl[am]), 1e-30)),
                }
                for am in a_m_pairs
            },
        }

    # --- 1C(ii). Genuine 2D Curved-Connection Pure DIFF (O(eps) NONZERO Omega!) ---
    q1_t = 2.0 * math.pi / float(Ls[1])
    q2_2d = q0 * q0 + q1_t * q1_t
    diff2_res: dict[str, Any] = {}
    # Verify exact torsion-free condition on 2D DIFF at eps = 0.02
    e2_chk, s2_chk, o2_chk, _, _ = make_2d_curved_connection_diff(Ls, 0.02)
    diff2_res["cartan_torsion_2d_diff_eps002"] = verify_cartan_torsion_free(5, e2_chk, o2_chk, pts_check)
    diff2_res["max_omega_2d_diff_eps002"] = float(np.max(np.abs(o2_chk(pts_check))))

    for eps_d2 in (0.002, 0.001):
        for mode in ("frozen", "comoving"):
            acc = {k: {am: 0.0 for am in a_m_pairs} for k in ("orig", "edge", "unclosed", "trace_all")}
            acc_b = {am: 0.0 for am in a_m_pairs}
            min_j = 1.0
            for sgn in (-1.0, 1.0):
                e2, s2, o2, _, inv2 = make_2d_curved_connection_diff(Ls, sgn * eps_d2)
                if mode == "comoving":
                    mcur, mj = remap_mesh_general(mesh144, inv2)
                    min_j = min(min_j, mj)
                else:
                    mcur = mesh144
                asm = assemble_p1_and_scalars(mcur, edge144, e2, s2, o2, n_sub=2)
                ev = eval_paired_actions(asm, tw_orig, a_m_pairs, include_controls=True)
                eb0 = la.eigvalsh(build_twisted_matrices(asm, tw_orig[0])["Y_orig"])
                eb1 = la.eigvalsh(build_twisted_matrices(asm, tw_orig[1])["Y_orig"])
                for am in a_m_pairs:
                    for k in ("orig", "edge", "unclosed", "trace_all"):
                        acc[k][am] += ev["means"][k][am]
                    ac, ms = am
                    acc_b[am] += 0.5 * (
                        float(np.sum(s7n.smooth_k0(ms * ms + eb0, ac)))
                        + float(np.sum(s7n.smooth_k0(ms * ms + eb1, ac)))
                    )
            norm_d2 = 1.0 / (eps_d2 * eps_d2 * q2_2d * vol)
            diff2_res[f"{mode}_eps{eps_d2:.3f}"] = {
                "min_jac": min_j,
                "by_am": {
                    f"a{am[0]:.2f}_m{am[1]:.2f}": {
                        "M_P1_orig": float(acc["orig"][am] * norm_d2),
                        "M_P1_edge": float(acc["edge"][am] * norm_d2),
                        "M_P1_unclosed": float(acc["unclosed"][am] * norm_d2),
                        "M_P1_trace_all": float(acc["trace_all"][am] * norm_d2),
                        "M_B_scalar": float((acc_b[am] - 2.0 * b_fl[am]) * norm_d2),
                        "ratio_edge_over_orig": float(abs(acc["edge"][am]) / max(abs(acc["orig"][am]), 1e-30)),
                        "ratio_edge_over_B": float(abs(acc["edge"][am]) / max(abs(acc_b[am] - 2.0 * b_fl[am]), 1e-30)),
                    }
                    for am in a_m_pairs
                },
            }

    return {
        "gate1A_local_so5_frame_covariance": so5_res,
        "gate1B_curved_positivity_no_ghost": pos_audit,
        "gate1C_1d_diff_ward": diff1_res,
        "gate1C_2d_curved_connection_diff_ward": diff2_res,
    }


# ==============================================================================
# 4. Gate 2: Full 5D Refinement Ladder, All Polarizations, & 5D Newtonian Gear
# ==============================================================================

def continuum_general_torus_5d(
    Ls: np.ndarray,
    tw_perp: tuple[float, float, float, float],
    ms: float,
    ac: float,
    *,
    q_mult: int = 1,
    long_twist_mode: str = "pair",
    tail: float = 34.0,
) -> dict[str, float]:
    """
    Exact finite-torus 5D continuum TT and CONF benchmarks for arbitrary box lengths
    Ls = (L_0, L_1, L_2, L_3, L_4) and arbitrary transverse boundary phases
    tw_perp = (t_1, t_2, t_3, t_4) in {0, pi}^4, with wave along axis 0 (q = 2 pi q_mult / L_0).
    long_twist_mode:
      - "pair": average over longitudinal twists 0 and pi => k_0 in (pi/L_0) Z, weight 1/2;
      - "ap": single antiperiodic longitudinal twist pi => k_0 in (2 pi/L_0) (Z + 1/2), weight 1.
    Returns channel-specific matched finite-torus continuum targets:
      T_tor_12 (|E_+ k_perp|^2 = |E_x k_perp|^2 = k_1^2 + k_2^2),
      T_tor_34 (k_3^2 + k_4^2), T_tor_23 (k_2^2 + k_3^2), and C_tor.
    """
    L0 = float(Ls[0])
    L_p = [float(Ls[a]) for a in range(1, 5)]
    vol = float(np.prod(Ls))
    q = 2.0 * math.pi * float(q_mult) / L0
    if long_twist_mode == "pair":
        k0_max = int(math.ceil(tail * L0 / (2.0 * ac * math.pi))) + 4
        k0 = np.arange(-k0_max, k0_max + 1, dtype=np.float64) * (math.pi / L0)
        w_long = 0.5
    elif long_twist_mode == "ap":
        k0_max = int(math.ceil(tail * L0 / (4.0 * ac * math.pi))) + 4
        k0 = (2.0 * np.arange(-k0_max, k0_max, dtype=np.float64) + 1.0) * (math.pi / L0)
        w_long = 1.0
    else:
        raise ValueError(f"Unsupported long_twist_mode: {long_twist_mode}")

    # Build 1D momentum grids along each transverse axis (folding +/- signs via exact multiplicity)
    grids_k2 = []
    grids_wt = []
    for a in range(4):
        La = L_p[a]
        ta = float(tw_perp[a])
        if abs(ta) < 1e-12:
            # Periodic: k_a = 2 pi n / L_a, n=0 (wt 1), n>=1 (wt 2)
            nmax = int(math.ceil(tail * La / (4.0 * ac * math.pi))) + 2
            ns = np.arange(0, nmax + 1, dtype=np.float64)
            ka = (2.0 * math.pi / La) * ns
            wa = np.where(ns == 0.0, 1.0, 2.0)
        elif abs(ta - math.pi) < 1e-12:
            # Antiperiodic: k_a = (2 n + 1) pi / L_a, n>=0 (wt 2)
            nmax = int(math.ceil(tail * La / (4.0 * ac * math.pi))) + 2
            ns = np.arange(0, nmax + 1, dtype=np.float64)
            ka = (math.pi / La) * (2.0 * ns + 1.0)
            wa = np.full(len(ns), 2.0, dtype=np.float64)
        else:
            raise ValueError(f"Unsupported transverse twist {ta}; expected 0 or pi")
        grids_k2.append(ka * ka)
        grids_wt.append(wa)

    # Cartesian product over the 4 folded non-negative transverse axes (fast: ~10^4 modes!)
    k1_2, k2_2, k3_2, k4_2 = np.meshgrid(*grids_k2, indexing="ij")
    w1, w2, w3, w4 = np.meshgrid(*grids_wt, indexing="ij")
    K1 = k1_2.ravel()
    K2 = k2_2.ravel()
    K3 = k3_2.ravel()
    K4 = k4_2.ravel()
    Kperp2 = K1 + K2 + K3 + K4
    # Prune negligible UV modes safely beyond tail cutoff (2 a sqrt(Kperp2) > tail + 6)
    keep = (2.0 * ac * np.sqrt(Kperp2 + ms * ms)) <= (tail + 6.0)
    K1, K2, K3, K4, Kperp2 = K1[keep], K2[keep], K3[keep], K4[keep], Kperp2[keep]
    W = (w1 * w2 * w3 * w4).ravel()[keep] * (w_long / vol)

    def fp(z: np.ndarray) -> np.ndarray:
        s = np.sqrt(z)
        return -4.0 * ac * kv(1, 2.0 * ac * s) / s

    def fpp(z: np.ndarray) -> np.ndarray:
        return 4.0 * ac * ac * kv(2, 2.0 * ac * np.sqrt(z)) / z

    T12 = 0.0
    T34 = 0.0
    T23 = 0.0
    Tiso = 0.0
    MR = 0.0
    F_sum = 0.0
    dz = q * (2.0 * k0 + q)
    co = np.abs(dz) < 1e-12
    for start in range(0, len(W), 2048):
        sl = slice(start, start + 2048)
        w0 = W[sl, None]
        x = (Kperp2[sl] + ms * ms)[:, None] + (k0 * k0)[None, :]
        v = fp(x)
        hh = (fp(x + dz[None, :]) - v) / np.where(co[None, :], 1.0, dz[None, :])
        if np.any(co):
            hh[:, co] = fpp(x[:, co])
        hh_s = np.sum(hh, axis=1)
        v_s = np.sum(v, axis=1)
        T12 += 0.5 * float(np.dot(W[sl], hh_s * (K1[sl] + K2[sl])))
        T34 += 0.5 * float(np.dot(W[sl], hh_s * (K3[sl] + K4[sl])))
        T23 += 0.5 * float(np.dot(W[sl], hh_s * (K2[sl] + K3[sl])))
        Tiso += 0.25 * float(np.dot(W[sl], hh_s * Kperp2[sl]))
        MR += -0.5 * float(np.dot(W[sl], v_s))
        F_sum += float(np.dot(W[sl], hh_s))

    C_tor = (7.0 * Tiso - 4.0 * MR + q * q * F_sum) / 3.0
    return {
        "T_tor_12": float(T12),
        "T_tor_34": float(T34),
        "T_tor_23": float(T23),
        "T_tor_iso": float(Tiso),
        "C_tor": float(C_tor),
        "M_R_tor": float(MR),
    }


def measure_edge_5d_ladder_entry(
    mesh: dict[str, Any],
    edge_info: dict[str, Any],
    a_m_pairs: list[tuple[float, float]],
    *,
    q_mult: int = 1,
    include_extra_tt: bool = False,
    include_controls: bool = False,
    eps_tt: float = 0.0015,
    eps_conf: float = 0.0005,
) -> dict[str, Any]:
    Ls = mesh["Ls"]
    L0 = float(Ls[0])
    L_perp = float(Ls[1])
    vol = float(mesh["volume"])
    q0 = 2.0 * math.pi * float(q_mult) / L0
    q_vec = np.array([q0, 0.0, 0.0, 0.0, 0.0], dtype=np.float64)
    q2 = q0 * q0

    # Exact matched finite-torus continuum benchmarks for BOTH original AND switched twist ensembles!
    refs_by_tw: dict[str, dict[tuple[float, float], dict[str, float]]] = {
        "orig_tw": {},
        "swap_tw": {},
    }
    max_ref_crosscheck = 0.0
    for am in a_m_pairs:
        r_s8n = s8n.continuum_matched_torus(5, L0, L_perp, am[1], am[0], q_mult=q_mult)
        r_orig = continuum_general_torus_5d(Ls, (math.pi, math.pi, math.pi, math.pi), am[1], am[0], q_mult=q_mult)
        r_swap = continuum_general_torus_5d(Ls, (0.0, math.pi, math.pi, math.pi), am[1], am[0], q_mult=q_mult)
        err_t = abs(r_orig["T_tor_12"] - r_s8n["T_tor"]) / abs(r_s8n["T_tor"])
        err_c = abs(r_orig["C_tor"] - r_s8n["C_tor"]) / abs(r_s8n["C_tor"])
        max_ref_crosscheck = max(max_ref_crosscheck, err_t, err_c)
        if max_ref_crosscheck > 1e-11:
            raise ArithmeticError(f"General torus continuum cross-check failed: {max_ref_crosscheck:.2e}")
        refs_by_tw["orig_tw"][am] = r_orig
        refs_by_tw["swap_tw"][am] = r_swap

    tw_sets = {
        "orig_tw": [
            np.pi * np.array([1.0, 1.0, 1.0, 1.0, 1.0]),
            np.pi * np.array([0.0, 1.0, 1.0, 1.0, 1.0]),
        ],
        "swap_tw": [
            np.pi * np.array([1.0, 0.0, 1.0, 1.0, 1.0]),
            np.pi * np.array([0.0, 0.0, 1.0, 1.0, 1.0]),
        ],
    }

    E_plus = np.diag([0.0, 1.0, -1.0, 0.0, 0.0])
    E_cross = np.zeros((5, 5), dtype=np.float64)
    E_cross[1, 2] = E_cross[2, 1] = 1.0
    tt_channels: list[tuple[str, np.ndarray]] = [("TT_plus", E_plus), ("TT_cross", E_cross)]
    if include_extra_tt:
        E_34 = np.diag([0.0, 0.0, 0.0, 1.0, -1.0])
        E_23 = np.zeros((5, 5), dtype=np.float64)
        E_23[2, 3] = E_23[3, 2] = 1.0
        tt_channels.extend([("TT_34", E_34), ("TT_23", E_23)])

    keys = ["orig", "edge"] + (["unclosed", "trace_all"] if include_controls else [])
    res: dict[str, Any] = {
        "n_sites": int(mesh["n_sites"]),
        "n_simplices": int(mesh["n_simplices"]),
        "q_mult": int(q_mult),
        "q_ell": float(q0 * (vol / float(mesh["n_sites"])) ** 0.2),
        "general_torus_ref_crosscheck_err": float(max_ref_crosscheck),
        "tw_sets": {},
    }

    channel_asms: dict[str, list[dict[str, Any]]] = {}
    for ch_name, E_mat in tt_channels:
        asms = []
        for sgn in (-1.0, 1.0):
            ef, sf, of, _ = make_tt_general_geometry(5, E_mat, sgn * eps_tt, q_vec)
            asms.append(assemble_p1_and_scalars(mesh, edge_info, ef, sf, of, n_sub=2))
        channel_asms[ch_name] = asms

    if q_mult == 1:
        for b_disp, ch_name in ((0.0, "CONF_froz"), (1.0, "CONF_comp")):
            asms = []
            for sgn in (-1.0, 1.0):
                ef, sf, of, _ = s7n.make_wave_geometry(5, "CONF", sgn * eps_conf, q_vec)
                mcur = s8n.remap_mesh_1d_displacement(mesh, b_disp * sgn * eps_conf, q0)[0] if b_disp != 0.0 else mesh
                asms.append(assemble_p1_and_scalars(mcur, edge_info, ef, sf, of, n_sub=2))
            channel_asms[ch_name] = asms

    def _ref_key(ch_name: str) -> str:
        if ch_name.startswith("CONF"):
            return "C_tor"
        if ch_name == "TT_34":
            return "T_tor_34"
        if ch_name == "TT_23":
            return "T_tor_23"
        return "T_tor_12"

    for tw_name, tw_list in tw_sets.items():
        tw_out: dict[str, Any] = {
            "matched_continuum_targets": {
                f"a{am[0]:.2f}_m{am[1]:.2f}": refs_by_tw[tw_name][am] for am in a_m_pairs
            }
        }
        for ch_name, asms in channel_asms.items():
            is_conf = ch_name.startswith("CONF")
            ep = eps_conf if is_conf else eps_tt
            norm = (-1.0 / 6.0 if is_conf else 4.0) / (ep * ep * q2 * vol)
            ev_m = eval_paired_actions(asms[0], tw_list, a_m_pairs, include_controls=include_controls)
            ev_p = eval_paired_actions(asms[1], tw_list, a_m_pairs, include_controls=include_controls)
            rk = _ref_key(ch_name)
            ch_out: dict[str, Any] = {}
            for am in a_m_pairs:
                den = refs_by_tw[tw_name][am][rk]
                ch_out[f"a{am[0]:.2f}_m{am[1]:.2f}"] = {
                    k: float((ev_m["means"][k][am] + ev_p["means"][k][am]) * norm / den)
                    for k in keys
                }
            tw_out[ch_name] = ch_out
        ratios: dict[str, Any] = {}
        for am in a_m_pairs:
            tag = f"a{am[0]:.2f}_m{am[1]:.2f}"
            ratios[tag] = {
                k: float(tw_out["TT_cross"][tag][k] / tw_out["TT_plus"][tag][k])
                if abs(tw_out["TT_plus"][tag][k]) > 1e-12 else float("nan")
                for k in ("orig", "edge")
            }
        tw_out["TTx_over_TTp"] = ratios
        res["tw_sets"][tw_name] = tw_out

    return res


def relax_curved_delaunay_star_1d(
    mesh: dict[str, Any],
    vol_amp: float,
    q0: float,
    n_iter: int = 80,
) -> tuple[dict[str, Any], float, float]:
    """
    Prescribed incremental curved Delaunay-star centroid-response law on a curved 5D
    background with sqrt(g) = exp(vol_amp * cos(q0 x_0)):
      solves the zero-mean projected incremental fixed point
        P_perp[ f_i(g, x)/w_i(g, x) - f_i(0, x_init)/w_i(0, x_init) ] = 0
      where f_i(g, x) = sum_{T ni i} V_T^{(g)} (x_{T,0} - x_{i,0}).
    Note: subtracting the initial flat residual f_i(0, x_init)/w_i(0, x_init) makes this
    a prescribed incremental mesh-response law rather than an independently derived global
    energy functional minimum.
    Returns (remapped_mesh, effective_displacement_fraction_b_incr, max_fixed_point_residual).
    """
    Ls = mesh["Ls"]
    sids = mesh["sids"]
    n = int(mesh["n_sites"])
    x_coords = mesh["coords"].copy()
    dx0 = np.zeros(n, dtype=np.float64)
    vols_flat = mesh["vols0"]
    disp0_flat = mesh["cents"][:, None, 0] - mesh["coords"][:, :, 0]
    w0 = np.zeros(n, dtype=np.float64)
    f0 = np.zeros(n, dtype=np.float64)
    for a in range(6):
        np.add.at(w0, sids[:, a], vols_flat)
        np.add.at(f0, sids[:, a], vols_flat * disp0_flat[:, a])
    f0_site = f0 / w0

    res = np.zeros(n, dtype=np.float64)
    for _ in range(n_iter):
        xc = x_coords.copy()
        xc[..., 0] += dx0[sids]
        e_cur = xc[:, 1:, :] - xc[:, 0:1, :]
        e_old = mesh["coords"][:, 1:, :] - mesh["coords"][:, 0:1, :]
        jac = np.linalg.det(e_cur) / np.linalg.det(e_old)
        cents_cur = np.mean(xc, axis=1)
        vols_g = mesh["vols0"] * jac * np.exp(vol_amp * np.cos(q0 * cents_cur[:, 0]))
        disp0 = cents_cur[:, None, 0] - xc[:, :, 0]
        w_s = np.zeros(n, dtype=np.float64)
        f_s = np.zeros(n, dtype=np.float64)
        for a in range(6):
            np.add.at(w_s, sids[:, a], vols_g)
            np.add.at(f_s, sids[:, a], vols_g * disp0[:, a])
        res = (f_s / w_s) - f0_site
        res -= float(np.mean(res))
        dx0 += 0.70 * res
        dx0 -= float(np.mean(dx0))
        if float(np.max(np.abs(res))) < 1e-13:
            break

    pts0 = np.zeros(n, dtype=np.float64)
    seen = np.zeros(n, dtype=bool)
    for m_i in range(len(sids)):
        for a in range(6):
            si = int(sids[m_i, a])
            if not seen[si]:
                pts0[si] = float(mesh["coords"][m_i, a, 0] - mesh["tvecs"][m_i, a, 0] * Ls[0])
                seen[si] = True
    basis = -vol_amp * np.sin(q0 * pts0) / q0
    b_dyn = float(np.dot(dx0, basis) / np.dot(basis, basis)) if abs(vol_amp) > 1e-15 else 0.0

    # Build remapped mesh with exact dx0
    x_fin = x_coords.copy()
    x_fin[..., 0] += dx0[sids]
    e_new = x_fin[:, 1:, :] - x_fin[:, 0:1, :]
    e_old = mesh["coords"][:, 1:, :] - mesh["coords"][:, 0:1, :]
    jac = np.linalg.det(e_new) / np.linalg.det(e_old)
    if float(np.min(jac)) < 0.50:
        raise ArithmeticError(f"Elastic relaxed simplex inverted: min_jac={float(np.min(jac)):.4f}")
    dlam_new = np.zeros_like(mesh["dlam"])
    dlam_new[:, 1:, :] = np.swapaxes(np.linalg.inv(e_new), 1, 2)
    dlam_new[:, 0, :] = -np.sum(dlam_new[:, 1:, :], axis=1)
    cents_new = np.mean(x_fin, axis=1)
    m_new = dict(
        mesh,
        coords=x_fin,
        cents=cents_new,
        vols0=mesh["vols0"] * jac,
        dlam=dlam_new,
        x0_v2c=x_fin.reshape(-1, 5),
        x1_v2c=np.repeat(cents_new, 6, axis=0),
    )
    return m_new, b_dyn, float(np.max(np.abs(res)))


def continuum_newtonian_5d_torus(
    L0: float,
    L_perp: float,
    ms: float,
    ac: float,
    *,
    q_mult: int = 1,
) -> dict[str, float]:
    """
    Exact finite-torus 5D continuum Newtonian (phi, psi) quadratic response normalized
    to match the signed-pair sum convention:
      Q(phi, psi) = [Gamma(+eps) + Gamma(-eps)] / (eps^2 * q^2 * Vol) = d^2(Gamma / (q^2 Vol)) / d(eps)^2
    where g_44 = exp(2 phi cos(q x_0)), g_{0..3} = exp(-2 psi cos(q x_0)).

    Exact transverse decomposition of a_perp = (-psi, -psi, -psi, +phi) = s*(1,1,1,1) + t (sum t_j = 0):
      s = (phi - 3 psi) / 4,   sum t_j^2 = (3/4) (phi + psi)^2.
    Using the exact S8N signed-pair normalizations:
      - Pure TT (s = 0, sum t_j^2 = 1/2): Q = +(1/4) T_tor  =>  +(1/2) T_tor * (sum t_j^2)
      - Pure CONF (s = 1, sum t_j^2 = 0): Q = -6 C_tor      =>  -6 C_tor * s^2
    Therefore:
      Q(phi, psi) = (3/8) T_tor (phi + psi)^2 - (3/8) C_tor (phi - 3 psi)^2,
    giving exact Hessian entries H_ab = d^2(Gamma/(q^2 Vol)) / (d a d b) under the
    signed-pair estimator H_pp = Q(1,0), H_ss = Q(0,1), H_ps = [Q(1,1) - Q(1,-1)]/4:
      H_pp = (3/8) (T_tor - C_tor),
      H_ps = (3/8) (T_tor + 3 C_tor),
      H_ss = (3/8) (T_tor - 9 C_tor),
      gamma_5D_tor = -H_ps / H_ss = (T_tor + 3 C_tor) / (9 C_tor - T_tor),
    reducing to H_pp = 0, H_ps = +1.5 M, H_ss = -3.0 M, gamma_5D = 1/2 at T_tor = C_tor = M.
    """
    ref = s8n.continuum_matched_torus(5, L0, L_perp, ms, ac, q_mult=q_mult)
    T = ref["T_tor"]
    C = ref["C_tor"]
    H_pp = 0.375 * (T - C)
    H_ps = 0.375 * (T + 3.0 * C)
    H_ss = 0.375 * (T - 9.0 * C)
    return {
        "T_tor": float(T),
        "C_tor": float(C),
        "H_pp_tor": float(H_pp),
        "H_ps_tor": float(H_ps),
        "H_ss_tor": float(H_ss),
        "gamma_5d_tor": float(-H_ps / H_ss),
        "gamma_5d_EH": 0.5,
    }


def run_gate2_newtonian_and_elastic(
    mesh: dict[str, Any],
    edge_info: dict[str, Any],
    a_m_pairs: list[tuple[float, float]],
) -> dict[str, Any]:
    Ls = mesh["Ls"]
    L0 = float(Ls[0])
    L_perp = float(Ls[1])
    vol = float(mesh["volume"])
    q0 = 2.0 * math.pi / L0
    q2 = q0 * q0
    tw_orig = [
        np.pi * np.array([1.0, 1.0, 1.0, 1.0, 1.0]),
        np.pi * np.array([0.0, 1.0, 1.0, 1.0, 1.0]),
    ]

    # 1. Prescribed incremental curved Delaunay-star response on CONF background (eps_conf = 0.0005)
    eps_c = 0.0005
    q_vec = np.array([q0, 0.0, 0.0, 0.0, 0.0], dtype=np.float64)
    incr_out: dict[str, Any] = {
        "law_description": "Prescribed zero-mean incremental Delaunay-star centroid fixed point P_perp[f(g,x)/w(g,x) - f(0,x0)/w(0,x0)] = 0 (not an independently derived energy functional minimum)."
    }
    b_incrs = []
    res_max = 0.0
    ev_in = []
    for sgn in (-1.0, 1.0):
        ef, sf, of, _ = s7n.make_wave_geometry(5, "CONF", sgn * eps_c, q_vec)
        m_el, b_d, r_m = relax_curved_delaunay_star_1d(mesh, 5.0 * sgn * eps_c, q0)
        b_incrs.append(b_d)
        res_max = max(res_max, r_m)
        asm = assemble_p1_and_scalars(m_el, edge_info, ef, sf, of, n_sub=2)
        ev_in.append(eval_paired_actions(asm, tw_orig, a_m_pairs))
    norm_c = (-1.0 / 6.0) / (eps_c * eps_c * q2 * vol)
    incr_out["b_incr_mean"] = float(np.mean(b_incrs))
    incr_out["b_incr_pm"] = [float(b_incrs[0]), float(b_incrs[1])]
    incr_out["fixed_point_res_max"] = float(res_max)
    incr_out["CONF_over_C_incremental"] = {}
    for am in a_m_pairs:
        ref = s8n.continuum_matched_torus(5, L0, L_perp, am[1], am[0], q_mult=1)
        incr_out["CONF_over_C_incremental"][f"a{am[0]:.2f}_m{am[1]:.2f}"] = {
            k: float((ev_in[0]["means"][k][am] + ev_in[1]["means"][k][am]) * norm_c / ref["C_tor"])
            for k in ("orig", "edge")
        }

    # 2. Full 2x2 5D Newtonian (phi, psi) Hessian (frozen, incremental_centroid, & proper-volume-compensated)
    eps_n = 0.001
    e_chk, s_chk, o_chk, _ = make_diagonal_1d_wave_geometry(5, np.array([-eps_n, -eps_n, -eps_n, -eps_n, eps_n]), q0)
    tors_newt = verify_cartan_torsion_free(5, e_chk, o_chk, mesh["cents"][:64])
    newt_res: dict[str, Any] = {"cartan_torsion_newtonian": tors_newt, "max_incremental_fixed_point_res": 0.0, "modes": {}}

    for disp_mode in ("frozen", "incremental_centroid", "compensated"):
        def _eval_pair(p_c: float, s_c: float) -> dict[str, dict[tuple[float, float], float]]:
            out_s = {"orig": {am: 0.0 for am in a_m_pairs}, "edge": {am: 0.0 for am in a_m_pairs}}
            for sgn in (-1.0, 1.0):
                pp, ss = sgn * p_c, sgn * s_c
                ef, sf, of, _ = make_diagonal_1d_wave_geometry(5, np.array([-ss, -ss, -ss, -ss, pp]), q0)
                if disp_mode == "compensated":
                    amp_5 = (pp - 4.0 * ss) / 5.0
                    mcur = s8n.remap_mesh_1d_displacement(mesh, amp_5, q0)[0]
                elif disp_mode == "incremental_centroid":
                    mcur, _, r_n = relax_curved_delaunay_star_1d(mesh, pp - 4.0 * ss, q0)
                    newt_res["max_incremental_fixed_point_res"] = max(float(newt_res["max_incremental_fixed_point_res"]), float(r_n))
                else:
                    mcur = mesh
                asm = assemble_p1_and_scalars(mcur, edge_info, ef, sf, of, n_sub=2)
                ev = eval_paired_actions(asm, tw_orig, a_m_pairs)
                for k in ("orig", "edge"):
                    for am in a_m_pairs:
                        out_s[k][am] += ev["means"][k][am]
            return out_s

        g_p = _eval_pair(eps_n, 0.0)
        g_s = _eval_pair(0.0, eps_n)
        g_pp = _eval_pair(eps_n, eps_n)
        g_pm = _eval_pair(eps_n, -eps_n)

        norm_h = 1.0 / (eps_n * eps_n * q2 * vol)
        mode_out: dict[str, Any] = {}
        for am in a_m_pairs:
            cont = continuum_newtonian_5d_torus(L0, L_perp, am[1], am[0], q_mult=1)
            row: dict[str, Any] = {"continuum_tor": cont}
            for k in ("orig", "edge"):
                H_pp = g_p[k][am] * norm_h
                H_ss = g_s[k][am] * norm_h
                H_ps = 0.25 * (g_pp[k][am] - g_pm[k][am]) * norm_h
                gam = float(-H_ps / H_ss) if abs(H_ss) > 1e-15 else float("nan")
                # Exact inversion of H_pp = 0.375(T - C), H_ps = 0.375(T + 3C):
                #   H_ps - H_pp = 1.5 C,  3 H_pp + H_ps = 1.5 T,  H_ss = 3 H_pp - 2 H_ps!
                C_imp = (H_ps - H_pp) / 1.5
                T_imp = (3.0 * H_pp + H_ps) / 1.5
                H_ss_pred = 3.0 * H_pp - 2.0 * H_ps
                row[k] = {
                    "H_pp": float(H_pp),
                    "H_ps": float(H_ps),
                    "H_ss": float(H_ss),
                    "H_ss_from_TC_identity": float(H_ss_pred),
                    "H_ss_identity_rel_err": float(abs(H_ss - H_ss_pred) / max(abs(H_ss), 1e-15)),
                    "gamma_5d": gam,
                    "gamma_5d_over_cont_tor": float(gam / cont["gamma_5d_tor"]),
                    "T_imp_over_T_tor": float(T_imp / cont["T_tor"]),
                    "C_imp_over_C_tor": float(C_imp / cont["C_tor"]),
                    "det_H_negative_saddle": bool(H_pp * H_ss - H_ps * H_ps < 0.0),
                }
            mode_out[f"a{am[0]:.2f}_m{am[1]:.2f}"] = row
        newt_res["modes"][disp_mode] = mode_out

    return {"incremental_centroid_response": incr_out, "newtonian_5d_hessian": newt_res}


# ==============================================================================
# 5. Gate 3: Square No-Go Verification & Polar-Slice Temporal-TT Discriminant
# ==============================================================================

def _build_4d_polar_slice_hamiltonian(
    mesh4: dict[str, Any],
    einv_const: np.ndarray,
    twist4: np.ndarray,
    m_val: float,
    *,
    use_identity_polar: bool = False,
    Y_wilson_override: np.ndarray | None = None,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """
    Build the 4D spatial Polar-Slice square Hamiltonian H = [[0, F^dag], [F, 0]]
    with F = P @ sqrt(X), X = (Y + m^2 I) kron I_4, P = polar(m I + G + 0.5 ell Y)
    (or P = I control) under a spatially uniform 4x4 coframe matrix einv_const.
    Returns (H, F, P, Y, adj_bool).
    """
    n = int(mesh4["n_sites"])
    s = mesh4["sids"]
    v = mesh4["vols0"]
    l_fr = mesh4["dlam"] @ einv_const.T  # (M, 5, 4)
    w = mesh4["tvecs"]
    V = np.bincount(s.ravel(), weights=np.repeat(v / 5.0, 5), minlength=n)
    ell = float((float(mesh4["volume"]) / float(n)) ** 0.25)
    z = np.exp(1.0j * (w @ twist4)) / np.sqrt(V[s])

    Y = np.zeros((n, n), dtype=np.complex128)
    D_vec = np.zeros((4, n, n), dtype=np.complex128)
    adj = np.zeros((n, n), dtype=bool)
    for i in range(5):
        for j in range(5):
            ij = (s[:, i], s[:, j])
            adj[ij] = True
            wt = v * z[:, i].conj() * z[:, j]
            np.add.at(Y, ij, wt * np.sum(l_fr[:, i] * l_fr[:, j], axis=1))
            for k in range(4):
                np.add.at(D_vec[k], ij, wt * (l_fr[:, j, k] - l_fr[:, i, k]) / 10.0)
    Y = 0.5 * (Y + Y.conj().T)
    G = sum(np.kron(D_vec[k], GAM5[k]) for k in range(4))
    G = 0.5 * (G - G.conj().T)

    lam, U = la.eigh(Y)
    if float(lam[0]) < -1e-10:
        raise ArithmeticError(f"Negative 4D scalar eigenvalue: {float(lam[0]):.2e}")
    lam_pos = np.maximum(lam, 0.0)
    root_y = (U * np.sqrt(lam_pos + m_val * m_val)) @ U.conj().T
    root_X = np.kron(root_y, np.eye(4, dtype=np.complex128))
    if use_identity_polar:
        P = np.eye(4 * n, dtype=np.complex128)
    else:
        Y_w = Y if Y_wilson_override is None else Y_wilson_override
        A = G + np.kron(m_val * np.eye(n, dtype=np.complex128) + 0.5 * ell * Y_w, np.eye(4, dtype=np.complex128))
        ua, _, vh = la.svd(A, full_matrices=False)
        P = ua @ vh
    F = P @ root_X
    Z0 = np.zeros_like(F)
    H = np.block([[Z0, F.conj().T], [F, Z0]])
    H = 0.5 * (H + H.conj().T)
    return H, F, P, Y, adj


def _graph_distances(adj: np.ndarray) -> np.ndarray:
    n = int(adj.shape[0])
    dist = np.full((n, n), 999, dtype=np.int64)
    nbrs = [np.flatnonzero(adj[i]) for i in range(n)]
    for src in range(n):
        dist[src, src] = 0
        q = deque([src])
        while q:
            u = q.popleft()
            du = dist[src, u] + 1
            for nb in nbrs[u]:
                if dist[src, nb] > du:
                    dist[src, nb] = du
                    q.append(int(nb))
    return dist


def _eval_temporal_tt_perturbation(
    H0: np.ndarray,
    H1: np.ndarray,
    H2: np.ndarray,
    Y0: np.ndarray,
    Y1: np.ndarray,
    Y2: np.ndarray,
    L_tau: float,
    vol4: float,
    m_val: float,
    a_cut: float,
    *,
    q_mult: int = 1,
    tail: float = 34.0,
) -> dict[str, float]:
    """
    Exact O(eps^2) Euclidean-time TT wave response of D_5^dag D_5 = -d_tau^2 + H(tau)^2 - dot{H}(tau)
    (normalized by 1/8 for per-4-comp-Dirac/4 convention) minus paired scalar (-d_tau^2 + Y(tau) + m^2),
    summed over both longitudinal Euclidean-time twists (0 and pi => k_tau in (pi/L_tau) Z, weight 1/2).

    Derivation:
      M(tau) = -d_tau^2 + H(tau)^2 - dot{H}(tau)
             = M_0 + eps [ cos(q tau) (H_0 H_1 + H_1 H_0) + q sin(q tau) H_1 ]
                   + (eps^2 / 2) [ cos^2(q tau) (H_0 H_2 + H_2 H_0 + 2 H_1^2) + q sin(2 q tau) H_2 ] + O(eps^3).
      (Note the O(eps^2) sin(2q tau) term has zero diagonal k_tau->k_tau projection!)
      For each Euclidean-time momentum k = k_tau:
        - Unperturbed eigenbasis |a> of H_0 with eigenvalue E_a, z(k, a) = k^2 + E_a^2.
        - Diagonal O(eps^2) expectation <k,a| M_2 |k,a> = (1/2) (2 E_a (H_2)_{aa} + 2 (H_1^2)_{aa})
                                                         = (1/2) (H^2)_{2, aa}.
        - Off-diagonal +q sideband V_+ = (1/2) [ (H_0 H_1 + H_1 H_0) - i q H_1 ]:
          |(V_+)_{ab}|^2 = (1/4) [ (E_a + E_b)^2 + q^2 ] |(H_1)_{ab}|^2.
        - Sum over both +q and -q sidebands gives:
          Gamma''_ferm = (1/8) * (1/2) sum_k {
              sum_a f'(z_{k,a}) * (1/2) (H^2)_{2,aa}
            + 2 * sum_{a,b} h(z_{k,a}, z_{k+q,b}) * (1/4) [ (E_a + E_b)^2 + q^2 ] |(H_1)_{ab}|^2
          }
          where h(z_1, z_2) = (f'(z_2) - f'(z_1)) / (z_2 - z_1) > 0 is the divided difference of f'.
        - Paired scalar (-d_tau^2 + Y(tau) + m^2) has (Y_2)_{aa}/2 diagonal and |(Y_1)_{ab}|^2 / 4 sideband!
        - Static q = 0 audit: for a constant (cos(0) = 1) metric perturbation, H^2 is isospectral
          to Y + m^2 for every eps, so the full constant-perturbation second derivative (2x the
          cosine-averaged diagonal + sideband terms) cancels up to FD error O(eps_fd^2) ~ 1e-10.
    """
    q = 2.0 * math.pi * float(q_mult) / L_tau
    k_max = int(math.ceil(tail * L_tau / (2.0 * a_cut * math.pi))) + 4
    ks = np.arange(-k_max, k_max + 1, dtype=np.float64) * (math.pi / L_tau)

    # Diagonalize H0 (8n x 8n) and Y0 (n x n)
    E, U_h = la.eigh(H0)
    lam, U_y = la.eigh(Y0)
    z_h0 = E * E
    z_y0 = np.maximum(lam, 0.0) + m_val * m_val

    H1_e = U_h.conj().T @ H1 @ U_h
    H2_e = U_h.conj().T @ H2 @ U_h
    H1_abs2 = (H1_e.real ** 2 + H1_e.imag ** 2)
    # Diagonal of (H^2)_2 = H0 H2 + H2 H0 + 2 H1^2
    H2_sq_diag = 2.0 * E * np.diag(H2_e).real + 2.0 * np.sum(H1_abs2, axis=1)
    E_sum2 = (E[:, None] + E[None, :]) ** 2

    Y1_e = U_y.conj().T @ Y1 @ U_y
    Y2_e = U_y.conj().T @ Y2 @ U_y
    Y1_abs2 = (Y1_e.real ** 2 + Y1_e.imag ** 2)
    Y2_diag = np.diag(Y2_e).real

    def fp(z: np.ndarray) -> np.ndarray:
        s = np.sqrt(z)
        return -4.0 * a_cut * kv(1, 2.0 * a_cut * s) / s

    def fpp(z: np.ndarray) -> np.ndarray:
        return 4.0 * a_cut * a_cut * kv(2, 2.0 * a_cut * np.sqrt(z)) / z

    def div_diff(za: np.ndarray, zb: np.ndarray) -> np.ndarray:
        dz = zb[None, :] - za[:, None]
        co = np.abs(dz) < 1e-11
        fpa = fp(za)[:, None]
        fpb = fp(zb)[None, :]
        # Exact Taylor midpoint f''((za+zb)/2) when coincident
        mid = 0.5 * (za[:, None] + zb[None, :])
        return np.where(co, fpp(mid), (fpb - fpa) / np.where(co, 1.0, dz))

    # Sum over k (weight 0.5 for twist-pair average over 0 and pi)
    g2_ferm = 0.0
    g2_ferm_static_part = 0.0
    g2_ferm_dotH_part = 0.0
    g2_scal = 0.0
    g2_q0_check = 0.0
    for k in ks:
        zh_a = k * k + z_h0
        zh_b = (k + q) * (k + q) + z_h0
        zy_a = k * k + z_y0
        zy_b = (k + q) * (k + q) + z_y0

        hh_h = div_diff(zh_a, zh_b)
        hh_y = div_diff(zy_a, zy_b)

        diag_h = 0.5 * float(np.dot(fp(zh_a), H2_sq_diag))
        side_h_stat = 0.5 * float(np.sum(hh_h * E_sum2 * H1_abs2))
        side_h_dot = 0.5 * (q * q) * float(np.sum(hh_h * H1_abs2))
        g2_ferm += 0.5 * (diag_h + side_h_stat + side_h_dot) / 8.0
        g2_ferm_static_part += 0.5 * (diag_h + side_h_stat) / 8.0
        g2_ferm_dotH_part += 0.5 * side_h_dot / 8.0

        diag_y = 0.5 * float(np.dot(fp(zy_a), Y2_diag))
        side_y = 0.5 * float(np.sum(hh_y * Y1_abs2))
        g2_scal += 0.5 * (diag_y + side_y)

        # Exact constant-perturbation (cos(0)=1) q=0 Hessian cancellation audit (factor 2 removes <cos^2>=1/2):
        hh_h0 = div_diff(zh_a, zh_a)
        hh_y0 = div_diff(zy_a, zy_a)
        g2_q0_check += 0.5 * (
            (2.0 * diag_h + float(np.sum(hh_h0 * E_sum2 * H1_abs2))) / 8.0
            - (2.0 * diag_y + float(np.sum(hh_y0 * Y1_abs2)))
        )

    vol5 = L_tau * vol4
    M_tt = (4.0 / (q * q * vol5)) * (g2_ferm - g2_scal)
    M_dotH_only = (4.0 / (q * q * vol5)) * g2_ferm_dotH_part
    M_stat_diff = (4.0 / (q * q * vol5)) * (g2_ferm_static_part - g2_scal)
    return {
        "M_TT_temporal": float(M_tt),
        "M_dotH_term": float(M_dotH_only),
        "M_H2_minus_Y_sideband_term": float(M_stat_diff),
        "static_q0_cancellation_err": float(g2_q0_check / vol5),
    }


def _direct_fourier_matrix_cross_check(
    mesh4: dict[str, Any],
    E_mat: np.ndarray,
    twist4: np.ndarray,
    L_tau: float,
    m_val: float,
    a_cut: float,
    eps_fd: float = 0.004,
) -> dict[str, float]:
    """
    Independent cross-check of _eval_temporal_tt_perturbation by explicitly assembling
    a truncated 3-harmonic (k_tau = -q, 0, +q) Hermitian matrix for D_5^dag D_5 and
    (-d_tau^2 + Y + m^2) at +/-eps_fd and diagonalizing directly with la.eigvalsh!
    """
    q = 2.0 * math.pi / L_tau
    E2 = E_mat @ E_mat
    Id4 = np.eye(4, dtype=np.float64)

    def einv_at(ep: float) -> np.ndarray:
        return Id4 - math.sinh(0.5 * ep) * E_mat + (math.cosh(0.5 * ep) - 1.0) * E2

    H0, _, _, Y0, _ = _build_4d_polar_slice_hamiltonian(mesh4, Id4, twist4, m_val)
    Hp, _, _, Yp, _ = _build_4d_polar_slice_hamiltonian(mesh4, einv_at(eps_fd), twist4, m_val)
    Hm, _, _, Ym, _ = _build_4d_polar_slice_hamiltonian(mesh4, einv_at(-eps_fd), twist4, m_val)
    H1 = (Hp - Hm) / (2.0 * eps_fd)
    H2 = (Hp + Hm - 2.0 * H0) / (eps_fd * eps_fd)
    Y1 = (Yp - Ym) / (2.0 * eps_fd)
    Y2 = (Yp + Ym - 2.0 * Y0) / (eps_fd * eps_fd)

    # Compare 3-harmonic truncated matrix (+/-eps_fd) against the exact 3-harmonic perturbation sum
    ks_3 = np.array([-q, 0.0, q], dtype=np.float64)
    nh = H0.shape[0]
    ny = Y0.shape[0]
    # Build 3-harmonic operator M_trunc(ep) using exact cos(q tau), sin(q tau), cos^2(q tau) couplings
    # On harmonics (-q, 0, +q):
    #   cos(q tau) couples (-q <-> 0) and (0 <-> +q) with 1/2
    #   q sin(q tau) couples (-q -> 0) with -i q/2 and (0 -> -q) with +i q/2? Wait:
    #   <k+q | sin(q tau) | k> = <k+q | (e^{iq tau} - e^{-iq tau})/(2i) | k> = 1/(2i) = -i/2!
    #   And cos^2(q tau) has diagonal 1/2 on all 3 modes (plus 1/4 coupling -q <-> +q, which is O(eps^2) off-diag -> O(eps^4) in trace!)
    def _eval_3harm(ep: float) -> float:
        Mh = np.zeros((3 * nh, 3 * nh), dtype=np.complex128)
        My = np.zeros((3 * ny, 3 * ny), dtype=np.complex128)
        H2_sq = H0 @ H2 + H2 @ H0 + 2.0 * (H1 @ H1)
        Vp_h = 0.5 * ep * (H0 @ H1 + H1 @ H0 - 1.0j * q * H1)
        Vp_y = 0.5 * ep * Y1
        for idx_k, kk in enumerate(ks_3):
            slh = slice(idx_k * nh, (idx_k + 1) * nh)
            sly = slice(idx_k * ny, (idx_k + 1) * ny)
            Mh[slh, slh] = (kk * kk) * np.eye(nh) + (H0 @ H0) + 0.25 * (ep * ep) * H2_sq
            My[sly, sly] = (kk * kk + m_val * m_val) * np.eye(ny) + Y0 + 0.25 * (ep * ep) * Y2
        for idx_k in (0, 1):
            s0h, s1h = slice(idx_k * nh, (idx_k + 1) * nh), slice((idx_k + 1) * nh, (idx_k + 2) * nh)
            Mh[s1h, s0h] = Vp_h
            Mh[s0h, s1h] = Vp_h.conj().T
            s0y, s1y = slice(idx_k * ny, (idx_k + 1) * ny), slice((idx_k + 1) * ny, (idx_k + 2) * ny)
            My[s1y, s0y] = Vp_y
            My[s0y, s1y] = Vp_y.conj().T
        Mh = 0.5 * (Mh + Mh.conj().T)
        My = 0.5 * (My + My.conj().T)
        eh = la.eigvalsh(Mh)
        ey = la.eigvalsh(My)
        return float(np.sum(s7n.smooth_k0(eh, a_cut))) / 8.0 - float(np.sum(s7n.smooth_k0(ey, a_cut)))

    # Direct FD second derivative of 3-harmonic truncated matrix
    g2_direct = (_eval_3harm(eps_fd) + _eval_3harm(-eps_fd)) / (eps_fd * eps_fd)

    # Analytic 3-harmonic perturbation formula (only pairs (-q,0) and (0,+q), i.e., 2 couplings)
    E, U_h = la.eigh(H0)
    lam, U_y = la.eigh(Y0)
    z_h0 = E * E
    z_y0 = np.maximum(lam, 0.0) + m_val * m_val
    H1_e = U_h.conj().T @ H1 @ U_h
    H2_e = U_h.conj().T @ H2 @ U_h
    H1_abs2 = (H1_e.real ** 2 + H1_e.imag ** 2)
    H2_sq_diag = 2.0 * E * np.diag(H2_e).real + 2.0 * np.sum(H1_abs2, axis=1)
    E_sum2 = (E[:, None] + E[None, :]) ** 2
    Y1_e = U_y.conj().T @ Y1 @ U_y
    Y2_e = U_y.conj().T @ Y2 @ U_y
    Y1_abs2 = (Y1_e.real ** 2 + Y1_e.imag ** 2)
    Y2_diag = np.diag(Y2_e).real

    def fp(z: np.ndarray) -> np.ndarray:
        s = np.sqrt(z)
        return -4.0 * a_cut * kv(1, 2.0 * a_cut * s) / s

    def fpp(z: np.ndarray) -> np.ndarray:
        return 4.0 * a_cut * a_cut * kv(2, 2.0 * a_cut * np.sqrt(z)) / z

    def div_diff(za: np.ndarray, zb: np.ndarray) -> np.ndarray:
        dz = zb[None, :] - za[:, None]
        co = np.abs(dz) < 1e-11
        mid = 0.5 * (za[:, None] + zb[None, :])
        return np.where(co, fpp(mid), (fp(zb)[None, :] - fp(za)[:, None]) / np.where(co, 1.0, dz))

    g2_ana = 0.0
    for kk in ks_3:
        g2_ana += (0.5 * float(np.dot(fp(kk * kk + z_h0), H2_sq_diag))) / 8.0 - 0.5 * float(np.dot(fp(kk * kk + z_y0), Y2_diag))
    # Two adjacent pairs: (-q, 0) and (0, +q), each appearing twice in sum_{a,b} (forward + backward)
    for k0_p, k1_p in ((-q, 0.0), (0.0, q)):
        hh_h = div_diff(k0_p * k0_p + z_h0, k1_p * k1_p + z_h0)
        hh_y = div_diff(k0_p * k0_p + z_y0, k1_p * k1_p + z_y0)
        g2_ana += (2.0 * 0.25 * float(np.sum(hh_h * (E_sum2 + q * q) * H1_abs2))) / 8.0 - 2.0 * 0.25 * float(np.sum(hh_y * Y1_abs2))

    rel_err = abs(g2_direct - g2_ana) / max(abs(g2_ana), 1e-30)
    return {"g2_direct_3harm": float(g2_direct), "g2_analytic_3harm": float(g2_ana), "rel_err": float(rel_err)}


def run_gate3_square_and_polar(mesh144: dict[str, Any], edge144: dict[str, Any]) -> dict[str, Any]:
    # --- 3A(i). Normal_Square obstruction check on N=144_s0 ---
    Id5 = np.eye(5, dtype=np.float64)
    asm_fl = assemble_p1_and_scalars(mesh144, edge144, lambda X: np.broadcast_to(Id5, (len(X), 5, 5)).copy(), lambda X: np.ones(len(X)), None)
    Y_fl = build_twisted_matrices(asm_fl, np.zeros(5, dtype=np.float64))["Y_orig"]
    eigs_fl = la.eigvalsh(Y_fl)
    min_gap_144 = float(np.min(np.diff(eigs_fl)))

    # --- 3A(ii). Unique_Path obstruction check on 144-site Voronoi graph ---
    p58_data = json.loads((ROOT / "research" / "substructure_gates" / "results" / "probe58h2b_resolution_screen_results.json").read_text())
    pts_vor = np.asarray(p58_data["payload"]["by_N"]["144"]["p58_vision_s0"]["fresh_box_32_rows"]["+0.000"]["pts_frac"], dtype=np.float64)
    L_vor = np.full(5, float(len(pts_vor)) ** 0.2)
    back = eng.VoronoiFVMOpticalBackend(ell_wilson=1.0, r_W=1.0, allow_provisional_ops=True)
    g_vor = back.prepare_graph(pts_vor * L_vor, L_vor)
    pv = g_vor.payload
    nv_vor = len(pv["cell_vol"])
    i_v, j_v, w_v = pv["i"], pv["j"], pv["n_wrap"]
    g_vec = pv["flux"] / (2.0 * np.sqrt(pv["cell_vol"][i_v] * pv["cell_vol"][j_v]))[:, None]
    direct_set: set[tuple[int, int, tuple[int, ...]]] = set()
    adj_v: list[list[tuple[int, tuple[int, ...], np.ndarray]]] = [[] for _ in range(nv_vor)]
    for a, b, ww, gv in zip(i_v, j_v, w_v, g_vec):
        ia, ib = int(a), int(b)
        tw = tuple(int(c) for c in ww)
        mtw = tuple(-int(c) for c in ww)
        direct_set.add((ia, ib, tw))
        direct_set.add((ib, ia, mtw))
        adj_v[ia].append((ib, tw, gv))
        adj_v[ib].append((ia, mtw, -gv))
    counts_2hop: dict[tuple[int, int, tuple[int, ...]], int] = {}
    unique_b2: dict[tuple[int, int, tuple[int, ...]], float] = {}
    for mid in range(nv_vor):
        for u, wu, gu in adj_v[mid]:
            for v_n, wv, gv in adj_v[mid]:
                if u == v_n:
                    continue
                tot_w = tuple(wv[k] - wu[k] for k in range(5))
                key = (u, v_n, tot_w)
                if key in direct_set:
                    continue
                c_prev = counts_2hop.get(key, 0) + 1
                counts_2hop[key] = c_prev
                if c_prev == 1:
                    # Oriented path u -> mid -> v_n: g_{mid,u} = -gu, g_{v_n,mid} = gv
                    b2 = float(np.dot(gu, gu) * np.dot(gv, gv) - np.dot(gu, gv) ** 2)
                    unique_b2[key] = max(0.0, b2)
                elif key in unique_b2:
                    del unique_b2[key]
    b2_vals = np.array(list(unique_b2.values()), dtype=np.float64)
    n_noncol = int(np.sum(b2_vals > 1e-20))
    rms_spin_floor = float(math.sqrt(float(np.sum(b2_vals)) / float(nv_vor)))

    # --- 3B. Polar_Slice on 4D S7N N=96 mesh: unitarity, graph-distance tail decay, & temporal vs spatial TT ---
    L4 = np.array([8.0, 3.0, 3.0, 3.0], dtype=np.float64)
    pts4 = s7n.make_relaxed_4d_points(96, L4, 7310000, n_lloyd=8)
    mesh4 = s7n.build_periodic_nd_delaunay(pts4, L4)
    vol4 = float(mesh4["volume"])
    Id4 = np.eye(4, dtype=np.float64)
    tw4_ap = np.pi * np.ones(4, dtype=np.float64)

    # Graph-distance locality tail decay across m = 0.2, 0.8, 1.6
    tail_audit: dict[str, Any] = {}
    for m_val in (0.2, 0.8, 1.6):
        H0, F0, _, Y0, adj4 = _build_4d_polar_slice_hamiltonian(mesh4, Id4, tw4_ap, m_val)
        n4 = int(mesh4["n_sites"])
        X0 = np.kron(Y0 + m_val * m_val * np.eye(n4), np.eye(4))
        sq_err = float(np.max(np.abs(F0.conj().T @ F0 - X0)))
        E_h, R_h = la.eigh(H0)
        U_t = (R_h * np.exp(-0.731j * E_h)) @ R_h.conj().T
        unit_err = float(np.max(np.abs(U_t.conj().T @ U_t - np.eye(8 * n4))))
        e_y = la.eigvalsh(Y0)
        stat_cancel = abs(float(np.sum(s7n.smooth_k0(E_h * E_h, 0.9))) / 8.0 - float(np.sum(s7n.smooth_k0(e_y + m_val * m_val, 0.9)))) / float(n4)
        dist = _graph_distances(adj4)
        F_blk = F0.reshape(n4, 4, n4, 4).transpose(0, 2, 1, 3)
        blk_norm2 = np.sum(F_blk.real ** 2 + F_blk.imag ** 2, axis=(2, 3))
        tot_norm = math.sqrt(float(np.sum(blk_norm2)))
        by_dist = {}
        for d_hop in range(int(np.max(dist)) + 1):
            by_dist[f"d_{d_hop}"] = float(math.sqrt(float(np.sum(blk_norm2[dist == d_hop]))) / tot_norm)
        tail_audit[f"m{m_val:.1f}"] = {
            "FdagF_minus_X_max": sq_err,
            "unitarity_err": unit_err,
            "static_SmoothK0_cancel": float(stat_cancel),
            "off_neighbor_frob_frac": float(math.sqrt(float(np.sum(blk_norm2[dist > 1]))) / tot_norm),
            "frob_frac_by_graph_dist": by_dist,
        }

    # Truncation cross-check: validates analytic perturbation formula against direct eigvalsh of 3-harmonic truncation
    E4_plus = np.diag([0.0, 1.0, -1.0, 0.0])
    E4_cross = np.zeros((4, 4), dtype=np.float64)
    E4_cross[1, 2] = E4_cross[2, 1] = 1.0
    L_tau = 6.0
    a_test, m_test = 1.4, 0.8
    cross_chk = _direct_fourier_matrix_cross_check(mesh4, E4_plus, tw4_ap, L_tau, m_test, a_test, eps_fd=0.004)
    cross_chk["scope_note"] = "Validates the O(eps^2) trace expansion against direct eigvalsh of the same 3-harmonic FD truncation."

    # Temporal-TT (+ and ×) response normalized against BOTH infinite-volume T_inf AND exact matched finite-torus
    # continuum T_tor_23 on Ls = [L_tau=6.0, L_x0=8.0, L_x1=3.0, L_x2=3.0, L_x3=3.0], tw_perp = (pi, pi, pi, pi)!
    T_inf_5d = s8n.continuum_infinite_q(5, m_test, a_test, 2.0 * math.pi / L_tau)["T_inf"]
    Ls_temp = np.array([L_tau, L4[0], L4[1], L4[2], L4[3]], dtype=np.float64)
    T_tor_temp = continuum_general_torus_5d(Ls_temp, (math.pi, math.pi, math.pi, math.pi), m_test, a_test, q_mult=1, long_twist_mode="pair")["T_tor_23"]
    eps_fd = 0.004
    temporal_tt: dict[str, Any] = {
        "L_tau": L_tau,
        "Ls_5d_temporal": [float(x) for x in Ls_temp],
        "a_cut": a_test,
        "m_val": m_test,
        "T_inf_5d": float(T_inf_5d),
        "T_tor_matched_5d": float(T_tor_temp),
    }
    H0_ref, _, _, Y0_ref, _ = _build_4d_polar_slice_hamiltonian(mesh4, Id4, tw4_ap, m_test, use_identity_polar=False)
    for ctrl_name, use_id, freeze_w in (
        ("polar_P", False, False),
        ("polar_P_frozen_W", False, True),
        ("identity_P_control", True, False),
    ):
        ch_res: dict[str, Any] = {}
        yw_ov = Y0_ref if freeze_w else None
        for ch_name, E_mat in (("TT_plus", E4_plus), ("TT_cross", E4_cross)):
            E2 = E_mat @ E_mat
            einv_p = Id4 - math.sinh(0.5 * eps_fd) * E_mat + (math.cosh(0.5 * eps_fd) - 1.0) * E2
            einv_m = Id4 + math.sinh(0.5 * eps_fd) * E_mat + (math.cosh(0.5 * eps_fd) - 1.0) * E2
            H0, _, _, Y0, _ = _build_4d_polar_slice_hamiltonian(mesh4, Id4, tw4_ap, m_test, use_identity_polar=use_id, Y_wilson_override=yw_ov)
            Hp, _, _, Yp, _ = _build_4d_polar_slice_hamiltonian(mesh4, einv_p, tw4_ap, m_test, use_identity_polar=use_id, Y_wilson_override=yw_ov)
            Hm, _, _, Ym, _ = _build_4d_polar_slice_hamiltonian(mesh4, einv_m, tw4_ap, m_test, use_identity_polar=use_id, Y_wilson_override=yw_ov)
            H1 = (Hp - Hm) / (2.0 * eps_fd)
            H2 = (Hp + Hm - 2.0 * H0) / (eps_fd * eps_fd)
            Y1 = (Yp - Ym) / (2.0 * eps_fd)
            Y2 = (Yp + Ym - 2.0 * Y0) / (eps_fd * eps_fd)
            out_t = _eval_temporal_tt_perturbation(H0, H1, H2, Y0, Y1, Y2, L_tau, vol4, m_test, a_test, q_mult=1)
            out_t["M_over_T_inf_5d"] = float(out_t["M_TT_temporal"] / T_inf_5d)
            out_t["M_over_T_tor_matched_5d"] = float(out_t["M_TT_temporal"] / T_tor_temp)
            ch_res[ch_name] = out_t
        ch_res["TTx_over_TTp"] = float(ch_res["TT_cross"]["M_TT_temporal"] / ch_res["TT_plus"]["M_TT_temporal"])
        temporal_tt[ctrl_name] = ch_res

    # Separate Euclidean P1 + Y^edge spatial-TT reference on the exact same 4D N=96 mesh
    # (NOTE: this is a separate Euclidean P1+Y^edge operator at q_sp = 2pi/8 with antiperiodic x_0 twist,
    # NOT a spatially curved completion of Polar_Slice!)
    edge4 = precompute_lifted_edges(mesh4)
    q_sp = 2.0 * math.pi / float(L4[0])
    q_vec4 = np.array([q_sp, 0.0, 0.0, 0.0], dtype=np.float64)
    T_inf_5d_sp = s8n.continuum_infinite_q(5, m_test, a_test, q_sp)["T_inf"]
    Ls_sp = np.array([L4[0], L4[1], L4[2], L4[3], L_tau], dtype=np.float64)
    T_tor_sp_0 = continuum_general_torus_5d(Ls_sp, (math.pi, math.pi, math.pi, 0.0), m_test, a_test, q_mult=1, long_twist_mode="ap")["T_tor_12"]
    T_tor_sp_pi = continuum_general_torus_5d(Ls_sp, (math.pi, math.pi, math.pi, math.pi), m_test, a_test, q_mult=1, long_twist_mode="ap")["T_tor_12"]
    T_tor_sp = 0.5 * (T_tor_sp_0 + T_tor_sp_pi)
    spatial_ref: dict[str, Any] = {
        "scope_note": "Separate Euclidean P1+Y^edge spatial-TT benchmark on the same 4D N=96 mesh (q_sp=2pi/8, ap x_0 twist); NOT a spatially varying curved Polar_Slice Hamiltonian.",
        "q_spatial": float(q_sp),
        "T_inf_5d_qsp": float(T_inf_5d_sp),
        "T_tor_matched_5d_qsp": float(T_tor_sp),
    }
    k_max_s = int(math.ceil(34.0 * L_tau / (2.0 * a_test * math.pi))) + 4
    ks_s = np.arange(-k_max_s, k_max_s + 1, dtype=np.float64) * (math.pi / L_tau)
    eps_sp = 0.002
    for ch_name, E_mat in (("TT_plus", E4_plus), ("TT_cross", E4_cross)):
        g_orig, g_edge = 0.0, 0.0
        for sgn in (-1.0, 1.0):
            ef, sf, of, _ = make_tt_general_geometry(4, E_mat, sgn * eps_sp, q_vec4)
            asm4 = assemble_p1_and_scalars(mesh4, edge4, ef, sf, of, n_sub=2)
            mats4 = build_twisted_matrices(asm4, tw4_ap)
            ef4 = la.eigvalsh(mats4["X"])
            eo4 = la.eigvalsh(mats4["Y_orig"])
            ee4 = la.eigvalsh(mats4["Y_edge"])
            for k in ks_s:
                sh = k * k + m_test * m_test
                fx = float(np.sum(s7n.smooth_k0(sh + ef4, a_test))) / 4.0
                g_orig += 0.5 * (fx - float(np.sum(s7n.smooth_k0(sh + eo4, a_test))))
                g_edge += 0.5 * (fx - float(np.sum(s7n.smooth_k0(sh + ee4, a_test))))
        norm_sp = 4.0 / (eps_sp * eps_sp * q_sp * q_sp * L_tau * vol4)
        spatial_ref[ch_name] = {
            "M_P1_orig": float(g_orig * norm_sp),
            "M_P1_edge": float(g_edge * norm_sp),
            "M_P1_edge_over_T_inf_5d": float(g_edge * norm_sp / T_inf_5d_sp),
            "M_P1_edge_over_T_tor_matched_5d": float(g_edge * norm_sp / T_tor_sp),
        }
    spatial_ref["TTx_over_TTp_orig"] = float(spatial_ref["TT_cross"]["M_P1_orig"] / spatial_ref["TT_plus"]["M_P1_orig"])
    spatial_ref["TTx_over_TTp_edge"] = float(spatial_ref["TT_cross"]["M_P1_edge"] / spatial_ref["TT_plus"]["M_P1_edge"])

    return {
        "gate3A_normal_square_min_eig_gap_N144": min_gap_144,
        "gate3A_unique_path_voronoi_144": {
            "scope_note": "Twist-averaged RMS spin-variance lower bound for the one-hop face-flux ansatz; distinct winding contributions can interfere at a single fixed twist.",
            "n_sites": nv_vor,
            "n_links": int(len(i_v)),
            "n_unique_2hop_no_direct": int(len(b2_vals)),
            "n_noncollinear": n_noncol,
            "max_b": float(math.sqrt(float(np.max(b2_vals)))),
            "twist_averaged_rms_spin_variance_floor": rms_spin_floor,
        },
        "gate3B_polar_slice_locality_and_unitarity": tail_audit,
        "gate3B_3harm_truncation_crosscheck": cross_chk,
        "gate3B_polar_slice_temporal_tt": temporal_tt,
        "gate3B_separate_euclidean_p1_edge_spatial_ref": spatial_ref,
    }


# ==============================================================================
# Main Driver
# ==============================================================================

def main() -> None:
    t0 = time.time()
    print("=== Sprint 9 — Track S9N-edge: Edge-Closed Y^edge & Polar-Slice Kill-Screen ===", flush=True)
    a_m_pairs = [(1.4, 0.8), (0.6, 0.8), (1.0, 1.6)]
    Ls5 = np.array([6.0, 2.8, 2.8, 2.8, 2.8], dtype=np.float64)

    # Build the 5 matched S8N 5D meshes (exact same seeds & 6-step Delaunay-star smoothing!)
    specs = [
        ("N144_s0", 144, 8100001, True, True, True),
        ("N144_s1", 144, 8100002, False, False, False),
        ("N240_s0", 240, 8100003, True, True, False),
        ("N240_s1", 240, 8100004, False, False, False),
        ("N320_s0", 320, 8100005, True, True, False),
    ]
    meshes: dict[str, tuple[dict[str, Any], dict[str, Any]]] = {}
    for label, n_s, seed, _, _, _ in specs:
        rng = _make_rng(seed)
        _, m = s8n.make_relaxed_5d_points(rng.random((n_s, 5)) * Ls5[None, :], Ls5, n_lloyd=6)
        ei = precompute_lifted_edges(m)
        meshes[label] = (m, ei)
        print(f"  Built {label}: N={n_s}, simplices={m['n_simplices']}, lifted_edges={ei['n_lifted']} ({time.time()-t0:.1f}s)", flush=True)

    # Gate 1
    m144, e144 = meshes["N144_s0"]
    print("\n--- Gate 1: SO(5) Covariance, Curved Positivity, 1D & 2D Curved-Connection DIFF ---", flush=True)
    g1 = run_gate1_validity(m144, e144, a_m_pairs)
    s_so5 = g1["gate1A_local_so5_frame_covariance"]
    print(f"  1A SO(5) cov (n_sub=2): X={s_so5['n_sub_2']['X_spec_max_abs_diff']:.2e}, Y_edge={s_so5['n_sub_2']['Y_edge_spec_max_abs_diff']:.2e}, Y_unclosed(FAIL)={s_so5['n_sub_2']['Y_unclosed_must_fail_max_abs_diff']:.2e}", flush=True)
    print(f"  1A SO(5) cov (n_sub=4): X={s_so5['n_sub_4']['X_spec_max_abs_diff']:.2e}, Y_edge={s_so5['n_sub_4']['Y_edge_spec_max_abs_diff']:.2e}", flush=True)
    for r in g1["gate1B_curved_positivity_no_ghost"]:
        print(f"  1B Positivity {r['case']:20s}: tors={r['cartan_torsion']:.1e}, min_nz_edge={r['min_nz_eig_Y_edge']:.4f}, min_gen={r['min_gen_eig_Yedge_over_Yorig']:.4f}, pos={r['positive_definite_on_complement']}", flush=True)
    d2 = g1["gate1C_2d_curved_connection_diff_ward"]
    print(f"  1C 2D DIFF (tors={d2['cartan_torsion_2d_diff_eps002']:.2e}, max|om|={d2['max_omega_2d_diff_eps002']:.4f}):", flush=True)
    for tag_m in ("frozen_eps0.002", "comoving_eps0.002", "comoving_eps0.001"):
        r_am = d2[tag_m]["by_am"]["a1.40_m0.80"]
        print(f"    {tag_m:18s}: orig={r_am['M_P1_orig']:+.3e}, edge={r_am['M_P1_edge']:+.3e}, unclosed={r_am['M_P1_unclosed']:+.3e}, edge/B={r_am['ratio_edge_over_B']:.2e}", flush=True)

    # Gate 2A: Refinement ladder (q1 on all 5, q2 on s0 at 144/240/320)
    print("\n--- Gate 2A: 5D Refinement Ladder (q1 & q2, Orig & Swap Twists, Extra TT, Controls) ---", flush=True)
    ladder: dict[str, Any] = {}
    for label, _, _, do_q2, do_extra, do_ctrl in specs:
        m, ei = meshes[label]
        out_q1 = measure_edge_5d_ladder_entry(m, ei, a_m_pairs, q_mult=1, include_extra_tt=do_extra, include_controls=do_ctrl)
        ladder[f"{label}_q1"] = out_q1
        tw_o = out_q1["tw_sets"]["orig_tw"]
        tw_s = out_q1["tw_sets"]["swap_tw"]
        tag = "a1.40_m0.80"
        print(
            f"  {label} q1 (a1.4,m0.8) orig_tw: TT+={tw_o['TT_plus'][tag]['edge']:.4f}, TT×={tw_o['TT_cross'][tag]['edge']:.4f} "
            f"(x/+={tw_o['TTx_over_TTp'][tag]['edge']:.6f}), CONF_froz={tw_o['CONF_froz'][tag]['edge']:.4f}, CONF_comp={tw_o['CONF_comp'][tag]['edge']:.4f} "
            f"| swap_tw: TT+={tw_s['TT_plus'][tag]['edge']:.4f}, x/+={tw_s['TTx_over_TTp'][tag]['edge']:.6f} ({time.time()-t0:.1f}s)",
            flush=True,
        )
        if do_q2:
            out_q2 = measure_edge_5d_ladder_entry(m, ei, a_m_pairs, q_mult=2, include_extra_tt=False, include_controls=False)
            ladder[f"{label}_q2"] = out_q2
            q2o = out_q2["tw_sets"]["orig_tw"]
            q2s = out_q2["tw_sets"]["swap_tw"]
            print(
                f"  {label} q2 (a1.4,m0.8): orig_tw TT+={q2o['TT_plus'][tag]['edge']:+.4f} (x/+={q2o['TTx_over_TTp'][tag]['edge']:.5f}) "
                f"| swap_tw TT+={q2s['TT_plus'][tag]['edge']:+.4f} (x/+={q2s['TTx_over_TTp'][tag]['edge']:.5f}) ({time.time()-t0:.1f}s)",
                flush=True,
            )

    # Gate 2B: Newtonian 5D (phi, psi) Hessian + Prescribed incremental centroid response on N144_s0 and N240_s0
    print("\n--- Gate 2B: Full 5D Newtonian (phi, psi) Einstein Gear & Prescribed Incremental Centroid Response ---", flush=True)
    g2b: dict[str, Any] = {}
    for label in ("N144_s0", "N240_s0"):
        m, ei = meshes[label]
        g2b[label] = run_gate2_newtonian_and_elastic(m, ei, a_m_pairs)
        el = g2b[label]["incremental_centroid_response"]
        nh = g2b[label]["newtonian_5d_hessian"]["modes"]
        tag = "a1.40_m0.80"
        print(
            f"  {label}: b_incr={el['b_incr_mean']:.4f}, CONF_incr(edge)={el['CONF_over_C_incremental'][tag]['edge']:.4f} "
            f"| Newt(cont={nh['frozen'][tag]['continuum_tor']['gamma_5d_tor']:.4f}): "
            f"froz={nh['frozen'][tag]['edge']['gamma_5d']:.4f}, "
            f"incr={nh['incremental_centroid'][tag]['edge']['gamma_5d']:.4f} (T={nh['incremental_centroid'][tag]['edge']['T_imp_over_T_tor']:.3f},C={nh['incremental_centroid'][tag]['edge']['C_imp_over_C_tor']:.3f}), "
            f"comp={nh['compensated'][tag]['edge']['gamma_5d']:.4f} (T={nh['compensated'][tag]['edge']['T_imp_over_T_tor']:.3f},C={nh['compensated'][tag]['edge']['C_imp_over_C_tor']:.3f}) ({time.time()-t0:.1f}s)",
            flush=True,
        )

    # Gate 3: Square no-gos & Polar-Slice real-time temporal-TT screen
    print("\n--- Gate 3: Square No-Gos & Polar-Slice Real-Time Temporal-TT Screen ---", flush=True)
    g3 = run_gate3_square_and_polar(m144, e144)
    print(f"  3A Normal_Square min_gap={g3['gate3A_normal_square_min_eig_gap_N144']:.6f} | Unique_Path noncol={g3['gate3A_unique_path_voronoi_144']['n_noncollinear']}, tw_avg_rms_floor={g3['gate3A_unique_path_voronoi_144']['twist_averaged_rms_spin_variance_floor']:.6f}", flush=True)
    print(f"  3B 3-harm trunc cross-check rel_err={g3['gate3B_3harm_truncation_crosscheck']['rel_err']:.2e}", flush=True)
    pt = g3["gate3B_polar_slice_temporal_tt"]
    sp = g3["gate3B_separate_euclidean_p1_edge_spatial_ref"]
    print(f"  3B Temporal TT polar_P : TT+/Ttor={pt['polar_P']['TT_plus']['M_over_T_tor_matched_5d']:.4f} (Tinf={pt['polar_P']['TT_plus']['M_over_T_inf_5d']:.4f}), TTx/Ttor={pt['polar_P']['TT_cross']['M_over_T_tor_matched_5d']:.4f}, x/+={pt['polar_P']['TTx_over_TTp']:.5f}, q0_err={pt['polar_P']['TT_plus']['static_q0_cancellation_err']:.2e}", flush=True)
    print(f"  3B Temporal TT froz_W  : TT+/Ttor={pt['polar_P_frozen_W']['TT_plus']['M_over_T_tor_matched_5d']:.4f}, TTx/Ttor={pt['polar_P_frozen_W']['TT_cross']['M_over_T_tor_matched_5d']:.4f}, x/+={pt['polar_P_frozen_W']['TTx_over_TTp']:.5f}", flush=True)
    print(f"  3B Temporal TT P=I ctrl: TT+/Ttor={pt['identity_P_control']['TT_plus']['M_over_T_tor_matched_5d']:.4f}, TTx/Ttor={pt['identity_P_control']['TT_cross']['M_over_T_tor_matched_5d']:.4f}, x/+={pt['identity_P_control']['TTx_over_TTp']:.5f}", flush=True)
    print(f"  3B Sep. P1+Y^e Spatial : TT+/Ttor={sp['TT_plus']['M_P1_edge_over_T_tor_matched_5d']:.4f}, TTx/Ttor={sp['TT_cross']['M_P1_edge_over_T_tor_matched_5d']:.4f}, x/+={sp['TTx_over_TTp_edge']:.5f}", flush=True)

    wall = float(time.time() - t0)
    payload = {
        "experiment": "S9N_edge_closed_p1_and_polar_gravity",
        "wall_seconds": wall,
        "rng_seed_audit": {
            "n_total_rng_seeds": len(_USED_SEEDS),
            "n_unique_rng_seeds": len(set(_USED_SEEDS)),
            "all_rng_seeds_unique": len(_USED_SEEDS) == len(set(_USED_SEEDS)),
        },
        "scope_boundary": (
            "Tier-1 Euclidean & 4D+1 static-slice neutral gravity kill-screen for the covariantly "
            "edge-closed scalar partner Y^edge of P1 and the non-normal Polar_Slice square Hamiltonian. "
            "Tests genuinely non-Abelian local SO(5) frame covariance (R_12 @ R_23), sampled Euclidean "
            "curved positivity (not general Lorentzian ghost freedom; periodic warp A_0 cos(q x_0) is "
            "not AdS_5), 1D and 2D curved-connection DIFF cancellation, 5D refinement across N=144..320 "
            "with matched finite-torus benchmarks for both original and switched twists (including TT_34 "
            "and TT_23), 5D Newtonian (phi, psi) metric Hessian under frozen/compensated/prescribed-incremental "
            "centroid laws (not an independently derived global energy minimum), twist-averaged square no-go "
            "bounds, and Polar_Slice temporal-TT polarization splitting alongside a separate Euclidean P1+Y^edge "
            "spatial benchmark. Does not establish full continuum Einstein recovery or 0PN free fall."
        ),
        "gate1_validity": g1,
        "gate2A_5d_refinement_ladder": ladder,
        "gate2B_newtonian_and_elastic": g2b,
        "gate3_square_and_polar": g3,
    }
    RESULT_PATH.parent.mkdir(parents=True, exist_ok=True)
    RESULT_PATH.write_text(json.dumps(payload, indent=2) + "\n")
    print(f"\nWrote {RESULT_PATH} in {wall:.1f}s", flush=True)


if __name__ == "__main__":
    main()
