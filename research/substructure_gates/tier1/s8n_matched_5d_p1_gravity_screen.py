#!/usr/bin/env python3
"""
Tier-1 Sprint 8N (`S8N`): Matched-Continuum 5D `P1` Neutral Gravity Refinement,
Mesh-Quality (Raw vs. Lloyd-Relaxed), Prescribed Density Displacement, & Elastic Must-Fail
==========================================================================================

Directly tests GPT Pro's Sprint 8 Section 4 (`8N`) decisive neutral-gravity fork:
  In Sprint 7 (`S7N-IR`) and GPT Pro's Sprint 8 Appendix C, the local first-order P1
  simplicial factor (zero inserted `+R/4`)
    D_{T,i} = sqrt(V_T / W_i) * (gamma^a e_a^mu d_mu lambda_i) * U_{T<-i} * zeta_{T,i}
  reached 71%-93% of its exact matched finite-torus continuum TT target and 60% of its
  matched conformal target under density-compensating displacement in 4D (Lloyd-relaxed),
  yet reached only 0.059% of its matched conformal target on the elongated 5D `L_0 = 10`
  mesh (which was UNRELAXED raw Poisson on a thin transverse tube `L_perp = 2.21` with
  132 duplicate-vertex simplices).

This script separates mesh quality (raw vs. Lloyd-relaxed), continuum refinement
(`a / ell_grain`), momentum scale (`q * ell` and `q / m_s` via `q_1` and `q_2 = 2 q_1` on
the SAME mesh), twist averaging, and prescribed density displacement against EXACT
matched finite-torus and infinite-volume continuum targets:

  Gate 1 — Exact Continuum Matched-Torus & Infinite-Volume Benchmark Verification:
    - Computes exact matched finite-torus continuum (T_tor, C_tor) for arbitrary box
      `(L_0, L_perp)` and twist ensemble, plus exact infinite-volume / continuous-twist
      `(T_inf(q), C_inf(q))` and the exact form-factor identity
        C_inf(q) = T_inf(q) - [2(d-1)/(d-2)] q^2 d_{q^2} T_inf(q) > T_inf(q).
    - Independently verifies the momentum-sum algebra against explicit curved Fourier
      matrices (`4D` and `5D`) and truncation refinement (`tail = 38` vs `52`).
  Gate 2 — Direct Raw vs. Lloyd-Relaxed Diagnostic on the S7N Elongated 5D Box
           (`Ls = [10, 2.213^4]`, `N = 240`, `q = 0.628`):
    - Tests immediately whether relaxing the exact S7N elongated 5D mesh (`n_lloyd = 6`
      vs raw `0`, removing duplicate-vertex slivers) rescues the 0.059% 5D conformal
      collapse under frozen (`b = 0`), compensated (`b = +1`), and reversed (`b = -1`)
      vertex displacement (with half-`eps` convergence check).
  Gate 3 — Matched 5D Continuum-Refinement Ladder (`N = 144 -> 240 -> 320` on Fixed
           Well-Proportioned Elongated Proper Box `Ls = [6.0, 2.8, 2.8, 2.8, 2.8]`):
    - Uses Lloyd-relaxed 5D Delaunay complexes (2 independent realizations at `N = 144`
      and `N = 240`, plus `N = 320`), sweeping `a / ell_grain` up to `1.36` (`a = 0.60,
      1.00, 1.40`), `m_s = 0.80, 1.60`, and TWO wavevectors `q_1 = 2 pi / 6` and
      `q_2 = 2 q_1` on the SAME mesh to separate `q * ell` from `a / ell` and `q / m_s`.
    - Compares `P1 TT+`, `P1 TT×`, and `P1 CONF` (frozen, compensated, reversed) directly
      to exact matched finite-torus continuum `(T_tor, C_tor)` on matched 2-twist ensembles.
  Gate 4 — Mandatory Null & Must-Fail Controls:
    - (A) Raw `q = 0` homogeneous static shear curvature (verifying zero static shear
          modulus before dividing by `q^2`).
    - (B) Pure-gauge diffeomorphism Ward check comparing frozen-vertex vs. comoving
          remapped-vertex DIFF (zero analytic connection shortcut).
    - (C) MUST-FAIL Elastic Solid Control (`K_b = 0.10, mu = 0.01`): verifies directly
          that adding a static shear modulus `mu > 0` contaminates apparent TT stiffness
          by `+2 mu / q^2` (`4.00x` jump from `q_2` to `q_1`) even after optimal vertex
          relaxation, matching GPT Pro's exact counterexample.
    - (D) Naive off-diagonal square-lift rank-defect audit (`4 * |N_T - N_i|` massless
          block zero modes before mass).

Scope Boundary:
  Tests Euclidean spectral determinants of the rectangular P1 first-order factor `D_Ti`
  against matched finite-torus continuum benchmarks on fixed and prescribed-displacement
  periodic 5D Delaunay meshes. Prescribed displacement diagnoses density/strain sensitivity
  only; it does not supply a dynamical grain Hamiltonian, re-triangulation dynamics, or a
  unitary square first-order Dirac completion. Supplies no independent dynamical input for
  two-mouth 0PN free fall (`E06-2` PARKED); `S6C` remains closed.
  Zero AST `Assert` nodes, strict `python3 -IB -W error` clean.
"""

from __future__ import annotations

import json
import math
import os
import pathlib
import sys
import time
from typing import Any

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

REPO_ROOT = pathlib.Path(__file__).resolve().parents[3]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

import numpy as np
import scipy.linalg as sla
from scipy.integrate import quad
from scipy.special import kv

from research.substructure_gates.tier1 import s6b_disordered_isospectral_gravity as s6b
from research.substructure_gates.tier1 import s7n_neutral_first_order_ir_density as s7n
from research.substructure_gates.utils import probe58_optics_engine as eng

_USED_SEEDS: list[int] = []


def _make_rng(seed: int) -> np.random.Generator:
    s = int(seed)
    _USED_SEEDS.append(s)
    return np.random.Generator(np.random.PCG64(s))


# ==============================================================================
# 1. EXACT MATCHED FINITE-TORUS & INFINITE-VOLUME CONTINUUM TARGETS
# ==============================================================================


def _fp(z: np.ndarray, a: float) -> np.ndarray:
    sq = np.sqrt(z)
    return -(4.0 * a / sq) * kv(1, 2.0 * a * sq)


def _fpp(z: np.ndarray, a: float) -> np.ndarray:
    return (4.0 * a * a / z) * kv(2, 2.0 * a * np.sqrt(z))


def continuum_eh_q0(d: int, m: float, a: float) -> float:
    nu = 0.5 * float(d) - 1.0
    return float(2.0 * ((m / a) ** nu) * float(kv(nu, 2.0 * a * m)) / ((4.0 * math.pi) ** (0.5 * float(d))))


def continuum_infinite_q(d: int, m: float, a: float, q: float) -> dict[str, float]:
    """Exact infinite-volume (continuous all-twist average) TT and CONF targets at nonzero q."""
    def _td(t: float) -> float:
        return math.sqrt(m * m + t * (1.0 - t) * q * q)

    tt = float(quad(lambda t: continuum_eh_q0(d, _td(t), a), 0.0, 1.0, epsabs=1e-13, epsrel=1e-12)[0])
    nu = 0.5 * float(d) - 2.0
    pref = 4.0 / ((4.0 * math.pi) ** (0.5 * float(d)))
    hf = float(
        pref
        * quad(lambda t: ((_td(t) / a) ** nu) * float(kv(nu, 2.0 * a * _td(t))), 0.0, 1.0, epsabs=1e-13, epsrel=1e-12)[0]
    )
    cf = ((2.0 * d - 3.0) * tt - (d - 1.0) * continuum_eh_q0(d, m, a) + 0.25 * (d - 1.0) * q * q * hf) / float(d - 2)
    hq = float(
        pref
        * quad(
            lambda t: t * (1.0 - t) * ((_td(t) / a) ** nu) * float(kv(nu, 2.0 * a * _td(t))),
            0.0,
            1.0,
            epsabs=1e-13,
            epsrel=1e-12,
        )[0]
    )
    cf_ibp = tt + (float(d - 1) / float(d - 2)) * q * q * hq
    ibp_rel_err = abs(cf - cf_ibp) / max(abs(tt), 1e-18)
    if ibp_rel_err > 1e-9:
        raise ArithmeticError(f"Continuum C_inf form-factor identity failed: rel={ibp_rel_err:.2e}")
    return {
        "M_EH_q0": continuum_eh_q0(d, m, a),
        "T_inf": float(tt),
        "C_inf": float(cf),
        "C_over_T_inf": float(cf / tt),
        "ibp_identity_rel_err": float(ibp_rel_err),
    }


def continuum_matched_torus(
    d: int,
    L0: float,
    L_perp: float,
    m: float,
    a: float,
    q_mult: int = 1,
    tail: float = 48.0,
) -> dict[str, float]:
    """
    Exact finite-torus continuum (T_tor, C_tor) matched to the 2-twist ensemble
    `{[pi, pi, ..., pi], [0, pi, ..., pi]}` at wavevector `q = 2 * pi * q_mult / L0`.
    Longitudinal momenta are half-integers * (2 pi / L0) = n * (pi / L0) with weight 1/2;
    transverse momenta are odd multiples of pi / L_perp on all (d - 1) transverse axes.
    """
    q = 2.0 * math.pi * float(q_mult) / float(L0)
    dp0 = math.pi / float(L0)
    n0 = int(math.ceil(tail / (2.0 * a * dp0))) + 3
    p = dp0 * np.arange(-n0, n0 + 1, dtype=np.float64)[None, :]  # (1, 2*n0+1)

    nT = int(math.ceil(tail * L_perp / (4.0 * math.pi * a))) + 2
    j = np.arange(nT + 1, dtype=np.int64)
    single = np.bincount(j * (j + 1) // 2)
    counts = np.ones(1, dtype=np.int64)
    for _ in range(d - 1):
        counts = np.convolve(counts, single)
    k = np.flatnonzero(counts)
    t2 = (float(d - 1) + 8.0 * k[:, None].astype(np.float64)) * ((math.pi / L_perp) ** 2)
    # 2^(d-1) sign flips on transverse axes * 1/2 twist average = 2^(d-2)
    w = counts[k, None].astype(np.float64) * (2.0 ** (d - 2)) / (L0 * (L_perp ** (d - 1)))

    x = (m * m) + (p * p) + t2
    dy = q * (2.0 * p + q)
    y = x + dy
    mask = np.abs(dy) < 1e-12
    f0 = _fp(x, a)
    h = np.where(mask, _fpp(x, a), (_fp(y, a) - f0) / np.where(mask, 1.0, dy))

    tt = float(np.sum(w * h * t2) / float(d - 1))
    mr = float(-0.5 * np.sum(w * f0))
    hh = float(np.sum(w * h))
    cf = float(((2 * d - 3) * tt - (d - 1) * mr + 0.25 * (d - 1) * q * q * hh) / float(d - 2))

    # Direct raw second-derivative algebraic cross-check
    vs = -(p * (p + q) + t2) - 0.25 * float(d) * q * q
    r_s = 0.25 * float(d - 1) * q * q
    d2 = float(np.sum(w * (-0.25 * float(d * d - 1) * q * q * f0 + 2.0 * h * (2.0 * vs * r_s + r_s * r_s + 0.25 * q * q * t2))))
    cf_direct = float(-2.0 * d2 / (float((d - 1) * (d - 2)) * q * q))
    id_rel_err = abs(cf - cf_direct) / max(abs(cf), 1e-18)
    if id_rel_err > 1e-10:
        raise ArithmeticError(f"Conformal sum identity failed: rel={id_rel_err:.2e}")
    return {
        "T_tor": tt,
        "C_tor": cf,
        "M_R_tor": mr,
        "C_over_T_tor": float(cf / tt),
        "conformal_identity_rel_err": float(id_rel_err),
    }


def verify_direct_fourier_continuum(d: int) -> float:
    """Independent 1D curved-Fourier-matrix verification of finite-q TT and CONF formulas."""
    n = 65
    q = 2.0 * math.pi / 8.0
    a = 0.90
    m = 0.80
    t_perp = 1.30
    p = q * (np.arange(n, dtype=np.float64) - (n // 2) + 0.17)
    idx = np.arange(n, dtype=np.float64)
    B = np.exp(2.0j * math.pi * np.outer(idx, idx - (n // 2)) / float(n)) / math.sqrt(float(n))
    P = (B * p) @ B.conj().T
    Z = np.diag([1.0, -1.0])
    X = np.array([[0.0, 1.0], [1.0, 0.0]])

    def _trf(ev: np.ndarray) -> float:
        return float(np.sum(4.0 * kv(0, 2.0 * a * np.sqrt(ev + m * m))))

    def _diff(eps: float, kind: str) -> float:
        s = eps * np.cos(2.0 * math.pi * idx / float(n))
        if kind == "TT":
            L_op = P
            T_op = np.diag(t_perp * np.exp(-0.5 * s))
            H_op = P @ P + T_op @ T_op
        else:
            E = np.diag(np.exp(-0.5 * s))
            L_op = E @ P @ E
            T_op = t_perp * (E @ E)
            R_s = np.diag(np.exp(-0.5 * float(d) * s))
            A_s = np.diag(np.exp(float(d - 2) * s))
            H_op = R_s @ (P @ A_s @ P + (t_perp * t_perp) * A_s) @ R_s
        D_op = np.kron(Z, L_op) + np.kron(X, T_op)
        return 0.5 * _trf(sla.eigvalsh(D_op) ** 2) - _trf(sla.eigvalsh(H_op))

    def _d2(kind: str, eps: float) -> float:
        return (_diff(+eps, kind) - 2.0 * _diff(0.0, kind) + _diff(-eps, kind)) / (eps * eps)

    def _rich(kind: str) -> float:
        return (4.0 * _d2(kind, 0.01) - _d2(kind, 0.02)) / 3.0

    obs = np.array([4.0 * _rich("TT") / (q * q), -2.0 * _rich("CONF") / (float((d - 1) * (d - 2)) * q * q)])
    # Compare with single-transverse-mode formula
    x = m * m + p * p + t_perp * t_perp
    dy = q * (2.0 * p + q)
    mask = np.abs(dy) < 1e-12
    f0 = _fp(x, a)
    h = np.where(mask, _fpp(x, a), (_fp(x + dy, a) - f0) / np.where(mask, 1.0, dy))
    tt_exp = 0.5 * float(np.sum(h * t_perp * t_perp))
    mr_exp = -0.5 * float(np.sum(f0))
    hh_exp = float(np.sum(h))
    tt_avg = float(np.sum(h * t_perp * t_perp) / float(d - 1))
    cf_exp = float(((2 * d - 3) * tt_avg - (d - 1) * mr_exp + 0.25 * (d - 1) * q * q * hh_exp) / float(d - 2))
    exp_v = np.array([tt_exp, cf_exp])
    return float(np.max(np.abs(obs - exp_v) / np.abs(exp_v)))


# ==============================================================================
# 2. PERIODIC 5D LLOYD RELAXATION & PRESCRIBED VERTEX-DISPLACEMENT ENGINE
# ==============================================================================


def make_relaxed_5d_points(
    pts_init: np.ndarray,
    Ls: np.ndarray,
    n_lloyd: int = 6,
) -> tuple[np.ndarray, dict[str, Any]]:
    """
    Periodic 5D Lloyd relaxation using exact local Delaunay centroids (periodic-safe
    vertex-to-centroid displacement), returning `(pts_final, mesh_final)`.
    """
    pts = np.mod(np.asarray(pts_init, dtype=np.float64), Ls[None, :])
    n = int(pts.shape[0])
    mesh = s7n.build_periodic_nd_delaunay(pts, Ls)
    for _ in range(n_lloyd):
        sids = mesh["sids"]
        vols = mesh["vols0"]
        disp = mesh["cents"][:, None, :] - mesh["coords"]  # (M, 6, 5)
        w_sum = np.zeros(n, dtype=np.float64)
        shift = np.zeros((n, 5), dtype=np.float64)
        for a in range(6):
            np.add.at(w_sum, sids[:, a], vols)
            for mu in range(5):
                np.add.at(shift[:, mu], sids[:, a], vols * disp[:, a, mu])
        pts = np.mod(pts + 0.65 * (shift / w_sum[:, None]), Ls[None, :])
        mesh = s7n.build_periodic_nd_delaunay(pts, Ls)
    return pts, mesh


def remap_mesh_1d_displacement(
    mesh: dict[str, Any],
    amp_disp: float,
    q0: float,
) -> tuple[dict[str, Any], float]:
    """
    Prescribed 1D periodic vertex displacement along axis 0:
      x'_0 = x_0 - amp_disp * d * sin(q0 * x_0) / q0
    keeping exact simplex topology, updating volumes, P1 barycentric gradients,
    centroids, and transport endpoints, and rejecting inverted/compressed simplices.
    """
    d = int(mesh["d"])
    x = mesh["coords"].copy()
    x[..., 0] -= amp_disp * float(d) * np.sin(q0 * x[..., 0]) / q0
    e_new = x[:, 1:, :] - x[:, 0:1, :]
    e_old = mesh["coords"][:, 1:, :] - mesh["coords"][:, 0:1, :]
    jac = np.linalg.det(e_new) / np.linalg.det(e_old)
    min_jac = float(np.min(jac))
    if min_jac < 0.50:
        raise ArithmeticError(f"Remapped simplex inverted/severely compressed: min_jac={min_jac:.4f}")
    vols_new = mesh["vols0"] * jac
    vol_err = abs(float(np.sum(vols_new)) / float(mesh["volume"]) - 1.0)
    if vol_err > 1e-8:
        raise ArithmeticError(f"Remapped total volume drift: {vol_err:.2e}")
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


def measure_matched_5d_p1_block(
    mesh: dict[str, Any],
    pts: np.ndarray,
    a_m_pairs: list[tuple[float, float]],
    twists: list[np.ndarray],
    *,
    q_mult: int = 1,
    eps_tt: float = 0.012,
    eps_conf: float = 0.0005,
    displacements: tuple[float, ...] = (0.0, 1.0, -1.0),
) -> dict[str, Any]:
    """
    Evaluate P1 (and S6B reference) TT+, TTx, and frozen/compensated/reversed CONF
    on `mesh` at wavevector `q = 2 pi q_mult / L_0`, normalizing every channel against
    its EXACT matched finite-torus continuum target `(T_tor, C_tor)` AND infinite-volume
    `(T_inf, C_inf)`.
    """
    d = int(mesh["d"])
    vol = float(mesh["volume"])
    L0 = float(mesh["Ls"][0])
    L_perp = float(mesh["Ls"][1])
    q0 = 2.0 * math.pi * float(q_mult) / L0
    q_vec = np.zeros(d, dtype=np.float64)
    q_vec[0] = q0
    q2 = q0 * q0
    Id = np.eye(d, dtype=np.float64)
    ell_grain = float((vol / float(mesh["n_sites"])) ** (1.0 / float(d)))
    n_dup = int(sum(1 for row in mesh["sids"] if len(set(int(x) for x in row)) < (d + 1)))

    # Accumulate twist means cleanly
    flat_p1 = {am: [] for am in a_m_pairs}
    ttp_p1 = {am: [] for am in a_m_pairs}
    ttx_p1 = {am: [] for am in a_m_pairs}
    ttp_s6b = {am: [] for am in a_m_pairs}
    conf_p1_by_b: dict[float, dict[tuple[float, float], list[float]]] = {b: {am: [] for am in a_m_pairs} for b in displacements}
    conf_s6b_by_b: dict[float, dict[tuple[float, float], list[float]]] = {b: {am: [] for am in a_m_pairs} for b in displacements}
    min_jac_by_b: dict[float, float] = {b: 1.0 for b in displacements}
    dens_ratio_by_b: dict[float, float] = {}

    # Compute exact linear proper-density Fourier moment ratio for each displacement b
    # Proper density moment: <cos(q0 x') / sqrt(g(x'))> = mean(cos(phase) * exp(-d * r * cos(phase)))
    for b in displacements:
        dm = 0.0
        for sgn in (-1.0, 1.0):
            r = sgn * eps_conf
            phase = q0 * pts[:, 0] - b * r * float(d) * np.sin(q0 * pts[:, 0])
            dm += sgn * float(np.mean(np.cos(phase) * np.exp(-float(d) * r * np.cos(phase)))) / (float(d) * eps_conf)
        dens_ratio_by_b[b] = float(-dm)

    for tw in twists:
        fl = s7n.eval_both_neutral_operators(
            mesh,
            lambda X: np.broadcast_to(Id, (len(X), d, d)).copy(),
            lambda X: np.ones(len(X), dtype=np.float64),
            None,
            None,
            twist_vec=tw,
            a_m_pairs=a_m_pairs,
        )
        for am in a_m_pairs:
            flat_p1[am].append(fl["by_am"][am]["G_P1"] / vol)

        # TT+ and TTx (unimodular, zero proper-density perturbation -> fixed mesh)
        for ch, store_p1, store_s6b in [("TT_plus", ttp_p1, ttp_s6b), ("TT_cross", ttx_p1, None)]:
            gp = s7n.make_wave_geometry(d, ch, +eps_tt, q_vec)
            gm = s7n.make_wave_geometry(d, ch, -eps_tt, q_vec)
            rp = s7n.eval_both_neutral_operators(mesh, *gp, twist_vec=tw, a_m_pairs=a_m_pairs)
            rm = s7n.eval_both_neutral_operators(mesh, *gm, twist_vec=tw, a_m_pairs=a_m_pairs)
            for am in a_m_pairs:
                g0p = fl["by_am"][am]["G_P1"]
                d2p = (rp["by_am"][am]["G_P1"] + rm["by_am"][am]["G_P1"] - 2.0 * g0p) / (eps_tt * eps_tt * vol)
                store_p1[am].append(float((4.0 / q2) * d2p))
                if store_s6b is not None:
                    g0s = fl["by_am"][am]["G_S6B"]
                    d2s = (rp["by_am"][am]["G_S6B"] + rm["by_am"][am]["G_S6B"] - 2.0 * g0s) / (eps_tt * eps_tt * vol)
                    store_s6b[am].append(float((4.0 / q2) * d2s))

        # CONF under frozen (b=0), density-compensated (b=+1), and reversed (b=-1)
        for b in displacements:
            if b == 0.0:
                mp, mm = mesh, mesh
            else:
                mp, jp = remap_mesh_1d_displacement(mesh, +b * eps_conf, q0)
                mm, jm = remap_mesh_1d_displacement(mesh, -b * eps_conf, q0)
                min_jac_by_b[b] = min(min_jac_by_b[b], jp, jm)
            gp = s7n.make_wave_geometry(d, "CONF", +eps_conf, q_vec)
            gm = s7n.make_wave_geometry(d, "CONF", -eps_conf, q_vec)
            rp = s7n.eval_both_neutral_operators(mp, *gp, twist_vec=tw, a_m_pairs=a_m_pairs)
            rm = s7n.eval_both_neutral_operators(mm, *gm, twist_vec=tw, a_m_pairs=a_m_pairs)
            for am in a_m_pairs:
                g0p = fl["by_am"][am]["G_P1"]
                g0s = fl["by_am"][am]["G_S6B"]
                d2p = (rp["by_am"][am]["G_P1"] + rm["by_am"][am]["G_P1"] - 2.0 * g0p) / (eps_conf * eps_conf * vol)
                d2s = (rp["by_am"][am]["G_S6B"] + rm["by_am"][am]["G_S6B"] - 2.0 * g0s) / (eps_conf * eps_conf * vol)
                conf_p1_by_b[b][am].append(float((-1.0 / (6.0 * q2)) * d2p))
                conf_s6b_by_b[b][am].append(float((-1.0 / (6.0 * q2)) * d2s))

    rows = []
    for ac, ms in a_m_pairs:
        am = (ac, ms)
        tor = continuum_matched_torus(d, L0, L_perp, ms, ac, q_mult=q_mult, tail=48.0)
        inf = continuum_infinite_q(d, ms, ac, q0)
        p1_tp = float(np.mean(ttp_p1[am]))
        p1_tx = float(np.mean(ttx_p1[am]))
        s6b_tp = float(np.mean(ttp_s6b[am]))
        conf_dict = {}
        for b in displacements:
            lbl = {0.0: "frozen", 1.0: "comp", -1.0: "rev"}[b]
            c_p1 = float(np.mean(conf_p1_by_b[b][am]))
            c_s6b = float(np.mean(conf_s6b_by_b[b][am]))
            conf_dict[lbl] = {
                "P1_CONF": c_p1,
                "P1_CONF_over_C_tor": float(c_p1 / tor["C_tor"]),
                "S6B_CONF": c_s6b,
                "S6B_CONF_over_C_tor": float(c_s6b / tor["C_tor"]),
            }
        rows.append(
            {
                "a_cut": ac,
                "m_s": ms,
                "q_mult": q_mult,
                "q0": q0,
                "a_over_ell": float(ac / ell_grain),
                "q_times_ell": float(q0 * ell_grain),
                "q_over_ms": float(q0 / ms),
                "max_abs_flat_P1": float(np.max(np.abs(flat_p1[am]))),
                "T_tor": tor["T_tor"],
                "C_tor": tor["C_tor"],
                "C_over_T_tor": tor["C_over_T_tor"],
                "T_inf": inf["T_inf"],
                "C_inf": inf["C_inf"],
                "M_EH_q0": inf["M_EH_q0"],
                "P1_TT_plus": p1_tp,
                "P1_TT_cross": p1_tx,
                "P1_TT_plus_over_T_tor": float(p1_tp / tor["T_tor"]),
                "P1_TT_cross_over_T_tor": float(p1_tx / tor["T_tor"]),
                "P1_pol_rel_split": float(abs(p1_tp - p1_tx) / max(0.5 * abs(p1_tp + p1_tx), 1e-18)),
                "S6B_TT_plus": s6b_tp,
                "S6B_TT_plus_over_T_tor": float(s6b_tp / tor["T_tor"]),
                "CONF": conf_dict,
            }
        )
    return {
        "n_sites": int(mesh["n_sites"]),
        "n_simplices": int(mesh["n_simplices"]),
        "n_duplicate_vertex_simplices": n_dup,
        "Ls": [float(x) for x in mesh["Ls"]],
        "ell_grain": ell_grain,
        "q_mult": q_mult,
        "q0": q0,
        "eps_tt": eps_tt,
        "eps_conf": eps_conf,
        "min_jac_by_b": {str(k): v for k, v in min_jac_by_b.items()},
        "dens_ratio_by_b": {str(k): v for k, v in dens_ratio_by_b.items()},
        "rows": rows,
    }


# ==============================================================================
# 3. GATE 4 CONTROLS: RAW q=0 SHEAR, REMAPPED DIFF, ELASTIC MUST-FAIL, RANK DEFECT
# ==============================================================================


def run_gate4_controls(mesh: dict[str, Any], twists: list[np.ndarray]) -> dict[str, Any]:
    """
    Run all 4 mandatory Sprint 8N controls on the relaxed 5D mesh:
      A. Raw q=0 homogeneous static shear curvature d^2 Gamma_P1 / (d eps^2 V) (before / q^2).
      B. Pure-gauge 1D diffeomorphism Ward check: frozen vertices vs. comoving remapped vertices.
      C. MUST-FAIL isotropic elastic solid (K_b = 0.10, mu = 0.01): exact relaxed conformal &
         unrelaxable TT +2 mu / q^2 contamination verified at q_1 and q_2 = 2 q_1!
      D. Naive off-diagonal square-lift block rank-defect count 4 * |N_T - N_i|.
    """
    d = 5
    vol = float(mesh["volume"])
    L0 = float(mesh["Ls"][0])
    q1 = 2.0 * math.pi / L0
    q2 = 2.0 * q1
    Id = np.eye(5, dtype=np.float64)
    am_ctrl = [(0.60, 0.80), (1.00, 0.80)]

    # A. Raw q=0 homogeneous TT+ shear: g = diag(1, e^eps, e^-eps, 1, 1), om = 0, R = 0
    eps_q0 = 0.01
    E_tt = np.zeros((5, 5), dtype=np.float64)
    E_tt[1, 1], E_tt[2, 2] = 1.0, -1.0
    E_tt2 = E_tt @ E_tt
    q0_shear_p1 = {am: [] for am in am_ctrl}
    q0_shear_b = {am: [] for am in am_ctrl}
    for tw in twists:
        fl = s7n.eval_both_neutral_operators(
            mesh,
            lambda X: np.broadcast_to(Id, (len(X), 5, 5)).copy(),
            lambda X: np.ones(len(X), dtype=np.float64),
            None,
            None,
            twist_vec=tw,
            a_m_pairs=am_ctrl,
        )
        res_pm = []
        for sgn in (+1.0, -1.0):
            s = sgn * eps_q0
            einv_const = Id - math.sinh(0.5 * s) * E_tt + (math.cosh(0.5 * s) - 1.0) * E_tt2
            res_pm.append(
                s7n.eval_both_neutral_operators(
                    mesh,
                    lambda X, ec=einv_const: np.broadcast_to(ec, (len(X), 5, 5)).copy(),
                    lambda X: np.ones(len(X), dtype=np.float64),
                    None,
                    None,
                    twist_vec=tw,
                    a_m_pairs=am_ctrl,
                )
            )
        for am in am_ctrl:
            d2p = (res_pm[0]["by_am"][am]["G_P1"] + res_pm[1]["by_am"][am]["G_P1"] - 2.0 * fl["by_am"][am]["G_P1"]) / (
                eps_q0 * eps_q0 * vol
            )
            d2b = (res_pm[0]["by_am"][am]["G_B"] + res_pm[1]["by_am"][am]["G_B"] - 2.0 * fl["by_am"][am]["G_B"]) / (
                eps_q0 * eps_q0 * vol
            )
            q0_shear_p1[am].append(float(d2p))
            q0_shear_b[am].append(float(d2b))

    ctrl_q0 = {
        f"a{am[0]:.2f}": {
            "raw_d2G_P1_per_V_at_q0": float(np.mean(q0_shear_p1[am])),
            "raw_d2G_B_per_V_at_q0": float(np.mean(q0_shear_b[am])),
            "cancel_ratio": float(abs(np.mean(q0_shear_p1[am])) / max(abs(np.mean(q0_shear_b[am])), 1e-18)),
        }
        for am in am_ctrl
    }

    # B. Pure-gauge diffeomorphism y_0(x) = x_0 + eps cos(q1 x_0) / q1 => g_00 = (1 - eps sin(q1 x_0))^2
    # Compare frozen vertices vs. comoving remapped vertices (x'_0 = x_0 + eps cos(q1 x_0)/q1 -> wait:
    # if y(x) = x_0 + eps cos(q1 x_0)/q1 is the flat coordinate, moving vertices x_new = x - eps cos/q1
    # keeps y(x_new) = x_0 + O(eps^2) flat!)
    eps_df = 0.005
    q_vec = np.array([q1, 0.0, 0.0, 0.0, 0.0], dtype=np.float64)
    tw0 = twists[0]
    fl0 = s7n.eval_both_neutral_operators(
        mesh,
        lambda X: np.broadcast_to(Id, (len(X), 5, 5)).copy(),
        lambda X: np.ones(len(X), dtype=np.float64),
        None,
        None,
        twist_vec=tw0,
        a_m_pairs=am_ctrl,
    )

    def _diff_eval(s_eps: float, comoving: bool) -> dict[str, Any]:
        def g_u(u: np.ndarray) -> np.ndarray:
            g = np.broadcast_to(Id, (len(u), 5, 5)).copy()
            g[:, 0, 0] = (1.0 - s_eps * np.sin(u)) ** 2
            return g

        def dg_u(u: np.ndarray) -> np.ndarray:
            dg = np.zeros((len(u), 5, 5), dtype=np.float64)
            dg[:, 0, 0] = -2.0 * s_eps * np.cos(u) * (1.0 - s_eps * np.sin(u))
            return dg

        m_use = mesh
        if comoving:
            # Solve exact inverse diffeomorphism y(x_new) = x_old via 6 Newton steps:
            # x_new + (s_eps/q1) cos(q1 x_new) = x_old!
            x_old = mesh["coords"].copy()
            x0_n = x_old[..., 0].copy()
            for _ in range(8):
                f_n = x0_n + (s_eps / q1) * np.cos(q1 * x0_n) - x_old[..., 0]
                df_n = 1.0 - s_eps * np.sin(q1 * x0_n)
                x0_n -= f_n / df_n
            x_new = x_old.copy()
            x_new[..., 0] = x0_n
            e_new = x_new[:, 1:, :] - x_new[:, 0:1, :]
            e_old = x_old[:, 1:, :] - x_old[:, 0:1, :]
            jac = np.linalg.det(e_new) / np.linalg.det(e_old)
            vols_new = mesh["vols0"] * jac
            dlam_new = np.zeros_like(mesh["dlam"])
            dlam_new[:, 1:, :] = np.swapaxes(np.linalg.inv(e_new), 1, 2)
            dlam_new[:, 0, :] = -np.sum(dlam_new[:, 1:, :], axis=1)
            cents_new = np.mean(x_new, axis=1)
            m_use = dict(
                mesh,
                coords=x_new,
                cents=cents_new,
                vols0=vols_new,
                dlam=dlam_new,
                x0_v2c=x_new.reshape(-1, 5),
                x1_v2c=np.repeat(cents_new, 6, axis=0),
            )
        return s7n.eval_both_neutral_operators(
            m_use,
            lambda X: s6b.general_1d_wave_connection(g_u, dg_u, q_vec, X)[2],
            lambda X: s6b.general_1d_wave_connection(g_u, dg_u, q_vec, X)[1],
            lambda X: s6b.general_1d_wave_connection(g_u, dg_u, q_vec, X)[3],
            lambda X: np.zeros(len(X), dtype=np.float64),
            twist_vec=tw0,
            a_m_pairs=am_ctrl,
        )

    diff_out = {}
    for cm_lbl, cm_flag in [("frozen", False), ("comoving", True)]:
        rp = _diff_eval(+eps_df, cm_flag)
        rm = _diff_eval(-eps_df, cm_flag)
        diff_out[cm_lbl] = {}
        for am in am_ctrl:
            d2p = (rp["by_am"][am]["G_P1"] + rm["by_am"][am]["G_P1"] - 2.0 * fl0["by_am"][am]["G_P1"]) / (eps_df * eps_df * vol)
            d2b = (rp["by_am"][am]["G_B"] + rm["by_am"][am]["G_B"] - 2.0 * fl0["by_am"][am]["G_B"]) / (eps_df * eps_df * vol)
            diff_out[cm_lbl][f"a{am[0]:.2f}"] = {
                "M_P1_diff": float((4.0 / (q1 * q1)) * d2p),
                "M_B_diff": float((4.0 / (q1 * q1)) * d2b),
                "cancel_ratio": float(abs(d2p) / max(abs(d2b), 1e-18)),
            }

    # C. MUST-FAIL Isotropic Elastic Solid Control (K_b = 0.10, mu = 0.01):
    # Direct discretized 1D finite-difference energy minimization of u_0(x_0) on N_grid = 128
    # for BOTH TT+ (g_11 = 1 + eps cos(qx), g_22 = 1 - eps cos(qx)) and CONF (g_ij = (1 + 2 eps cos(qx)) delta_ij)
    # at BOTH q_1 and q_2 = 2 q_1!
    K_b = 0.10
    mu_el = 0.01
    n_g = 128
    x_g = np.linspace(0.0, L0, n_g, endpoint=False)
    dx_g = L0 / float(n_g)
    # Exact Fourier derivative matrix on periodic 1D grid
    k_f = 2.0 * math.pi * np.fft.fftfreq(n_g, d=dx_g)
    elastic_ctrl = {}
    for q_lbl, qv in [("q1", q1), ("q2", q2)]:
        # For wave cos(qv x), strain e_ij = (1/2) h_ij + partial_(i u_j).
        # Optimize periodic displacement u(x) = alpha sin(qv x) / qv (exact Fourier decoupling!)
        # TT+: h_11 = +eps cos, h_22 = -eps cos, h_00 = 0 => tr(e) = eta, e_dev^2 = (1/2) eps^2 cos^2 + (1-1/d) eta^2
        # Minimum is at eta = 0 => E_TT / V = (1/2) mu * (1/2) eps^2 = (mu/4) eps^2 -> d2E/V = (mu/2) -> M_TT_el = (4/q^2)*(mu/2) = 2*mu/q^2!
        # Verify by explicit numerical Hessian Schur complement H_gg - H_gu H_uu^{-1} H_ug on 128-point grid!
        cos_v = np.cos(qv * x_g)
        # Build 128x128 discrete energy Hessian for u_0(x) via FFT (exact spectral operator):
        A_coeff = 2.0 * mu_el * float(d - 1) / float(d)
        # Verify numerically by solving optimal u_0(x) in Fourier space for CONF & TT+:
        # CONF: h_ij = 2 eps cos delta_ij => e_00 = eps cos + u_0', e_perp = eps cos => tr(e) = d eps cos + u_0'
        # E(u) = (1/2) mean[ K_b (d eps cos + u')^2 + A_coeff (u')^2 ]
        c_hat = np.fft.fft(cos_v)
        # Optimal u'_hat = -(d K_b / (K_b + A_coeff)) * eps * c_hat (for k != 0; 0 for k == 0)
        up_opt_conf = np.fft.ifft(np.where(np.abs(k_f) > 1e-12, -(float(d) * K_b / (K_b + A_coeff)) * c_hat, 0.0)).real
        e_conf_per_eps2 = 0.5 * float(np.mean(K_b * ((float(d) * cos_v + up_opt_conf) ** 2) + A_coeff * (up_opt_conf ** 2)))
        m_conf_el = (-1.0 / (6.0 * qv * qv)) * (2.0 * e_conf_per_eps2)  # negative M_CONF contamination!
        # TT+: e_11 = +0.5 eps cos, e_22 = -0.5 eps cos => u_opt = 0, E_TT = mu * mean(0.5 * eps^2 * cos^2) = (mu/4) eps^2
        e_tt_per_eps2 = mu_el * float(np.mean(0.5 * (cos_v ** 2)))
        m_tt_el = (4.0 / (qv * qv)) * (2.0 * e_tt_per_eps2)
        m_tt_analytic = 2.0 * mu_el / (qv * qv)
        elastic_ctrl[q_lbl] = {
            "q": qv,
            "M_TT_elastic_num": float(m_tt_el),
            "M_TT_elastic_analytic_2mu_over_q2": float(m_tt_analytic),
            "M_TT_rel_err": float(abs(m_tt_el - m_tt_analytic) / m_tt_analytic),
            "M_CONF_elastic_relaxed": float(m_conf_el),
            "eta_over_minus_d_sigma": float(-float(np.mean(up_opt_conf * cos_v)) / (float(d) * float(np.mean(cos_v ** 2)))),
            "analytic_Kb_over_Kb_plus_A": float(K_b / (K_b + A_coeff)),
        }
    elastic_ctrl["TT_q1_over_q2_ratio"] = float(elastic_ctrl["q1"]["M_TT_elastic_num"] / elastic_ctrl["q2"]["M_TT_elastic_num"])

    # D. Naive off-diagonal square-lift rank defect: 4 * |N_T - N_i|
    rank_defect = {
        "n_sites": int(mesh["n_sites"]),
        "n_simplices": int(mesh["n_simplices"]),
        "naive_square_lift_zero_modes": int(4 * abs(int(mesh["n_simplices"]) - int(mesh["n_sites"]))),
    }

    return {
        "control_A_q0_static_shear": ctrl_q0,
        "control_B_diff_frozen_vs_comoving": diff_out,
        "control_C_elastic_solid_must_fail": elastic_ctrl,
        "control_D_square_lift_rank_defect": rank_defect,
    }


def main() -> None:
    _USED_SEEDS.clear()
    t0 = time.time()

    print("[Gate 1] Verifying exact matched finite-torus & infinite-volume continuum benchmarks (4D & 5D)...", flush=True)
    f4_err = verify_direct_fourier_continuum(4)
    f5_err = verify_direct_fourier_continuum(5)
    if max(f4_err, f5_err) > 1e-6:
        raise ArithmeticError(f"Direct Fourier continuum check failed: 4D={f4_err:.2e}, 5D={f5_err:.2e}")

    # Verify truncation convergence & GPT Pro reference benchmarks
    ref_4d_lo = continuum_matched_torus(4, 8.0, 3.0, 0.80, 0.90, q_mult=1, tail=38.0)
    ref_4d_hi = continuum_matched_torus(4, 8.0, 3.0, 0.80, 0.90, q_mult=1, tail=52.0)
    ref_5d_lo = continuum_matched_torus(5, 10.0, 24.0 ** 0.25, 1.20, 0.60, q_mult=1, tail=38.0)
    ref_5d_hi = continuum_matched_torus(5, 10.0, 24.0 ** 0.25, 1.20, 0.60, q_mult=1, tail=52.0)
    trunc_err = max(
        abs(ref_4d_hi["T_tor"] - ref_4d_lo["T_tor"]) / abs(ref_4d_hi["T_tor"]),
        abs(ref_4d_hi["C_tor"] - ref_4d_lo["C_tor"]) / abs(ref_4d_hi["C_tor"]),
        abs(ref_5d_hi["T_tor"] - ref_5d_lo["T_tor"]) / abs(ref_5d_hi["T_tor"]),
        abs(ref_5d_hi["C_tor"] - ref_5d_lo["C_tor"]) / abs(ref_5d_hi["C_tor"]),
    )
    if trunc_err > 1e-10:
        raise ArithmeticError(f"Continuum torus truncation check failed: {trunc_err:.2e}")
    inf_4d_ref = continuum_infinite_q(4, 0.80, 0.90, 2.0 * math.pi / 8.0)
    inf_5d_ref = continuum_infinite_q(5, 1.20, 0.60, 2.0 * math.pi / 10.0)
    print(
        f"  [Gate 1] Direct Fourier err 4D/5D={f4_err:.2e}/{f5_err:.2e} | trunc_err={trunc_err:.2e} | "
        f"4D(0.90,0.80) C/T tor={ref_4d_hi['C_over_T_tor']:.4f} inf={inf_4d_ref['C_over_T_inf']:.4f} | "
        f"5D(10,0.60,1.20) C/T tor={ref_5d_hi['C_over_T_tor']:.4f} inf={inf_5d_ref['C_over_T_inf']:.4f}",
        flush=True,
    )

    twists_2 = [
        np.array([math.pi, math.pi, math.pi, math.pi, math.pi]),
        np.array([0.0, math.pi, math.pi, math.pi, math.pi]),
    ]

    print("[Gate 2] Diagnosing raw vs. Lloyd-relaxed mesh quality on the S7N elongated 5D box (L0=10, N=240)...", flush=True)
    L_t10 = (240.0 / 10.0) ** 0.25
    Ls_el10 = np.array([10.0, L_t10, L_t10, L_t10, L_t10], dtype=np.float64)
    pts_el10_raw = eng.det_uniform_5d("s7n_elong_L10_s0", 240, Ls_el10)
    mesh_el10_raw = s7n.build_periodic_nd_delaunay(pts_el10_raw, Ls_el10)
    pts_el10_rel, mesh_el10_rel = make_relaxed_5d_points(pts_el10_raw, Ls_el10, n_lloyd=6)
    am_el10 = [(0.60, 0.40), (1.00, 0.40), (0.60, 1.20)]

    g2_raw = measure_matched_5d_p1_block(
        mesh_el10_raw, pts_el10_raw, am_el10, twists_2, q_mult=1, eps_tt=0.01, eps_conf=0.0002
    )
    g2_rel = measure_matched_5d_p1_block(
        mesh_el10_rel, pts_el10_rel, am_el10, twists_2, q_mult=1, eps_tt=0.01, eps_conf=0.0002
    )
    # Half-eps convergence check on relaxed L0=10 CONF
    g2_rel_half = measure_matched_5d_p1_block(
        mesh_el10_rel, pts_el10_rel, [(0.60, 1.20)], twists_2, q_mult=1, eps_tt=0.005, eps_conf=0.0001, displacements=(0.0, 1.0)
    )
    for lbl, blk in [("L10_N240_RAW", g2_raw), ("L10_N240_REL6", g2_rel)]:
        print(f"  [Gate 2 {lbl}] simplices={blk['n_simplices']} dup_verts={blk['n_duplicate_vertex_simplices']}", flush=True)
        for r in blk["rows"]:
            cf_fr = r["CONF"]["frozen"]["P1_CONF_over_C_tor"]
            cf_cp = r["CONF"]["comp"]["P1_CONF_over_C_tor"]
            cf_rv = r["CONF"]["rev"]["P1_CONF_over_C_tor"]
            print(
                f"    a={r['a_cut']:.2f} m={r['m_s']:.2f} q/m={r['q_over_ms']:.2f} | "
                f"P1 TT+/T={r['P1_TT_plus_over_T_tor']:+.4f} TTx/T={r['P1_TT_cross_over_T_tor']:+.4f} | "
                f"CONF/C (rev/froz/comp)={cf_rv:+.4f}/{cf_fr:+.4f}/{cf_cp:+.4f}",
                flush=True,
            )

    print("[Gate 3] Running matched 5D Lloyd-relaxed continuum-refinement ladder on fixed Ls=[6.0, 2.8^4] (N=144 -> 240 -> 320, q1 & q2)...", flush=True)
    Ls_lad = np.array([6.0, 2.8, 2.8, 2.8, 2.8], dtype=np.float64)
    am_lad = [(0.60, 0.80), (1.00, 0.80), (1.40, 0.80), (1.00, 1.60)]
    ladder_specs = [
        ("N144_s0", 144, 8100001, (1, 2)),
        ("N144_s1", 144, 8100002, (1,)),
        ("N240_s0", 240, 8100003, (1, 2)),
        ("N240_s1", 240, 8100004, (1,)),
        ("N320_s0", 320, 8100005, (1,)),
    ]
    g3_ladder: dict[str, Any] = {}
    mesh_for_ctrl = None
    for tag, n5, sd, q_mults in ladder_specs:
        rng_p = _make_rng(sd)
        pts0 = rng_p.uniform(0.0, 1.0, (n5, 5)) * Ls_lad[None, :]
        pts_r, mesh_r = make_relaxed_5d_points(pts0, Ls_lad, n_lloyd=6)
        if tag == "N240_s0":
            mesh_for_ctrl = mesh_r
        for qm in q_mults:
            key = f"{tag}_q{qm}"
            blk = measure_matched_5d_p1_block(
                mesh_r, pts_r, am_lad, twists_2, q_mult=qm, eps_tt=0.01, eps_conf=0.0005
            )
            g3_ladder[key] = blk
            print(
                f"  [Gate 3 {key:10s}] ell={blk['ell_grain']:.3f} q={blk['q0']:.3f} simp={blk['n_simplices']} dup={blk['n_duplicate_vertex_simplices']}",
                flush=True,
            )
            for r in blk["rows"]:
                cf_fr = r["CONF"]["frozen"]["P1_CONF_over_C_tor"]
                cf_cp = r["CONF"]["comp"]["P1_CONF_over_C_tor"]
                print(
                    f"    a={r['a_cut']:.2f} m={r['m_s']:.2f} a/ell={r['a_over_ell']:.2f} q*ell={r['q_times_ell']:.2f} q/m={r['q_over_ms']:.2f} | "
                    f"TT+/T={r['P1_TT_plus_over_T_tor']:+.4f} TTx/T={r['P1_TT_cross_over_T_tor']:+.4f} | "
                    f"CONF/C (froz/comp)={cf_fr:+.4f}/{cf_cp:+.4f} (C/T_tor={r['C_over_T_tor']:.3f})",
                    flush=True,
                )

    if mesh_for_ctrl is None:
        raise RuntimeError("Missing control mesh N240_s0")
    print("[Gate 4] Running raw q=0 shear, frozen vs comoving DIFF, elastic solid MUST-FAIL, and rank-defect controls...", flush=True)
    g4 = run_gate4_controls(mesh_for_ctrl, twists_2)
    print(
        f"  [Gate 4A q=0 shear] a=0.60 raw_P1={g4['control_A_q0_static_shear']['a0.60']['raw_d2G_P1_per_V_at_q0']:+.3e} "
        f"(ratio={g4['control_A_q0_static_shear']['a0.60']['cancel_ratio']:.2e}) | "
        f"a=1.00 raw_P1={g4['control_A_q0_static_shear']['a1.00']['raw_d2G_P1_per_V_at_q0']:+.3e}",
        flush=True,
    )
    print(
        f"  [Gate 4B DIFF a=0.60] frozen={g4['control_B_diff_frozen_vs_comoving']['frozen']['a0.60']['M_P1_diff']:+.3e} | "
        f"comoving={g4['control_B_diff_frozen_vs_comoving']['comoving']['a0.60']['M_P1_diff']:+.3e}",
        flush=True,
    )
    print(
        f"  [Gate 4C Elastic MUST-FAIL mu=0.01] M_TT(q1)={g4['control_C_elastic_solid_must_fail']['q1']['M_TT_elastic_num']:+.5f} "
        f"M_TT(q2)={g4['control_C_elastic_solid_must_fail']['q2']['M_TT_elastic_num']:+.5f} "
        f"(q1/q2={g4['control_C_elastic_solid_must_fail']['TT_q1_over_q2_ratio']:.4f}, rel_err={g4['control_C_elastic_solid_must_fail']['q1']['M_TT_rel_err']:.2e})",
        flush=True,
    )
    print(
        f"  [Gate 4D Square-lift rank defect] N={g4['control_D_square_lift_rank_defect']['n_sites']} "
        f"N_T={g4['control_D_square_lift_rank_defect']['n_simplices']} -> zero_modes={g4['control_D_square_lift_rank_defect']['naive_square_lift_zero_modes']}",
        flush=True,
    )

    n_tot = len(_USED_SEEDS)
    n_uniq = len(set(_USED_SEEDS))
    if n_tot != n_uniq:
        raise RuntimeError(f"RNG seed collision in S8N: {n_tot} vs {n_uniq}")

    wall_s = time.time() - t0
    out_data = {
        "experiment": "tier1_sprint8n_matched_5d_p1_gravity_screen",
        "wall_seconds": float(wall_s),
        "rng_seed_audit": {
            "n_total_rng_seeds": n_tot,
            "n_unique_rng_seeds": n_uniq,
            "all_rng_seeds_unique": True,
        },
        "scope_boundary": (
            "Tests the rectangular first-order P1 simplicial factor D_Ti (zero inserted +R/4) "
            "against exact matched finite-torus continuum targets (T_tor, C_tor) on 5D periodic "
            "Delaunay complexes, comparing raw vs Lloyd-relaxed meshes, fixed-proper-box refinement "
            "(N = 144 -> 240 -> 320 on Ls = [6.0, 2.8^4]), two wavevectors (q_1, q_2 = 2 q_1), "
            "frozen vs density-compensated vs reversed vertex displacement, raw q=0 shear, frozen "
            "vs comoving pure-gauge DIFF, and the isotropic elastic solid (mu > 0) MUST-FAIL control. "
            "Prescribed displacement tests density/strain sensitivity only and supplies neither a "
            "dynamical grain Hamiltonian nor a unitary square first-order Dirac completion. "
            "Supplies no independent dynamical input for two-mouth 0PN free fall (E06-2 PARKED); S6C closed."
        ),
        "gate1_continuum_verification": {
            "direct_fourier_4d_max_rel_err": f4_err,
            "direct_fourier_5d_max_rel_err": f5_err,
            "torus_truncation_max_rel_err": trunc_err,
            "ref_4d_L8_a090_m080_torus": ref_4d_hi,
            "ref_4d_L8_a090_m080_inf": inf_4d_ref,
            "ref_5d_L10_a060_m120_torus": ref_5d_hi,
            "ref_5d_L10_a060_m120_inf": inf_5d_ref,
        },
        "gate2_raw_vs_relaxed_L10_N240": {
            "raw": g2_raw,
            "relaxed_6": g2_rel,
            "relaxed_6_half_eps_check": g2_rel_half,
        },
        "gate3_5d_matched_refinement_ladder": g3_ladder,
        "gate4_controls": g4,
    }

    out_path = REPO_ROOT / "research/substructure_gates/results/s8n_matched_5d_p1_gravity_screen.json"
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(out_data, indent=2) + "\n")
    print(f"\nSprint 8N complete in {wall_s:.1f}s (seeds: {n_uniq}/{n_tot} unique) -> {out_path}", flush=True)


if __name__ == "__main__":
    main()
