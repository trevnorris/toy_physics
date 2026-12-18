#!/usr/bin/env python3
"""
Probe 58 Separated Geometry-Interchangeable Optics Engine (`probe58_optics_engine_v2`):

Decouples the Probe 58 optical measurement, Richardson stencil, conjugate-twist,
and covariant kinetic infrastructure from the underlying discrete graph geometry,
hopping operators, and gauge-link paths. This module performs local/sharded
spectral evaluations and deterministic conjugate-pair extractions only; it makes
no statistical or production classification decisions.

Architecture:
  1. Geometry-independent optical harness:
       - Bianchi-consistent periodic EM wave definitions (`F01_F23`, `F01_F21`,
         `F01_F24`, `F41_F23`)
       - Exact cover-space straight-line Peierls phase utility (works for both
         minimum-image dense graphs and non-minimum-image Voronoi cover faces,
         with a pluggable `gauge_path_fn` hook for alternative link paths)
       - 13-point O(h^4) Richardson extractor, 17-node nested light-mass bundle
         evaluator, blind (1, 1/2) odd-ray audit, and verified conjugate
         complex-twist pair extractors for 13-pt, 17-pt light, and odd-ray data
       - Generalized cell-weight seam-invariant covariant kinetic slope
         `compute_zkin_cov_sym` in consistent wrap gauge
  2. Interchangeable geometry backend interface (`OpticalGeometryBackend`):
       - `GaussianRGGOpticalBackend`: preserves the exact `probe58_v6` 2-live-matrix
         low-RSS Gaussian RGG baseline (verified to < 1e-13 against
         `probe_3d_stage3_s02_p58_optical_and_wall_suite.py`), plus a closed-lift
         3-hop uniform-flux triangle control.
       - `VoronoiFVMOpticalBackend`: implements the periodic 5D cover-space Voronoi
         finite-volume tessellation, exact endpoint/wrap/normal/divergence/moment/
         volume audit (sum G_ij = 0, sum G_ij x_ij^T = V I, sum v_i = V), matched
         zero-field |k|^2 scalar/fermion dispersion verifier, wrap-gauge boundary
         twists matching `compute_zkin_cov_sym`, and pluggable gauge-link path
         hook. Production optical node evaluation is explicitly GUARDED behind
         `allow_provisional_ops=False` until finalized microscopic Voronoi hopping
         operators and gauge-link path definitions are approved. Explicit
         provisional local diagnostic operators (`voronoi_fvm_provisional`, `V3A`,
         `VR2`, `VQ50`) are dispatched strictly by name; unknown labels fail fast.

Status:
  All GCP optical executions are SUSPENDED (`$0` GCP spend). Awaiting updated
  microscopic operator definitions and confirmed local optical comparisons before
  resuming production runs.

Scope Boundary:
  Euclidean finite-graph optical infrastructure only. Zero direct RNG imports,
  zero AST `Assert` nodes, strict `python3 -B -W error` clean. Does not run
  dynamical compact-U(1) MC (`P57B` DEFERRED) or supply an independent dynamical
  input for two-mouth 0PN free fall (`E06-2` PARKED).
"""

from __future__ import annotations

import argparse
import collections
import dataclasses
import hashlib
import itertools
import json
import math
import os
import pathlib
import sys
from typing import Any, Callable

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

import numpy as np
import scipy.linalg as sla
from scipy.linalg import blas
import scipy.spatial as spspat
import scipy.special as sps

OPTICS_ENGINE_VERSION = "probe58_optics_engine_v2"

ELL_0 = 0.65
RW_0 = 0.75
ACUT_0 = 0.60
TWIST_AP5 = (math.pi, math.pi, math.pi, math.pi, math.pi)


# ==============================================================================
# 1. DETERMINISTIC POINTS, CLIFFORD ALGEBRA, REGULATORS, & TWIST PROJECTORS
# ==============================================================================


def det_uniform_5d(seed_id: str, N: int, Ls: list[float] | tuple[float, ...]) -> np.ndarray:
    """Deterministic SHA-256 counter-mode uniform points in [0, L_mu)^5 (zero RNG)."""
    L_arr = np.asarray(Ls, dtype=np.float64)
    if L_arr.shape != (5,) or not np.isfinite(L_arr).all() or np.any(L_arr <= 0.0):
        raise ValueError("Ls must be a positive finite 5-vector")
    if isinstance(N, bool) or not isinstance(N, (int, np.integer)) or int(N) < 1:
        raise ValueError("N must be an integer >= 1")
    n_int = int(N)
    pts = np.empty((n_int, 5), dtype=np.float64)
    scale = 1.0 / float(1 << 64)
    for i in range(n_int):
        for mu in range(5):
            h = hashlib.sha256(f"{seed_id}:{i}:{mu}".encode("utf-8")).digest()
            pts[i, mu] = (int.from_bytes(h[:8], "big") * scale) * L_arr[mu]
    return pts


def _build_gam5() -> tuple[np.ndarray, ...]:
    s1 = np.array([[0.0, 1.0], [1.0, 0.0]], dtype=np.complex128)
    s2 = np.array([[0.0, -1.0j], [1.0j, 0.0]], dtype=np.complex128)
    s3 = np.array([[1.0, 0.0], [0.0, -1.0]], dtype=np.complex128)
    i2 = np.eye(2, dtype=np.complex128)
    g0 = np.kron(s1, s1)
    g1 = np.kron(s1, s2)
    g2 = np.kron(s1, s3)
    g3 = np.kron(s2, i2)
    g4 = np.kron(s3, i2)
    return (g0, g1, g2, g3, g4)


GAM5 = _build_gam5()


def reg_phi_fn(reg: str, a_cut: float) -> Callable[[np.ndarray], np.ndarray]:
    """Return spectral action trace function phi(x) for 'log' or 'K0'."""
    if reg == "log":
        def _phi_log(x: np.ndarray) -> np.ndarray:
            xv = np.maximum(np.asarray(x, dtype=np.float64), 1e-30)
            return np.log(xv)
        return _phi_log
    if reg == "K0":
        a_f = float(a_cut)
        if not math.isfinite(a_f) or a_f <= 0.0:
            raise ValueError("K0 regulator requires finite a_cut > 0")
        def _phi_k0(x: np.ndarray) -> np.ndarray:
            xv = np.maximum(np.asarray(x, dtype=np.float64), 1e-30)
            return -2.0 * sps.k0(2.0 * a_f * np.sqrt(xv))
        return _phi_k0
    raise ValueError(f"unknown regulator: {reg}")


def canonical_twist_tuple(tv: list[float] | tuple[float, ...] | np.ndarray) -> tuple[float, ...]:
    two_pi = 2.0 * math.pi
    out: list[float] = []
    for x in tv:
        v = float(x) % two_pi
        if abs(v - two_pi) < 1e-12 or abs(v) < 1e-12:
            v = 0.0
        out.append(round(v, 11))
    return tuple(out)


def conjugate_twist_tuple(tv: list[float] | tuple[float, ...] | np.ndarray) -> tuple[float, ...]:
    return canonical_twist_tuple([-float(x) for x in tv])


def is_real_twist(tv: list[float] | tuple[float, ...] | np.ndarray) -> bool:
    return canonical_twist_tuple(tv) == conjugate_twist_tuple(tv)


def verify_conjugate_twist_pairs(twists: list[list[float]]) -> bool:
    """Multiplicity-preserving closure check under tau -> -tau mod 2*pi (conjugate before rounding)."""
    if not twists:
        return False
    for t in twists:
        arr = np.asarray(t, dtype=np.float64)
        if arr.shape != (5,) or not np.isfinite(arr).all():
            return False
    return (
        collections.Counter(canonical_twist_tuple(t) for t in twists)
        == collections.Counter(conjugate_twist_tuple(t) for t in twists)
    )


def get_twist_set(name: str, wave_plane: str = "F01_F23") -> list[list[float]]:
    """Canonical twist projectors (AP5, PER5, 4-sign, 8-sign, 32-twist, 16-hol, L5_comp4)."""
    pi = math.pi
    if name == "AP5":
        return [[pi, pi, pi, pi, pi]]
    if name == "PER5":
        return [[0.0, 0.0, 0.0, 0.0, 0.0]]
    if name == "4-sign":
        return [[pi, t1, pi, t3, pi] for t1 in (0.0, pi) for t3 in (0.0, pi)]
    if name == "8-sign":
        if wave_plane == "F41_F23":
            return [[t0, t1, pi, t3, pi] for t0 in (0.0, pi) for t1 in (0.0, pi) for t3 in (0.0, pi)]
        return [[pi, t1, pi, t3, t4] for t1 in (0.0, pi) for t3 in (0.0, pi) for t4 in (0.0, pi)]
    if name == "32-twist":
        return [list(t) for t in itertools.product((0.0, pi), repeat=5)]
    if name == "16-hol":
        vals = (0.0, 0.5 * pi, pi, 1.5 * pi)
        return [[pi, t1, pi, t3, pi] for t1 in vals for t3 in vals]
    if name == "L5_comp4":
        return [[0.0, t1, 0.0, t3, pi] for t1 in (0.0, pi) for t3 in (0.0, pi)]
    raise ValueError(f"unknown twist set: {name}")


def _degenerate_twist_lifts(twist_vec: list[float] | tuple[float, ...] | np.ndarray) -> list[np.ndarray]:
    c_tw = canonical_twist_tuple(twist_vec)
    opts: list[list[float]] = []
    for x in c_tw:
        if abs(x - math.pi) < 1e-9:
            opts.append([-math.pi, +math.pi])
        elif x > math.pi:
            opts.append([x - 2.0 * math.pi])
        else:
            opts.append([x])
    lifts: list[np.ndarray] = [np.array([], dtype=np.float64)]
    for ch in opts:
        lifts = [np.append(v, val) for v in lifts for val in ch]
    return lifts


# ==============================================================================
# 2. WAVE PLANES, COVER-SPACE PEIERLS PHASES, & GENERALIZED COVARIANT Z_KIN
# ==============================================================================


def wave_plane_axes(wave_plane: str) -> tuple[int, int, int, int]:
    """Return (k_ax_f, pol_ax_f, k_ax_g, pol_ax_g) for Bianchi-consistent periodic waves."""
    if wave_plane == "F01_F23":
        return 0, 1, 2, 3
    if wave_plane == "F01_F21":
        return 0, 1, 2, 1
    if wave_plane == "F01_F24":
        return 0, 1, 2, 4
    if wave_plane == "F41_F23":
        return 4, 1, 2, 3
    raise ValueError(f"unknown wave_plane: {wave_plane}")


def straight_cover_edge_unit_phases(
    pts: np.ndarray,
    i_idx: np.ndarray,
    dx_edges: np.ndarray,
    Ls: list[float] | tuple[float, ...],
    wave_plane: str,
    harmonic_h: int,
) -> tuple[np.ndarray, np.ndarray, float, float]:
    """
    Exact analytical straight-line Peierls integral along ANY directed periodic
    cover-space displacement dx_edges[e] = x_{j,image} - x_i starting at pts[i_idx[e]]:
      A_{p1}(x_{k1}) = (f / q1) sin(q1 x_{k1}),   A_{p2}(x_{k2}) = (g / q2) sin(q2 x_{k2})
      theta_f(e) = (dx_{p1} / q1) sin(q1 (x_{i,k1} + dx_{k1}/2)) sinc(q1 dx_{k1} / (2 pi)).
    Valid identically for minimum-image links AND non-minimum-image Voronoi cover faces.
    Note: numpy.sinc(u) == sin(pi u) / (pi u).
    """
    k1, p1, k2, p2 = wave_plane_axes(wave_plane)
    q1 = (2.0 * math.pi * float(harmonic_h)) / float(Ls[k1])
    q2 = (2.0 * math.pi * float(harmonic_h)) / float(Ls[k2])
    xm1 = pts[i_idx, k1] + 0.5 * dx_edges[:, k1]
    xm2 = pts[i_idx, k2] + 0.5 * dx_edges[:, k2]
    th_f = (1.0 / q1) * dx_edges[:, p1] * np.sin(q1 * xm1) * np.sinc((q1 * dx_edges[:, k1]) / (2.0 * math.pi))
    th_g = (1.0 / q2) * dx_edges[:, p2] * np.sin(q2 * xm2) * np.sinc((q2 * dx_edges[:, k2]) / (2.0 * math.pi))
    return th_f, th_g, q1, q2


def dense_matrix_unit_phases(
    pts: np.ndarray,
    dx_mat: np.ndarray,
    Ls: list[float] | tuple[float, ...],
    wave_plane: str,
    harmonic_h: int,
) -> tuple[np.ndarray, np.ndarray, float, float]:
    """Exact antisymmetrized dense (N, N) straight-line Peierls unit phases (Gaussian baseline)."""
    k1, p1, k2, p2 = wave_plane_axes(wave_plane)
    q1 = (2.0 * math.pi * float(harmonic_h)) / float(Ls[k1])
    q2 = (2.0 * math.pi * float(harmonic_h)) / float(Ls[k2])
    xm1 = pts[:, k1][:, None] + 0.5 * dx_mat[:, :, k1]
    xm2 = pts[:, k2][:, None] + 0.5 * dx_mat[:, :, k2]
    th_f = (1.0 / q1) * dx_mat[:, :, p1] * np.sin(q1 * xm1) * np.sinc((q1 * dx_mat[:, :, k1]) / (2.0 * math.pi))
    th_g = (1.0 / q2) * dx_mat[:, :, p2] * np.sin(q2 * xm2) * np.sinc((q2 * dx_mat[:, :, k2]) / (2.0 * math.pi))
    th_f = 0.5 * (th_f - th_f.T)
    th_g = 0.5 * (th_g - th_g.T)
    return th_f, th_g, q1, q2


def compute_zkin_cov_sym(
    H: np.ndarray,
    pts: np.ndarray,
    Ls: list[float] | tuple[float, ...],
    k1_ax: int,
    q1: float,
    twist_vec: list[float] | tuple[float, ...] | np.ndarray,
    *,
    cell_norm_weights: np.ndarray | None = None,
    site_unitary: np.ndarray | None = None,
) -> float:
    """
    Seam-invariant, gauge-covariant, lift-averaged symmetric Rayleigh kinetic proxy
    for wrap-gauge operators:
      v_i(k; tau_lift) = S_i * b_i * exp(i (k e_{k1} - tau_lift / L) . x_i),
      Z_kin_cov_sym = avg_{lifts} [E(+q1) + E(-q1) - 2 E(0)] / (2 q1^2),
    where b_i defaults to 1/sqrt(N) (Gaussian baseline) or sqrt(v_i / V) (Voronoi FVM).
    """
    N = pts.shape[0]
    L_arr = np.asarray(Ls, dtype=np.float64)
    x_over_L = pts / L_arr[None, :]
    if cell_norm_weights is None:
        b_w = np.full(N, 1.0 / math.sqrt(float(N)), dtype=np.float64)
    else:
        b_w = np.asarray(cell_norm_weights, dtype=np.float64)
        if b_w.shape != (N,) or abs(float(np.dot(b_w, b_w)) - 1.0) > 1e-9:
            raise ValueError("cell_norm_weights must be a unit-L2 N-vector")
    ph_p = np.exp(+1.0j * q1 * pts[:, k1_ax])
    ph_m = ph_p.conj()
    s_u = np.ones(N, dtype=np.complex128) if site_unitary is None else np.asarray(site_unitary, dtype=np.complex128)
    lifts = _degenerate_twist_lifts(twist_vec)

    z_acc = 0.0
    for lift in lifts:
        carr = (s_u * b_w) * np.exp(-1.0j * (x_over_L @ lift))
        c_p = carr * ph_p
        c_m = carr * ph_m
        V = np.zeros((4 * N, 12), dtype=np.complex128)
        for a_i in range(4):
            V[a_i::4, a_i] = carr
            V[a_i::4, 4 + a_i] = c_p
            V[a_i::4, 8 + a_i] = c_m
        HV = H @ V
        norms2 = np.sum(HV.real * HV.real + HV.imag * HV.imag, axis=0)
        e0 = float(np.sum(norms2[0:4])) * 0.25
        ep = float(np.sum(norms2[4:8])) * 0.25
        em = float(np.sum(norms2[8:12])) * 0.25
        z_acc += (ep + em - 2.0 * e0) / (2.0 * q1 * q1)
    return float(z_acc / float(len(lifts)))


# ==============================================================================
# 3. INTERCHANGEABLE GEOMETRY BACKEND PROTOCOL & DATACLASSES
# ==============================================================================


@dataclasses.dataclass(frozen=True)
class PreparedOpticalGraph:
    """Backend-prepared geometry & wave-phase container passed to the optical harness."""
    geometry_id: str
    gauge_path_kind: str
    pts: np.ndarray
    Ls: tuple[float, ...]
    volume: float
    wave_plane: str
    harmonic_h: int
    q1: float
    q2: float
    k1_ax: int
    length_scale: float
    cell_norm_weights: np.ndarray
    metadata: dict[str, Any]
    payload: dict[str, Any]


@dataclasses.dataclass(frozen=True)
class NodeSpectraResult:
    """Spectra and optional kinetic proxy returned by a backend for one EM field node."""
    eB: np.ndarray
    eQ: np.ndarray | None
    z_kin_info: dict[str, float] | None = None


class OpticalGeometryBackend:
    """
    Abstract interchangeable geometry backend for Probe 58 optical evaluations.
    Any concrete geometry (Gaussian RGG, Periodic Voronoi FVM, Balanced Gaussian,
    etc.) encapsulates its hopping operators, Wilson term, cell normalization,
    and gauge-link path convention behind these four methods.
    """

    geometry_id: str = "abstract"
    gauge_path_kind: str = "unspecified"
    supported_operators: tuple[str, ...] = ()

    def describe_backend(self) -> dict[str, Any]:
        return {
            "geometry_id": self.geometry_id,
            "gauge_path_kind": self.gauge_path_kind,
            "supported_operators": list(self.supported_operators),
        }

    def prepare_graph(
        self,
        pts: np.ndarray,
        Ls: list[float] | tuple[float, ...],
        *,
        wave_plane: str = "F01_F23",
        harmonic_h: int = 1,
        **kwargs: Any,
    ) -> PreparedOpticalGraph:
        raise NotImplementedError

    def eval_node_spectra(
        self,
        graph: PreparedOpticalGraph,
        *,
        f_amp: float,
        g_amp: float,
        twist_vec: list[float] | tuple[float, ...] | np.ndarray,
        op_kind: str,
        m_val: float,
        xB_val: float,
        boson_only: bool = False,
        compute_zkin: bool = False,
        return_raw_eigs: bool = False,
        site_unitary: np.ndarray | None = None,
    ) -> NodeSpectraResult:
        raise NotImplementedError

    def supports_in_pass_mass_shift(self, op_kind: str) -> bool:
        return False

    def eval_flux_loop_control(self, graph: PreparedOpticalGraph) -> dict[str, Any]:
        raise NotImplementedError


# ==============================================================================
# 4. CONCRETE BACKEND 1: PRESERVED GAUSSIAN-RGG BASELINE (`probe58_v6`)
# ==============================================================================


class GaussianRGGOpticalBackend(OpticalGeometryBackend):
    """
    Preserved `probe58_v6` Gaussian Random Geometric Graph baseline backend.
    Bit-exact 2-live-matrix low-RSS implementation matching
    `probe_3d_stage3_s02_p58_optical_and_wall_suite.py` to < 1e-13.
    """

    geometry_id = "gaussian_rgg_v6_baseline"
    gauge_path_kind = "minimum_image_straight_line_peierls"
    supported_operators = ("3A", "R2", "Q_50")

    def __init__(self, ell: float = ELL_0, r_W: float = RW_0) -> None:
        if not (math.isfinite(ell) and math.isfinite(r_W) and ell > 0.0 and r_W > 0.0):
            raise ValueError("ell and r_W must be positive finite numbers")
        self.ell = float(ell)
        self.r_W = float(r_W)

    def describe_backend(self) -> dict[str, Any]:
        return {
            **super().describe_backend(),
            "ell": self.ell,
            "r_W": self.r_W,
            "microscopic_ops_status": "PRESERVED_BASELINE_V6",
        }

    def supports_in_pass_mass_shift(self, op_kind: str) -> bool:
        return op_kind == "Q_50"

    def prepare_graph(
        self,
        pts: np.ndarray,
        Ls: list[float] | tuple[float, ...],
        *,
        wave_plane: str = "F01_F23",
        harmonic_h: int = 1,
        **kwargs: Any,
    ) -> PreparedOpticalGraph:
        if isinstance(harmonic_h, bool) or not isinstance(harmonic_h, (int, np.integer)) or int(harmonic_h) < 1:
            raise ValueError("harmonic_h must be a positive integer")
        pts_a = np.asarray(pts, dtype=np.float64)
        Ls_t = tuple(float(x) for x in Ls)
        L_arr = np.asarray(Ls_t, dtype=np.float64)
        if pts_a.ndim != 2 or pts_a.shape[1] != 5 or pts_a.shape[0] < 1 or not np.isfinite(pts_a).all():
            raise ValueError("pts must be a finite (N, 5) array with N >= 1")
        if L_arr.shape != (5,) or not np.isfinite(L_arr).all() or np.any(L_arr <= 0.0):
            raise ValueError("Ls must be a positive finite 5-vector")
        N = pts_a.shape[0]
        Vol = float(math.prod(Ls_t))

        dx = pts_a[None, :, :] - pts_a[:, None, :]
        n_wrap = np.rint(dx / L_arr[None, None, :])
        dx = dx - L_arr[None, None, :] * n_wrap
        d2 = np.sum(dx * dx, axis=2)
        K = np.exp(-d2 / (2.0 * self.ell * self.ell))
        np.fill_diagonal(K, 0.0)
        deg = np.sum(K, axis=1)
        if np.any(deg <= 0.0):
            raise ArithmeticError("disconnected vertex in Gaussian RGG")
        inv_sq = 1.0 / np.sqrt(deg)
        W_real = K * inv_sq[:, None] * inv_sq[None, :]
        del d2, K, deg, inv_sq

        th_f, th_g, q1, q2 = dense_matrix_unit_phases(pts_a, dx, Ls_t, wave_plane, int(harmonic_h))
        k1_ax, _, _, _ = wave_plane_axes(wave_plane)
        b_w = np.full(N, 1.0 / math.sqrt(float(N)), dtype=np.float64)

        return PreparedOpticalGraph(
            geometry_id=self.geometry_id,
            gauge_path_kind=self.gauge_path_kind,
            pts=pts_a,
            Ls=Ls_t,
            volume=Vol,
            wave_plane=wave_plane,
            harmonic_h=int(harmonic_h),
            q1=float(q1),
            q2=float(q2),
            k1_ax=int(k1_ax),
            length_scale=self.ell,
            cell_norm_weights=b_w,
            metadata={"N": N, "ell": self.ell, "r_W": self.r_W, "rho_real": float(N) / Vol},
            payload={"W_real": W_real, "dx": dx, "n_wrap": n_wrap, "th_f": th_f, "th_g": th_g},
        )

    def eval_node_spectra(
        self,
        graph: PreparedOpticalGraph,
        *,
        f_amp: float,
        g_amp: float,
        twist_vec: list[float] | tuple[float, ...] | np.ndarray,
        op_kind: str,
        m_val: float,
        xB_val: float,
        boson_only: bool = False,
        compute_zkin: bool = False,
        return_raw_eigs: bool = False,
        site_unitary: np.ndarray | None = None,
    ) -> NodeSpectraResult:
        if (not boson_only) and (op_kind not in self.supported_operators):
            raise ValueError(f"unsupported operator {op_kind} for {self.geometry_id}")
        tv = np.asarray(twist_vec, dtype=np.float64)
        if tv.shape != (5,) or not np.isfinite(tv).all():
            raise ValueError("Expected five finite twist angles")
        W_real = graph.payload["W_real"]
        dx = graph.payload["dx"]
        n_wrap = graph.payload["n_wrap"]
        th_f = graph.payload["th_f"]
        th_g = graph.payload["th_g"]
        N = W_real.shape[0]

        phase = np.einsum("ijk,k->ij", n_wrap, tv)
        if f_amp != 0.0 or g_amp != 0.0:
            phase = phase + (float(f_amp) * th_f + float(g_amp) * th_g)
        W = W_real * np.exp(1.0j * phase)
        del phase
        if site_unitary is not None:
            su = np.asarray(site_unitary, dtype=np.complex128)
            W = su[:, None] * W * su[None, :].conj()

        lap = np.eye(N, dtype=np.complex128) - W
        L_sc = (2.0 / (self.ell * self.ell)) * lap
        eL = np.maximum(
            sla.eigvalsh(0.5 * (L_sc + L_sc.conj().T), lower=True, check_finite=False, overwrite_a=True, driver="evd"),
            0.0,
        )
        del L_sc
        eB_out = eL if return_raw_eigs else np.maximum(eL + float(xB_val), 1e-30)
        if boson_only:
            del W, lap
            return NodeSpectraResult(eB=eB_out, eQ=None, z_kin_info=None)

        lap_op = (lap @ lap) if op_kind == "R2" else lap
        del lap

        H = np.zeros((4 * N, 4 * N), dtype=np.complex128)
        inv_e2 = 1.0 / (self.ell * self.ell)
        for mu in range(5):
            g = GAM5[mu]
            Wdx = (inv_e2 * W) * dx[:, :, mu]
            for r_i in range(4):
                for c_i in range(4):
                    gv = g[r_i, c_i]
                    if gv != 0.0j:
                        H[r_i::4, c_i::4] += gv * Wdx
            del Wdx
        del W
        rw_e = self.r_W / self.ell
        for a_i in range(4):
            H[a_i::4, a_i::4] += rw_e * lap_op
        del lap_op
        if op_kind != "Q_50":
            H.flat[:: 4 * N + 1] += float(m_val)

        z_kin_info: dict[str, float] | None = None
        if compute_zkin:
            zk_cov = compute_zkin_cov_sym(
                H, graph.pts, graph.Ls, graph.k1_ax, graph.q1, twist_vec,
                cell_norm_weights=graph.cell_norm_weights, site_unitary=site_unitary,
            )
            psi_phase = np.exp(1.0j * graph.q1 * graph.pts[:, graph.k1_ax]) / math.sqrt(float(N))
            psi_0 = np.full(N, 1.0 / math.sqrt(float(N)), dtype=np.complex128)
            V_leg = np.zeros((4 * N, 8), dtype=np.complex128)
            for a_i in range(4):
                V_leg[a_i::4, a_i] = psi_phase
                V_leg[a_i::4, 4 + a_i] = psi_0
            HV_leg = H @ V_leg
            n2_leg = np.sum(HV_leg.real * HV_leg.real + HV_leg.imag * HV_leg.imag, axis=0)
            zk_leg = float(np.sum(n2_leg[0:4]) - np.sum(n2_leg[4:8])) / (4.0 * graph.q1 * graph.q1)
            z_kin_info = {"Z_kin_cov_sym": float(zk_cov), "Z_kin_v5_legacy": float(zk_leg)}

        Q = blas.zherk(1.0, H, trans=2, lower=1)
        del H
        eQ_raw = np.maximum(sla.eigvalsh(Q, lower=True, check_finite=False, overwrite_a=True, driver="evd"), 0.0)
        del Q
        if return_raw_eigs:
            return NodeSpectraResult(eB=eB_out, eQ=eQ_raw, z_kin_info=z_kin_info)
        eQ = (eQ_raw + float(m_val) * float(m_val)) if op_kind == "Q_50" else eQ_raw
        eQ = np.maximum(eQ, 1e-30)
        return NodeSpectraResult(eB=eB_out, eQ=eQ, z_kin_info=z_kin_info)

    def eval_flux_loop_control(self, graph: PreparedOpticalGraph) -> dict[str, Any]:
        """3-hop closed-lift simple-area triangle cosine flux control for Gaussian RGG baseline."""
        W_real = graph.payload["W_real"]
        dx = graph.payload["dx"]
        th_f = graph.payload["th_f"]
        th_g = graph.payload["th_g"]
        k1, p1, k2, p2 = wave_plane_axes(graph.wave_plane)
        N = W_real.shape[0]
        L_tol = 1e-10 * np.asarray(graph.Ls, dtype=np.float64)
        dx_k1, dx_p1 = dx[:, :, k1], dx[:, :, p1]
        dx_k2, dx_p2 = dx[:, :, k2], dx[:, :, p2]
        W3_f4 = W3_g4 = W3_f2g2 = 0.0
        for i in range(N):
            wi = W_real[i]
            af_jk = 0.5 * (dx_k1[i, :, None] * dx_p1[i, None, :] - dx_p1[i, :, None] * dx_k1[i, None, :])
            ag_jk = 0.5 * (dx_k2[i, :, None] * dx_p2[i, None, :] - dx_p2[i, :, None] * dx_k2[i, None, :])
            w_ijk = (wi[:, None] * wi[None, :]) * W_real
            # Restrict uniform Euclidean area control strictly to closed lifted triangles.
            closed = np.all(np.abs(dx[i, :, None, :] + dx - dx[i, None, :, :]) <= L_tol, axis=-1)
            w_ijk = w_ijk * closed
            W3_f4 += float(np.sum(w_ijk * (af_jk ** 4)))
            W3_g4 += float(np.sum(w_ijk * (ag_jk ** 4)))
            W3_f2g2 += float(np.sum(w_ijk * (af_jk ** 2) * (ag_jk ** 2)))
        c40_u = -(1.0 / 24.0) * W3_f4
        c04_u = -(1.0 / 24.0) * W3_g4
        c22_u = -(1.0 / 4.0) * W3_f2g2
        cavg_u = 0.5 * (c40_u + c04_u)
        ratio_u = float(c22_u / cavg_u) if abs(cavg_u) > 1e-30 else float("nan")
        return {
            "control_kind": "gaussian_3hop_closed_lift_uniform_flux",
            "C_40": float(c40_u), "C_04": float(c04_u), "C_22": float(c22_u),
            "ratio_C22_over_Cavg": ratio_u,
            "has_finite_wave_phases": bool(th_f.shape == (N, N) and th_g.shape == (N, N)),
        }


# ==============================================================================
# 5. CONCRETE BACKEND 2: SHARED VORONOI FINITE-VOLUME GEOMETRY ADAPTER
# ==============================================================================


def build_periodic_voronoi_faces(
    pts: np.ndarray,
    Ls: list[float] | tuple[float, ...],
    *,
    init_k: int = 180,
) -> dict[str, Any]:
    """
    Construct exact unoriented periodic 5D Voronoi faces on the covering space
    (including non-minimum-image, multi-image, and self-image faces) via
    5D HalfspaceIntersection + 4D ConvexHull face areas.
    Raises explicit ArithmeticError on cell inconsistency, box-guard breach, or
    non-simple Voronoi vertices (zero AST Assert nodes).
    """
    pts_a = np.asarray(pts, dtype=np.float64)
    L_arr = np.asarray(Ls, dtype=np.float64)
    if pts_a.ndim != 2 or pts_a.shape[1] != 5 or L_arr.shape != (5,):
        raise ValueError("pts must have shape (N, 5) and Ls length 5")
    n = pts_a.shape[0]
    tiles = np.array(list(itertools.product((-1, 0, 1), repeat=5)), dtype=np.int64)
    all_pts = (pts_a[None, :, :] + tiles[:, None, :] * L_arr[None, None, :]).reshape(-1, 5)
    tree = spspat.cKDTree(all_pts)
    k0 = min(int(init_k), all_pts.shape[0] - 1)

    ii: list[int] = []
    jj: list[int] = []
    dd: list[np.ndarray] = []
    ff: list[np.ndarray] = []
    nw: list[np.ndarray] = []
    max_neighbors = 0

    for i in range(n):
        _, ids = tree.query(pts_a[i], k=k0)
        ids = np.asarray(ids, dtype=np.int64)
        ids = ids[ids != (121 * n + i)]  # exclude self in tile (0,0,0,0,0), index 121 = (3^5 - 1)//2
        while True:
            x = all_pts[ids] - pts_a[i]
            half = np.c_[x, -0.5 * np.sum(x * x, axis=1)]
            hs = spspat.HalfspaceIntersection(half, np.zeros(5, dtype=np.float64))
            vv = hs.intersections
            near, look = tree.query(vv + pts_a[i])
            misses = np.unique(look[near < np.linalg.norm(vv, axis=1) - 1e-9])
            if len(misses) == 0:
                break
            ids2 = np.union1d(ids, misses)
            if len(ids2) == len(ids):
                raise ArithmeticError(f"Voronoi halfspace inconsistency at site {i}")
            ids = ids2
        if np.any(np.abs(vv) > 0.5 * L_arr[None, :] + 1e-9):
            raise ArithmeticError(f"Voronoi cell at site {i} exceeds +/-L/2 cover guard")
        max_neighbors = max(max_neighbors, len(ids))
        incident = np.asarray(hs.dual_facets, dtype=np.int64)
        if incident.shape != (len(vv), 5):
            raise ArithmeticError(f"non-simple 5D Voronoi vertex at site {i}: shape {incident.shape}")
        choices = incident.ravel()
        idx = np.argsort(choices)
        freq = np.bincount(choices, minlength=len(ids))
        offset = np.cumsum(freq) - freq
        for r in np.where(freq > 0)[0]:
            tile_idx = int(ids[r] // n)
            j = int(ids[r] % n)
            t_vec = tiles[tile_idx]
            if j < i or (j == i and tuple(int(v) for v in t_vec) < (0, 0, 0, 0, 0)):
                continue
            verts = vv[idx[offset[r] : offset[r] + freq[r]] // 5]
            plane = sla.null_space(x[r][None, :])
            area = float(spspat.ConvexHull(verts @ plane).volume)
            dist = float(np.linalg.norm(x[r]))
            if dist <= 0.0 or area <= 0.0:
                raise ArithmeticError(f"degenerate Voronoi face ({i}, {j})")
            ii.append(i)
            jj.append(j)
            dd.append(x[r].copy())
            ff.append((area / dist) * x[r])
            nw.append(t_vec.copy())

    i_arr = np.array(ii, dtype=np.int64)
    j_arr = np.array(jj, dtype=np.int64)
    disp_arr = np.array(dd, dtype=np.float64)
    flux_arr = np.array(ff, dtype=np.float64)
    wrap_arr = np.array(nw, dtype=np.int64)
    return {
        "i": i_arr, "j": j_arr, "disp": disp_arr, "flux": flux_arr, "n_wrap": wrap_arr,
        "max_neighbors": int(max_neighbors),
    }


def audit_voronoi_geometry(pts: np.ndarray, Ls: list[float] | tuple[float, ...], faces: dict[str, Any]) -> dict[str, Any]:
    """Verify endpoint lifts, wraps, normals, divergence, cell volumes, and matched slope tensors."""
    p = np.asarray(pts, dtype=np.float64)
    L_arr = np.asarray(Ls, dtype=np.float64)
    if (
        p.ndim != 2
        or p.shape[0] < 1
        or p.shape[1] != 5
        or L_arr.shape != (5,)
        or not np.isfinite(p).all()
        or not np.isfinite(L_arr).all()
        or np.any(L_arr <= 0.0)
    ):
        raise ValueError("Invalid periodic box or sites")
    n = int(p.shape[0])
    vol_tot = float(np.prod(L_arr))
    i_idx = np.asarray(faces["i"], dtype=np.int64)
    j_idx = np.asarray(faces["j"], dtype=np.int64)
    disp = np.asarray(faces["disp"], dtype=np.float64)
    flux = np.asarray(faces["flux"], dtype=np.float64)

    if (
        i_idx.ndim != 1
        or not i_idx.size
        or j_idx.shape != i_idx.shape
        or disp.shape != (len(i_idx), 5)
        or flux.shape != disp.shape
        or min(int(i_idx.min()), int(j_idx.min())) < 0
        or max(int(i_idx.max()), int(j_idx.max())) >= n
        or not np.isfinite(disp).all()
        or not np.isfinite(flux).all()
    ):
        raise ValueError("Invalid periodic faces")

    delta = p[j_idx] - p[i_idx]
    wraps = np.rint((disp - delta) / L_arr[None, :]).astype(np.int64)
    if float(np.max(np.abs(disp - delta - wraps * L_arr[None, :]) / L_arr[None, :])) > 1e-10:
        raise ValueError("Face displacements disagree with periodic lifts of input points")
    if "n_wrap" in faces:
        nw_in = np.asarray(faces["n_wrap"], dtype=np.int64)
        if nw_in.shape != wraps.shape or not np.array_equal(nw_in, wraps):
            raise ValueError("Face winding labels disagree with input points")

    dist = np.linalg.norm(disp, axis=1)
    area = np.linalg.norm(flux, axis=1)
    if min(float(dist.min()), float(area.min())) <= 0.0:
        raise ValueError("Degenerate edge or face")
    if float(np.max(np.linalg.norm(flux / area[:, None] - disp / dist[:, None], axis=1))) > 1e-9:
        raise ValueError("Inconsistent Voronoi face normal direction")

    cond = area / dist
    cell_vol = np.bincount(i_idx, area * dist / 10.0, minlength=n) + np.bincount(j_idx, area * dist / 10.0, minlength=n)
    vol_rel_err = abs(float(np.sum(cell_vol)) / vol_tot - 1.0)

    bal = np.zeros((n, 5), dtype=np.float64)
    np.add.at(bal, i_idx, flux)
    np.add.at(bal, j_idx, -flux)
    flux_res = float(np.max(np.linalg.norm(bal, axis=1)))

    ferm_tensor = (flux.T @ disp) / vol_tot
    scal_tensor = ((disp * cond[:, None]).T @ disp) / vol_tot
    ferm_tensor_err = float(np.max(np.abs(ferm_tensor - np.eye(5))))
    scal_tensor_err = float(np.max(np.abs(scal_tensor - np.eye(5))))
    nonmin_cnt = int(np.sum(np.any(np.abs(disp) > 0.5 * L_arr[None, :], axis=1)))
    self_cnt = int(np.sum(i_idx == j_idx))
    max_dist = float(np.max(dist))

    ok = bool(
        vol_rel_err < 1e-10
        and flux_res < 1e-10
        and ferm_tensor_err < 1e-10
        and scal_tensor_err < 1e-10
        and float(np.min(cell_vol)) > 0.0
    )
    return {
        "audit_passed": ok,
        "n_sites": n,
        "n_faces": int(len(i_idx)),
        "nonminimum_face_count": nonmin_cnt,
        "self_image_face_count": self_cnt,
        "max_face_distance": max_dist,
        "cell_vol_min": float(np.min(cell_vol)),
        "cell_vol_max": float(np.max(cell_vol)),
        "vol_sum_rel_err": float(vol_rel_err),
        "flux_balance_max_err": float(flux_res),
        "fermion_slope_tensor_err": float(ferm_tensor_err),
        "scalar_slope_tensor_err": float(scal_tensor_err),
        "cell_vol": cell_vol,
    }


class VoronoiFVMOpticalBackend(OpticalGeometryBackend):
    """
    Shared Voronoi Finite-Volume geometry adapter (Variant B geometry: common
    periodic cover-space Voronoi faces with analytically matched |k|^2 scalar
    and fermion leading dispersion).

    IMPORTANT PRODUCTION GUARD:
      Because both hopping operators and gauge-link paths change on the Voronoi
      tessellation, `allow_provisional_ops` defaults to `False`, causing
      `eval_node_spectra()` to raise `NotImplementedError` until updated
      microscopic optical operator and gauge-link path definitions are approved
      and compared locally. Explicit provisional local diagnostic labels:
        - `voronoi_fvm_provisional` / `V3A`: linear Wilson term (0.5 r_W ell B)
        - `VR2`: squared gauged Laplacian Wilson term (0.25 r_W ell^3 B^2)
        - `VQ50`: massless H_0 squared then shifted by +m^2 I
      All other operator labels are rejected with ValueError.
    """

    geometry_id = "voronoi_fvm_shared_v1"
    supported_operators = ("voronoi_fvm_provisional", "V3A", "VR2", "VQ50")

    def __init__(
        self,
        *,
        ell_wilson: float = ELL_0,
        r_W: float = RW_0,
        gauge_path_kind: str = "straight_cover_edge_peierls",
        gauge_path_fn: Callable[..., tuple[np.ndarray, np.ndarray, float, float]] | None = None,
        allow_provisional_ops: bool = False,
        face_cache_path: pathlib.Path | None = None,
    ) -> None:
        if not (math.isfinite(ell_wilson) and math.isfinite(r_W) and ell_wilson > 0.0 and r_W > 0.0):
            raise ValueError("positive finite Wilson parameters required")
        self.ell_wilson = float(ell_wilson)
        self.r_W = float(r_W)
        self.gauge_path_kind = str(gauge_path_kind)
        self.gauge_path_fn = gauge_path_fn
        self.allow_provisional_ops = bool(allow_provisional_ops)
        self.face_cache_path = face_cache_path

    def describe_backend(self) -> dict[str, Any]:
        return {
            **super().describe_backend(),
            "ell_wilson": self.ell_wilson,
            "r_W": self.r_W,
            "allow_provisional_ops": self.allow_provisional_ops,
            "microscopic_ops_status": (
                "PROVISIONAL_LOCAL_DIAGNOSTIC_ONLY"
                if self.allow_provisional_ops
                else "SUSPENDED_PENDING_UPDATED_MICROSCOPIC_OPERATORS"
            ),
        }

    def supports_in_pass_mass_shift(self, op_kind: str) -> bool:
        return op_kind == "VQ50"

    def prepare_graph(
        self,
        pts: np.ndarray,
        Ls: list[float] | tuple[float, ...],
        *,
        wave_plane: str = "F01_F23",
        harmonic_h: int = 1,
        faces: dict[str, Any] | None = None,
        **kwargs: Any,
    ) -> PreparedOpticalGraph:
        if isinstance(harmonic_h, bool) or not isinstance(harmonic_h, (int, np.integer)) or int(harmonic_h) < 1:
            raise ValueError("harmonic_h must be a positive integer")
        pts_a = np.asarray(pts, dtype=np.float64)
        Ls_t = tuple(float(x) for x in Ls)
        Vol = float(math.prod(Ls_t))

        if faces is None:
            if self.face_cache_path is not None and self.face_cache_path.is_file():
                with np.load(self.face_cache_path) as fz:
                    faces_d = {k: fz[k] for k in fz.files}
            else:
                faces_d = build_periodic_voronoi_faces(pts_a, Ls_t)
        else:
            faces_d = faces

        aud = audit_voronoi_geometry(pts_a, Ls_t, faces_d)
        if not aud["audit_passed"]:
            raise ArithmeticError(f"Voronoi geometry audit failed: { {k: v for k, v in aud.items() if k != 'cell_vol'} }")
        cell_vol = aud["cell_vol"]
        b_w = np.sqrt(cell_vol / Vol)

        i_idx = np.asarray(faces_d["i"], dtype=np.int64)
        j_idx = np.asarray(faces_d["j"], dtype=np.int64)
        disp = np.asarray(faces_d["disp"], dtype=np.float64)
        flux = np.asarray(faces_d["flux"], dtype=np.float64)
        dist = np.linalg.norm(disp, axis=1)
        area = np.linalg.norm(flux, axis=1)
        cond = area / dist
        n_wrap = (
            np.asarray(faces_d["n_wrap"], dtype=np.int64)
            if "n_wrap" in faces_d
            else np.rint((disp - (pts_a[j_idx] - pts_a[i_idx])) / np.asarray(Ls_t, dtype=np.float64)[None, :]).astype(np.int64)
        )

        if self.gauge_path_fn is not None:
            th_f, th_g, q1, q2 = self.gauge_path_fn(
                pts_a, i_idx, j_idx, disp, flux, cell_vol, Ls_t, wave_plane, int(harmonic_h)
            )
        else:
            th_f, th_g, q1, q2 = straight_cover_edge_unit_phases(pts_a, i_idx, disp, Ls_t, wave_plane, int(harmonic_h))
        k1_ax, _, _, _ = wave_plane_axes(wave_plane)

        meta = {k: v for k, v in aud.items() if k != "cell_vol"}
        meta["ell_wilson"] = self.ell_wilson
        meta["r_W"] = self.r_W
        meta["gauge_path_custom"] = self.gauge_path_fn is not None
        return PreparedOpticalGraph(
            geometry_id=self.geometry_id,
            gauge_path_kind=self.gauge_path_kind,
            pts=pts_a,
            Ls=Ls_t,
            volume=Vol,
            wave_plane=wave_plane,
            harmonic_h=int(harmonic_h),
            q1=float(q1),
            q2=float(q2),
            k1_ax=int(k1_ax),
            length_scale=self.ell_wilson,
            cell_norm_weights=b_w,
            metadata=meta,
            payload={
                "i": i_idx, "j": j_idx, "disp": disp, "flux": flux, "n_wrap": n_wrap,
                "cond": cond, "cell_vol": cell_vol, "th_f": th_f, "th_g": th_g,
            },
        )

    def _assemble_variant_b_pair(
        self,
        graph: PreparedOpticalGraph,
        edge_phase: np.ndarray,
        m_val: float,
        op_kind: str = "V3A",
        *,
        boson_only: bool = False,
    ) -> tuple[np.ndarray, np.ndarray | None]:
        """Assemble the shared Variant B (B, H) pair for given per-face U(1) edge phases."""
        if (not boson_only) and (op_kind not in self.supported_operators):
            raise ValueError(f"Unsupported Voronoi operator {op_kind!r}")
        n = graph.pts.shape[0]
        i_idx = graph.payload["i"]
        j_idx = graph.payload["j"]
        flux = graph.payload["flux"]
        cond = graph.payload["cond"]
        vol = graph.payload["cell_vol"]

        t = np.exp(1.0j * edge_phase) / np.sqrt(vol[i_idx] * vol[j_idx])
        diag_cond = (np.bincount(i_idx, cond, minlength=n) + np.bincount(j_idx, cond, minlength=n)) / vol
        W_sc = np.zeros((n, n), dtype=np.complex128)
        np.add.at(W_sc, (i_idx, j_idx), cond * t)
        B = np.diag(diag_cond).astype(np.complex128) - W_sc - W_sc.conj().T
        if boson_only:
            return B, None

        lap = (0.5 * self.ell_wilson * self.ell_wilson) * (B @ B) if op_kind == "VR2" else B
        H = (0.5 * self.r_W * self.ell_wilson) * np.kron(lap, np.eye(4, dtype=np.complex128))
        if op_kind != "VQ50":
            H.flat[:: 4 * n + 1] += float(m_val)
        W_dir = np.zeros((n, n), dtype=np.complex128)
        for mu in range(5):
            W_dir.fill(0.0j)
            np.add.at(W_dir, (i_idx, j_idx), flux[:, mu] * t)
            D_mu = 0.5 * (W_dir - W_dir.conj().T)
            g = GAM5[mu]
            for r_i in range(4):
                for c_i in range(4):
                    gv = g[r_i, c_i]
                    if gv != 0.0j:
                        H[r_i::4, c_i::4] += gv * D_mu
        return B, H

    def verify_zero_field_matched_dispersion(
        self, graph: PreparedOpticalGraph, *, k_probe: float = 0.005, axis: int = 0
    ) -> dict[str, Any]:
        """
        Pure zero-EM-field verification of the Variant B matched leading dispersion:
          - Constant mode b_i = sqrt(v_i / V) lies in ker(B) and ker(H) at k=0, m=0;
          - At small wave vector k = k_probe e_axis: lambda_min(B)/k^2 ~ 1 and
            sigma_{1..4}(H)^2 / k^2 ~ 1 simultaneously without fitting.
        """
        disp = graph.payload["disp"]
        b_w = graph.cell_norm_weights

        B0, H0 = self._assemble_variant_b_pair(graph, np.zeros(len(disp), dtype=np.float64), m_val=0.0, op_kind="V3A")
        if H0 is None:
            raise ArithmeticError("expected Dirac matrix for zero-field dispersion verification")
        const_B_res = float(np.linalg.norm(B0 @ b_w))
        phi0 = np.kron(b_w[:, None], np.eye(4, dtype=np.complex128))
        const_H_res = float(np.linalg.norm(H0 @ phi0, ord=2))
        del B0, H0

        k_vec = np.zeros(5, dtype=np.float64)
        k_vec[int(axis)] = float(k_probe)
        Bk, Hk = self._assemble_variant_b_pair(graph, disp @ k_vec, m_val=0.0, op_kind="V3A")
        if Hk is None:
            raise ArithmeticError("expected Dirac matrix for zero-field dispersion verification")
        eB0 = float(sla.eigvalsh(0.5 * (Bk + Bk.conj().T), subset_by_index=[0, 0], check_finite=False)[0])
        Qk = blas.zherk(1.0, Hk, trans=2, lower=1)
        eQ4 = sla.eigvalsh(Qk, lower=True, subset_by_index=[0, 3], check_finite=False, overwrite_a=True)
        del Bk, Hk, Qk
        k2 = float(k_probe * k_probe)
        scal_ratio = eB0 / k2
        ferm_ratios = [float(x / k2) for x in eQ4]
        return {
            "axis": int(axis),
            "k_probe": float(k_probe),
            "const_B_residual": const_B_res,
            "const_H_residual": const_H_res,
            "scalar_lambda_over_k2": float(scal_ratio),
            "fermion_sigma2_over_k2_quartet": ferm_ratios,
            "max_rel_dev_from_unit_cone": float(max(abs(scal_ratio - 1.0), max(abs(r - 1.0) for r in ferm_ratios))),
        }

    def eval_node_spectra(
        self,
        graph: PreparedOpticalGraph,
        *,
        f_amp: float,
        g_amp: float,
        twist_vec: list[float] | tuple[float, ...] | np.ndarray,
        op_kind: str,
        m_val: float,
        xB_val: float,
        boson_only: bool = False,
        compute_zkin: bool = False,
        return_raw_eigs: bool = False,
        site_unitary: np.ndarray | None = None,
    ) -> NodeSpectraResult:
        if not self.allow_provisional_ops:
            raise NotImplementedError(
                "VoronoiFVMOpticalBackend optical evaluation is suspended pending updated "
                "microscopic hopping operator and gauge-link path definitions (set "
                "allow_provisional_ops=True only for explicit local diagnostic experiments)."
            )
        if (not boson_only) and (op_kind not in self.supported_operators):
            raise ValueError(f"Unsupported Voronoi operator {op_kind!r}")
        tv = np.asarray(twist_vec, dtype=np.float64)
        if tv.shape != (5,) or not np.isfinite(tv).all():
            raise ValueError("Expected five finite twist angles")
        # Wrap-gauge convention matching GaussianRGGOpticalBackend and compute_zkin_cov_sym:
        # Voronoi n_wrap satisfies disp = p_j - p_i + L * n_wrap (opposite sign to Gaussian n_wrap).
        edge_phase = -(graph.payload["n_wrap"] @ tv)
        if f_amp != 0.0 or g_amp != 0.0:
            edge_phase = edge_phase + (float(f_amp) * graph.payload["th_f"] + float(g_amp) * graph.payload["th_g"])
        B, H = self._assemble_variant_b_pair(
            graph, edge_phase, m_val=float(m_val), op_kind=op_kind, boson_only=boson_only
        )
        if site_unitary is not None:
            su = np.asarray(site_unitary, dtype=np.complex128)
            B = su[:, None] * B * su[None, :].conj()
            if H is not None:
                su4 = np.repeat(su, 4)
                H = su4[:, None] * H * su4[None, :].conj()

        eL = np.maximum(sla.eigvalsh(0.5 * (B + B.conj().T), lower=True, check_finite=False, overwrite_a=True, driver="evd"), 0.0)
        del B
        eB_out = eL if return_raw_eigs else np.maximum(eL + float(xB_val), 1e-30)
        if boson_only or H is None:
            return NodeSpectraResult(eB=eB_out, eQ=None, z_kin_info=None)

        z_kin_info: dict[str, float] | None = None
        if compute_zkin:
            zk_cov = compute_zkin_cov_sym(
                H, graph.pts, graph.Ls, graph.k1_ax, graph.q1, twist_vec,
                cell_norm_weights=graph.cell_norm_weights, site_unitary=site_unitary,
            )
            z_kin_info = {"Z_kin_cov_sym": float(zk_cov)}

        Q = blas.zherk(1.0, H, trans=2, lower=1)
        del H
        eQ_raw = np.maximum(sla.eigvalsh(Q, lower=True, check_finite=False, overwrite_a=True, driver="evd"), 0.0)
        del Q
        if return_raw_eigs:
            return NodeSpectraResult(eB=eB_out, eQ=eQ_raw, z_kin_info=z_kin_info)
        shifted = (eQ_raw + float(m_val) * float(m_val)) if op_kind == "VQ50" else eQ_raw
        eQ_out = np.maximum(shifted, 1e-30)
        return NodeSpectraResult(eB=eB_out, eQ=eQ_out, z_kin_info=z_kin_info)

    def eval_flux_loop_control(self, graph: PreparedOpticalGraph) -> dict[str, Any]:
        return {
            "control_kind": "voronoi_flux_loop_pending_micro_ops",
            "status": "PENDING_UPDATED_GAUGE_LINK_PATHS",
            "n_faces": int(graph.metadata["n_faces"]),
            "nonminimum_face_count": int(graph.metadata["nonminimum_face_count"]),
        }


# ==============================================================================
# 6. GEOMETRY-INDEPENDENT OPTICAL EXTRACTORS (13-PT, 17-PT LIGHT, ODD-RAY, CONJ PAIR)
# ==============================================================================


def extract_13pt_from_raw_actions(
    raw_actions: dict[str, dict[str, dict[str, float]]],
    h_em: float,
    sp_keys: tuple[str, ...] = ("bos", "ferm", "tot"),
) -> dict[str, Any]:
    """Apply exact 13-point O(h^4) Richardson quartic & quadratic weights to even-symmetrized actions."""
    V4 = np.array(
        [
            [1.0, 1.0, 1.0, 1.0],
            [0.0, 0.25, 1.0, 4.0],
            [0.0, 1.0 / 16.0, 1.0, 16.0],
            [0.0, 1.0 / 64.0, 1.0, 64.0],
        ],
        dtype=np.float64,
    )
    w_t2 = np.linalg.solve(V4, np.array([0.0, 1.0, 0.0, 0.0])) / (h_em * h_em)
    w_t4 = np.array([189.0, -256.0, 68.0, -1.0], dtype=np.float64) / (36.0 * (h_em ** 4))

    extracted: dict[str, Any] = {}
    for rname, r_blk in raw_actions.items():
        extracted[rname] = {}
        for sp_k in sp_keys:
            if sp_k not in r_blk or not r_blk[sp_k]:
                continue
            ua = r_blk[sp_k]
            u0 = float(ua["0"])
            g_ray: dict[str, float] = {}
            cond_ray: dict[str, float] = {}
            q2_ray: dict[str, float] = {}
            for rtag in ("f", "g", "p", "m"):
                vec = np.array([u0, ua[f"{rtag}_h2"], ua[f"{rtag}_h"], ua[f"{rtag}_2h"]], dtype=np.float64)
                val4 = float(np.dot(w_t4, vec))
                g_ray[rtag] = val4
                cond_ray[rtag] = float(np.sum(np.abs(w_t4 * vec)) / max(abs(val4), 1e-30))
                q2_ray[rtag] = float(np.dot(w_t2, vec))
            g40 = g_ray["f"]
            g04 = g_ray["g"]
            g22 = 0.5 * (g_ray["p"] + g_ray["m"]) - g40 - g04
            g_odd = 0.5 * (g_ray["p"] - g_ray["m"])
            g_avg = 0.5 * (g40 + g04)
            c40 = (8.0 / 3.0) * g40
            c04 = (8.0 / 3.0) * g04
            c22 = 4.0 * g22
            c_avg = 0.5 * (c40 + c04)
            c_sum = c40 + c04
            pure_imb = float((c40 - c04) / c_sum) if abs(c_sum) > 1e-30 else None
            z_em_f = 4.0 * q2_ray["f"]
            z_em_g = 4.0 * q2_ray["g"]
            extracted[rname][sp_k] = {
                "g_40": float(g40),
                "g_04": float(g04),
                "g_22": float(g22),
                "g_p_ray": float(g_ray["p"]),
                "g_m_ray": float(g_ray["m"]),
                "g_odd": float(g_odd),
                "odd_sum_a31_plus_a13": float(g_odd),
                "g_avg": float(g_avg),
                "C_40": float(c40),
                "C_04": float(c04),
                "C_22": float(c22),
                "C_avg": float(c_avg),
                "pure_imbalance": pure_imb,
                "SD_even": float(c40 + c04 + c22),
                "Z_EM_f": float(z_em_f),
                "Z_EM_g": float(z_em_g),
                "Z_EM_avg": float(0.5 * (z_em_f + z_em_g)),
                "max_stencil_cond": float(max(cond_ray.values())),
            }
    return extracted


def resolve_both_odd_quartics(
    g_40: float, g_04: float, g_22: float, g_odd_sum: float, g_ray12: float
) -> dict[str, float]:
    """Combine 4-ray odd sum g_odd = a_31 + a_13 with (1, 1/2) ray to resolve (a_31, a_13)."""
    even_12 = float(g_40) + 0.0625 * float(g_04) + 0.25 * float(g_22)
    odd_12 = float(g_ray12) - even_12
    a_31 = (8.0 / 3.0) * (odd_12 - 0.125 * float(g_odd_sum))
    a_13 = float(g_odd_sum) - a_31
    return {
        "g_31": float(a_31),
        "g_13": float(a_13),
        "a_31": float(a_31),
        "a_13": float(a_13),
        "odd_diff_a31_minus_a13": float(a_31 - a_13),
        "odd_sum_a31_plus_a13": float(a_31 + a_13),
        "max_abs_odd": float(max(abs(a_31), abs(a_13))),
    }


def _checked_graph(
    backend: OpticalGeometryBackend,
    pts: np.ndarray,
    Ls: list[float] | tuple[float, ...],
    plane: str,
    harmonic: int,
    graph: PreparedOpticalGraph | None,
) -> PreparedOpticalGraph:
    if isinstance(harmonic, bool) or not isinstance(harmonic, (int, np.integer)) or int(harmonic) < 1:
        raise ValueError("Expected a positive integer harmonic")
    h_int = int(harmonic)
    if graph is None:
        graph = backend.prepare_graph(pts, Ls, wave_plane=plane, harmonic_h=h_int)
    pts_a = np.asarray(pts, dtype=np.float64)
    Ls_a = np.asarray(Ls, dtype=np.float64)
    if (
        graph.geometry_id != backend.geometry_id
        or graph.gauge_path_kind != backend.gauge_path_kind
        or graph.wave_plane != plane
        or graph.harmonic_h != h_int
        or not np.array_equal(pts_a, graph.pts)
        or not np.array_equal(Ls_a, np.asarray(graph.Ls, dtype=np.float64))
    ):
        raise ValueError("Prepared geometry, point set, or wave does not match the request")
    for key in ("ell", "r_W", "ell_wilson"):
        if key in graph.metadata and graph.metadata[key] != getattr(backend, key, None):
            raise ValueError(f"Backend parameter mismatch: {key}")
    if "gauge_path_custom" in graph.metadata:
        if bool(graph.metadata["gauge_path_custom"]) != (getattr(backend, "gauge_path_fn", None) is not None):
            raise ValueError("Backend gauge_path_fn custom-hook mismatch")
    return graph


def _check_twist(twist: list[float] | tuple[float, ...] | np.ndarray) -> None:
    v = np.asarray(twist, dtype=np.float64)
    if v.shape != (5,) or not np.isfinite(v).all():
        raise ValueError("Five finite twist angles required")


def _identity(
    graph: PreparedOpticalGraph,
    twist: list[float] | tuple[float, ...] | np.ndarray,
    a_cut: float,
) -> dict[str, Any]:
    """Bind deterministic numeric graph digest, twist, regulator cutoff, and engine version."""
    h = hashlib.sha256()
    for key, val in [
        ("points", graph.pts),
        ("box", np.asarray(graph.Ls, dtype=np.float64)),
        ("weights", graph.cell_norm_weights),
        *sorted(graph.payload.items()),
    ]:
        a = np.ascontiguousarray(val)
        if a.dtype.hasobject:
            raise ValueError("Unsupported graph payload for deterministic pairing")
        h.update(str((key, a.shape, a.dtype.str)).encode("utf-8"))
        h.update(memoryview(a).cast("B"))
    return {
        "twist_vec": [float(v) for v in twist],
        "a_fixed": float(a_cut),
        "graph_digest": h.hexdigest(),
        "engine_version": OPTICS_ENGINE_VERSION,
    }


def _pair_records(
    rec_pos: dict[str, Any], rec_neg: dict[str, Any], keys: tuple[str, ...]
) -> tuple[dict[str, Any], dict[str, Any]]:
    if not isinstance(rec_pos, dict) or not isinstance(rec_neg, dict):
        raise ValueError("Conjugate records must be dicts")
    if "result" not in rec_pos or "result" not in rec_neg:
        raise ValueError("Conjugate records must contain 'result'")
    p, n = rec_pos["result"], rec_neg["result"]
    if not isinstance(p, dict) or not isinstance(n, dict):
        raise ValueError("Conjugate record 'result' payloads must be dicts")
    for key in (
        "engine_version",
        "geometry_id",
        "gauge_path_kind",
        "graph_digest",
        "wave_plane",
        "harmonic_h",
        "op_kind",
        "q1",
        "q2",
        "a_fixed",
        *keys,
    ):
        if key not in p or key not in n or p[key] != n[key]:
            raise ValueError(f"Conjugate pair mismatch: {key}")
    for z in (p, n):
        if "twist_vec" not in z:
            raise ValueError("Missing twist_vec in conjugate record")
        _check_twist(z["twist_vec"])
    tw_sum = np.asarray(p["twist_vec"], dtype=np.float64) + np.asarray(n["twist_vec"], dtype=np.float64)
    if not np.allclose(np.exp(1.0j * tw_sum), 1.0, atol=1e-11, rtol=0.0):
        raise ValueError("Records have nonconjugate twists")
    return p, n


def _even_pair(a: Any, b: Any) -> tuple[Any, float]:
    diff = 0.0

    def combine(u: Any, v: Any, tag: str = "") -> Any:
        nonlocal diff
        if isinstance(u, dict):
            if not isinstance(v, dict) or set(u.keys()) != set(v.keys()):
                raise ValueError("Pair has different node sets or regulators")
            return {k: combine(w, v[k], k) for k, w in u.items()}
        fu, fv = float(u), float(v)
        if not (math.isfinite(fu) and math.isfinite(fv)):
            raise ValueError("Nonfinite pair input")
        if tag == "0":
            diff = max(diff, abs(fu - fv))
        return 0.5 * (fu + fv)

    sym = combine(a, b)
    if diff > 1e-11:
        raise ArithmeticError(f"Charge-conjugation origin mismatch: {diff:.3e}")
    return sym, float(diff)


def eval_optical_13pt(
    backend: OpticalGeometryBackend,
    pts: np.ndarray,
    Ls: list[float] | tuple[float, ...],
    twist_vec: list[float] | tuple[float, ...],
    op_kind: str,
    m_val: float,
    *,
    wave_plane: str = "F01_F23",
    harmonic_h: int = 1,
    h_em: float = 0.12,
    a_fixed: float = ACUT_0,
    include_matched_am: bool = True,
    boson_only: bool = False,
    prepared_graph: PreparedOpticalGraph | None = None,
) -> dict[str, Any]:
    """Geometry-independent 13-point Richardson O(h^4) optical evaluator."""
    graph = _checked_graph(backend, pts, Ls, wave_plane, harmonic_h, prepared_graph)
    _check_twist(twist_vec)
    Vol = graph.volume
    if (
        not math.isfinite(h_em)
        or h_em <= 0.0
        or not math.isfinite(m_val)
        or m_val < 0.0
        or (include_matched_am and m_val == 0.0)
    ):
        raise ValueError("Invalid step or mass")
    xB_val = float(m_val) * float(m_val)
    a_matched = (0.9 / float(m_val)) if include_matched_am else 0.0

    regs = [("log", 0.0), ("K0_fixed", float(a_fixed))]
    if include_matched_am:
        regs.append(("K0_matched", a_matched))
    reg_fns = {rn: reg_phi_fn("log" if rn == "log" else "K0", av) for rn, av in regs}

    rays = {"f": (1.0, 0.0), "g": (0.0, 1.0), "p": (1.0, 1.0), "m": (1.0, -1.0)}
    nodes: list[tuple[str, float, float]] = [("0", 0.0, 0.0)]
    for rtag, (cf_r, cg_r) in rays.items():
        for stag, mult in (("h2", 0.5), ("h", 1.0), ("2h", 2.0)):
            nodes.append((f"{rtag}_{stag}", mult * h_em * cf_r, mult * h_em * cg_r))

    sp_keys: tuple[str, ...] = ("bos",) if boson_only else ("bos", "ferm", "tot")
    raw_actions: dict[str, dict[str, dict[str, float]]] = {rn: {sk: {} for sk in sp_keys} for rn, _ in regs}
    min_bos_gap = float("inf")
    min_ferm_gap: float | None = None if boson_only else float("inf")
    low_spec_origin: dict[str, list[float]] = {}
    Z_kin_cov_sym: float | None = None
    Z_kin_v5_legacy: float | None = None

    for ntag, fv, gv in nodes:
        res_n = backend.eval_node_spectra(
            graph,
            f_amp=fv, g_amp=gv, twist_vec=twist_vec, op_kind=op_kind,
            m_val=float(m_val), xB_val=xB_val, boson_only=boson_only,
            compute_zkin=(ntag == "0" and not boson_only),
        )
        if res_n.z_kin_info is not None:
            Z_kin_cov_sym = res_n.z_kin_info.get("Z_kin_cov_sym")
            Z_kin_v5_legacy = res_n.z_kin_info.get("Z_kin_v5_legacy")
        if ntag == "0":
            low_spec_origin["bos_eigs_4"] = [float(x) for x in res_n.eB[:4]]
            if res_n.eQ is not None:
                low_spec_origin["ferm_eigs_4"] = [float(x) for x in res_n.eQ[:4]]
        min_bos_gap = min(min_bos_gap, math.sqrt(float(res_n.eB[0])))
        if res_n.eQ is not None and min_ferm_gap is not None:
            min_ferm_gap = min(min_ferm_gap, math.sqrt(float(res_n.eQ[0])))
        for rn, phi_fn in reg_fns.items():
            sb = float(2.0 * np.sum(phi_fn(res_n.eB)) / Vol)
            raw_actions[rn]["bos"][ntag] = sb
            if res_n.eQ is not None:
                sf = float(-0.5 * np.sum(phi_fn(res_n.eQ)) / Vol)
                raw_actions[rn]["ferm"][ntag] = sf
                raw_actions[rn]["tot"][ntag] = sb + sf

    is_real_tw = is_real_twist(twist_vec)
    extracted = extract_13pt_from_raw_actions(raw_actions, h_em, sp_keys=sp_keys) if is_real_tw else None
    return {
        **_identity(graph, twist_vec, a_fixed),
        "geometry_id": graph.geometry_id,
        "gauge_path_kind": graph.gauge_path_kind,
        "op_kind": "BOSON_ONLY" if boson_only else op_kind,
        "m_val": float(m_val),
        "xB_val": float(xB_val),
        "wave_plane": wave_plane,
        "harmonic_h": int(harmonic_h),
        "q1": float(graph.q1),
        "q2": float(graph.q2),
        "q1_ell": float(graph.q1 * graph.length_scale),
        "h_em": float(h_em),
        "Z_kin_cov_sym": None if Z_kin_cov_sym is None else float(Z_kin_cov_sym),
        "Z_kin_v5_legacy": None if Z_kin_v5_legacy is None else float(Z_kin_v5_legacy),
        "Z_kin_q": None if Z_kin_cov_sym is None else float(Z_kin_cov_sym),
        "min_bos_gap": float(min_bos_gap),
        "min_ferm_gap": None if min_ferm_gap is None else float(min_ferm_gap),
        "low_spec_origin": low_spec_origin,
        "is_real_twist": bool(is_real_tw),
        "complex_twist_unpaired": bool(not is_real_tw),
        "raw_actions": raw_actions,
        "extracted": extracted,
    }


def _remap_step(
    raw_17: dict[str, dict[str, dict[str, float]]], is_primary: bool
) -> dict[str, dict[str, dict[str, float]]]:
    m_map = {"h2": "r1", "h": "r2", "2h": "r3"} if is_primary else {"h2": "r0", "h": "r1", "2h": "r2"}
    out_r: dict[str, dict[str, dict[str, float]]] = {}
    for rn, rblk in raw_17.items():
        out_r[rn] = {}
        for sk, umap in rblk.items():
            sub = {"0": umap["0"]}
            for rtag in ("f", "g", "p", "m"):
                for skey, rkey in m_map.items():
                    sub[f"{rtag}_{skey}"] = umap[f"{rtag}_{rkey}"]
            out_r[rn][sk] = sub
    return out_r


def eval_optical_light_17pt(
    backend: OpticalGeometryBackend,
    pts: np.ndarray,
    Ls: list[float] | tuple[float, ...],
    twist_vec: list[float] | tuple[float, ...],
    op_kind: str,
    masses: list[float],
    *,
    wave_plane: str = "F01_F23",
    harmonic_h: int = 1,
    h_primary: float = 0.03,
    h_check: float = 0.015,
    a_fixed: float = ACUT_0,
    prepared_graph: PreparedOpticalGraph | None = None,
) -> dict[str, Any]:
    """Geometry-independent 17-node nested light-mass optical bundle evaluator."""
    if len(masses) < 1:
        raise ValueError("masses must be non-empty")
    if not all(math.isfinite(m) and m > 0.0 for m in masses):
        raise ValueError("Positive finite masses required for matched K0")
    if len({f"m={m:.2f}" for m in masses}) != len(masses):
        raise ValueError("Multiple masses collide in two-decimal output keys")
    if not (math.isfinite(h_primary) and math.isfinite(h_check) and h_primary > 0.0 and h_check > 0.0):
        raise ValueError("Invalid step")
    use_shift = backend.supports_in_pass_mass_shift(op_kind)
    if (not use_shift) and len(masses) != 1:
        raise ValueError(f"in-pass mass shift not supported for ({backend.geometry_id}, {op_kind})")
    if abs(h_primary - 2.0 * h_check) > 1e-12:
        raise ValueError("nested 17-node union requires h_primary == 2 * h_check")

    graph = _checked_graph(backend, pts, Ls, wave_plane, harmonic_h, prepared_graph)
    _check_twist(twist_vec)
    Vol = graph.volume
    rays = {"f": (1.0, 0.0), "g": (0.0, 1.0), "p": (1.0, 1.0), "m": (1.0, -1.0)}
    radii_tags = [("r0", 0.5 * h_check), ("r1", h_check), ("r2", h_primary), ("r3", 2.0 * h_primary)]
    nodes: list[tuple[str, float, float]] = [("0", 0.0, 0.0)]
    for rtag, (cf_r, cg_r) in rays.items():
        for rt_lbl, rad in radii_tags:
            nodes.append((f"{rtag}_{rt_lbl}", rad * cf_r, rad * cg_r))

    phi_log = reg_phi_fn("log", 0.0)
    phi_k0f = reg_phi_fn("K0", a_fixed)
    phi_k0m_by_m = {mv: reg_phi_fn("K0", 0.9 / mv) for mv in masses}

    raw_by_m: dict[str, dict[str, dict[str, dict[str, float]]]] = {
        f"m={mv:.2f}": {rn: {sk: {} for sk in ("bos", "ferm", "tot")} for rn in ("log", "K0_fixed", "K0_matched")}
        for mv in masses
    }
    min_bos_gap_by_m = {f"m={mv:.2f}": float("inf") for mv in masses}
    min_ferm_gap_by_m = {f"m={mv:.2f}": float("inf") for mv in masses}
    Z_kin_cov_sym: float | None = None
    Z_kin_v5_legacy: float | None = None

    m_build = 0.0 if use_shift else float(masses[0])
    for ntag, fv, gv in nodes:
        res_n = backend.eval_node_spectra(
            graph,
            f_amp=fv, g_amp=gv, twist_vec=twist_vec, op_kind=op_kind,
            m_val=m_build, xB_val=0.0, boson_only=False,
            compute_zkin=(ntag == "0"), return_raw_eigs=True,
        )
        if res_n.z_kin_info is not None:
            Z_kin_cov_sym = res_n.z_kin_info.get("Z_kin_cov_sym")
            Z_kin_v5_legacy = res_n.z_kin_info.get("Z_kin_v5_legacy")
        if res_n.eQ is None:
            raise ArithmeticError("expected fermion eigenvalues for light 17-pt bundle")
        for mv in masses:
            mk = f"m={mv:.2f}"
            eB_m = np.maximum(res_n.eB + mv * mv, 1e-30)
            eQ_m = np.maximum((res_n.eQ + mv * mv) if use_shift else res_n.eQ, 1e-30)
            min_bos_gap_by_m[mk] = min(min_bos_gap_by_m[mk], math.sqrt(float(eB_m[0])))
            min_ferm_gap_by_m[mk] = min(min_ferm_gap_by_m[mk], math.sqrt(float(eQ_m[0])))
            for rn, pfn in (("log", phi_log), ("K0_fixed", phi_k0f), ("K0_matched", phi_k0m_by_m[mv])):
                sb = float(2.0 * np.sum(pfn(eB_m)) / Vol)
                sf = float(-0.5 * np.sum(pfn(eQ_m)) / Vol)
                raw_by_m[mk][rn]["bos"][ntag] = sb
                raw_by_m[mk][rn]["ferm"][ntag] = sf
                raw_by_m[mk][rn]["tot"][ntag] = sb + sf

    by_mass: dict[str, Any] = {}
    is_real_tw = is_real_twist(twist_vec)
    for mv in masses:
        mk = f"m={mv:.2f}"
        ext_p = extract_13pt_from_raw_actions(_remap_step(raw_by_m[mk], True), h_primary) if is_real_tw else None
        ext_c = extract_13pt_from_raw_actions(_remap_step(raw_by_m[mk], False), h_check) if is_real_tw else None
        step_linf: dict[str, float] = {}
        if ext_p is not None and ext_c is not None:
            for rn in ("log", "K0_fixed", "K0_matched"):
                tp, tc = ext_p[rn]["tot"], ext_c[rn]["tot"]
                diff_inf = max(abs(tp["C_40"] - tc["C_40"]), abs(tp["C_04"] - tc["C_04"]), abs(tp["C_22"] - tc["C_22"]))
                norm_inf = max(abs(tc["C_40"]), abs(tc["C_04"]), abs(tc["C_22"]), 1e-30)
                step_linf[rn] = float(diff_inf / norm_inf)
        by_mass[mk] = {
            "m_val": float(mv), "xB_val": float(mv * mv),
            "min_bos_gap": float(min_bos_gap_by_m[mk]), "min_ferm_gap": float(min_ferm_gap_by_m[mk]),
            "extracted_primary_h0p03": ext_p, "extracted_check_h0p015": ext_c,
            "step_linf_rel_diff": step_linf, "raw_actions_17": raw_by_m[mk],
        }
    return {
        **_identity(graph, twist_vec, a_fixed),
        "geometry_id": graph.geometry_id, "gauge_path_kind": graph.gauge_path_kind,
        "op_kind": op_kind, "masses": [float(m) for m in masses],
        "in_pass_mass_shift_used": bool(use_shift and len(masses) > 1),
        "wave_plane": wave_plane, "harmonic_h": int(harmonic_h),
        "q1": float(graph.q1), "q2": float(graph.q2),
        "q1_ell": float(graph.q1 * graph.length_scale),
        "h_em_primary": float(h_primary), "h_em_check": float(h_check),
        "n_union_nodes": len(nodes),
        "Z_kin_cov_sym": None if Z_kin_cov_sym is None else float(Z_kin_cov_sym),
        "Z_kin_v5_legacy": None if Z_kin_v5_legacy is None else float(Z_kin_v5_legacy),
        "is_real_twist": bool(is_real_tw),
        "complex_twist_unpaired": bool(not is_real_tw),
        "by_mass": by_mass,
    }


def _extract_ray(raw_ray: dict[str, dict[str, dict[str, float]]], h_em: float) -> dict[str, dict[str, float]]:
    w_t4 = np.array([189.0, -256.0, 68.0, -1.0], dtype=np.float64) / (36.0 * (h_em ** 4))
    g_ray12: dict[str, dict[str, float]] = {}
    for rn in raw_ray:
        g_ray12[rn] = {}
        for sk in ("bos", "ferm", "tot"):
            ua = raw_ray[rn][sk]
            vec = np.array([ua["0"], ua["h2"], ua["h"], ua["2h"]], dtype=np.float64)
            g_ray12[rn][sk] = float(np.dot(w_t4, vec))
    return g_ray12


def eval_optical_odd_ray_audit(
    backend: OpticalGeometryBackend,
    pts: np.ndarray,
    Ls: list[float] | tuple[float, ...],
    twist_vec: list[float] | tuple[float, ...],
    op_kind: str,
    m_val: float,
    *,
    wave_plane: str = "F01_F23",
    harmonic_h: int = 1,
    h_em: float = 0.12,
    ray_dir: tuple[float, float] = (1.0, 0.5),
    a_fixed: float = ACUT_0,
    include_matched_am: bool = True,
    prepared_graph: PreparedOpticalGraph | None = None,
) -> dict[str, Any]:
    """Geometry-independent blind (1, 1/2) odd-ray audit evaluator."""
    graph = _checked_graph(backend, pts, Ls, wave_plane, harmonic_h, prepared_graph)
    _check_twist(twist_vec)
    Vol = graph.volume
    if (
        not math.isfinite(h_em)
        or h_em <= 0.0
        or not math.isfinite(m_val)
        or m_val < 0.0
        or (include_matched_am and m_val == 0.0)
    ):
        raise ValueError("Invalid step or mass")
    rf, rg = float(ray_dir[0]), float(ray_dir[1])
    if not (math.isfinite(rf) and math.isfinite(rg)) or (rf == 0.0 and rg == 0.0):
        raise ValueError("ray_dir must be a finite nonzero 2-tuple")

    xB_val = float(m_val) * float(m_val)
    regs = [("log", 0.0), ("K0_fixed", float(a_fixed))]
    if include_matched_am:
        regs.append(("K0_matched", 0.9 / float(m_val)))
    reg_fns = {rn: reg_phi_fn("log" if rn == "log" else "K0", av) for rn, av in regs}

    nodes = [
        ("0", 0.0, 0.0),
        ("h2", 0.5 * h_em * rf, 0.5 * h_em * rg),
        ("h", h_em * rf, h_em * rg),
        ("2h", 2.0 * h_em * rf, 2.0 * h_em * rg),
    ]
    raw_ray: dict[str, dict[str, dict[str, float]]] = {rn: {sk: {} for sk in ("bos", "ferm", "tot")} for rn, _ in regs}
    for ntag, fv, gv in nodes:
        res_n = backend.eval_node_spectra(
            graph, f_amp=fv, g_amp=gv, twist_vec=twist_vec, op_kind=op_kind,
            m_val=float(m_val), xB_val=xB_val, boson_only=False, compute_zkin=False,
        )
        if res_n.eQ is None:
            raise ArithmeticError("expected fermion eigenvalues for odd-ray audit")
        for rn, phi_fn in reg_fns.items():
            sb = float(2.0 * np.sum(phi_fn(res_n.eB)) / Vol)
            sf = float(-0.5 * np.sum(phi_fn(res_n.eQ)) / Vol)
            raw_ray[rn]["bos"][ntag] = sb
            raw_ray[rn]["ferm"][ntag] = sf
            raw_ray[rn]["tot"][ntag] = sb + sf

    is_real_tw = is_real_twist(twist_vec)
    g_ray12 = _extract_ray(raw_ray, h_em) if is_real_tw else None
    return {
        **_identity(graph, twist_vec, a_fixed),
        "geometry_id": graph.geometry_id, "gauge_path_kind": graph.gauge_path_kind,
        "op_kind": op_kind, "m_val": float(m_val), "ray_dir": [rf, rg],
        "wave_plane": wave_plane, "harmonic_h": int(harmonic_h), "h_em": float(h_em),
        "q1": float(graph.q1), "q2": float(graph.q2),
        "is_real_twist": bool(is_real_tw),
        "complex_twist_unpaired": bool(not is_real_tw),
        "raw_actions_ray12": raw_ray, "g_ray12": g_ray12,
    }


def extract_optical_from_conjugate_pair(rec_pos: dict[str, Any], rec_neg: dict[str, Any]) -> dict[str, Any]:
    """Pair verified raw 13-node complex-conjugate records (+tau, -tau) before Richardson extraction."""
    p, n = _pair_records(rec_pos, rec_neg, ("h_em", "m_val"))
    raw, diff = _even_pair(p["raw_actions"], n["raw_actions"])
    return {"origin_max_diff": diff, "extracted": extract_13pt_from_raw_actions(raw, float(p["h_em"]))}


def extract_odd_ray_from_conjugate_pair(rec_pos: dict[str, Any], rec_neg: dict[str, Any]) -> dict[str, Any]:
    """Pair verified raw odd-ray complex-conjugate records (+tau, -tau) before quartic extraction."""
    p, n = _pair_records(rec_pos, rec_neg, ("h_em", "m_val", "ray_dir"))
    raw, diff = _even_pair(p["raw_actions_ray12"], n["raw_actions_ray12"])
    return {"origin_max_diff": diff, "g_ray12": _extract_ray(raw, float(p["h_em"]))}


def extract_light_from_conjugate_pair(rec_pos: dict[str, Any], rec_neg: dict[str, Any]) -> dict[str, Any]:
    """Pair verified raw 17-node light-bundle complex-conjugate records (+tau, -tau) before extraction."""
    p, n = _pair_records(rec_pos, rec_neg, ("h_em_primary", "h_em_check", "masses"))
    if set(p["by_mass"].keys()) != set(n["by_mass"].keys()):
        raise ValueError("Mismatched light bundles")
    out: dict[str, Any] = {}
    for key, v in p["by_mass"].items():
        raw, diff = _even_pair(v["raw_actions_17"], n["by_mass"][key]["raw_actions_17"])
        out[key] = {
            "origin_max_diff": diff,
            "primary": extract_13pt_from_raw_actions(_remap_step(raw, True), float(p["h_em_primary"])),
            "check": extract_13pt_from_raw_actions(_remap_step(raw, False), float(p["h_em_check"])),
        }
    return {"by_mass": out}


# ==============================================================================
# 7. SELF-TEST: BASELINE PARITY + VORONOI GEOMETRY, GAUGE, & PAIRING REGRESSIONS
# ==============================================================================


def run_self_test() -> dict[str, Any]:
    """
    Fast guarded local verification (~6-15 s, $0 GCP spend):
      1. Baseline parity (< 1e-13) of `GaussianRGGOpticalBackend` against preserved
         `probe_3d_stage3_s02_p58_optical_and_wall_suite.py` (`probe58_v6`) when present;
      2. Closed-lift 3-hop Gaussian uniform-flux control check;
      3. Twist-closure check (`16-hol` passes, unpaired/invalid rejected), plus
         complex-twist pairing integrity for 13-pt, 17-pt light, and odd-ray
         (duplicate positive-twist record MUST raise ValueError);
      4. Periodic 5D Voronoi FVM geometry audit + zero-field matched |k|^2 dispersion
         + production guard check (`allow_provisional_ops=False` -> NotImplementedError);
      5. Explicit Voronoi provisional operator dispatch (`V3A`/`VR2`/`VQ50`/reject
         unknown), `F01_F21` shared polarization, `VQ50` exact m^2 shift, wrap-gauge
         invariance of spectra & `Z_kin_cov_sym` under +2pi twist shifts, periodic
         coordinate lifts, and site-unitary transforms on AP5 and a complex twist;
      6. Geometry/cache/reuse/mass-key guards rejecting mismatched inputs.
    """
    Ls4 = [4.0, 4.0, 4.0, 4.0, 4.0]
    pts48 = det_uniform_5d("p58_engine_parity_s0", 48, Ls4)
    g_be = GaussianRGGOpticalBackend()
    g_graph48 = g_be.prepare_graph(pts48, Ls4, wave_plane="F01_F23", harmonic_h=1)

    # 1. Optional baseline parity against preserved v6 suite
    v6_parity: dict[str, Any] = {"available": False}
    here = pathlib.Path(__file__).resolve().parent
    if str(here) not in sys.path:
        sys.path.insert(0, str(here))
    try:
        import probe_3d_stage3_s02_p58_optical_and_wall_suite as v6_base
    except ImportError:
        v6_base = None

    if v6_base is not None and hasattr(v6_base, "_eval_optical_13pt_graph"):
        max_heavy_diff = 0.0
        for op_k in ("3A", "R2", "Q_50"):
            r_new = eval_optical_13pt(g_be, pts48, Ls4, list(TWIST_AP5), op_k, 1.50, prepared_graph=g_graph48)
            r_old = v6_base._eval_optical_13pt_graph(pts48, Ls4, list(TWIST_AP5), op_k, 1.50)
            for rn in ("log", "K0_fixed", "K0_matched"):
                for ck in ("C_40", "C_04", "C_22", "g_odd", "g_avg", "Z_EM_avg"):
                    max_heavy_diff = max(
                        max_heavy_diff,
                        abs(float(r_new["extracted"][rn]["tot"][ck]) - float(r_old["extracted"][rn]["tot"][ck])),
                    )
            max_heavy_diff = max(max_heavy_diff, abs(float(r_new["Z_kin_cov_sym"]) - float(r_old["Z_kin_cov_sym"])))

        max_light_diff: float | None = None
        if hasattr(v6_base, "_eval_optical_light_17pt_bundle"):
            l_new = eval_optical_light_17pt(
                g_be, pts48, Ls4, list(TWIST_AP5), "Q_50", [0.25, 0.40, 0.60], prepared_graph=g_graph48
            )
            l_old = v6_base._eval_optical_light_17pt_bundle(pts48, Ls4, list(TWIST_AP5), "Q_50", [0.25, 0.40, 0.60])
            max_light_diff = 0.0
            for mk in ("m=0.25", "m=0.40", "m=0.60"):
                for rn in ("log", "K0_fixed", "K0_matched"):
                    for ck in ("C_40", "C_04", "C_22"):
                        max_light_diff = max(
                            max_light_diff,
                            abs(
                                float(l_new["by_mass"][mk]["extracted_primary_h0p03"][rn]["tot"][ck])
                                - float(l_old["by_mass"][mk]["extracted_primary_h0p03"][rn]["tot"][ck])
                            ),
                        )

        max_odd_diff: float | None = None
        if hasattr(v6_base, "_eval_optical_odd_ray_audit"):
            o_new = eval_optical_odd_ray_audit(
                g_be, pts48, Ls4, list(TWIST_AP5), "3A", 1.50, include_matched_am=False, prepared_graph=g_graph48
            )
            o_old = v6_base._eval_optical_odd_ray_audit(pts48, Ls4, list(TWIST_AP5), "3A", 1.50)
            max_odd_diff = max(
                abs(float(o_new["g_ray12"][rn]["tot"]) - float(o_old["g_ray12"][rn]))
                for rn in ("log", "K0_fixed")
            )

        v6_parity = {
            "available": True,
            "max_heavy_13pt_abs_diff": float(max_heavy_diff),
            "max_light_17pt_abs_diff": max_light_diff,
            "max_odd_ray12_abs_diff": max_odd_diff,
        }

    # 2. Closed-lift 3-hop Gaussian uniform-flux control
    flux_ctrl = g_be.eval_flux_loop_control(g_graph48)

    # 3. Twist closure + complex conjugate pairing regressions (13-pt, light 17-pt, odd-ray)
    tw_16_ok = verify_conjugate_twist_pairs(get_twist_set("16-hol"))
    tw_bad_rejected = not verify_conjugate_twist_pairs([[math.pi, 0.5 * math.pi, math.pi, math.pi, math.pi]])

    tw_p = [math.pi, 0.5 * math.pi, math.pi, math.pi, math.pi]
    tw_m = [math.pi, 1.5 * math.pi, math.pi, math.pi, math.pi]
    cp_p = eval_optical_13pt(g_be, pts48, Ls4, tw_p, "3A", 1.50, prepared_graph=g_graph48)
    cp_m = eval_optical_13pt(g_be, pts48, Ls4, tw_m, "3A", 1.50, prepared_graph=g_graph48)
    unpaired_ok = bool(cp_p["extracted"] is None and cp_m["extracted"] is None and cp_p["complex_twist_unpaired"])
    pair_13 = extract_optical_from_conjugate_pair({"result": cp_p}, {"result": cp_m})

    dup_pair_rejected = False
    try:
        extract_optical_from_conjugate_pair({"result": cp_p}, {"result": cp_p})
    except ValueError:
        dup_pair_rejected = True

    odd_p = eval_optical_odd_ray_audit(g_be, pts48, Ls4, tw_p, "3A", 1.50, include_matched_am=False, prepared_graph=g_graph48)
    odd_m = eval_optical_odd_ray_audit(g_be, pts48, Ls4, tw_m, "3A", 1.50, include_matched_am=False, prepared_graph=g_graph48)
    odd_unpaired_ok = bool(odd_p["g_ray12"] is None and odd_m["g_ray12"] is None and odd_p["complex_twist_unpaired"])
    pair_odd = extract_odd_ray_from_conjugate_pair({"result": odd_p}, {"result": odd_m})

    l_p = eval_optical_light_17pt(g_be, pts48, Ls4, tw_p, "Q_50", [0.25, 0.40], prepared_graph=g_graph48)
    l_m = eval_optical_light_17pt(g_be, pts48, Ls4, tw_m, "Q_50", [0.25, 0.40], prepared_graph=g_graph48)
    pair_light = extract_light_from_conjugate_pair({"result": l_p}, {"result": l_m})
    light_origin_diff = max(float(v["origin_max_diff"]) for v in pair_light["by_mass"].values())

    # 4. Periodic Voronoi FVM geometry + zero-field dispersion + production guard on N=64
    pts64 = det_uniform_5d("p58_voronoi_selftest_s0", 64, Ls4)
    pts64_b = det_uniform_5d("p58_voronoi_selftest_s1", 64, Ls4)
    v_be_guard = VoronoiFVMOpticalBackend(allow_provisional_ops=False)
    v_graph = v_be_guard.prepare_graph(pts64, Ls4, wave_plane="F01_F23", harmonic_h=1)
    v_disp = v_be_guard.verify_zero_field_matched_dispersion(v_graph, k_probe=0.005, axis=0)
    guard_blocked = False
    try:
        v_be_guard.eval_node_spectra(
            v_graph, f_amp=0.0, g_amp=0.0, twist_vec=TWIST_AP5,
            op_kind="voronoi_fvm_provisional", m_val=0.35, xB_val=0.1225,
        )
    except NotImplementedError:
        guard_blocked = True

    # 5. Voronoi provisional operator dispatch, F01_F21, VQ50 mass shift, & gauge/twist invariance
    v_be = VoronoiFVMOpticalBackend(allow_provisional_ops=True)
    v_graph_shared = v_be.prepare_graph(pts64, Ls4, wave_plane="F01_F21", harmonic_h=1, faces=v_graph.payload)
    r_prov = v_be.eval_node_spectra(
        v_graph, f_amp=0.03, g_amp=0.02, twist_vec=TWIST_AP5,
        op_kind="voronoi_fvm_provisional", m_val=0.25, xB_val=0.0625, compute_zkin=True,
    )
    r_v3a = v_be.eval_node_spectra(
        v_graph, f_amp=0.03, g_amp=0.02, twist_vec=TWIST_AP5,
        op_kind="V3A", m_val=0.25, xB_val=0.0625, compute_zkin=True,
    )
    r_vr2 = v_be.eval_node_spectra(
        v_graph, f_amp=0.03, g_amp=0.02, twist_vec=TWIST_AP5,
        op_kind="VR2", m_val=0.25, xB_val=0.0625, compute_zkin=True,
    )
    r_vq50 = v_be.eval_node_spectra(
        v_graph, f_amp=0.03, g_amp=0.02, twist_vec=TWIST_AP5,
        op_kind="VQ50", m_val=0.25, xB_val=0.0625, compute_zkin=True,
    )
    r_vq50_raw = v_be.eval_node_spectra(
        v_graph, f_amp=0.03, g_amp=0.02, twist_vec=TWIST_AP5,
        op_kind="VQ50", m_val=0.0, xB_val=0.0, return_raw_eigs=True,
    )
    r_shared = v_be.eval_node_spectra(
        v_graph_shared, f_amp=0.03, g_amp=0.02, twist_vec=TWIST_AP5,
        op_kind="V3A", m_val=0.25, xB_val=0.0625,
    )
    prov_eq_v3a = float(np.max(np.abs(r_prov.eQ - r_v3a.eQ))) if (r_prov.eQ is not None and r_v3a.eQ is not None) else float("inf")
    vr2_diff_v3a = float(np.max(np.abs(r_vr2.eQ - r_v3a.eQ))) if (r_vr2.eQ is not None and r_v3a.eQ is not None) else 0.0
    vq50_diff_v3a = float(np.max(np.abs(r_vq50.eQ - r_v3a.eQ))) if (r_vq50.eQ is not None and r_v3a.eQ is not None) else 0.0
    vq50_shift_err = (
        float(np.max(np.abs(r_vq50.eQ - (r_vq50_raw.eQ + 0.25 * 0.25))))
        if (r_vq50.eQ is not None and r_vq50_raw.eQ is not None)
        else float("inf")
    )
    shared_diff_sep = float(np.max(np.abs(r_shared.eQ - r_v3a.eQ))) if (r_shared.eQ is not None and r_v3a.eQ is not None) else 0.0

    bad_op_rejected = False
    try:
        v_be.eval_node_spectra(
            v_graph, f_amp=0.0, g_amp=0.0, twist_vec=TWIST_AP5,
            op_kind="NONEXISTENT_OP", m_val=0.25, xB_val=0.0625,
        )
    except ValueError:
        bad_op_rejected = True

    # Wrap-gauge invariance of spectra & Z_kin_cov_sym (+2pi twist shift, periodic coordinate lift, site unitary)
    tw_shift_delta = 2.0 * math.pi * np.array([1.0, 2.0, 3.0, 1.0, 3.0], dtype=np.float64)
    su_det = np.exp(1.0j * np.linspace(0.13, 2.71, pts64.shape[0]))
    shifts_int = np.array([[(i + mu) % 3 - 1 for mu in range(5)] for i in range(pts64.shape[0])], dtype=np.int64)
    pts64_lifted = pts64 + shifts_int * np.asarray(Ls4, dtype=np.float64)[None, :]
    faces_lifted = {
        "i": v_graph.payload["i"],
        "j": v_graph.payload["j"],
        "disp": v_graph.payload["disp"],
        "flux": v_graph.payload["flux"],
        "n_wrap": v_graph.payload["n_wrap"] - (shifts_int[v_graph.payload["j"]] - shifts_int[v_graph.payload["i"]]),
    }
    v_graph_lifted = v_be.prepare_graph(pts64_lifted, Ls4, wave_plane="F01_F23", harmonic_h=1, faces=faces_lifted)

    max_gauge_spec_err = 0.0
    max_gauge_zkin_err = 0.0
    for tw_base in (list(TWIST_AP5), [math.pi, 0.37, -1.12, 0.5 * math.pi, 2.1]):
        r0 = v_be.eval_node_spectra(v_graph, f_amp=0.0, g_amp=0.0, twist_vec=tw_base, op_kind="V3A", m_val=0.25, xB_val=0.0625, compute_zkin=True)
        r_2pi = v_be.eval_node_spectra(v_graph, f_amp=0.0, g_amp=0.0, twist_vec=np.asarray(tw_base) + tw_shift_delta, op_kind="V3A", m_val=0.25, xB_val=0.0625, compute_zkin=True)
        r_su = v_be.eval_node_spectra(v_graph, f_amp=0.0, g_amp=0.0, twist_vec=tw_base, op_kind="V3A", m_val=0.25, xB_val=0.0625, compute_zkin=True, site_unitary=su_det)
        r_lift = v_be.eval_node_spectra(v_graph_lifted, f_amp=0.0, g_amp=0.0, twist_vec=tw_base, op_kind="V3A", m_val=0.25, xB_val=0.0625, compute_zkin=True)
        for rc in (r_2pi, r_su, r_lift):
            if r0.eQ is not None and rc.eQ is not None:
                max_gauge_spec_err = max(max_gauge_spec_err, float(np.max(np.abs(r0.eQ - rc.eQ))))
            if r0.z_kin_info is not None and rc.z_kin_info is not None:
                max_gauge_zkin_err = max(
                    max_gauge_zkin_err,
                    abs(float(r0.z_kin_info["Z_kin_cov_sym"]) - float(rc.z_kin_info["Z_kin_cov_sym"])),
                )

    # 6. Mismatched geometry/reuse/mass-key guards
    mismatched_faces_rejected = False
    try:
        audit_voronoi_geometry(pts64_b, Ls4, v_graph.payload)
    except ValueError:
        mismatched_faces_rejected = True

    mismatched_wave_rejected = False
    try:
        eval_optical_13pt(g_be, pts48, Ls4, list(TWIST_AP5), "3A", 1.50, wave_plane="F01_F21", prepared_graph=g_graph48)
    except ValueError:
        mismatched_wave_rejected = True

    colliding_mass_rejected = False
    try:
        eval_optical_light_17pt(g_be, pts48, Ls4, list(TWIST_AP5), "Q_50", [0.251, 0.252], prepared_graph=g_graph48)
    except ValueError:
        colliding_mass_rejected = True

    v6_ok = (
        True
        if not v6_parity["available"]
        else (
            v6_parity["max_heavy_13pt_abs_diff"] < 1e-13
            and (v6_parity["max_light_17pt_abs_diff"] is None or v6_parity["max_light_17pt_abs_diff"] < 1e-13)
            and (v6_parity["max_odd_ray12_abs_diff"] is None or v6_parity["max_odd_ray12_abs_diff"] < 1e-11)
        )
    )
    passed = bool(
        v6_ok
        and math.isfinite(flux_ctrl["ratio_C22_over_Cavg"])
        and tw_16_ok
        and tw_bad_rejected
        and unpaired_ok
        and dup_pair_rejected
        and odd_unpaired_ok
        and pair_13["origin_max_diff"] < 1e-12
        and pair_odd["origin_max_diff"] < 1e-12
        and light_origin_diff < 1e-12
        and v_graph.metadata["audit_passed"] is True
        and v_disp["const_B_residual"] < 1e-12
        and v_disp["const_H_residual"] < 1e-12
        and v_disp["max_rel_dev_from_unit_cone"] < 1e-3
        and guard_blocked
        and prov_eq_v3a == 0.0
        and vr2_diff_v3a > 1e-3
        and vq50_diff_v3a > 1e-3
        and vq50_shift_err < 1e-12
        and shared_diff_sep > 1e-6
        and bad_op_rejected
        and max_gauge_spec_err < 1e-12
        and max_gauge_zkin_err < 1e-12
        and mismatched_faces_rejected
        and mismatched_wave_rejected
        and colliding_mass_rejected
    )
    return {
        "engine_version": OPTICS_ENGINE_VERSION,
        "passed": passed,
        "gaussian_baseline_parity": v6_parity,
        "gaussian_closed_lift_flux_control": flux_ctrl,
        "twist_and_pairing_checks": {
            "hol16_closure_passed": tw_16_ok,
            "unpaired_twist_set_rejected": tw_bad_rejected,
            "complex_13pt_unpaired_suppressed": unpaired_ok,
            "duplicate_complex_pair_rejected": dup_pair_rejected,
            "complex_odd_ray_unpaired_suppressed": odd_unpaired_ok,
            "conjugate_13pt_origin_diff": float(pair_13["origin_max_diff"]),
            "conjugate_odd_origin_diff": float(pair_odd["origin_max_diff"]),
            "conjugate_light_origin_diff": float(light_origin_diff),
        },
        "voronoi_fvm_adapter": {
            "geometry_audit": v_graph.metadata,
            "zero_field_matched_dispersion": v_disp,
            "production_guard_refused_without_final_ops": guard_blocked,
            "provisional_eq_v3a_diff": prov_eq_v3a,
            "vr2_vs_v3a_max_diff": vr2_diff_v3a,
            "vq50_vs_v3a_max_diff": vq50_diff_v3a,
            "vq50_exact_mass_shift_err": vq50_shift_err,
            "f01_f21_vs_f01_f23_max_diff": shared_diff_sep,
            "unknown_operator_rejected": bad_op_rejected,
            "wrap_gauge_max_spec_err": max_gauge_spec_err,
            "wrap_gauge_max_zkin_err": max_gauge_zkin_err,
        },
        "integrity_guards": {
            "mismatched_voronoi_faces_rejected": mismatched_faces_rejected,
            "mismatched_prepared_wave_rejected": mismatched_wave_rejected,
            "colliding_mass_keys_rejected": colliding_mass_rejected,
        },
    }


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Probe 58 Separated Geometry-Interchangeable Optics Engine")
    parser.add_argument("--self-test", action="store_true", help="Run baseline parity + Voronoi geometry, gauge, & guard checks")
    args = parser.parse_args(argv)
    if args.self_test:
        res = run_self_test()
        print(json.dumps(res, indent=2, sort_keys=True, allow_nan=False))
        return 0 if res["passed"] else 1
    parser.print_help()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
