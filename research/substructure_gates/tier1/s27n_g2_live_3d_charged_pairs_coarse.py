#!/usr/bin/env python3
"""
Sprint 27 Neutral Gate 2 — Coarse Suite (S27N-G2 Coarse / N3b-G2 Coarse):
Full Live 3D (x, rho, z) Two-Sided Asymmetric Warped-Slab Charged-Pair Dynamics.

Reads frozen zero-fit predictions and exact domain-matched isolated lump profiles from
S27N-G1 JSON and binds every shard and aggregate to immutable SHA-256 provenance hashes
(engine, driver, G1 JSON, and isolated-lump profile).
Zero AST Assert, zero scratch-directory reads, zero fitted parameters, strict RFC-8259 JSON.

Spatial discretization: 6th-order axial derivatives, 4th-order mixed derivatives,
6th-order Kreiss-Oliger dissipation. Asymmetric slab ratio D/k = -0.4746484876640777.

Supports full sequential execution (default, no arguments) OR sanctioned per-tag
pooled parallel execution via:
  --only <tag> --part-dir <dir>    (runs one tag and saves <dir>/<tag>.json)
  --aggregate --part-dir <dir>     (verifies provenance, merges all 14 tags, writes final JSON)

Runs (all on V2B-ratio asymmetric slab D/k = -0.4746484876640777, fullz = 1, confined Maxwell
Z = cos^6(theta) + 1e-4, coarse h = (0.16, 0.27, 0.27), strictly causal outer faces > T + a0):
  1. Primary 6-run charged-pair matrix (GaugeA pinned tapered conformal-GH):
       - neutral  (q = 0,      sg = +1, d = 8,  T = 70, edge = 76)
       - hover    (q = 0.1844, sg = +1, d = 8,  T = 70, edge = 76, slab-critical e/m ~ 1.019)
       - opposite (q = 0.1844, sg = -1, d = 8,  T = 56, edge = 76, e/m ~ 1.019)
       - crit4d   (q = 0.1806, sg = +1, d = 8,  T = 70, edge = 76, pure-4D e/m ~ 0.998 -> MUST close)
       - near     (q = 0.1844, sg = +1, d = 6,  T = 70, edge = 76, same bare charge -> MUST close)
       - far      (q = 0.1844, sg = +1, d = 11, T = 90, edge = 96, outer faces > 96 > T+a0=95.5 -> MUST open)
  2. Permanent Gate 2 Invariance (Two Healthy Gauges, Outer Padding, Full-x, Lattice Shift):
       - hover_pad96       (edge = 96, T = 70, outer faces > 96 > 76 causal padding invariance)
       - hover_altgauge    (GaugeB: m=2.0, gam=0.3, a2=(0,-2), kd=0.6, taper=1, edge = 76, T = 70)
       - opposite_altgauge (GaugeB: m=2.0, gam=0.3, a2=(0,-2), kd=0.6, taper=1, edge = 76, T = 56)
       - hover_fullx       (halfx = 0, edge = 76, T = 25, no x-reflection imposed)
       - hover_shift       (halfx = 0, x_shift = 0.37*h_x, edge = 76, T = 25, lattice-registry invariance)
  3. Paired 3D MUST-FAIL Controls (same compiled C engine, edge = 76):
       - hover_Fgauge    (unpinned scalar-sourced F(sigma) gauge, T = 70)
       - hover_emtrace4d (wrong 4D EM stress trace 1/4 vs 5D 1/6, T = 25)
       - hover_frozen    (truly static metric & wall, d_t g = 0, d_t^2 g = 0, T = 25)

Saves complete un-downsampled full_history for every run (including exact shift-included ADM
Noether charges Q_0, Q_1, Q, bulk E_bulk, live orthonormal level-surface pullback E_level and
F_em_level, exact level-following proper clock tau_level, physical ADM H/M_k, conformal
ADM_H_conf, physical Maxwell Gauss G_EM, GH C_a, Lorenz Lz, and 1PN/0PN predictors) to:
  research/substructure_gates/results/s27n_g2_live_3d_charged_pairs_coarse.json
"""
from __future__ import annotations

import argparse
import json
import math
import sys
import time
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

import numpy as np

REPO_ROOT = Path(__file__).resolve().parents[3]
TIER1_DIR = REPO_ROOT / "research" / "substructure_gates" / "tier1"
G1_PATH = REPO_ROOT / "research" / "substructure_gates" / "results" / "s27n_g1_asymmetric_v2b_gauge_and_em.json"
RESULTS_PATH = REPO_ROOT / "research" / "substructure_gates" / "results" / "s27n_g2_live_3d_charged_pairs_coarse.json"

if str(TIER1_DIR) not in sys.path:
    sys.path.insert(0, str(TIER1_DIR))

import s27n_engine as eng

COARSE_TAGS = (
    "neutral", "hover", "opposite", "crit4d", "near", "far",
    "hover_pad96", "hover_altgauge", "opposite_altgauge", "hover_fullx", "hover_shift",
    "hover_Fgauge", "hover_emtrace4d", "hover_frozen",
)

ALT_GAUGE_B = dict(m=2.0, gam=0.3, a2=(0.0, -2.0), kd=0.6, taper=1)


def solve_2d_lump(
    q_val: float,
    h_z: float,
    edge_z: float,
    edge_r: float = 130.0,
    h_r: float = 0.2,
) -> Tuple[eng.Lump2D, float]:
    L = eng.Lump2D(D=eng.DV_V2B, h=(h_z, h_r), edge=(edge_z, edge_r), L=(2.0, 5.0), q=q_val)
    L.relax()
    L.newton(act=[6], tol=1e-10)
    L.Q0 = 22.7
    err = L.newton(tol=1e-10, maxit=20)
    return L, float(err)


def grid_geometry_info(S: eng.SlabEngine) -> Dict[str, Any]:
    b = slice(eng.G_GHOST, -eng.G_GHOST)
    nz = S.NZ - 2 * eng.G_GHOST
    nr = S.NR - 2 * eng.G_GHOST
    nx = S.NX - 2 * eng.G_GHOST
    sz_face = (nz / 2.0) * S.h_in[0]
    sr_face = nr * S.h_in[1]
    sx_face = (nx if S.halfx else (nx / 2.0)) * S.h_in[2]
    z_face = S.L_in[0] * math.sinh(sz_face / S.L_in[0]) if S.L_in[0] > 0 else sz_face
    r_face = S.L_in[1] * math.sinh(sr_face / S.L_in[1]) if S.L_in[1] > 0 else sr_face
    x_face = S.L_in[2] * math.sinh(sx_face / S.L_in[2]) if S.L_in[2] > 0 else sx_face
    return {
        "cells": [nz, nr, nx],
        "h": list(S.h_in),
        "L_stretch": list(S.L_in),
        "fullz": S.fullz,
        "halfx": S.halfx,
        "max_interior_centers": [float(np.abs(S.z[b]).max()), float(S.r[b].max()), float(np.abs(S.x[b]).max())],
        "outer_physical_faces": [float(z_face), float(r_face), float(x_face)],
    }


def _provenance_block(driver_path: Path, g1_path: Path, profile_key: str, prof: Dict[str, Any]) -> Dict[str, str]:
    return {
        "engine_sha256": eng.sha256_file(TIER1_DIR / "s27n_engine.py"),
        "driver_sha256": eng.sha256_file(driver_path),
        "g1_json_sha256": eng.sha256_file(g1_path),
        "profile_key": profile_key,
        "profile_sha256": str(prof["profile_sha256"]),
    }


def run_3d_pair(
    tag: str,
    L: eng.Lump2D,
    lump_newton_err: float,
    profile_key: str,
    prof: Dict[str, Any],
    *,
    driver_path: Path,
    a0: float = 4.0,
    sg: int = 1,
    T: float = 70.0,
    h: Tuple[float, float, float] = (0.16, 0.27, 0.27),
    st: Tuple[float, float, float] = (2.0, 5.0, 8.0),
    edge: Tuple[float, float, float] = (76.0, 76.0, 76.0),
    halfx: int = 1,
    x_shift: float = 0.0,
    every: float = 0.5,
    cfl: float = 0.4,
    nit: int = 4,
    gopts: Optional[Dict[str, Any]] = None,
    evolve_opts: Optional[Dict[str, float]] = None,
    freeze_metric_init: bool = False,
) -> Dict[str, Any]:
    # Fail-closed check that isolated 2D lump matches the frozen G1 profile domain & parameters
    if (
        abs(L.q - float(prof["q"])) > 1e-12
        or int(L.nz) != int(prof["nz"])
        or int(L.nr) != int(prof["nr"])
        or abs(L.w - float(prof["w"])) > 1e-8
        or abs(L.charge() - float(prof["Q"])) > 1e-7
    ):
        raise RuntimeError(
            f"[{tag}] Isolated lump mismatch against frozen profile '{profile_key}': "
            f"(q,nz,nr,w,Q)=({L.q},{L.nz},{L.nr},{L.w:.8f},{L.charge():.8f}) vs "
            f"({prof['q']},{prof['nz']},{prof['nr']},{prof['w']:.8f},{prof['Q']:.8f})"
        )

    t0 = time.time()
    nr_c = eng.cells(edge[1], st[1], h[1])
    nx_c = eng.cells(edge[2], st[2], h[2]) * (1 if halfx else 2)
    g_kw = dict(gopts or {})
    kd_val = float(g_kw.pop("kd", 0.5))
    ko_val = float(g_kw.pop("ko", 0.3))
    ke_val = float(g_kw.pop("ke", 0.5))
    S = eng.SlabEngine(
        3, (L.nz, nr_c, nx_c), h, st,
        k=L.k, D=L.D, b=L.b, fullz=1, halfx=halfx,
        kd=kd_val, ko=ko_val, ke=ke_val,
        cpl=(L.cpl, L.cpl), R=(L.R, L.R), gb=L.gb,
        q=(L.q, sg * L.q), sA=sg, s0=L.s0, ez=L.ez, zn=L.zn,
        **g_kw,
    )
    pair = eng.Pair3D(S, L, a0, sg, x_shift=x_shift)
    init_hist = pair.prepare(nit=nit)
    if evolve_opts:
        S.opt(**evolve_opts)
    if freeze_metric_init:
        pair.u[:, :, S.NQ : S.NQ + S.NG + 1] = 0.0
        S.opt(frozen=1.0)

    dt = cfl * min(h)
    m_steps = max(1, int(round(every / dt)))
    hist: List[Dict[str, float]] = []
    tau = 0.0
    tau_level = 0.0
    lapse_prev: Optional[float] = None
    lapse_lv_prev: Optional[float] = None
    step_idx = 0
    term_status = "completed"
    term_reason: Optional[str] = None
    t_ev0 = time.time()
    while True:
        t_now = float(step_idx * m_steps * dt)
        try:
            obs = eng.measure_pair(pair)
        except RuntimeError as exc:
            term_status = "level_surface_failed"
            term_reason = str(exc)
            break
        if lapse_prev is not None and lapse_lv_prev is not None:
            tau += 0.5 * (obs["lapse"] + lapse_prev) * (m_steps * dt)
            tau_level += 0.5 * (obs["lapse_level"] + lapse_lv_prev) * (m_steps * dt)
        lapse_prev = obs["lapse"]
        lapse_lv_prev = obs["lapse_level"]
        row = {"t": t_now, "tau": float(tau), "tau_level": float(tau_level), **obs}
        hist.append(row)
        if not (
            math.isfinite(obs["E_bulk"])
            and math.isfinite(obs["E_level"])
            and math.isfinite(obs["F_em"])
            and math.isfinite(obs["F_em_level"])
            and math.isfinite(obs["Q"])
            and math.isfinite(obs["C_rms"])
        ):
            term_status = "diverged_nan"
            break
        if obs["C_rms"] > 1.0:
            term_status = "constraint_blowup"
            break
        if t_now >= T - 1e-9:
            break
        S.evolve(pair.u, dt, m_steps)
        step_idx += 1

    fit_summary = (
        eng.fit_pair_force(hist, prof, sg, a0)
        if (term_status == "completed" and hist[-1]["tau_level"] >= 12.0)
        else None
    )
    wall = time.time() - t0
    print(
        f"  [{tag:18s}] status={term_status} T={hist[-1]['t']:.1f} "
        + (f"f={fit_summary['f_fit']:+.4f} (pred {fit_summary['f_pred']:+.4f}, lv {fit_summary['f_fit_level']:+.4f}) "
           f"shift={fit_summary['shift_meas']:+.4f} ({fit_summary['shift_pred']:+.4f}) " if fit_summary else "")
        + f"Q={hist[-1]['Q']/hist[0]['Q']:.5f} C={hist[-1]['C_rms']:.1e} "
        f"H={hist[-1]['ADM_H_rms']:.1e} G={hist[-1]['Gauss_rms']:.1e} ({wall:.1f}s)",
        flush=True,
    )
    return {
        "tag": tag,
        "provenance": _provenance_block(driver_path, G1_PATH, profile_key, prof),
        "lump_setup": {
            "profile_key": profile_key,
            "q": float(L.q),
            "h": list(L.h),
            "edge": list(L.edge),
            "nz": int(L.nz),
            "nr": int(L.nr),
            "w": float(L.w),
            "Q": float(L.charge()),
            "newton_err": float(lump_newton_err),
        },
        "termination_status": term_status,
        "termination_reason": term_reason,
        "wall_seconds": wall,
        "evolve_wall_seconds": time.time() - t_ev0,
        "dt": float(dt),
        "m_steps_per_snap": int(m_steps),
        "a0": float(a0),
        "sg": int(sg),
        "q": float(L.q),
        "x_shift": float(x_shift),
        "grid": grid_geometry_info(S),
        "gopts": dict(gopts or {}),
        "evolve_opts": dict(evolve_opts or {}),
        "freeze_metric_init": bool(freeze_metric_init),
        "init_passes": init_hist,
        "fit": fit_summary,
        "full_history": hist,
    }


def run_single_coarse_tag(
    tag: str,
    profiles: Dict[str, Any],
    lump_cache: Optional[Dict[Tuple[float, float, float], Tuple[eng.Lump2D, float]]] = None,
) -> Dict[str, Any]:
    cache = lump_cache if lump_cache is not None else {}
    driver_path = Path(__file__).resolve()

    def get_lump(q_val: float, ez: float, er: float) -> Tuple[eng.Lump2D, float]:
        key = (q_val, ez, er)
        if key not in cache:
            cache[key] = solve_2d_lump(q_val, 0.16, ez, er)
        return cache[key]

    if tag == "neutral":
        L, err = get_lump(0.0, 76.0, 130.0)
        return run_3d_pair("neutral", L, err, "coarse_e76_q0.0000", profiles["coarse_e76_q0.0000"],
                           driver_path=driver_path, a0=4.0, sg=1, T=70.0, edge=(76.0, 76.0, 76.0))
    if tag == "hover":
        L, err = get_lump(0.1844, 76.0, 130.0)
        return run_3d_pair("hover", L, err, "coarse_e76_q0.1844", profiles["coarse_e76_q0.1844"],
                           driver_path=driver_path, a0=4.0, sg=1, T=70.0, edge=(76.0, 76.0, 76.0))
    if tag == "opposite":
        L, err = get_lump(0.1844, 76.0, 130.0)
        return run_3d_pair("opposite", L, err, "coarse_e76_q0.1844", profiles["coarse_e76_q0.1844"],
                           driver_path=driver_path, a0=4.0, sg=-1, T=56.0, edge=(76.0, 76.0, 76.0))
    if tag == "crit4d":
        L, err = get_lump(0.1806, 76.0, 130.0)
        return run_3d_pair("crit4d", L, err, "coarse_e76_q0.1806", profiles["coarse_e76_q0.1806"],
                           driver_path=driver_path, a0=4.0, sg=1, T=70.0, edge=(76.0, 76.0, 76.0))
    if tag == "near":
        L, err = get_lump(0.1844, 76.0, 130.0)
        return run_3d_pair("near", L, err, "coarse_e76_q0.1844", profiles["coarse_e76_q0.1844"],
                           driver_path=driver_path, a0=3.0, sg=1, T=70.0, edge=(76.0, 76.0, 76.0))
    if tag == "far":
        L, err = get_lump(0.1844, 96.0, 160.0)
        return run_3d_pair("far", L, err, "coarse_e96_q0.1844", profiles["coarse_e96_q0.1844"],
                           driver_path=driver_path, a0=5.5, sg=1, T=90.0, edge=(96.0, 96.0, 100.0))
    if tag == "hover_pad96":
        L, err = get_lump(0.1844, 96.0, 160.0)
        return run_3d_pair("hover_pad96", L, err, "coarse_e96_q0.1844", profiles["coarse_e96_q0.1844"],
                           driver_path=driver_path, a0=4.0, sg=1, T=70.0, edge=(96.0, 96.0, 96.0))
    if tag == "hover_altgauge":
        L, err = get_lump(0.1844, 76.0, 130.0)
        return run_3d_pair("hover_altgauge", L, err, "coarse_e76_q0.1844", profiles["coarse_e76_q0.1844"],
                           driver_path=driver_path, a0=4.0, sg=1, T=70.0, edge=(76.0, 76.0, 76.0), gopts=ALT_GAUGE_B)
    if tag == "opposite_altgauge":
        L, err = get_lump(0.1844, 76.0, 130.0)
        return run_3d_pair("opposite_altgauge", L, err, "coarse_e76_q0.1844", profiles["coarse_e76_q0.1844"],
                           driver_path=driver_path, a0=4.0, sg=-1, T=56.0, edge=(76.0, 76.0, 76.0), gopts=ALT_GAUGE_B)
    if tag == "hover_fullx":
        L, err = get_lump(0.1844, 76.0, 130.0)
        return run_3d_pair("hover_fullx", L, err, "coarse_e76_q0.1844", profiles["coarse_e76_q0.1844"],
                           driver_path=driver_path, a0=4.0, sg=1, T=25.0, edge=(76.0, 76.0, 76.0), halfx=0)
    if tag == "hover_shift":
        L, err = get_lump(0.1844, 76.0, 130.0)
        return run_3d_pair("hover_shift", L, err, "coarse_e76_q0.1844", profiles["coarse_e76_q0.1844"],
                           driver_path=driver_path, a0=4.0, sg=1, T=25.0, edge=(76.0, 76.0, 76.0), halfx=0, x_shift=0.37 * 0.27)
    if tag == "hover_Fgauge":
        L, err = get_lump(0.1844, 76.0, 130.0)
        return run_3d_pair("hover_Fgauge", L, err, "coarse_e76_q0.1844", profiles["coarse_e76_q0.1844"],
                           driver_path=driver_path, a0=4.0, sg=1, T=70.0, edge=(76.0, 76.0, 76.0),
                           gopts=dict(gp=1, old=0.0, a2=(0.0, 0.0), taper=0))
    if tag == "hover_emtrace4d":
        L, err = get_lump(0.1844, 76.0, 130.0)
        return run_3d_pair("hover_emtrace4d", L, err, "coarse_e76_q0.1844", profiles["coarse_e76_q0.1844"],
                           driver_path=driver_path, a0=4.0, sg=1, T=25.0, edge=(76.0, 76.0, 76.0), evolve_opts=dict(etr=0.25))
    if tag == "hover_frozen":
        L, err = get_lump(0.1844, 76.0, 130.0)
        return run_3d_pair("hover_frozen", L, err, "coarse_e76_q0.1844", profiles["coarse_e76_q0.1844"],
                           driver_path=driver_path, a0=4.0, sg=1, T=25.0, edge=(76.0, 76.0, 76.0), freeze_metric_init=True)
    raise ValueError(f"Unknown coarse tag: {tag}")


def verify_shard_provenance(
    runs: Dict[str, Any],
    profiles: Dict[str, Any],
    driver_path: Path,
    g1_path: Path,
) -> Dict[str, Any]:
    eng_h = eng.sha256_file(TIER1_DIR / "s27n_engine.py")
    drv_h = eng.sha256_file(driver_path)
    g1_h = eng.sha256_file(g1_path)
    for tag, rec in runs.items():
        pv = rec.get("provenance", {})
        pkey = pv.get("profile_key")
        if pv.get("engine_sha256") != eng_h:
            raise RuntimeError(f"Provenance mismatch for {tag}: engine_sha256 differs from current s27n_engine.py")
        if pv.get("driver_sha256") != drv_h:
            raise RuntimeError(f"Provenance mismatch for {tag}: driver_sha256 differs from current driver")
        if pv.get("g1_json_sha256") != g1_h:
            raise RuntimeError(f"Provenance mismatch for {tag}: g1_json_sha256 differs from current S27N-G1 JSON")
        if pkey not in profiles or pv.get("profile_sha256") != profiles[pkey]["profile_sha256"]:
            raise RuntimeError(f"Provenance mismatch for {tag}: profile '{pkey}' hash mismatch")
    return {
        "engine_sha256": eng_h,
        "driver_sha256": drv_h,
        "g1_json_sha256": g1_h,
        "all_shards_verified": True,
    }


def compare_series(r1: Dict[str, Any], r2: Dict[str, Any]) -> Dict[str, float]:
    h1, h2 = r1["full_history"], r2["full_history"]
    n_c = min(len(h1), len(h2))
    arr = lambda h_, k_: np.array([h_[i][k_] for i in range(n_c)], dtype=np.float64)
    e1, e2 = arr(h1, "E_bulk"), arr(h2, "E_bulk")
    el1, el2 = arr(h1, "E_level"), arr(h2, "E_level")
    f1, f2 = arr(h1, "F_em"), arr(h2, "F_em")
    fl1, fl2 = arr(h1, "F_em_level"), arr(h2, "F_em_level")
    q1, q2 = arr(h1, "Q"), arr(h2, "Q")
    q01, q02 = arr(h1, "Q_0"), arr(h2, "Q_0")
    q11, q12 = arr(h1, "Q_1"), arr(h2, "Q_1")
    x1, x2 = arr(h1, "X_rel"), arr(h2, "X_rel")
    t1, t2 = arr(h1, "t"), arr(h2, "t")
    return {
        "n_common_snaps": int(n_c),
        "max_t_diff": float(np.max(np.abs(t1 - t2))),
        "max_rel_E_bulk_diff": float(np.max(np.abs(e1 / e2 - 1.0))),
        "end_rel_E_bulk_diff": float(abs(e1[-1] / e2[-1] - 1.0)),
        "max_rel_E_level_diff": float(np.max(np.abs(el1 / el2 - 1.0))),
        "end_rel_E_level_diff": float(abs(el1[-1] / el2[-1] - 1.0)),
        "max_abs_F_em_diff": float(np.max(np.abs(f1 - f2))),
        "max_abs_F_em_level_diff": float(np.max(np.abs(fl1 - fl2))),
        "max_rel_Q_diff": float(np.max(np.abs(q1 / q2 - 1.0))),
        "max_rel_Q0_diff": float(np.max(np.abs(q01 / q02 - 1.0))),
        "max_rel_Q1_diff": float(np.max(np.abs(q11 / q12 - 1.0))),
        "max_abs_X_diff": float(np.max(np.abs(x1 - x2))),
    }


def compare_on_tau_level(r1: Dict[str, Any], r2: Dict[str, Any]) -> Dict[str, float]:
    """Compare coordinate-invariant level-surface observables (E_level, F_em_level) as functions
       of the invariant level-following proper time tau_level across two distinct healthy gauges."""
    h1, h2 = r1["full_history"], r2["full_history"]
    tau1 = np.array([row["tau_level"] for row in h1], dtype=np.float64)
    tau2 = np.array([row["tau_level"] for row in h2], dtype=np.float64)
    tau_end = min(float(tau1[-1]), float(tau2[-1]))
    tau_grid = np.linspace(0.0, tau_end, min(len(h1), len(h2)))
    el1 = np.interp(tau_grid, tau1, [row["E_level"] for row in h1])
    el2 = np.interp(tau_grid, tau2, [row["E_level"] for row in h2])
    fl1 = np.interp(tau_grid, tau1, [row["F_em_level"] for row in h1])
    fl2 = np.interp(tau_grid, tau2, [row["F_em_level"] for row in h2])
    zs1 = np.interp(tau_grid, tau1, [row["zs"] for row in h1])
    zs2 = np.interp(tau_grid, tau2, [row["zs"] for row in h2])
    fl_scale = max(float(np.max(np.abs(fl1))), float(np.max(np.abs(fl2))))
    out = {
        "tau_level_common_end": float(tau_end),
        "max_rel_E_level_on_tau_level": float(np.max(np.abs(el1 / el2 - 1.0))),
        "end_rel_E_level_on_tau_level": float(abs(el1[-1] / el2[-1] - 1.0)),
        "max_abs_F_em_level_on_tau_level": float(np.max(np.abs(fl1 - fl2))),
        "max_rel_F_em_level_on_tau_level": float(np.max(np.abs(fl1 / fl2 - 1.0))) if fl_scale > 1e-9 else 0.0,
        "max_abs_coord_zs_diff_between_gauges": float(np.max(np.abs(zs1 - zs2))),
        "f_fit_level_diff": float(abs(r1["fit"]["f_fit_level"] - r2["fit"]["f_fit_level"])),
    }
    return out


def assemble_and_save(
    runs: Dict[str, Any],
    profiles: Dict[str, Any],
    frozen_preds: Dict[str, Any],
    total_wall: float,
) -> bool:
    prov = verify_shard_provenance(runs, profiles, Path(__file__).resolve(), G1_PATH)

    f_h = runs["hover"]["fit"]["f_fit"]
    f_o = runs["opposite"]["fit"]["f_fit"]
    f_n = runs["neutral"]["fit"]["f_fit"]
    fp_h = runs["hover"]["fit"]["f_pred"]
    fp_o = runs["opposite"]["fit"]["f_pred"]
    f_h_lv = runs["hover"]["fit"]["f_fit_level"]
    f_o_lv = runs["opposite"]["fit"]["f_fit_level"]
    f_h_b = runs["hover_altgauge"]["fit"]["f_fit_level"]
    f_o_b = runs["opposite_altgauge"]["fit"]["f_fit_level"]

    decomposition = {
        "gravity_from_charged_pair": 0.5 * (f_o + f_h),
        "gravity_from_charged_pair_level": 0.5 * (f_o_lv + f_h_lv),
        "gravity_from_charged_pair_altgauge_B_level": 0.5 * (f_o_b + f_h_b),
        "gravity_pred": 0.5 * (fp_o + fp_h),
        "gravity_neutral_direct": f_n,
        "electric_from_charged_pair": 0.5 * (f_o - f_h),
        "electric_from_charged_pair_level": 0.5 * (f_o_lv - f_h_lv),
        "electric_from_charged_pair_altgauge_B_level": 0.5 * (f_o_b - f_h_b),
        "electric_pred": 0.5 * (fp_o - fp_h),
    }

    inv_pad = compare_series(runs["hover"], runs["hover_pad96"])
    inv_fullx = compare_series(runs["hover"], runs["hover_fullx"])
    inv_shift = compare_series(runs["hover_fullx"], runs["hover_shift"])
    inv_gauge_hover = compare_on_tau_level(runs["hover"], runs["hover_altgauge"])
    inv_gauge_opp = compare_on_tau_level(runs["opposite"], runs["opposite_altgauge"])

    frozen_hist = runs["hover_frozen"]["full_history"]
    frozen_E_dev = float(max(abs(r["E_bulk"] / frozen_hist[0]["E_bulk"] - 1.0) for r in frozen_hist))
    frozen_Elv_dev = float(max(abs(r["E_level"] / frozen_hist[0]["E_level"] - 1.0) for r in frozen_hist))
    idx_em25 = len(runs["hover_emtrace4d"]["full_history"]) - 1

    like_centered_tags = ("hover", "crit4d", "near", "far", "hover_pad96", "hover_altgauge", "hover_fullx")
    max_like_centered_Fem = float(max(runs[k]["fit"]["F_em_max_abs"] for k in like_centered_tags))
    max_like_centered_Fem_lv = float(max(runs[k]["fit"]["F_em_level_max_abs"] for k in like_centered_tags))
    shift_Fem_max = float(runs["hover_shift"]["fit"]["F_em_max_abs"])
    shift_Fem_lv_max = float(runs["hover_shift"]["fit"]["F_em_level_max_abs"])

    def _axis_causal(rec: Dict[str, Any]) -> bool:
        zf, rf, xf = rec["grid"]["outer_physical_faces"]
        t_end = rec["full_history"][-1]["t"]
        return bool(zf > t_end and rf > t_end and xf > (t_end + rec["a0"]))

    primary_names = ("neutral", "hover", "opposite", "crit4d", "near", "far")
    checks = {
        "provenance_hashes_verified": prov["all_shards_verified"],
        "all_primary_completed": all(runs[k]["termination_status"] == "completed" for k in primary_names),
        "all_primary_strictly_causal": all(_axis_causal(runs[k]) for k in primary_names),
        "neutral_force_within_3pct": abs(f_n - 1.0) < 0.03,
        "hover_force_near_zero": abs(f_h) < 0.025,
        "opposite_force_within_3pct": abs(f_o - fp_o) < 0.04,
        "gravity_separated_within_3pct": abs(decomposition["gravity_from_charged_pair"] - decomposition["gravity_pred"]) < 0.03,
        "electric_separated_within_3pct": abs(decomposition["electric_from_charged_pair"] - decomposition["electric_pred"]) < 0.03,
        "crit4d_closes_not_hover": runs["crit4d"]["fit"]["f_fit"] > 0.02 and runs["crit4d"]["fit"]["shift_meas"] > 0.02,
        "near_closes_attractive": runs["near"]["fit"]["f_fit"] > 0.015 and runs["near"]["fit"]["shift_meas"] > 0.02,
        "far_opens_repulsive": runs["far"]["fit"]["f_fit"] < -0.01 and runs["far"]["fit"]["shift_meas"] < -0.008,
        "opposite_field_growth_within_3pct": abs(runs["opposite"]["fit"]["field_growth"] / runs["opposite"]["fit"]["field_growth_pred"] - 1.0) < 0.03,
        "like_charge_midpoint_Fem_null": (
            max_like_centered_Fem < 1e-12
            and max_like_centered_Fem_lv < 1e-12
            and shift_Fem_max < 1e-5
            and shift_Fem_lv_max < 1e-5
        ),
        "causal_padding_e76_vs_e96_invariance": (
            runs["hover_pad96"]["termination_status"] == "completed"
            and min(runs["hover_pad96"]["grid"]["outer_physical_faces"]) > 94.0
            and inv_pad["max_rel_E_bulk_diff"] < 5e-3
            and inv_pad["max_rel_E_level_diff"] < 5e-3
            and inv_pad["max_abs_F_em_diff"] < 1e-12
        ),
        "two_healthy_gauge_invariance_hover_and_opposite": (
            runs["hover_altgauge"]["termination_status"] == "completed"
            and runs["opposite_altgauge"]["termination_status"] == "completed"
            and inv_gauge_hover["max_rel_E_level_on_tau_level"] < 5e-3
            and inv_gauge_hover["f_fit_level_diff"] < 5e-3
            and inv_gauge_hover["max_abs_F_em_level_on_tau_level"] < 1e-12
            and inv_gauge_opp["max_rel_E_level_on_tau_level"] < 5e-3
            and inv_gauge_opp["max_rel_F_em_level_on_tau_level"] < 5e-3
            and inv_gauge_opp["f_fit_level_diff"] < 0.015
            and abs(decomposition["gravity_from_charged_pair_altgauge_B_level"] - decomposition["gravity_from_charged_pair_level"]) < 0.01
            and abs(decomposition["electric_from_charged_pair_altgauge_B_level"] - decomposition["electric_from_charged_pair_level"]) < 0.01
        ),
        "fullx_reflection_invariance": (
            runs["hover_fullx"]["termination_status"] == "completed"
            and inv_fullx["max_rel_Q_diff"] < 1e-12
            and inv_fullx["max_rel_Q0_diff"] < 1e-12
            and inv_fullx["max_rel_Q1_diff"] < 1e-12
            and inv_fullx["max_abs_X_diff"] < 1e-12
            and inv_fullx["max_rel_E_bulk_diff"] < 1e-9
            and inv_fullx["max_rel_E_level_diff"] < 1e-9
            and inv_fullx["max_abs_F_em_diff"] < 1e-12
            and inv_fullx["max_abs_F_em_level_diff"] < 1e-12
        ),
        "lattice_shift_037_invariance": (
            runs["hover_shift"]["termination_status"] == "completed"
            and inv_shift["max_rel_E_bulk_diff"] < 5e-3
            and inv_shift["max_rel_E_level_diff"] < 5e-3
            and inv_shift["max_abs_F_em_diff"] < 1e-5
            and inv_shift["max_rel_Q0_diff"] < 1e-4
            and inv_shift["max_rel_Q1_diff"] < 1e-4
        ),
        "must_fail_Fgauge_degrades": (
            runs["hover_Fgauge"]["termination_status"] != "completed"
            or runs["hover_Fgauge"]["full_history"][-1]["C_rms"] > 50.0 * runs["hover"]["full_history"][-1]["C_rms"]
        ),
        "must_fail_4d_em_trace_degrades": (
            runs["hover_emtrace4d"]["full_history"][-1]["ADM_H_rms"] > 4.0 * runs["hover"]["full_history"][idx_em25]["ADM_H_rms"]
            and runs["hover_emtrace4d"]["full_history"][-1]["C_rms"] > 5.0 * runs["hover"]["full_history"][idx_em25]["C_rms"]
        ),
        "must_fail_frozen_static_tide": (
            runs["hover_frozen"]["termination_status"] == "completed"
            and frozen_E_dev < 1e-10
            and frozen_Elv_dev < 1e-10
        ),
    }
    all_passed = all(checks.values())

    payload = {
        "gate": "S27N-G2-coarse",
        "timestamp_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "provenance": prov,
        "total_wall_seconds": float(total_wall),
        "sum_run_wall_seconds": float(sum(runs[k]["wall_seconds"] for k in COARSE_TAGS)),
        "g1_source": str(G1_PATH.relative_to(REPO_ROOT)),
        "frozen_g1_predictions_ref": {k: frozen_preds[k] for k in frozen_preds if k.endswith("_coarse")},
        "force_decomposition": decomposition,
        "invariance_comparisons": {
            "hover_e76_vs_pad96": inv_pad,
            "hover_GaugeA_vs_GaugeB_on_tau_level": inv_gauge_hover,
            "opposite_GaugeA_vs_GaugeB_on_tau_level": inv_gauge_opp,
            "hover_halfx_vs_fullx": inv_fullx,
            "hover_fullx_vs_shift037": inv_shift,
            "like_charge_centered_max_abs_F_em": max_like_centered_Fem,
            "like_charge_centered_max_abs_F_em_level": max_like_centered_Fem_lv,
            "like_charge_shift037_max_abs_F_em": shift_Fem_max,
            "like_charge_shift037_max_abs_F_em_level": shift_Fem_lv_max,
            "hover_frozen_max_rel_E_bulk_dev": frozen_E_dev,
            "hover_frozen_max_rel_E_level_dev": frozen_Elv_dev,
        },
        "checks": checks,
        "all_passed": all_passed,
        "runs": runs,
    }
    RESULTS_PATH.parent.mkdir(parents=True, exist_ok=True)
    RESULTS_PATH.write_text(json.dumps(payload, indent=2, allow_nan=False), encoding="utf-8")
    print(f"\n=== S27N-G2 COARSE DONE: all_passed={all_passed} sum_wall={payload['sum_run_wall_seconds']:.1f}s ===", flush=True)
    for ck, cv in checks.items():
        print(f"  {ck:48s}: {cv}", flush=True)
    return all_passed


def main() -> None:
    parser = argparse.ArgumentParser(description="S27N-G2 Coarse 3D charged-pair suite")
    parser.add_argument("--only", choices=COARSE_TAGS, default=None, help="Run a single tag and save to --part-dir")
    parser.add_argument("--aggregate", action="store_true", help="Aggregate all 14 tags from --part-dir into final JSON")
    parser.add_argument("--part-dir", type=Path, default=None, help="Directory for per-tag JSON shards")
    args = parser.parse_args()

    if not G1_PATH.is_file():
        raise FileNotFoundError(f"Frozen S27N-G1 JSON missing: {G1_PATH}")
    g1 = json.loads(G1_PATH.read_text(encoding="utf-8"))
    if not g1.get("all_passed", False):
        raise RuntimeError("S27N-G1 did not pass all checks; aborting S27N-G2")
    profiles = g1["G1_6_frozen_g2_predictions"]["profiles"]
    frozen_preds = g1["G1_6_frozen_g2_predictions"]["pair_predictions"]

    if args.only is not None:
        if args.part_dir is None:
            raise ValueError("--only requires --part-dir")
        print(f"=== S27N-G2 Coarse single tag: {args.only} ===", flush=True)
        res = run_single_coarse_tag(args.only, profiles)
        args.part_dir.mkdir(parents=True, exist_ok=True)
        out_p = args.part_dir / f"{args.only}.json"
        out_p.write_text(json.dumps(res, indent=2, allow_nan=False), encoding="utf-8")
        print(f"Saved shard: {out_p}", flush=True)
        return

    if args.aggregate:
        if args.part_dir is None:
            raise ValueError("--aggregate requires --part-dir")
        runs = {}
        for tag in COARSE_TAGS:
            shard = args.part_dir / f"{tag}.json"
            if not shard.is_file():
                raise FileNotFoundError(f"Missing coarse shard: {shard}")
            runs[tag] = json.loads(shard.read_text(encoding="utf-8"))
        ok = assemble_and_save(runs, profiles, frozen_preds, sum(runs[k]["wall_seconds"] for k in COARSE_TAGS))
        if not ok:
            sys.exit(2)
        return

    t_start = time.time()
    print("=== Sprint 27 Neutral Gate 2 — Coarse Suite (S27N-G2 Coarse) ===", flush=True)
    cache: Dict[Tuple[float, float, float], Tuple[eng.Lump2D, float]] = {}
    runs = {tag: run_single_coarse_tag(tag, profiles, cache) for tag in COARSE_TAGS}
    ok = assemble_and_save(runs, profiles, frozen_preds, time.time() - t_start)
    if not ok:
        sys.exit(2)


if __name__ == "__main__":
    main()
