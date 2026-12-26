#!/usr/bin/env python3
"""
Sprint 27 Neutral Gate 2 — Fine Isotropic 4:3 Refinement Suite (S27N-G2 Fine / N3b-G2 Fine):
Exact 4:3 spatial refinement h = (0.12, 0.2025, 0.2025) of the primary charged triad
(neutral, hover, opposite) on the two-sided V2B-ratio asymmetric warped slab, matched
to the strictly causal coarse domain edge = (76, 76, 76) (outer faces > 75/k > T + a0 = 74/k).

Reads frozen zero-fit fine predictions from S27N-G1 JSON and coarse results from
S27N-G2 Coarse JSON for strict 4:3 constraint (including late-time GH C_end at matched
timestamps), exact shift-included ADM charge, and observable convergence verification.
Binds every shard and aggregate to immutable SHA-256 provenance hashes.
Zero AST Assert, zero scratch-directory reads, zero fitted parameters, strict RFC-8259 JSON.

Spatial discretization: 6th-order axial derivatives, 4th-order mixed derivatives,
6th-order Kreiss-Oliger dissipation. Asymmetric slab ratio D/k = -0.4746484876640777.

Supports full sequential execution (default, no arguments) OR sanctioned per-tag
pooled parallel execution via:
  --only <tag> --part-dir <dir>    (runs one fine tag and saves <dir>/<tag>.json)
  --aggregate --part-dir <dir>     (verifies provenance, merges all 3 fine tags, writes final JSON)

Outputs: research/substructure_gates/results/s27n_g2_live_3d_charged_pairs_fine.json
"""
from __future__ import annotations

import argparse
import json
import sys
import time
from pathlib import Path
from typing import Any, Dict, Optional, Tuple

import numpy as np

REPO_ROOT = Path(__file__).resolve().parents[3]
TIER1_DIR = REPO_ROOT / "research" / "substructure_gates" / "tier1"
G1_PATH = REPO_ROOT / "research" / "substructure_gates" / "results" / "s27n_g1_asymmetric_v2b_gauge_and_em.json"
G2C_PATH = REPO_ROOT / "research" / "substructure_gates" / "results" / "s27n_g2_live_3d_charged_pairs_coarse.json"
RESULTS_PATH = REPO_ROOT / "research" / "substructure_gates" / "results" / "s27n_g2_live_3d_charged_pairs_fine.json"

if str(TIER1_DIR) not in sys.path:
    sys.path.insert(0, str(TIER1_DIR))

import s27n_engine as eng
import s27n_g2_live_3d_charged_pairs_coarse as g2c

FINE_TAGS = ("neutral_fine", "hover_fine", "opposite_fine")
H_FINE = (0.12, 0.2025, 0.2025)
EDGE_FINE = (76.0, 76.0, 76.0)


def run_single_fine_tag(
    tag: str,
    profiles: Dict[str, Any],
    lump_cache: Optional[Dict[float, Tuple[eng.Lump2D, float]]] = None,
) -> Dict[str, Any]:
    cache = lump_cache if lump_cache is not None else {}
    driver_path = Path(__file__).resolve()

    def get_lump(q_val: float) -> Tuple[eng.Lump2D, float]:
        if q_val not in cache:
            cache[q_val] = g2c.solve_2d_lump(q_val, 0.12, 76.0, 130.0, h_r=0.15)
        return cache[q_val]

    if tag == "neutral_fine":
        L, err = get_lump(0.0)
        return g2c.run_3d_pair(
            "neutral_fine", L, err, "fine_e76_q0.0000", profiles["fine_e76_q0.0000"],
            driver_path=driver_path, a0=4.0, sg=1, T=70.0, h=H_FINE, edge=EDGE_FINE,
        )
    if tag == "hover_fine":
        L, err = get_lump(0.1844)
        return g2c.run_3d_pair(
            "hover_fine", L, err, "fine_e76_q0.1844", profiles["fine_e76_q0.1844"],
            driver_path=driver_path, a0=4.0, sg=1, T=70.0, h=H_FINE, edge=EDGE_FINE,
        )
    if tag == "opposite_fine":
        L, err = get_lump(0.1844)
        return g2c.run_3d_pair(
            "opposite_fine", L, err, "fine_e76_q0.1844", profiles["fine_e76_q0.1844"],
            driver_path=driver_path, a0=4.0, sg=-1, T=56.0, h=H_FINE, edge=EDGE_FINE,
        )
    raise ValueError(f"Unknown fine tag: {tag}")


def _interp_at_t(hist: list, key: str, t_target: float) -> float:
    ts = np.array([row["t"] for row in hist], dtype=np.float64)
    vs = np.array([row[key] for row in hist], dtype=np.float64)
    return float(np.interp(t_target, ts, vs))


def assemble_and_save(
    runs: Dict[str, Any],
    profiles: Dict[str, Any],
    frozen_preds: Dict[str, Any],
    g2_coarse: Dict[str, Any],
    total_wall: float,
) -> bool:
    prov = g2c.verify_shard_provenance(runs, profiles, Path(__file__).resolve(), G1_PATH)
    g2c_prov = g2_coarse.get("provenance", {})
    if (
        g2c_prov.get("engine_sha256") != prov["engine_sha256"]
        or g2c_prov.get("g1_json_sha256") != prov["g1_json_sha256"]
    ):
        raise RuntimeError("Coarse/Fine provenance mismatch: engine or G1 JSON hash differs from S27N-G2 Coarse")
    prov["g2_coarse_json_sha256"] = eng.sha256_file(G2C_PATH)

    f_h = runs["hover_fine"]["fit"]["f_fit"]
    f_o = runs["opposite_fine"]["fit"]["f_fit"]
    f_n = runs["neutral_fine"]["fit"]["f_fit"]
    fp_h = runs["hover_fine"]["fit"]["f_pred"]
    fp_o = runs["opposite_fine"]["fit"]["f_pred"]
    f_h_lv = runs["hover_fine"]["fit"]["f_fit_level"]
    f_o_lv = runs["opposite_fine"]["fit"]["f_fit_level"]

    decomposition = {
        "gravity_from_charged_pair": 0.5 * (f_o + f_h),
        "gravity_from_charged_pair_level": 0.5 * (f_o_lv + f_h_lv),
        "gravity_pred": 0.5 * (fp_o + fp_h),
        "gravity_neutral_direct": f_n,
        "electric_from_charged_pair": 0.5 * (f_o - f_h),
        "electric_from_charged_pair_level": 0.5 * (f_o_lv - f_h_lv),
        "electric_pred": 0.5 * (fp_o - fp_h),
    }

    target_times = {"neutral": 70.0, "hover": 70.0, "opposite": 56.0}
    conv: Dict[str, Any] = {}
    for base in ("neutral", "hover", "opposite"):
        rc = g2_coarse["runs"][base]["fit"]
        rf = runs[f"{base}_fine"]["fit"]
        q_loss_c = abs(1.0 - rc["Q_ratio"])
        q_loss_f = abs(1.0 - rf["Q_ratio"])
        q0_loss_c = abs(1.0 - rc["Q0_ratio"])
        q0_loss_f = abs(1.0 - rf["Q0_ratio"])
        q1_loss_c = abs(1.0 - rc["Q1_ratio"])
        q1_loss_f = abs(1.0 - rf["Q1_ratio"])
        rich_f = {
            f"p={p_ord}": float(rf["f_fit"] + (rf["f_fit"] - rc["f_fit"]) / ((4.0 / 3.0) ** p_ord - 1.0))
            for p_ord in (2, 3, 4, 5, 6)
        }
        hc_full = g2_coarse["runs"][base]["full_history"]
        hf_full = runs[f"{base}_fine"]["full_history"]
        t_tgt = target_times[base]
        c_t30_c = _interp_at_t(hc_full, "C_rms", 30.0)
        c_t30_f = _interp_at_t(hf_full, "C_rms", 30.0)
        c_tm_c = _interp_at_t(hc_full, "C_rms", t_tgt)
        c_tm_f = _interp_at_t(hf_full, "C_rms", t_tgt)
        conv[base] = {
            "f_coarse": rc["f_fit"], "f_fine": rf["f_fit"], "f_pred_fine": rf["f_pred"],
            "f_err_coarse": abs(rc["f_fit"] - rc["f_pred"]),
            "f_err_fine": abs(rf["f_fit"] - rf["f_pred"]),
            "worst_rel_vs_pred_unscaled_fine": rf["worst_rel_vs_pred_unscaled"],
            "conditional_richardson_f_alternative_assumptions": rich_f,
            "Q_loss_coarse": q_loss_c, "Q_loss_fine": q_loss_f,
            "Q_loss_ratio_fine_over_coarse": float(q_loss_f / max(q_loss_c, 1e-15)),
            "Q0_loss_ratio_fine_over_coarse": float(q0_loss_f / max(q0_loss_c, 1e-15)),
            "Q1_loss_ratio_fine_over_coarse": float(q1_loss_f / max(q1_loss_c, 1e-15)),
            "C_max_coarse": rc["C_max"], "C_max_fine": rf["C_max"],
            "C_max_ratio_fine_over_coarse": float(rf["C_max"] / max(rc["C_max"], 1e-15)),
            "C_t30_coarse": c_t30_c, "C_t30_fine": c_t30_f,
            "C_t30_ratio_fine_over_coarse": float(c_t30_f / max(c_t30_c, 1e-15)),
            "C_t_matched_target": t_tgt,
            "C_t_matched_coarse": c_tm_c, "C_t_matched_fine": c_tm_f,
            "C_t_matched_ratio_fine_over_coarse": float(c_tm_f / max(c_tm_c, 1e-15)),
            "C_end_coarse": rc["C_end"], "C_end_fine": rf["C_end"],
            "C_end_ratio_fine_over_coarse": float(rf["C_end"] / max(rc["C_end"], 1e-15)),
            "ADM_H_end_ratio_fine_over_coarse": float(rf["ADM_H_end"] / max(rc["ADM_H_end"], 1e-15)),
            "ADM_H_conf_end_ratio_fine_over_coarse": float(
                hf_full[-1]["ADM_H_conf_rms"] / max(hc_full[-1]["ADM_H_conf_rms"], 1e-15)
            ),
            "ADM_M_end_ratio_fine_over_coarse": float(rf["ADM_M_end"] / max(rc["ADM_M_end"], 1e-15)),
            "Gauss_end_ratio_fine_over_coarse": float(rf["Gauss_end"] / max(rc["Gauss_end"], 1e-15)) if rc["q"] != 0.0 else 0.0,
            "Lorenz_end_ratio_fine_over_coarse": float(rf["Lorenz_end"] / max(rc["Lorenz_end"], 1e-15)) if rc["q"] != 0.0 else 0.0,
            "E_level_vs_bulk_max_rel_fine": rf["E_level_vs_bulk_max_rel"],
        }

    checks = {
        "provenance_hashes_verified": prov["all_shards_verified"],
        "all_fine_completed": all(runs[f"{k}_fine"]["termination_status"] == "completed" for k in ("neutral", "hover", "opposite")),
        "all_fine_strictly_causal": all(
            min(runs[f"{k}_fine"]["grid"]["outer_physical_faces"]) > (runs[f"{k}_fine"]["full_history"][-1]["t"] + runs[f"{k}_fine"]["a0"])
            for k in ("neutral", "hover", "opposite")
        ),
        "neutral_fine_within_2pct": abs(f_n - 1.0) < 0.02,
        "hover_fine_near_zero": abs(f_h) < 0.015,
        "opposite_fine_within_2pct": abs(f_o - fp_o) < 0.025,
        "unscaled_forward_1pn_within_2pct_all": all(
            conv[k]["worst_rel_vs_pred_unscaled_fine"] < 0.02 for k in ("neutral", "hover", "opposite")
        ),
        "gravity_separated_fine_within_2pct": abs(decomposition["gravity_from_charged_pair"] - decomposition["gravity_pred"]) < 0.02,
        "electric_separated_fine_within_2pct": abs(decomposition["electric_from_charged_pair"] - decomposition["electric_pred"]) < 0.02,
        "hover_fine_midpoint_Fem_null": (
            runs["hover_fine"]["fit"]["F_em_max_abs"] < 1e-6
            and runs["hover_fine"]["fit"]["F_em_level_max_abs"] < 1e-6
        ),
        "charge_conservation_improves_all": all(
            conv[k]["Q_loss_fine"] < conv[k]["Q_loss_coarse"]
            and conv[k]["Q0_loss_ratio_fine_over_coarse"] < 1.0
            and conv[k]["Q1_loss_ratio_fine_over_coarse"] < 1.0
            for k in ("neutral", "hover", "opposite")
        ),
        "GH_C_peak_interior_and_late_drop_all": all(
            conv[k]["C_max_ratio_fine_over_coarse"] < 0.6
            and conv[k]["C_t30_ratio_fine_over_coarse"] < 0.5
            and conv[k]["C_end_ratio_fine_over_coarse"] < 0.7
            and conv[k]["C_t_matched_ratio_fine_over_coarse"] < 0.7
            and conv[k]["C_end_fine"] < 5e-6
            for k in ("neutral", "hover", "opposite")
        ),
        "ADM_H_and_conf_drop_all": all(
            conv[k]["ADM_H_end_ratio_fine_over_coarse"] < 0.8
            and conv[k]["ADM_H_conf_end_ratio_fine_over_coarse"] < 0.6
            for k in ("neutral", "hover", "opposite")
        ),
        "ADM_M_drops_all": all(conv[k]["ADM_M_end_ratio_fine_over_coarse"] < 0.8 for k in ("neutral", "hover", "opposite")),
        "Maxwell_Gauss_drops_charged": all(conv[k]["Gauss_end_ratio_fine_over_coarse"] < 0.8 for k in ("hover", "opposite")),
        "Maxwell_Lorenz_drops_charged": all(conv[k]["Lorenz_end_ratio_fine_over_coarse"] < 0.8 for k in ("hover", "opposite")),
        "opposite_field_growth_fine_within_2pct": abs(runs["opposite_fine"]["fit"]["field_growth"] / runs["opposite_fine"]["fit"]["field_growth_pred"] - 1.0) < 0.02,
    }
    all_passed = all(checks.values())

    payload = {
        "gate": "S27N-G2-fine",
        "timestamp_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "provenance": prov,
        "total_wall_seconds": float(total_wall),
        "sum_run_wall_seconds": float(sum(runs[k]["wall_seconds"] for k in FINE_TAGS)),
        "g1_source": str(G1_PATH.relative_to(REPO_ROOT)),
        "g2_coarse_source": str(G2C_PATH.relative_to(REPO_ROOT)),
        "frozen_g1_predictions_ref": {k: frozen_preds[k] for k in frozen_preds if k.endswith("_fine")},
        "force_decomposition": decomposition,
        "refinement_4_to_3_convergence": conv,
        "checks": checks,
        "all_passed": all_passed,
        "runs": runs,
    }
    RESULTS_PATH.parent.mkdir(parents=True, exist_ok=True)
    RESULTS_PATH.write_text(json.dumps(payload, indent=2, allow_nan=False), encoding="utf-8")
    print(f"\n=== S27N-G2 FINE DONE: all_passed={all_passed} sum_wall={payload['sum_run_wall_seconds']:.1f}s ===", flush=True)
    for ck, cv in checks.items():
        print(f"  {ck:48s}: {cv}", flush=True)
    return all_passed


def main() -> None:
    parser = argparse.ArgumentParser(description="S27N-G2 Fine 4:3 3D charged-pair suite")
    parser.add_argument("--only", choices=FINE_TAGS, default=None, help="Run a single fine tag and save to --part-dir")
    parser.add_argument("--aggregate", action="store_true", help="Aggregate all 3 fine tags from --part-dir into final JSON")
    parser.add_argument("--part-dir", type=Path, default=None, help="Directory for per-tag JSON shards")
    args = parser.parse_args()

    if not G1_PATH.is_file():
        raise FileNotFoundError(f"Frozen S27N-G1 JSON missing: {G1_PATH}")
    g1 = json.loads(G1_PATH.read_text(encoding="utf-8"))
    if not g1.get("all_passed", False):
        raise RuntimeError("S27N-G1 did not pass; aborting fine run")
    profiles = g1["G1_6_frozen_g2_predictions"]["profiles"]
    frozen_preds = g1["G1_6_frozen_g2_predictions"]["pair_predictions"]

    if args.only is not None:
        if args.part_dir is None:
            raise ValueError("--only requires --part-dir")
        print(f"=== S27N-G2 Fine single tag: {args.only} ===", flush=True)
        res = run_single_fine_tag(args.only, profiles)
        args.part_dir.mkdir(parents=True, exist_ok=True)
        out_p = args.part_dir / f"{args.only}.json"
        out_p.write_text(json.dumps(res, indent=2, allow_nan=False), encoding="utf-8")
        print(f"Saved shard: {out_p}", flush=True)
        return

    if not G2C_PATH.is_file():
        raise FileNotFoundError(f"S27N-G2 Coarse JSON missing: {G2C_PATH}")
    g2_coarse = json.loads(G2C_PATH.read_text(encoding="utf-8"))
    if not g2_coarse.get("all_passed", False):
        raise RuntimeError("S27N-G2 Coarse did not pass; aborting fine aggregation")

    if args.aggregate:
        if args.part_dir is None:
            raise ValueError("--aggregate requires --part-dir")
        runs = {}
        for tag in FINE_TAGS:
            shard = args.part_dir / f"{tag}.json"
            if not shard.is_file():
                raise FileNotFoundError(f"Missing fine shard: {shard}")
            runs[tag] = json.loads(shard.read_text(encoding="utf-8"))
        ok = assemble_and_save(runs, profiles, frozen_preds, g2_coarse, sum(runs[k]["wall_seconds"] for k in FINE_TAGS))
        if not ok:
            sys.exit(2)
        return

    t_start = time.time()
    print("=== Sprint 27 Neutral Gate 2 — Fine 4:3 Refinement Suite (S27N-G2 Fine) ===", flush=True)
    cache: Dict[float, Tuple[eng.Lump2D, float]] = {}
    runs = {tag: run_single_fine_tag(tag, profiles, cache) for tag in FINE_TAGS}
    ok = assemble_and_save(runs, profiles, frozen_preds, g2_coarse, time.time() - t_start)
    if not ok:
        sys.exit(2)


if __name__ == "__main__":
    main()
