"""Copy an explicit paper-evidence allowlist from Git, never from live states.

Mechanical archival operation only: no solver imports or numerical evolution.
Existing snapshots must match; they are never silently overwritten.
"""
from pathlib import Path
import ast
import hashlib
import json
import subprocess

BASE = "a635c83c9f8394daf071c9c007cc9ce8d3977428"
HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]


def git(*args):
    return subprocess.check_output(["git", "-C", str(ROOT), *args])


def selected(path):
    p = Path(path)
    if path in {
        "software/stage1_solver/reports/figures/zero_pn_effective_ode_live.png",
        "software/stage1_solver/reports/figures/zero_pn_effective_wave_causal.png",
    }:
        return True
    if p.suffix not in (".py", ".wl", ".json", ".md"):
        return False
    if path.startswith(("software/stage1_solver/tools/zero_pn_effective_",
                        "research/pde_ledger_v3/_measurements/zero_pn_effective_")):
        return "pilot" not in path
    names = {
        "gliding_virial_0pn", "gliding_virial_0pn_methods", "gliding_virial_0pn_summary",
        "gliding_sink_0pn", "gliding_sink_controls", "rim_pair_binding_0pn",
        "rim_pair_binding_0pn_config", "rim_pair_binding_summary", "virial_sink_0pn",
        "mouth_radius_pivot", "mouth_radius_pivot_summary", "mouth_carrier_0pn", "two_drain_energy", "plot_gliding_virial_0pn",
        "zero_pn_effective_closeout", "zero_pn_effective_closeout_methods",
    }
    if p.stem in names and path.startswith(("software/stage1_solver/", "research/pde_ledger_v3/_measurements/", "docs/_measurements/")):
        return True
    return path in {
        "AGENTS.md", "CLAUDE.md", "scripts/s11c_guarded_run.py",
        "docs/notes/zero_pn_analog_gravity_paper_plan_2026-11-27.md",
    }


def main():
    paths = sorted(p for p in git("ls-tree", "-r", "--name-only", BASE).decode().splitlines() if selected(p))
    # Close same-directory Python imports mechanically against the immutable tree.
    tree = set(git("ls-tree", "-r", "--name-only", BASE).decode().splitlines())
    pending = list(paths)
    while pending:
        path = pending.pop()
        if not path.endswith(".py"):
            continue
        for node in ast.walk(ast.parse(git("show", BASE + ":" + path))):
            modules = ([node.module] if isinstance(node, ast.ImportFrom) and node.module
                       else [n.name for n in node.names] if isinstance(node, ast.Import) else [])
            for module in modules:
                candidate = str(Path(path).parent / (module.replace(".", "/") + ".py"))
                if candidate in tree and candidate not in paths:
                    paths.append(candidate)
                    pending.append(candidate)
    paths.sort()
    records = []
    for path in paths:
        data = git("show", BASE + ":" + path)
        target = HERE / "evidence" / path
        if target.exists():
            if target.read_bytes() != data:
                raise RuntimeError("Existing snapshot differs: " + path)
        else:
            target.parent.mkdir(parents=True, exist_ok=True)
            target.write_bytes(data)
        records.append({"path": path, "bytes": len(data), "sha256": hashlib.sha256(data).hexdigest()})
    hashes = {r["path"]: r["sha256"] for r in records}
    m = HERE / "evidence/research/pde_ledger_v3/_measurements"
    checks = []
    for name in ("zero_pn_effective_m3.json", "zero_pn_effective_m3_build.json"):
        obj = json.loads((m / name).read_text())
        pins = obj.get("source_sha256", {})
        if not isinstance(pins, dict):
            pins = {}
        for key in ("artifact", "source", "input"):
            if key in obj:
                pins[obj[key]] = obj[key + "_sha256"]
        for item in obj.get("predecessors", []):
            pins[item["path"]] = item["sha256"]
        for item in obj.get("runs", []):
            if "result_path" in item:
                pins[item["result_path"]] = item["result_sha256"]
        for path, sha in pins.items():
            path = path.removeprefix("/var/projects/toy_physics/")
            actual = hashlib.sha256(git("show", BASE + ":" + path)).hexdigest()
            if actual != sha:
                raise RuntimeError("Pinned baseline mismatch: " + path)
            checks.append({"manifest": name, "path": path, "sha256": sha, "matches": True})
    payload = {"baseline_commit": BASE, "selection": "Explicit effective-model reports, code and measurement allowlist; no production states", "files": records, "active_pin_checks": checks}
    (HERE / "SOURCE_MANIFEST.json").write_text(json.dumps(payload, indent=2) + "\n")
    guard = HERE / "scripts/s11c_guarded_run.py"
    guard.parent.mkdir(exist_ok=True)
    guard.write_bytes((HERE / "evidence/scripts/s11c_guarded_run.py").read_bytes())
    print(json.dumps({"baseline": BASE, "copied_files": len(records), "active_pins_verified": len(checks), "production_states_loaded": False}))


if __name__ == "__main__":
    main()
