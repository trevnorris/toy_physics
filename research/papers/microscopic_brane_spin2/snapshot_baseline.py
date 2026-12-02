#!/usr/bin/env python3
"""Snapshot immutable Git blobs. Historical producers are never executed."""
import argparse
import hashlib
import json
import subprocess
from pathlib import Path

BASE = '185ad1a739e1005c70c2924758ba561adf6e4a87'
PAPERS = {'Paper1': '356445e1', 'Paper2': 'ba1431e7', 'Paper3': '54b09766'}

def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--input', required=True)
    parser.add_argument('--output', required=True)
    args = parser.parse_args()
    root = Path(args.output).resolve()
    def git(*parts):
        return subprocess.check_output(['git', '-C', args.input, *parts])
    tree = {}
    for line in git('ls-tree', '-r', BASE).decode().splitlines():
        meta, path = line.split('\t')
        mode, kind, oid = meta.split()
        tree[path] = (mode, oid)
    selected = {
        'scripts/s11c_guarded_run.py',
        'docs/notes/paper4_stage1_preregistration_2026-12-01.md',
        'docs/notes/paper4_microscopic_emergent_spin2_notes_2026-11-30.md',
        'docs/notes/trapped_wave_and_relativistic_brane_pivot_2026-12-01.md',
    }
    for path in tree:
        if path.startswith(('software/stage1_solver/tools/paper4_stage1',
                            'software/stage1_solver/reports/paper4_stage1',
                            'research/pde_ledger_v3/_measurements/paper4_stage1')):
            selected.add(path)
    for paper in ('gliding_mouth_0pn', 'two_sided_charge_light', 'relativistic_1pn_obstructions'):
        for name in ('manuscript.tex', 'appendices.tex', 'references.bib', 'PARAMETER_LEDGER.json',
                     'OBSERVATIONAL_INPUTS.json', 'LITERATURE.md', 'LITERATURE_VERIFICATION.json',
                     'CLAIM_EVIDENCE.json', 'NUMBER_PROVENANCE.json', 'NOTATION.json'):
            path = f'research/papers/{paper}/{name}'
            if path in tree:
                selected.add(path)
    template = 'research/papers/relativistic_1pn_obstructions/'
    for path in tree:
        if path.startswith(template) and path[len(template):].count('/') == 0 and path.endswith('.py'):
            selected.add(path)
    entries = []
    blobs = {}
    for path in sorted(selected):
        mode, oid = tree[path]
        if mode not in ('100644', '100755'):
            raise RuntimeError('Nonregular source: ' + path)
        data = git('cat-file', 'blob', oid)
        blobs[path] = data
        entries.append({'path': path, 'git_blob': oid, 'sha256': hashlib.sha256(data).hexdigest(),
                        'bytes': len(data), 'role': 'historical source; read only; never executed'})
    common = {'baseline_commit': BASE, 'paper_checkpoints': PAPERS,
              'stage_checkpoints': {'A': '3d680d19', 'B': '48bee99e', 'C': '8c95845b', 'D': '3eefc441', 'E': '185ad1a7'},
              'policy': 'Snapshot before drafting. Saved Stage 1A-E measurements are consumed directly. No historical replay, production-state access, or held-out data.',
              'files': entries}
    root.mkdir(parents=True, exist_ok=True)
    for name in ('SOURCE_SELECTION.json', 'SOURCE_MANIFEST.json'):
        target = root / name
        payload = (json.dumps(common, indent=2) + '\n').encode()
        if target.exists():
            if target.read_bytes() != payload:
                raise RuntimeError('Refusing snapshot mutation: ' + name)
        else:
            target.write_bytes(payload)
            target.chmod(0o444)
    for path, data in blobs.items():
        target = root / 'evidence' / path
        target.parent.mkdir(parents=True, exist_ok=True)
        if target.exists():
            if target.read_bytes() != data:
                raise RuntimeError('Refusing evidence mutation: ' + path)
        else:
            target.write_bytes(data)
            target.chmod(0o444)
    print(json.dumps({'baseline': BASE, 'files': len(entries), 'bytes': sum(x['bytes'] for x in entries), 'historical_runs': 0}))

if __name__ == '__main__':
    main()
