#!/usr/bin/env python3
"""Refresh artifact/presentation metadata without replaying scientific work."""
import argparse
import copy
import hashlib
import json
import os
from pathlib import Path


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def object_sha(value):
    return hashlib.sha256(json.dumps(value, sort_keys=True, separators=(',', ':')).encode()).hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    cfg = json.loads(args.input.read_text())
    previous = json.loads(Path(cfg['previous_manifest']).read_text())
    result = copy.deepcopy(previous)
    allowed = set(cfg['mutable_reports'])
    preservation = {}
    errors = []
    for path, expected in previous['artifact_sha256'].items():
        current = sha(path)
        if path not in allowed:
            preservation[path] = {'previous': expected, 'current': current}
            if expected != current:
                errors.append('Prior artifact changed: ' + path)
        result['artifact_sha256'][path] = current
    folder = Path(cfg['plot_guard_directory'])
    guard = {name: json.loads((folder / (name + '.json')).read_text()) for name in
             ('invocation', 'effective-limits', 'limit-validation', 'duration-validation', 'child-outcome', 'outcome')}
    record = {
        'name': 'standalone_saved_data_summary_figure',
        'role': 'presentation only; no scientific replay',
        'workload_command': guard['invocation']['command'], 'guard_command': cfg['plot_guard_command'],
        'guard': guard, 'literal_stdout': (folder / 'stdout').read_text(),
        'literal_stderr': (folder / 'stderr').read_text(),
        'artifact_sha256': {path: sha(path) for path in cfg['plot_artifacts']},
        'visual_inspection': {**cfg['visual_inspection'], 'figure_sha256': sha(cfg['figure'])},
    }
    limits = guard['effective-limits']
    if (limits['memory.max'] != '2147483648' or limits['memory.swap.max'] != '0'
            or guard['duration-validation']['actual']['RuntimeMaxUSec'] != 'infinity'
            or guard['outcome']['exitCode'] != 0):
        errors.append('Presentation guard verification failed')
    plot_measurement = json.loads(Path(cfg['plot_measurement']).read_text())
    for path, expected in plot_measurement['input_sha256'].items():
        if sha(path) != expected:
            errors.append('Plot input changed: ' + path)
    if plot_measurement['figure_sha256'] != sha(cfg['figure']):
        errors.append('Figure differs from render record')
    for path in cfg['new_artifacts']:
        result['artifact_sha256'][path] = sha(path)
    result.setdefault('presentation_runs', []).append(record)
    result.setdefault('status_history', []).append({
        'status': previous['status'], 'unfinished': previous['unfinished'],
        'previous_manifest_sha256': sha(cfg['previous_manifest']),
        'resolution': 'User-authorized standalone plot and visual inspection; no reducer replay.'})
    result.setdefault('packaging_history', []).append(previous['packaging'])
    own = Path(os.environ['S11C_POOLED_GUARD_MANIFEST']).parent
    result['packaging'] = {
        'source_sha256': sha(__file__), 'config_sha256': sha(args.input),
        'invocation': json.loads((own / 'invocation.json').read_text()),
        'effective_limits': json.loads((own / 'effective-limits.json').read_text()),
        'duration_validation': json.loads((own / 'duration-validation.json').read_text()),
    }
    result['status'] = 'FIGURE_COMPLETE_AWAITING_AUDIT_AND_INDEPENDENT_REVIEW'
    result['unfinished'] = ['orchestrator audit', 'independent review']
    result['figure_completion_preservation'] = {
        'previous_artifacts': preservation,
        'previous_scientific_runs_sha256': object_sha(previous['scientific_runs']),
        'current_scientific_runs_sha256': object_sha(result['scientific_runs']),
        'authorized_report_edits': cfg['mutable_reports'], 'errors': errors,
    }
    args.output.write_text(json.dumps(result, indent=2) + '\n')
    print(json.dumps({
        'manifest': str(args.output), 'status': result['status'],
        'preserved_artifact_count': len(preservation),
        'scientific_runs_before': object_sha(previous['scientific_runs']),
        'scientific_runs_after': object_sha(result['scientific_runs']),
        'presentation_outcome': guard['outcome'], 'errors': errors,
    }, sort_keys=True), flush=True)
    if errors:
        raise RuntimeError('Read-only metadata verification failed; raw record emitted')


if __name__ == '__main__':
    main()
