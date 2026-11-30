"""Extend the preserved Stage 2 manifest; read evidence only, never replay jobs."""
import argparse
import datetime
import hashlib
import json
from pathlib import Path


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def read(path):
    return json.loads(Path(path).read_text())


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--input', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    cfg = read(args.input)
    prior = Path(cfg['prior_manifest'])
    data = read(prior)
    issues, records = [], []
    for name, directory in cfg['log_directories'].items():
        directory = Path(directory)
        inv = read(directory / 'invocation.json')
        outcome = read(directory / 'outcome.json')
        limits = read(directory / 'limit-validation.json')
        command = inv['command']
        source = Path(command[1])
        input_path = Path(command[command.index('--input') + 1])
        output_path = Path(command[command.index('--output') + 1])
        result = read(output_path)
        recorded_source = result.get('closeout_source_sha256', result.get('source_sha256'))
        samples, evidence = [], []
        for line in (directory / 'stdout').read_text().splitlines():
            try:
                row = json.loads(line)
            except ValueError:
                continue
            (samples if row.get('test') == 'sample' else evidence).append(line)
        if samples:
            evidence.extend([samples[0], samples[-1]])
        resources = [json.loads(line) for line in (directory / 'resource-samples.jsonl').read_text().splitlines() if line.strip()]
        diagnostic = {'test': 'closeout_provenance', 'name': name,
                      'exit_code': outcome['exitCode'],
                      'source_hash_match': recorded_source == digest(source),
                      'limits_verified': limits['verified'], 'swap_max': inv['swapMax'],
                      'peak_memory_bytes': max(int(row.get('memory.peak', 0)) for row in resources),
                      'wall_deadline': inv.get('wallDeadlineSeconds'),
                      'inactivity_deadline': inv.get('inactivityDeadlineSeconds')}
        print(json.dumps(diagnostic), flush=True)
        records.append({
            **diagnostic,
            'guard_command': ['python3', 'scripts/s11c_guarded_run.py', '--pool', inv['pool'], '--memory-gib', str(inv['memoryMax'] // 1024**3), '--log-directory', str(directory), '--'] + command,
            'source_input_sha256': {str(p): digest(p) for p in (source, input_path, Path('scripts/s11c_guarded_run.py'))},
            'source_hash_recorded_by_workload': recorded_source,
            'start_utc': inv['startedUtc'], 'elapsed_wall_seconds': outcome['wallSeconds'],
            'memory_cap_bytes': inv['memoryMax'],
            'effective_limits': read(directory / 'effective-limits.json'),
            'duration_verification': read(directory / 'duration-validation.json'),
            'scientific_output': {'path': str(output_path), 'sha256': digest(output_path), 'bytes': output_path.stat().st_size},
            'stdout': {'path': str(directory / 'stdout'), 'sha256': digest(directory / 'stdout'), 'literal_evidence_lines': evidence},
            'input_measurement_hashes_recorded_by_workload': result.get('inputs_sha256', {}),
        })
        if (outcome['exitCode'] != 0 or not limits['verified'] or inv['swapMax'] != 0
                or recorded_source != digest(source) or inv.get('wallDeadlineSeconds') is not None
                or inv.get('inactivityDeadlineSeconds') is not None):
            issues.append(name)
    preservation = []
    for original, expected in read(cfg['preserved_hash_inventory']).items():
        actual_path = prior if Path(original) == args.output else Path(original)
        row = {'path': original, 'verified_path': str(actual_path), 'sha256': digest(actual_path), 'expected_sha256': expected}
        row['unchanged'] = row['sha256'] == expected
        preservation.append(row)
        if not row['unchanged']:
            issues.append('preservation:' + original)
    legacy_summary = read(cfg['legacy_summary'])
    extended_summary = read(cfg['extended_summary'])
    changed_fields = [key for key, value in legacy_summary.items() if extended_summary.get(key) != value]
    print(json.dumps({'test': 'preservation', 'files': len(preservation), 'changed_paths': [r['path'] for r in preservation if not r['unchanged']], 'changed_legacy_summary_fields': changed_fields}), flush=True)
    issues.extend('legacy_summary:' + k for k in changed_fields)
    data.update({
        'status': 'Requested sharp-interface/LW/dimensional diagnostic package completed; stop for independent review',
        'review': 'pending; no review launched and no commit made',
        'closeout_created_utc': datetime.datetime.now(datetime.timezone.utc).isoformat(),
        'closeout_source_sha256': digest(__file__), 'closeout_config': cfg,
        'closeout_config_sha256': digest(args.input),
        'prior_manifest': {'path': str(prior), 'sha256': digest(prior), 'original_runs_preserved_verbatim': True},
        'closeout_runs': records, 'preservation_checks': preservation,
        'legacy_summary_changed_fields': changed_fields,
        'closeout_issues': issues,
        'artifact_sha256': {p: digest(p) for p in cfg['artifacts']},
        'remaining_physics': [
            'approximately 0.85 percent remaining sharp thinning half-input delay discrepancy; only two joint space/time resolutions',
            'finite-window flux bounds, checkerboard numerical null direction, and conditional sharp phase-coexistence law',
            'exact retarded periodic EM comparator, finite Gaussian self-force and support contraction',
            'physical endpoint ensemble and compact permanent-string/charged-throat realization',
            'independent amplitude calibration and common-medium projection between standalone unit boxes',
            'gravity gates G1-G3 and operational-clock response remain open'],
    })
    args.output.write_text(json.dumps(data, indent=2) + '\n')
    if issues:
        raise RuntimeError('Evidence validation failed after raw emission: ' + str(issues))


if __name__ == '__main__':
    main()
