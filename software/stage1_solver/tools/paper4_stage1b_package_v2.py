#!/usr/bin/env python3
"""Read-only evidence packaging for the stopped B1 attempts; no physics replay."""
import argparse
import hashlib
import json
from pathlib import Path


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--input', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    cfg = json.loads(args.input.read_text())
    records = []
    for spec in cfg['runs']:
        directory = Path(spec['guard_directory'])
        read = lambda name: json.loads((directory / name).read_text())
        invocation = read('invocation.json')
        outcome = read('outcome.json')
        samples = [json.loads(line) for line in (directory / 'resource-samples.jsonl').read_text().splitlines() if line]
        output = Path(spec['measurement'])
        record = {
            'id': spec['id'], 'disposition': spec['disposition'],
            'guarded_command': spec['guarded_command'],
            'invocation': invocation, 'outcome': outcome,
            'startedUtc': invocation['startedUtc'],
            'wallSeconds': outcome['wallSeconds'], 'exitCode': outcome['exitCode'],
            'effective_limits': read('effective-limits.json'),
            'limit_validation': read('limit-validation.json'),
            'duration_validation': read('duration-validation.json'),
            'peak_sampled_bytes': max(int(row['memory.current']) for row in samples),
            'kernel_peak_sampled_bytes': max(int(row['memory.peak']) for row in samples),
            'maximum_sampled_swap_bytes': max(int(row['memory.swap.current']) for row in samples),
            'resource_sample_count': len(samples),
            'resource_samples_sha256': sha(directory / 'resource-samples.jsonl'),
            'stdout': (directory / 'stdout').read_text(),
            'stderr': (directory / 'stderr').read_text(),
            'input_sha256': {name: sha(Path(name)) for name in spec['inputs']},
            'measurement': str(output), 'measurement_exists': output.exists(),
            'measurement_sha256': sha(output) if output.exists() else None,
        }
        records.append(record)
    result = {
        'base_commit': cfg['base_commit'],
        'status': 'STOPPED_INCOMPLETE_SQED_V2_SERIALIZATION_FAILURE',
        'review_status': 'No Stage 1B formal review launched; no scientific clearance claimed.',
        'preferred_vector_decision': cfg['preferred_vector_decision'],
        'runs': records,
        'artifact_sha256': {name: sha(Path(name)) for name in cfg['artifacts']},
        'packaging_script_sha256': sha(Path(__file__)),
        'packaging_config_sha256': sha(args.input),
        'pending': cfg['pending'],
        'packager_execution': None,
        'initial_history': json.loads(Path(cfg['initial_history']).read_text()),
        'initial_history_sha256': sha(Path(cfg['initial_history'])),
    }
    args.output.write_text(json.dumps(result, indent=2) + '\n')
    print(json.dumps({'status': result['status'], 'runs': [
        {key: row[key] for key in ['id', 'exitCode', 'wallSeconds', 'peak_sampled_bytes', 'kernel_peak_sampled_bytes', 'maximum_sampled_swap_bytes', 'measurement_exists']}
        for row in records], 'manifest': str(args.output)}, sort_keys=True), flush=True)


if __name__ == '__main__':
    main()
