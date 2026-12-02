#!/usr/bin/env python3
"""Read-only Stage 1E evidence collection; no scientific evaluation or replay."""
import argparse
import hashlib
import json
import shlex
import subprocess
from pathlib import Path


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def textsha(value):
    return hashlib.sha256(value.encode()).hexdigest()


def all_strings(value):
    if isinstance(value, str):
        yield value
    elif isinstance(value, dict):
        for child in value.values():
            yield from all_strings(child)
    elif isinstance(value, list):
        for child in value:
            yield from all_strings(child)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--input', type=Path, required=True)
    ap.add_argument('--output', type=Path, required=True)
    args = ap.parse_args()
    cfg = json.loads(args.input.read_text())
    old_text = Path(cfg['initial_manifest']).read_text()
    old = json.loads(old_text)
    archived_reports = {p: Path(q).read_text() for p, q in cfg['archived_reports'].items()}
    initial_checks = []
    for path, expected in old['artifact_sha256'].items():
        if path in archived_reports:
            actual = textsha(archived_reports[path])
            location = 'Embedded original text in initial-history JSON'
        else:
            location = cfg['archived_artifact_map'].get(path, path)
            actual = sha(location)
        initial_checks.append(dict(path=path, expected=expected, actual=actual,
                                   unchanged=actual == expected, preserved_at=location))
    protected_checks = []
    for row in old['preservation_checks']:
        actual = sha(row['path'])
        protected_checks.append(dict(group=row['group'], path=row['path'],
                                     expected=row['expected'], actual=actual,
                                     unchanged=actual == row['expected']))
    previous_manifest_check = dict(path=old['previous_manifest'],
        expected=old['previous_manifest_sha256'], actual=sha(old['previous_manifest']))
    previous_manifest_check['unchanged'] = previous_manifest_check['actual'] == previous_manifest_check['expected']
    original_run_checks = []
    for run in old['runs']:
        pins = dict(run['input_sha256'])
        pins[run['measurement']] = run['measurement_sha256']
        for path, expected in pins.items():
            actual = sha(path)
            original_run_checks.append(dict(run=run['id'], path=path, expected=expected,
                                            actual=actual, unchanged=actual == expected))
        original_run_checks.append(dict(run=run['id'], path='embedded stdout',
            expected=run['stdout_sha256'], actual=textsha(run['stdout']),
            unchanged=textsha(run['stdout']) == run['stdout_sha256']))
    history = dict(base_commit=cfg['base_commit'], initial_manifest_sha256=sha(cfg['initial_manifest']),
                   literal_initial_manifest=old_text, initial_manifest=old,
                   literal_initial_reports=archived_reports,
                   original_artifact_checks=initial_checks,
                   disposition='Preserved preflight without replay. User explicitly authorized the full-cover E1 definition; only current findings/methods/figure/manifest are replaced.')
    Path(cfg['initial_history_output']).write_text(json.dumps(history, indent=2) + '\n')
    new_runs = []
    for name in cfg['new_run_ids']:
        stem = 'paper4_stage1e_' + name
        folder = Path(cfg['guard_root']) / stem
        read = lambda filename: json.loads((folder / filename).read_text())
        inv, outcome = read('invocation.json'), read('outcome.json')
        limits, validation = read('effective-limits.json'), read('limit-validation.json')
        duration = read('duration-validation.json')
        samples = [json.loads(line) for line in (folder / 'resource-samples.jsonl').read_text().splitlines() if line.strip()]
        stdout, stderr = (folder / 'stdout').read_text(), (folder / 'stderr').read_text()
        measurement = f"research/pde_ledger_v3/_measurements/{stem}.json"
        source = f"software/stage1_solver/tools/{stem}.py"
        config = f"software/stage1_solver/tools/{stem}_config.json"
        input_paths = {source, config, *cfg['source_dependencies'].get(name, [])}
        run_config = json.loads(Path(config).read_text())
        # Only explicit measurement paths are read. No repository-wide search, imports, or notes.
        for value in all_strings(run_config):
            if value.startswith('research/pde_ledger_v3/_measurements/') and Path(value).is_file():
                input_paths.add(value)
        checks = dict(exit_zero=outcome['exitCode'] == 0,
            two_gib=int(limits['memory.max']) == 2 * 1024**3,
            zero_swap_cap=int(limits['memory.swap.max']) == 0,
            limits_verified=validation['verified'], duration_verified=duration['verified'],
            no_wall_deadline=inv['wallDeadlineSeconds'] is None,
            no_inactivity_deadline=inv['inactivityDeadlineSeconds'] is None,
            runtime_infinite=duration['actual']['RuntimeMaxUSec'] == 'infinity',
            final_stdout_matches_measurement=json.loads(stdout.splitlines()[-1]) == json.loads(Path(measurement).read_text()))
        command = ['python3', 'scripts/s11c_guarded_run.py', '--pool', inv['pool'],
                   '--memory-gib', '2', '--log-directory', str(folder), '--', *inv['command']]
        new_runs.append(dict(id=name, guarded_command=shlex.join(command),
            invocation=inv, outcome=outcome, startedUtc=inv['startedUtc'],
            wallSeconds=outcome['wallSeconds'], exitCode=outcome['exitCode'],
            effective_limits=limits, limit_validation=validation, duration_validation=duration,
            resource_checks=checks,
            peak_sampled_bytes=max(int(x['memory.current']) for x in samples),
            kernel_peak_sampled_bytes=max(int(x['memory.peak']) for x in samples),
            maximum_sampled_swap_bytes=max(int(x['memory.swap.current']) for x in samples),
            resource_samples=samples, stdout=stdout, stderr=stderr,
            stdout_sha256=sha(folder / 'stdout'), stderr_sha256=sha(folder / 'stderr'),
            input_sha256={p: sha(p) for p in sorted(input_paths)},
            measurement=measurement, measurement_sha256=sha(measurement),
            stdout_format='Incremental emit-before-guard JSON-lines stream; final line equals measurement.'))
    paths = set()
    for pattern in cfg['artifact_globs']:
        paths.update(str(p) for p in Path('.').glob(pattern) if p.is_file() and str(p) != str(args.output))
    head = subprocess.check_output(['git', 'rev-parse', 'HEAD'], text=True).strip()
    tracked = subprocess.check_output(['git', 'diff', '--name-only', cfg['base_commit']], text=True).splitlines()
    manifest = dict(base_commit=cfg['base_commit'], head_at_packaging=head,
        status='AUTHORIZED_COVER_CONTINUATION_COMPLETE_PENDING_AUDIT_AND_REVIEW',
        review_status='Stage 1E has no independent review verdict; Stage 1D SCOPED CLEAR remains scoped to its unchanged checkpoint.',
        scope=cfg['scope'], authorization=cfg['authorization'], limitations=cfg['limitations'],
        protected_scope=old['protected_scope'], tracked_changes_since_checkpoint=tracked,
        previous_manifest=old['previous_manifest'], previous_manifest_sha256=old['previous_manifest_sha256'],
        previous_manifest_check=previous_manifest_check, preservation_checks=protected_checks,
        preservation_counts=old['preservation_counts'],
        initial_history=cfg['initial_history_output'], initial_history_sha256=sha(cfg['initial_history_output']),
        initial_artifact_checks=initial_checks, original_run_preservation_checks=original_run_checks,
        prelaunch_history=old['prelaunch_history'], initial_packager_execution=old['packager_execution'],
        runs=old['runs'] + new_runs, completed_original_run_count=len(old['runs']),
        completed_new_run_count=len(new_runs), scientific_replays=0,
        artifact_sha256={p: sha(p) for p in sorted(paths)},
        figure_inspection=cfg['figure_inspection'], packager_execution=None,
        packager_source_sha256=sha(__file__), packager_config_sha256=sha(args.input),
        guard_source_sha256=sha('scripts/s11c_guarded_run.py'))
    args.output.write_text(json.dumps(manifest, indent=2) + '\n')
    raw = dict(status=manifest['status'], base_commit=head, tracked_changes=tracked,
        original_artifact_checks=initial_checks, original_run_checks=original_run_checks,
        preservation_checks=protected_checks, previous_manifest_check=previous_manifest_check,
        artifact_count=len(paths), original_run_count=len(old['runs']), new_run_count=len(new_runs),
        run_resource_summary=[{k: r[k] for k in ['id', 'exitCode', 'wallSeconds',
            'peak_sampled_bytes', 'kernel_peak_sampled_bytes', 'maximum_sampled_swap_bytes',
            'resource_checks']} for r in new_runs],
        artifact_sha256=manifest['artifact_sha256'])
    print(json.dumps(raw, sort_keys=True), flush=True)
    # Preservation/resource checks only. No physics target is a pass/fail criterion.
    if head != cfg['base_commit'] or tracked:
        raise RuntimeError('Checkpoint preservation failure; raw evidence already emitted.')
    if not all(x['unchanged'] for x in initial_checks + protected_checks + original_run_checks + [previous_manifest_check]):
        raise RuntimeError('Pinned evidence changed; raw hashes already emitted.')
    if not all(all(r['resource_checks'].values()) and r['maximum_sampled_swap_bytes'] == 0 for r in new_runs):
        raise RuntimeError('Guard or stdout metadata invalid; raw metadata already emitted.')


if __name__ == '__main__':
    main()
