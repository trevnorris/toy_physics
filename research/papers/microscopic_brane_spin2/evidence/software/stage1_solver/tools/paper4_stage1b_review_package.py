#!/usr/bin/env python3
"""Read-only evidence fold: preserve nine records, append PV scan and literal review."""
import argparse
import hashlib
import json
from pathlib import Path


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--input', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    cfg = json.loads(args.input.read_text())
    history = json.loads(Path(cfg['history']).read_text())
    checks = []

    def check(path, expected, kind):
        actual = sha(path) if Path(path).is_file() else None
        checks.append(dict(path=path, expected=expected, actual=actual,
                           unchanged=actual == expected, kind=kind))

    for record in history['runs']:
        for path, expected in record['input_sha256'].items():
            check(path, expected, 'preserved_run_input')
        if record['measurement_exists'] and record['measurement'].endswith('.json'):
            check(record['measurement'], record['measurement_sha256'], 'preserved_raw_json')
    for path, expected in history['artifact_sha256'].items():
        if path not in cfg['updated_reports']:
            check(path, expected, 'preserved_artifact')
    for key, path in cfg['previous_packager_pins'].items():
        check(path, history[key], 'previous_packager')

    spec = cfg['scan']
    directory = Path(spec['guard_directory'])
    read = lambda name: json.loads((directory / name).read_text())
    invocation, outcome = read('invocation.json'), read('outcome.json')
    samples = [json.loads(line) for line in (directory / 'resource-samples.jsonl').read_text().splitlines() if line]
    record = dict(
        id='paper4_stage1b_pv_scan', disposition='Exit 0. Parent-derived PV photon regulator-mass scan; no prior scientific replay.',
        guarded_command=spec['guarded_command'], invocation=invocation, outcome=outcome,
        startedUtc=invocation['startedUtc'], wallSeconds=outcome['wallSeconds'], exitCode=outcome['exitCode'],
        effective_limits=read('effective-limits.json'), limit_validation=read('limit-validation.json'),
        duration_validation=read('duration-validation.json'),
        peak_sampled_bytes=max(int(r['memory.current']) for r in samples),
        kernel_peak_sampled_bytes=max(int(r['memory.peak']) for r in samples),
        maximum_sampled_swap_bytes=max(int(r['memory.swap.current']) for r in samples),
        resource_sample_count=len(samples), resource_samples_sha256=sha(directory / 'resource-samples.jsonl'),
        stdout=(directory / 'stdout').read_text(), stderr=(directory / 'stderr').read_text(),
        input_sha256={path: sha(path) for path in spec['inputs']}, measurement=spec['measurement'],
        measurement_exists=Path(spec['measurement']).is_file(), measurement_sha256=sha(spec['measurement']))
    review_text = Path(cfg['review']).read_text()
    scope = next(line for line in review_text.splitlines() if line.startswith('Scope:'))
    artifacts = {path: sha(path) for path in history['artifact_sha256']}
    artifacts.update({path: sha(path) for path in cfg['additional_artifacts']})
    reviewer_sources = [dict(original_path=path, sha256=sha(path), text=Path(path).read_text())
                        for path in cfg['reviewer_sources']]
    scan = json.loads(Path(spec['measurement']).read_text())
    helper_path = spec['inputs'][2]
    check(spec['inputs'][0], scan['source_sha256'], 'scan_execution_source')
    check(helper_path, scan['helper_source_sha256'], 'scan_execution_helper')
    limits = record['effective_limits']
    resources = dict(
        two_gib_cap=int(limits['memory.max']) == 2 * 1024**3,
        zero_swap_cap=int(limits['memory.swap.max']) == 0,
        zero_sampled_swap=record['maximum_sampled_swap_bytes'] == 0,
        no_wall_deadline=invocation['wallDeadlineSeconds'] is None,
        no_inactivity_deadline=invocation['inactivityDeadlineSeconds'] is None,
        duration_verified=record['duration_validation']['verified'],
        limits_verified=record['limit_validation']['verified'], exit_zero=outcome['exitCode'] == 0)
    result = dict(
        base_commit=cfg['base_commit'], status='REVIEW_FOLD_AND_PV_SCAN_COMPLETE_AWAITING_ORCHESTRATOR_AUDIT',
        review_status='REVISE (literal independent verdict); fold not independently cleared.',
        history=history, history_sha256=sha(cfg['history']), runs=history['runs'] + [record],
        prior_run_count=len(history['runs']), preserved_runs_equal=True,
        historical_scientific_pin_checks=checks, scan_resource_checks=resources,
        historical_render_note=cfg['historical_render_note'],
        preferred_vector_decision=history['preferred_vector_decision'],
        open_physical_obligations=cfg['open_physical_obligations'], remaining_requested_calculations=[],
        independent_review=dict(original_path=cfg['review'], sha256=sha(cfg['review']),
                                verdict='REVISE', exact_scope=scope, literal_report=review_text,
                                disposition=cfg['fold_disposition'], reviewer_sources=reviewer_sources,
                                reviewer_raw_stdout_available=False,
                                reviewer_numbers_status='N1 gauge-control numbers quoted from the embedded review; original reviewer stdout unavailable. No reviewer run replayed.'),
        supersession=dict(preserved_file='research/pde_ledger_v3/_measurements/paper4_stage1b_summary.json',
                          field='scope', scope='Only incomplete photon PV-mass dependence interpretation; preserved JSON remains unchanged.',
                          replacement_measurement=spec['measurement'], replacement_reports=cfg['updated_reports']),
        artifact_sha256=artifacts, packaging_script_sha256=sha(__file__),
        packaging_config_sha256=sha(args.input), packager_execution=None)
    # Emit all raw evidence before integrity/resource validity checks; no physics targets.
    args.output.write_text(json.dumps(result, indent=2) + '\n')
    print(json.dumps(dict(status=result['status'], prior_run_count=len(history['runs']),
                         pin_count=len(checks), pin_checks=checks, scan_resource_checks=resources,
                         peak_sampled_bytes=record['peak_sampled_bytes'],
                         kernel_peak_sampled_bytes=record['kernel_peak_sampled_bytes'],
                         review_sha256=result['independent_review']['sha256'], artifact_sha256=artifacts), sort_keys=True), flush=True)
    if not all(row['unchanged'] for row in checks):
        raise RuntimeError('Preserved evidence hash mismatch; raw checks emitted.')
    if not all(resources.values()):
        raise RuntimeError('Guarded execution validation failed; raw checks emitted.')


if __name__ == '__main__':
    main()
