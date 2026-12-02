#!/usr/bin/env python3
"""Read-only evidence validation and prose-review packaging; no physics runs.

The review is embedded verbatim but never printed, including restricted gate notes.
After this process exits, its launcher outcome is attached as metadata only.
"""
import argparse
import copy
import hashlib
import json
import re
import subprocess
from pathlib import Path


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    cfg = json.loads(args.input.read_text())
    before = json.loads(Path(cfg['baseline_manifest']).read_text())
    result = copy.deepcopy(before)
    report_paths = set(cfg['edited_reports'])
    checks = []

    def pin(group, path, expected, allow_report_revision=False):
        actual = sha(path)
        row = dict(group=group, path=path, expected=expected, actual=actual,
                   unchanged=actual == expected,
                   authorized_report_revision=allow_report_revision)
        checks.append(row)
        return row

    for path, expected in before['artifact_sha256'].items():
        pin('stage1c_artifact', path, expected, path in report_paths)
    stdout_checks = []
    for run in before['runs']:
        for path, expected in run['input_sha256'].items():
            pin('run_input:' + run['id'], path, expected)
        pin('run_measurement:' + run['id'], run['measurement'], run['measurement_sha256'])
        lines = [line for line in run['stdout'].splitlines() if line.strip()]
        decoded = [json.loads(line) for line in lines]
        stdout_checks.append({
            'id': run['id'], 'format': 'incremental_emit_then_guard_JSON_lines',
            'nonempty_line_count': len(lines), 'all_lines_parse_as_JSON': True,
            'literal_stdout_sha256': hashlib.sha256(run['stdout'].encode()).hexdigest(),
            'expected_stdout_sha256': run['stdout_sha256'],
            'final_line_matches_measurement_after_JSON_parsing':
                bool(decoded) and decoded[-1] == json.loads(Path(run['measurement']).read_text()),
            'note': 'Object equality, not pretty-print byte equality; original stdout is preserved verbatim.'})
    previous = json.loads(Path(cfg['stage1b_manifest']).read_text())
    for path, expected in previous['artifact_sha256'].items():
        pin('stage1b_artifact', path, expected)
    prior_manifest_unchanged = sha(cfg['stage1b_manifest']) == before['previous_manifest_sha256']

    # Programmatic archival only: do not emit the review or restricted gate notes.
    review_bytes = Path(cfg['review']).read_bytes()
    review = review_bytes.decode('utf-8')
    verdict_match = re.search(r'\*\*LITERAL VERDICT:\*\*\s*`([^`]+)`', review)
    scope_match = re.search(r'(?ms)^\*\*SCOPE:\*\*\n.*?(?=^---\s*$)', review)
    review_metadata = {
        'source_path': cfg['review'], 'sha256': hashlib.sha256(review_bytes).hexdigest(),
        'literal_text': review, 'literal_verdict': verdict_match.group(1) if verdict_match else None,
        'literal_scope': scope_match.group(0) if scope_match else None,
        'scope_note': 'Literal independent review scope, including exclusions; no new clearance assigned.',
        'restricted_lines_handling': 'Lines 85–120 embedded programmatically, not displayed or manually inspected.'}

    tracked = subprocess.check_output(['git', 'diff', '--name-only', cfg['base_commit']], text=True).splitlines()
    head = subprocess.check_output(['git', 'rev-parse', 'HEAD'], text=True).strip()
    result['prose_review_fold_history'] = {
        'prior_manifest_sha256': sha(cfg['baseline_manifest']),
        'prior_artifact_sha256': before['artifact_sha256'],
        'prior_status': before['status'], 'prior_review_status': before['review_status'],
        'prior_coverage': before['coverage'],
        'prior_packaging_script_sha256': before['packaging_script_sha256'],
        'prior_packaging_config_sha256': before['packaging_config_sha256'],
        'prior_packager_execution': before['packager_execution'],
        'scope': 'Prose and review metadata only. All six original run objects retained unchanged.'}
    result['independent_review'] = review_metadata
    result['review_fold'] = cfg['dispositions']
    result['review_fold']['status'] = 'PROSE_FOLD_COMPLETE_PENDING_ORCHESTRATOR_AUDIT'
    result['review_fold']['new_clearance_verdict'] = None
    result['review_fold']['scientific_replays'] = 0
    result['review_fold']['stdout_validation'] = stdout_checks
    result['review_fold']['preservation_checks'] = checks
    result['review_fold']['stage1b_manifest_unchanged'] = prior_manifest_unchanged
    result['review_fold']['original_run_records_unchanged'] = result['runs'] == before['runs']
    result['review_status'] = 'REVISE (literal independent verdict); B1/N1–N7 prose fold awaits orchestrator audit. No new review or clearance.'
    result['status'] = 'PROSE_REVIEW_FOLD_COMPLETE_PENDING_ORCHESTRATOR_AUDIT'
    result['head_at_packaging'] = head
    result['tracked_changes_since_checkpoint'] = tracked
    result['coverage']['dimensions_and_sources'] = (
        'foundations: 25 density-target rows including pp plus 3 kinematic rows = 28; '
        '27 zero residuals; pp carries the expected [0,3,0,0] point-Lagrangian offset. '
        'Parent-derived matter stress and Noether identities unchanged.')
    result['artifact_sha256'] = {path: sha(path) for path in before['artifact_sha256']}
    for path in (str(Path(__file__).relative_to(Path.cwd())), str(args.input)):
        result['artifact_sha256'][path] = sha(path)
    result['packaging_script_sha256'] = sha(__file__)
    result['packaging_config_sha256'] = sha(args.input)
    result['packager_execution'] = None
    result['review_packager_command'] = cfg['guarded_command']

    # Raw preservation observations first; guards below concern integrity only.
    print(json.dumps({
        'head': head, 'base_commit': cfg['base_commit'], 'tracked_changes': tracked,
        'prior_hash_occurrences': len(checks),
        'unchanged_hash_occurrences': sum(row['unchanged'] for row in checks),
        'authorized_report_revision_count': sum(row['authorized_report_revision'] for row in checks),
        'unexpected_hash_changes': [row for row in checks if not row['unchanged'] and not row['authorized_report_revision']],
        'stage1b_hash_count': len(previous['artifact_sha256']),
        'stage1b_manifest_unchanged': prior_manifest_unchanged,
        'original_run_records_unchanged': result['runs'] == before['runs'],
        'stdout_validation': stdout_checks,
        'review_sha256': review_metadata['sha256'], 'literal_verdict': review_metadata['literal_verdict'],
        'literal_scope_extracted': scope_match is not None,
        'artifact_sha256': result['artifact_sha256']}, sort_keys=True), flush=True)
    if head != cfg['base_commit'] or tracked:
        raise RuntimeError('Checkpoint integrity failed; observations emitted.')
    if not prior_manifest_unchanged or any(not r['unchanged'] and not r['authorized_report_revision'] for r in checks):
        raise RuntimeError('Pinned artifact preservation failed; observations emitted.')
    if any(not row['final_line_matches_measurement_after_JSON_parsing'] or
           row['literal_stdout_sha256'] != row['expected_stdout_sha256'] for row in stdout_checks):
        raise RuntimeError('Preserved stdout integrity failed; observations emitted.')
    if not verdict_match or not scope_match:
        raise RuntimeError('Literal review metadata missing; no inferred verdict substituted.')
    if any(not all(run['resource_checks'].values()) or run['maximum_sampled_swap_bytes'] != 0 for run in before['runs']):
        raise RuntimeError('Original guarded-run metadata failed validation; observations emitted.')
    args.output.write_text(json.dumps(result, indent=2) + '\n')


if __name__ == '__main__':
    main()
