#!/usr/bin/env python3
"""Archive the supplied review and verify pinned evidence, without science replays."""
import argparse
import copy
import hashlib
import json
import re
from pathlib import Path


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--input', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    config = json.loads(args.input.read_text())
    before = json.loads(args.output.read_text())
    prior_manifest_sha = sha(args.output)
    result = copy.deepcopy(before)
    artifact_checks = []
    for path, expected in before['artifact_sha256'].items():
        actual = sha(path)
        artifact_checks.append(dict(path=path, expected=expected, actual=actual,
                                    unchanged=actual == expected))
    preservation_checks = []
    for pin in before['preservation_checks']:
        actual = sha(pin['path'])
        preservation_checks.append(dict(group=pin['group'], path=pin['path'],
            expected=pin['expected'], actual=actual, unchanged=actual == pin['expected']))

    review = Path(config['review']).read_text()
    verdict = re.search(r'\*\*LITERAL VERDICT:\*\*\s*`([^`]+)`', review)
    scope = re.search(r'(?ms)^- \*\*SCOPE:\*\*.*?(?=^- \*\*BLOCKING FINDINGS:\*\*)', review)
    blockers = re.search(r'(?m)^- \*\*BLOCKING FINDINGS:\*\*[^\n]*', review)
    notes_section = re.search(r'(?ms)^## Non-blocking notes\s*\n(.*?)(?=^## |\Z)', review)
    notes = {}
    if notes_section:
        for match in re.finditer(r'(?ms)^- \*\*(N[1-8])\b.*?(?=^- \*\*N[1-8]\b|\Z)', notes_section.group(1)):
            notes[match.group(1)] = match.group(0).rstrip('\n')
    blocking_count = 0 if blockers and re.fullmatch(r'- \*\*BLOCKING FINDINGS:\*\*\s*None\.', blockers.group(0)) else None
    closeout = dict(source=config['review'], sha256=sha(config['review']),
        literal_text=review, literal_verdict=verdict.group(1) if verdict else None,
        literal_scope=scope.group(0).rstrip('\n') if scope else None,
        blocking_findings_literal=blockers.group(0) if blockers else None,
        blocking_findings_count=blocking_count,
        non_blocking_notes_literal=notes_section.group(0).rstrip('\n') if notes_section else None,
        non_blocking_notes=notes,
        disposition='Literal independent verdict and qualifications archived; N1–N8 retained verbatim. No scientific script, config, measurement, report or figure edited, and no scientific run replayed.',
        prior_artifact_sha256=before['artifact_sha256'], prior_manifest_sha256=prior_manifest_sha,
        prior_status=before['status'], prior_review_status=before['review_status'],
        prior_artifact_preservation_checks=artifact_checks,
        prior_stage_preservation_checks=preservation_checks,
        scientific_replays=0, run_records_unchanged=result['runs'] == before['runs'])
    result['review_closeout'] = closeout
    result['review_status'] = 'SCOPED CLEAR (literal independent verdict and exact scope embedded); zero blocking findings. Non-blocking N1–N8 retained verbatim; scientific evidence and reports unchanged.'
    result['status'] = 'INDEPENDENT_REVIEW_SCOPED_CLEAR_CHECKPOINT_READY'
    for path in [str(Path(__file__).resolve().relative_to(Path.cwd())), str(args.input)]:
        result['artifact_sha256'][path] = sha(path)
    result['closeout_execution'] = None
    result['closeout_script_sha256'] = sha(__file__)
    result['closeout_config_sha256'] = sha(args.input)
    raw = dict(prior_artifact_preservation_checks=artifact_checks,
        prior_stage_preservation_checks=preservation_checks,
        prior_artifact_count=len(artifact_checks), prior_preservation_pin_count=len(preservation_checks),
        review_sha256=closeout['sha256'], literal_verdict=closeout['literal_verdict'],
        blocking_findings_count=blocking_count, scope_extracted=scope is not None,
        non_blocking_note_ids=sorted(notes), run_records_unchanged=closeout['run_records_unchanged'],
        artifact_sha256=result['artifact_sha256'])
    print(json.dumps(raw, sort_keys=True), flush=True)
    # Evidence/metadata validation only: no physics target assertion or computation.
    if not all(row['unchanged'] for row in artifact_checks + preservation_checks):
        raise RuntimeError('Pinned evidence changed; raw hashes emitted, manifest not replaced.')
    if len(artifact_checks) != config['expected_artifact_count'] or len(preservation_checks) != config['expected_preservation_pin_count']:
        raise RuntimeError('Unexpected preservation inventory; raw counts emitted.')
    if not verdict or not scope or blocking_count is None or set(notes) != set(config['expected_notes']):
        raise RuntimeError('Review metadata incomplete; no inferred clearance.')
    if closeout['literal_verdict'] != config['expected_literal_verdict']:
        raise RuntimeError('Supplied review verdict differs from closeout authorization.')
    args.output.write_text(json.dumps(result, indent=2) + '\n')


if __name__ == '__main__':
    main()
