"""Fail closed on kernel messages and missing emitted intermediate operands."""
import hashlib

REQUIRED_OBJECTS = {
    'verify_foundations_wolfram.wl': ['Gauss-Ez2-shell', 'Gauss-Ez2-shell-mean'],
    'verify_optics_wolfram.wl': ['angle_dm_from_roots', 'angle_db_from_roots'],
    'verify_gravity_wolfram.wl': ['mass_rhs', 'lapse_rhs', 'epsilon_from_metric_variation', 'pr_from_metric_variation'],
}

def inspect_stream(text):
    # No notice is allowlisted. This catches unknown tags as well as known errors.
    return {'text': text, 'bytes': len(text.encode('utf-8')),
            'sha256': hashlib.sha256(text.encode('utf-8')).hexdigest(),
            'message_lines': [line for line in text.splitlines() if '::' in line]}

def inspect_kernel(script, stdout, stderr, objects):
    streams = {name: inspect_stream(text) for name, text in [('stdout', stdout), ('stderr', stderr)]}
    required = REQUIRED_OBJECTS.get(script, [])
    missing = [key for key in required if not isinstance(objects, dict) or not objects.get(key)]
    return {'script': script, 'streams': streams, 'allowlisted_messages': [],
            'required_objects': required, 'missing_objects': missing,
            'emitted_object_keys': sorted(objects) if isinstance(objects, dict) else [],
            'passed': not missing and not any(row['message_lines'] for row in streams.values())}

def detection_controls():
    cases = [
        ('argrx', 'AssociateTo::argrx: wrong argument count'),
        ('argx', 'AssociateTo::argx: wrong argument count'),
        ('syntax', 'Syntax::sntxf: incomplete expression'),
        ('part', 'Part::partw: missing part'),
        ('precision', 'NIntegrate::precw: inadequate precision'),
        ('suppression', 'General::stop: Further output is suppressed'),
        ('unknown', 'FutureKernelSymbol::futuretag: unexpected message'),
    ]
    result = []
    for label, message in cases:
        for stream in ['stdout', 'stderr']:
            row = inspect_kernel('fixture.wl', message if stream == 'stdout' else '', message if stream == 'stderr' else '', {})
            result.append({'id': label+'-'+stream, 'rejected': not row['passed']})
    for script, keys in REQUIRED_OBJECTS.items():
        complete = dict.fromkeys(keys, 'emitted operand')
        for key in keys:
            altered = dict(complete); del altered[key]
            row = inspect_kernel(script, '', '', altered)
            result.append({'id': 'missing:'+key, 'rejected': not row['passed']})
    return result
