"""Assess preserved exterior proofs and independent checks; no science replay."""
import json
import re
from pathlib import Path
import mpmath as mp
import sympy as sy

mp.mp.dps = 120
D = Path('research/pde_ledger_v3/_measurements/path_a_stage1_a1_data')
out = {}

def load(name):
    return json.loads((D / (name + '.json')).read_text())

def txt(value):
    return mp.nstr(value, 100)

def num(value):
    clean = re.sub(r'`+[0-9.]*', '', str(value)).replace('*^', 'e')
    expr = sy.sympify(clean, locals={'I': sy.I})
    return mp.mpc(str(sy.N(sy.re(expr), 120)), str(sy.N(sy.im(expr), 120)))

def real(value):
    z = num(value)
    if z.imag != 0:
        raise ValueError('Nonreal margin in preserved raw data')
    return z.real

def emit(key, value):
    out[key] = value
    (D / 'exterior_assessment.json').write_text(json.dumps(out, indent=2) + '\n')
    print(json.dumps({'key': key, 'value': value}), flush=True)

names = ['sharp_endpoint_wolfram', 'sharp_family_threshold_wolfram',
         'sharp_adjacent_families_wolfram', 'sharp_vertical_exhaustion_wolfram',
         'sharp_real_sector_bounds_wolfram', 'r3_resolvent_uv_identity_wolfram',
         'r3_uv_remainder_wolfram', 'r3_dirac_outer_wolfram',
         'r3_scalar_maxima_wolfram']
messages = []
for name in names:
    obj = load(name)
    folder = Path('_scratch/s11c/path_a_stage1_a1_' + name)
    lines = [{'source': name, 'stream': stream, 'line': i, 'text': line}
             for stream in ['stdout', 'stderr']
             for i, line in enumerate((folder / stream).read_text().splitlines(), 1)
             if '::' in line]
    emit(name + '_message_raw', {'recorded': obj['kernel_messages'], 'literal_lines': lines})
    messages.extend(lines)
    emit(name + '_message_assessment', {
        'zero_recorded_and_literal_messages': str(obj['kernel_messages']['count']) == '0' and not lines})

for name, field in [('sharp_vertical_exhaustion_wolfram', 'raw_conditions'),
                    ('sharp_real_sector_bounds_wolfram', 'raw_margins')]:
    margins = []
    cases = 0
    for key, row in load(name).items():
        if isinstance(row, dict) and field in row:
            values = [real(x) for x in row[field]]
            emit(name + '_' + key + '_raw', {'margins': list(map(txt, values))})
            margins.extend(values)
            cases += 1
    emit(name + '_assessment', {'cases': cases, 'margin_count': len(margins),
         'minimum_margin': txt(min(margins)), 'strict_margins': all(x > 0 for x in margins)})

endpoint_differences = []
endpoint_margins = []
for key, row in load('sharp_endpoint_wolfram').items():
    if not key.endswith('_raw'):
        continue
    ds = [abs(num(x)) for x in row['python_difference']]
    ms = [real(x) for x in row['raw_margins']]
    emit('endpoint_' + key, {'absolute_differences': list(map(txt, ds)), 'majorant_margins': list(map(txt, ms))})
    endpoint_differences.extend(ds)
    endpoint_margins.extend(ms)
emit('endpoint_assessment', {'complex_points': len(endpoint_margins) // 2,
     'max_independent_difference': txt(max(endpoint_differences)),
     'minimum_majorant_margin': txt(min(endpoint_margins)),
     'strict_majorants': all(x > 0 for x in endpoint_margins)})

sym = load('r3_resolvent_uv_identity_sympy')
wl = load('r3_resolvent_uv_identity_wolfram')
symbolic = dict(sym['micro_resolvent']['residuals'])
symbolic.update({'SymPy_' + k + '_' + f: v for k, row in sym.items()
                 if k.endswith('_saved_comparison') for f, v in row.items()})
symbolic.update({'Wolfram_micro_' + k: v for k, v in wl['micro_resolvent'].items()})
for group, fields in {'theta_continuous': ['h0_relation'], 'winding': ['derivative_residual'],
                      'positive_laplace': ['residual'],
                      'log_identity': ['derivative_residual', 'anchor_ratio_residual']}.items():
    symbolic.update({'Wolfram_' + group + '_' + key: wl[group][key] for key in fields})
for key, row in wl.items():
    if isinstance(row, dict) and 'python_differences' in row:
        symbolic.update({key + '_python_' + str(i): v for i, v in enumerate(row['python_differences'])})
        symbolic.update({key + '_saved_' + str(i): v for i, v in enumerate(row['saved_UV_differences'])})
emit('resolvent_identity_raw', symbolic)
emit('resolvent_identity_assessment', {'exact_residuals': len(symbolic),
     'nonzero_residuals': {k: v for k, v in symbolic.items() if sy.simplify(sy.sympify(v)) != 0},
     'unreduced_SymPy_anchor': sym['single_mode_log_asymptote']['constant_at_delta1'],
     'anchor_resolution': 'The independent exact Wolfram log-ratio anchor is zero, together with the derivative identity on the positive domain.'})

uv = load('r3_uv_remainder')
margins = []
majorants = []
thresholds = []
for key, row in load('r3_uv_remainder_wolfram').items():
    if not isinstance(row, dict) or 'independent_signed_margin' not in row:
        continue
    margin = real(row['independent_signed_margin'])
    majorant = real(row['Python_E_upper_minus_independent'])
    source = uv[key + '_exterior']
    emit(key + '_uv_raw', {'independent_signed_margin': txt(margin),
         'saved_error_bound_minus_independent': txt(majorant), 'threshold': source['q_threshold'],
         'leading_kind': source['leading_kind'], 'kernel_sign': source['kernel_sign']})
    margins.append(margin)
    majorants.append(majorant)
    thresholds.append(source['q_threshold'])
emit('r3_uv_assessment', {'channels': len(margins), 'minimum_independent_margin': txt(min(margins)),
     'minimum_saved_minus_independent_error_bound': txt(min(majorants)),
     'all_strict_signed_margins': all(x > 0 for x in margins),
     'all_saved_error_bounds_cover_independent_constants': all(x >= 0 for x in majorants),
     'minimum_threshold': min(thresholds), 'maximum_threshold': max(thresholds),
     'finite_axis_count_complete': False, 'complex_census_complete': False})
emit('coverage', {'literal_message_lines': len(messages), 'stage_complete': False,
     'scope': 'Independent verification of exterior majorants and identities only; finite coordinates and bilayer global census remain open.'})
