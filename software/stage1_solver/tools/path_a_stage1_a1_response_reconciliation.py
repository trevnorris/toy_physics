"""Reconcile completed refinements and physical signs without replaying loops."""
import json
from pathlib import Path
import mpmath as mp
import sympy as s
from sympy.parsing.mathematica import parse_mathematica

mp.mp.dps = 100
d = Path('research/pde_ledger_v3/_measurements/path_a_stage1_a1_data')
out = {}
def load(name): return json.loads((d/(name+'.json')).read_text())
def emit(k, v):
    out[k] = v
    (d/'response_reconciliation.json').write_text(json.dumps(out, indent=2)+'\n')
    print(json.dumps({'key': k, 'value': v}), flush=True)
def val(x): return mp.mpc(x['real'], x['imag'])
def text(x): return mp.nstr(x, 80)

py = load('euclidean_barriers_sympy_corrected')
wl = load('euclidean_barriers_wolfram_corrected')
residuals = []
flags = []
for key, row in py.items():
    if key == 'f_ODE': continue
    other = wl[key]
    record = {}
    for field in ['g', 'gprime_reduced', 'a', 'b', 'R', 'L_R']:
        if field in row and field in other:
            r = s.cancel(s.sympify(row[field])-parse_mathematica(other[field]))
            record[field] = str(r)
            residuals.append(r)
    if 'uniform_sign_certificate' in row:
        record['SymPy_certificate'] = row['uniform_sign_certificate']
        record['Wolfram_certificate'] = other['uniform_sign_certificate']
        flags.append(row['uniform_sign_certificate'] == (other['uniform_sign_certificate'] == 'True'))
    emit('barrier_'+key, record)
emit('barrier_comparison', {'rational_residuals': len(residuals), 'nonzero_residuals': sum(r != 0 for r in residuals),
                           'certificate_flags': len(flags), 'different_flags': flags.count(False),
                           'discarded_drafts': 'The two uncorrected euclidean_barriers outputs have a nonzero basic ODE residual and supply no sign certificate.'})

tails = load('r2_log_tail')
derivatives = load('dispersion_derivative_recheck')
all_closure = []
for file in sorted(d.glob('dispersion_static_*.json')):
    data = json.loads(file.read_text())
    population = data['scope']['population']
    regulator = data['scope']['regulator']
    rows = []
    for key, row in data.items():
        if not key.startswith('dispersion_'): continue
        chosen = row
        source = file.name
        direct = row['direct_G_or_derivative']
        if file.stem == 'dispersion_static_r2a_pop00' and key in derivatives:
            chosen = derivatives[key]
            direct = chosen['analytic_derivative']
            source = 'dispersion_derivative_recheck.json#'+key
        ch, q, order = key[len('dispersion_'):].split('_')
        tailkey = population+'_'+ch+'_'+q
        if regulator == 'R2b2' and order == 'derivative0' and tailkey in tails:
            chosen = tails[tailkey]
            direct = chosen['saved_direct']
            source = 'r2_log_tail.json#'+tailkey
        absolute = abs(val(chosen['closure_difference']))
        scale = abs(val(direct))
        rec = {'case': file.stem, 'key': key, 'selected_source': source,
               'absolute_difference': text(absolute), 'relative_difference': text(absolute/scale if scale else absolute)}
        rows.append(rec)
        all_closure.append(rec)
    emit(file.stem, {'closure_rows': rows, 'domain': data.get('static_potential_domain', data.get('ordinary_dispersion_and_static_domain')),
                    'static_points': sum(k.startswith('potential_r') for k in data)})
emit('dispersion_aggregate', {'rows': len(all_closure), 'max_absolute': text(max(mp.mpf(x['absolute_difference']) for x in all_closure)),
                            'max_relative': text(max(mp.mpf(x['relative_difference']) for x in all_closure)),
                            'scope': 'Numerical closure differences after the explicit saved refinements; no assertion that quadrature estimates are rigorous bounds.'})

time = load('time_assessment')
samples = []
for key, rows in time.items():
    if key.endswith('_matching_operands'):
        samples += [dict(case=key[:-len('_matching_operands')], **row) for row in rows]
emit('largest_time_discretization_differences', sorted(samples, key=lambda x: mp.mpf(x['difference_over_1_plus_abs_full_response']), reverse=True)[:20])

verified = load('completed_verifications')
p2 = load('resumed_stop_summary')
portal_rows = []
for key, row in verified.items():
    if not key.startswith('P1_m') or 'Python' not in row: continue
    source = row['Python']
    portal_rows.append({'case': key, 'portal': 'P1', 'coefficient': source['speed_coefficient'],
                        'g_strict_upper_boundary': source['g_bound_one_loop'],
                        'independent_relative_difference': row['relative_difference']})
for key, row in p2.items():
    if not key.startswith('P2_') or 'physical_coefficient' not in row: continue
    portal_rows.append({'case': key, 'portal': 'P2', 'coefficient': row['physical_coefficient'],
                        'g_strict_upper_boundary': row['g_bound_saved_60_digits'],
                        'independent_relative_difference': row['relative_difference'],
                        'sign_multiplier_on_preserved_output': row['physical_sign_multiplier']})
emit('portal_table_operands', portal_rows)
extrema = {}
for portal in ['P1', 'P2']:
    rows = [r for r in portal_rows if r['portal'] == portal]
    strongest = min(rows, key=lambda r: mp.mpf(r['g_strict_upper_boundary']))
    weakest = max(rows, key=lambda r: mp.mpf(r['g_strict_upper_boundary']))
    extrema[portal] = {'cases': len(rows), 'smallest_boundary': strongest, 'largest_boundary': weakest,
                       'interpretation': 'Delta c/c=C*g_bulk^2+O(g_bulk^4), |g_bulk|<sqrt(10^-15/|C|). A formal boundary outside perturbation theory does not establish higher-order decoupling.'}
emit('portal_aggregate', extrema)
emit('coverage', {'integrals_replayed': 0, 'inversions_replayed': 0, 'portal_cases': len(portal_rows),
                  'dispersion_preparations': len(list(d.glob('dispersion_static_*.json'))), 'time_samples': len(samples)})
