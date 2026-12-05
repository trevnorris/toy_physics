#!/usr/bin/env python3
"""Compare fresh input-audit operands and plot the measured regulator moments.

This is not a comparison of either requested full nonlocal derivation route.
Run through s11c_guarded_run.py --pool. Emit before checking output validity.
"""
import argparse
import json
from pathlib import Path
import re

import mpmath as mp
import sympy as sp
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--data', type=Path, required=True)
    parser.add_argument('--figure', type=Path, required=True)
    parser.add_argument('--wolfram-log', type=Path, required=True)
    args = parser.parse_args()
    py = json.loads((args.data/'input_audit_sympy.json').read_text())
    wl = json.loads((args.data/'input_audit_wolfram.json').read_text())
    out = {}

    def emit(key, value):
        out[key] = value
        (args.data/'comparison.json').write_text(json.dumps(out, indent=2)+'\n')
        print(json.dumps({'key': key, 'value': value}, sort_keys=True), flush=True)

    def algebra(text):
        return sp.sympify(text.replace('^', '**'), locals={'r': sp.Symbol('r'), 'eps': sp.Symbol('epsilon'),
                                                        'epsilon': sp.Symbol('epsilon'), 'ell': sp.Symbol('ell')})

    rows = []
    for key in ('EOM_residual', 'first_integral_residual', 'scalar_SL_asymptotic_potential'):
        a, b = py['wall_equations'][key], wl['wall_equations'][key]
        rows.append({'object': key, 'sympy': a, 'wolfram': b, 'difference': str(sp.simplify(algebra(a)-algebra(b)))})
    for key in ('weights', 'moment_residuals', 'r0_weights'):
        for i, (a, b) in enumerate(zip(py['PV_moments'][key], wl['PV_moments'][key])):
            rows.append({'object': 'PV_'+key+'_'+str(i), 'sympy': a, 'wolfram': b,
                         'difference': str(sp.simplify(algebra(a)-algebra(b)))})
    emit('exact_comparisons', rows)
    dimension_rows = [{"name": k, **v} for k, v in py.items() if k.startswith('dimension_') and 'residual' in v]
    emit('dimensions', {'rows': dimension_rows, 'row_count': len(dimension_rows),
         'nonzero_rows': [v for v in dimension_rows if any(x != '0' for x in v['residual'])],
         'scope': '29 supplied-equation and alternative-convention rows, not all requested Stage A1 kernels'})
    mp.mp.dps = 80

    def wl_number(value):
        # InputForm records a precision suffix and may use *^ for powers of ten.
        value = re.sub(r'`[0-9.]*', '', value).replace('*^', 'e')
        return mp.mpf(value)

    numeric = []
    for key in ('I1_smooth_n2', 'I1_smooth_n3', 'I1_PV_massless'):
        a, b = mp.mpf(py[key]['quadrature']), wl_number(wl[key]['value'])
        numeric.append({'object': key, 'sympy_mpmath_operand': py[key]['quadrature'],
                        'wolfram_operand': wl[key]['value'], 'absolute_difference': mp.nstr(abs(a-b), 12)})
    for ep, ew in [('0.1', '1/10'), ('0.01', '1/100'), ('0.001', '1/1000')]:
        for key in ('H_eff_over_ell', 'Z_support_width_over_ell'):
            a = py['wall_numeric_'+ep][key]
            b = wl['wall_numeric_'+ew][key]
            numeric.append({'object': 'wall_'+ep+'_'+key, 'sympy_mpmath_operand': a,
                            'wolfram_operand': b, 'absolute_difference': mp.nstr(abs(mp.mpf(a)-wl_number(b)), 12)})
    emit('numeric_comparisons', numeric)
    log = args.wolfram_log.read_text()
    messages = [line for line in log.splitlines() if '::' in line]
    emit('wolfram_message_observation', {'kernel_record': wl['kernel_messages'],
                                       'stdout_double_colon_lines': messages})

    plt.rcParams.update({'font.size': 11, 'axes.spines.top': False, 'axes.spines.right': False})
    fig, axes = plt.subplots(1, 2, figsize=(12, 4.8))
    vals = [1.0]+[float(py[k]['quadrature']) for k in ('I1_PV_massless', 'I1_smooth_n2', 'I1_smooth_n3')]
    labels = ['R1 sharp', 'R2a PV', 'R2b n=2', 'R2b n=3']
    bars = axes[0].bar(labels, vals, color=['#376e89', '#af7055', '#5f8872', '#96ab70'])
    axes[0].bar_label(bars, fmt='%.6f', padding=4, fontsize=10)
    axes[0].set_ylim(0, 2.05)
    axes[0].set_ylabel(r'$I_1 / \Lambda^2$')
    axes[0].set_title('Massless EH proper-time moment')
    eps_labels = ['0.1', '0.01', '0.001']
    heff = [float(py['wall_numeric_'+e]['H_eff_over_ell']) for e in eps_labels]
    width = [float(py['wall_numeric_'+e]['Z_support_width_over_ell']) for e in eps_labels]
    xx = list(range(3))
    axes[1].plot(xx, heff, 'o-', label=r'supplied $H_{\rm eff}/\ell_0$', color='#376e89')
    axes[1].plot(xx, width, 'x--', label=r'width of $Z>0$, divided by $\ell_0$', color='#af7055')
    axes[1].set_xticks(xx, eps_labels)
    axes[1].set_xlabel(r'$\epsilon$')
    axes[1].set_ylabel('Dimensionless width')
    axes[1].set_title('Two distinct widths of the supplied wall')
    axes[1].legend(fontsize=9)
    fig.suptitle('Stage A1 input audit — incomplete Stage A1', fontsize=15)
    fig.text(0.5, 0.015, 'No nonlocal form factors, pole census, KK eigenvalues, or real-time stability results are plotted.',
             ha='center', fontsize=10, color='#555555')
    fig.tight_layout(rect=(0, 0.055, 1, 0.94))
    args.figure.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(args.figure, dpi=160)
    plt.close(fig)
    emit('figure', {'path': str(args.figure), 'stage_complete': False})
    # Output-integrity checks only, after all computed operands have been emitted.
    if messages or int(wl['kernel_messages']['count']):
        raise RuntimeError('Wolfram kernel messages recorded; output retained')
    if any(not mp.isfinite(mp.mpf(row['absolute_difference'])) for row in numeric):
        raise RuntimeError('Nonfinite comparison operand; output retained')


if __name__ == '__main__':
    main()
