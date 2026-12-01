#!/usr/bin/env python3
"""Render only saved Stage 1A expressions and measurements; no scientific replay."""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
import sympy as sp


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def substitute(expression, values):
    return expression.subs({symbol: values[str(symbol)]
                            for symbol in expression.free_symbols
                            if str(symbol) in values})


def curve(text, variable, grid, parameters):
    expression = substitute(sp.sympify(text), parameters)
    symbol = next(s for s in expression.free_symbols if str(s) == variable)
    evaluated = np.asarray(sp.lambdify(symbol, expression, 'numpy')(grid), dtype=float)
    return np.broadcast_to(evaluated, grid.shape).copy()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    cfg = json.loads(args.input.read_text())
    data = {name: json.loads(Path(path).read_text()) for name, path in cfg['inputs'].items()}
    wave = np.linspace(*cfg['wave_grid'])
    a1 = [curve(text, 'k_z', wave, cfg['a1_parameters'])
          for text in data['a1']['omega_squared_roots']]
    modes = data['a2']['modes']
    a2 = [curve(text, 'k', wave, cfg['a2_parameters']) for text in
          [*modes['transverse_roots'], modes['longitudinal_u_w2'], modes['longitudinal_theta_w2']]]
    angles = np.linspace(0, 1, cfg['angle_samples'])
    angular = curve(data['summary']['curl_angle_example']['U_R3'], 'cos_theta', angles, {})
    propagation = data['a2']['propagation']
    scalar_expression = sp.sympify(propagation['scalar_c2_linear_z'])
    ez = next(s for s in scalar_expression.free_symbols if str(s) == 'e_z')
    # Explicitly extract the linear strain coefficient BEFORE converting to float.
    scalar_c2_coefficient = sp.expand(scalar_expression).coeff(ez, 1)
    scalar_speed_coefficient = float(scalar_c2_coefficient / 2)
    optical_expression = sp.sympify(propagation['W_isotropic_fractional_speed_coefficient'])
    optical_speed_coefficient = float(substitute(optical_expression, cfg['photoelastic_parameters']))
    rest_expression = sp.sympify(propagation['scalar_rest_frequency_squared'])
    rest_frequency_coefficient = float(sp.diff(rest_expression, ez) / (2 * rest_expression))
    strain = np.linspace(*cfg['strain_grid'])
    loops = data['loops']['numerical']
    loop_scalar = [case['refined']['delta_cpsi2_over_cpsi2'] for case in loops]
    loop_curl = [case['refined']['delta_cgamma2_over_cgamma2'] for case in loops]
    record = {
        'role': 'saved-data figure only', 'base_commit': cfg['base_commit'],
        'source_sha256': sha(__file__), 'config_sha256': sha(args.input),
        'input_sha256': {path: sha(path) for path in cfg['inputs'].values()},
        'figure_path': str(args.output),
        'scalar_strain_extraction': {
            'saved_expression': str(scalar_expression), 'coefficient_of_e_z': str(scalar_c2_coefficient),
            'fractional_speed_coefficient': scalar_speed_coefficient},
        'optical_fractional_speed_coefficient': optical_speed_coefficient,
        'rest_frequency_squared_expression': str(rest_expression),
        'rest_fractional_frequency_coefficient': rest_frequency_coefficient,
        'a1_parameters': cfg['a1_parameters'], 'a2_parameters': cfg['a2_parameters'],
        'photoelastic_parameters': cfg['photoelastic_parameters'],
        'plotted_quantities': {
            'k': wave.tolist(), 'a1_omega2': [v.tolist() for v in a1],
            'a2_omega2': [v.tolist() for v in a2], 'cos_theta': angles.tolist(),
            'curl_U_R3': angular.tolist(), 'isotropic_strain': strain.tolist(),
            'scalar_fractional_speed': (strain * scalar_speed_coefficient).tolist(),
            'curl_fractional_speed': (strain * optical_speed_coefficient).tolist(),
            'rest_fractional_frequency': (strain * rest_frequency_coefficient).tolist(),
            'loop_scalar': loop_scalar, 'loop_curl': loop_curl},
        'loop_case_parameters': [case['parameters'] for case in loops],
        'validation_from_saved_summary': data['summary']['validation'],
        'versions': {'numpy': np.__version__, 'sympy': sp.__version__},
    }
    metadata = Path(cfg['metadata_output'])
    metadata.write_text(json.dumps(record, indent=2) + '\n')
    print(json.dumps(record, sort_keys=True), flush=True)
    # Numerical render validity only, after raw emission; no physics-target assertions.
    if not all(np.isfinite(v).all() for v in [*a1, *a2, angular, np.array(loop_scalar), np.array(loop_curl)]):
        raise ValueError('Non-finite plot data; raw values saved')

    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    plt.rcParams.update({'font.size': 10, 'axes.titlesize': 11, 'axes.labelsize': 10,
                         'legend.fontsize': 8.5, 'axes.spines.top': False,
                         'axes.spines.right': False})
    fig, ax = plt.subplots(2, 3, figsize=(14, 8.8), layout='constrained')
    fig.suptitle('Fixed A1 / A2 parent actions — Stage 1A\nSaved-data summary · conditional, unreviewed results', fontsize=15)
    for values, label, color in zip(a1, ['Healthy scalar branch', 'Negative-residue branch'], ['#2166ac', '#b2182b']):
        ax[0, 0].plot(wave, values, label=label, color=color, lw=2)
    ax[0, 0].axhline(0, color='0.55', lw=.8)
    ax[0, 0].set(title='A  |  A1 embedding spectrum', xlabel=r'$k$', ylabel=r'$\omega^2$')
    ax[0, 0].legend(loc='upper left')
    ax[0, 0].text(.97, .04, r'$c_b=\sigma_b=\kappa_K=1,\ s=0$', transform=ax[0, 0].transAxes, ha='right', fontsize=9)
    for values, label, color, style in zip(a2,
            ['Transverse acoustic ×2', 'Transverse gapped ×2', 'Longitudinal acoustic', 'Longitudinal gapped'],
            ['#2166ac', '#762a83', '#1b7837', '#b35806'], ['-', '-', '--', '--']):
        ax[0, 1].plot(wave, values, label=label, color=color, ls=style, lw=1.8)
    ax[0, 1].set(title='B  |  A2: six modes, four branches', xlabel=r'$k$', ylabel=r'$\omega^2$')
    ax[0, 1].legend(loc='upper left')
    ax[0, 2].plot(angles, angular, color='#2166ac', lw=2)
    ax[0, 2].axhline(0, color='0.55', lw=.8)
    ax[0, 2].set(title='C  |  Direction-dependent curl interaction', xlabel=r'$\cos\vartheta$ (separation to packet axis)', ylabel=r'$U R^3$ (normalized packet stress)')
    ax[0, 2].text(.03, .96, r'$P_\perp=-1,\ P_\parallel=3/4$'+'\n'+r'$\lambda_{el}=2,\ \mu_{el}=1$', transform=ax[0, 2].transAxes, va='top', fontsize=9)
    for factor, label, color, style in [
            (scalar_speed_coefficient, 'Scalar ray speed', '#2166ac', '-'),
            (optical_speed_coefficient, 'Curl ray speed', '#b2182b', '-'),
            (rest_frequency_coefficient, 'Resting scalar frequency', '#333333', '--')]:
        ax[1, 0].plot(strain, strain * factor, label=label, color=color, ls=style, lw=2)
    ax[1, 0].set(title='D  |  Isotropic strain: rays vs. clock', xlabel=r'$\epsilon_0$', ylabel='Fractional speed / frequency change')
    ax[1, 0].legend(loc='upper left')
    ax[1, 0].text(.97, .04, r'$p_1=0.2,\ p_2=0.1$', transform=ax[1, 0].transAxes, ha='right', fontsize=9)
    positions = np.arange(1, len(loops) + 1)
    ax[1, 1].bar(positions - .18, loop_scalar, .36, color='#2166ac', label='Scalar')
    ax[1, 1].bar(positions + .18, loop_curl, .36, color='#b2182b', label='Curl')
    ax[1, 1].axhline(0, color='0.55', lw=.8)
    ax[1, 1].set(title='E  |  Vacuum-loop derivative coefficients', xlabel='Saved parameter case (methods table)', ylabel=r'$(\delta c^2/c^2)\,/\,[\hbar\Lambda^4/(\rho_{el}c_T)]$', xticks=positions)
    ax[1, 1].ticklabel_format(axis='y', style='sci', scilimits=(0, 0))
    ax[1, 1].legend(loc='lower right')
    validation = data['summary']['validation']
    ax[1, 2].axis('off')
    notes = (
        'F  |  Scope and recorded controls\n\n'
        'No new physics run or parent-action change.\n'
        'Prescribed packets; substrate time throughout.\n'
        'Loop case 3 is a zero-frequency expansion,\n'
        'not a massive on-shell wave speed.\n\n'
        f"Dimensional term checks: {validation['dimension_rows']}\n"
        f"Generic-direction residual: {validation['generic_direction_maximum_difference']:.3g}\n"
        f"Direct vertex difference: {validation['maximum_refined_vertex_abs_error']:.3g}\n"
        f"Quadrature change: {validation['maximum_loop_quadrature_change']:.3g}\n\n"
        'Panel B numerical parameters:\n'
        r'$\rho_{el}=I_{rot}=\mu_{el}=K_{rot}=1$'+'\n'
        r'$\lambda_{el}=2,\ \kappa_c=4,\ K_{div,\theta}=1.5$'+'\n'
        r'$\ell_{lat}=0.2$'
    )
    ax[1, 2].text(0, 1, notes, va='top', fontsize=10, linespacing=1.4)
    for axis in ax.flat[:5]:
        axis.grid(alpha=.15)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(args.output, dpi=180)
    plt.close(fig)
    record['figure_sha256'] = sha(args.output)
    record['versions']['matplotlib'] = matplotlib.__version__
    metadata.write_text(json.dumps(record, indent=2) + '\n')
    print(json.dumps({'figure': str(args.output), 'figure_sha256': record['figure_sha256'],
                      'metadata': str(metadata)}, sort_keys=True), flush=True)


if __name__ == '__main__':
    main()
