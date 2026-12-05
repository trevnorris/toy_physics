#!/usr/bin/env python3
"""Stage A1 supplied-equation audit; not a form-factor or stability result.

Run only through the pooled guard. Every computed row is persisted before any
comparison. No previous engine output or blinded document is read.
"""
import argparse
import json
from pathlib import Path

import mpmath as mp
import sympy as sp


def encode(value):
    if isinstance(value, sp.MatrixBase):
        return encode(list(value))
    if isinstance(value, sp.Basic):
        return str(value)
    if isinstance(value, dict):
        return {str(k): encode(v) for k, v in value.items()}
    if isinstance(value, (tuple, list)):
        return [encode(v) for v in value]
    return value


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', required=True, type=Path)
    args = parser.parse_args()
    args.output.parent.mkdir(parents=True, exist_ok=True)
    output = {}

    def emit(key, value):
        value = encode(value)
        output[key] = value
        with args.output.open('w') as stream:
            json.dump(output, stream, indent=2)
            stream.write('\n')
        print(json.dumps({'key': key, 'value': value}, sort_keys=True), flush=True)

    emit('scope', {'engine': 'SymPy + mpmath', 'sympy': sp.__version__,
                   'mpmath': mp.__version__, 'stage_complete': False,
                   'scope': 'Dimensional consistency, supplied wall equations, PV moments, EH regulator moments only'})
    V = lambda *v: sp.Matrix(v)
    zero = V(0, 0, 0, 0)
    L, T, M, charge = V(0, 1, 0, 0), V(0, 0, 1, 0), V(1, 0, 0, 0), V(0, 0, 0, 1)
    hbar, c, cutoff, proper, mass = M+2*L-T, L-T, -L, 2*L, M
    density, A, B, q2 = M-L-2*T, M+L-2*T, M+3*L-2*T, -2*L
    f02 = M-2*T
    gaugeA = hbar-charge-L  # q integral A_M dx^M has units of action.
    fieldF = gaugeA-L
    Z0 = M-2*L-2*T-2*fieldF
    dimension_rows = [
        ('x0=ct', c+T, L), ('Q2=-z', q2, 2*cutoff),
        ('u=sQ2', proper+q2, zero), ('window_argument=sLambda2', proper+2*cutoff, zero),
        ('mass_exponent=sm2', proper+2*cutoff, zero),
        ('A_from_hbar_c_I1', hbar+c+2*cutoff, A),
        ('B_C_from_hbar_c_I2', hbar+c, B), ('A_R', A+q2, density),
        ('B_R2', B+2*q2, density), ('C_W2', B+2*q2, density),
        ('K2_zA', q2+A, density), ('K2_z2C', 2*q2+B, density),
        ('K0_zA', q2+A, density), ('K0_z2B', 2*q2+B, density),
        ('K2E_Q2A', q2+A, density), ('K2E_Q4C', 2*q2+B, density),
        ('K0E_Q2A', q2+A, density), ('K0E_Q4B', 2*q2+B, density),
        ('4D_action', density+T+3*L, hbar),
        ('5D_theta_action', f02-2*L+T+4*L, hbar),
        ('5D_theta_potential_action', f02-2*L+T+4*L, hbar),
        ('5D_gauge_action', Z0+2*fieldF+T+4*L, hbar),
        ('kappa_w', -L+L, zero), ('H_eff', L, L),
        ('bulk_c2k2', 2*c+2*cutoff, -2*T),
        ('bulk_M2c4_hbar2_mass_reading', 2*mass+4*c-2*hbar, -2*T),
        ('bulk_M_over_Lambda_literal_mass_reading', mass-cutoff, zero),
        ('bulk_M2c4_hbar2_wavenumber_reading', 2*cutoff+4*c-2*hbar, -2*T),
        ('bulk_Mc_over_hbarLambda_candidate_conversion', mass+c-hbar-cutoff, zero),
    ]
    for name, lhs, rhs in dimension_rows:
        emit('dimension_'+name, {'basis': ['M', 'L', 'T', 'Q'], 'lhs': lhs, 'rhs': rhs,
                                'residual': lhs-rhs})
    emit('dimension_assignments', {'f0_squared': f02, 'gauge_A': gaugeA, 'F': fieldF, 'Z0': Z0,
         'gauge_normalization': 'q integral A_M dx^M has action units; theta and epsilon are dimensionless',
         'mass_conversion_status': 'Candidate conversion is recorded, not silently substituted in the requested scan.'})

    r = sp.symbols('r', real=True)
    c1, c2, c3 = sp.symbols('c1 c2 c3')
    masses2 = [r, sp.Integer(2), sp.Integer(4), sp.Integer(6)]
    weights = [sp.Integer(1), c1, c2, c3]
    equations = [sum(w*x**j for w, x in zip(weights, masses2)) for j in range(3)]
    solved = sp.solve(equations, [c1, c2, c3], dict=True)[0]
    emit('PV_moments', {'physical_mass_squared_over_Lambda2': r,
        'regulator_mass_squared_over_Lambda2': masses2[1:],
        'weights': [sp.factor(w.subs(solved)) for w in weights],
        'moment_operands': equations,
        'moment_residuals': [sp.simplify(e.subs(solved)) for e in equations],
        'r0_weights': [w.subs(solved).subs(r, 0) for w in weights],
        'scope': 'Absolute regulator masses; threshold locations are 4 M_a^2, not gravitational pole locations.'})
    t = sp.symbols('t', positive=True)
    for n in (2, 3):
        window = (1-sp.exp(-t))**n
        emit('window_n'+str(n), {'window': window,
             'small_t_series': sp.series(window, t, 0, n+2),
             'a0_integrand_leading_power': n-3,
             'a1_integrand_leading_power': n-2,
             'a2_integrand_leading_power': n-1})

    epsilon, ell = sp.symbols('epsilon ell', positive=True)
    v = sp.symbols('v', real=True)
    kap2 = (1+epsilon)/ell**2
    a2 = epsilon/(1+epsilon)
    cos_theta = (v*v-1)/(v*v+1)
    sin_theta = 2*v/(1+v*v)
    theta_prime_squared = 4*kap2*(v*v+a2)/(1+v*v)**2
    theta_second = -2*kap2*v/(1+v*v)+4*v*kap2*(v*v+a2)/(1+v*v)**2
    potential = (epsilon*(1-cos_theta)+sin_theta**2/2)/ell**2
    potential_first = sin_theta*(epsilon+cos_theta)/ell**2
    potential_second = (epsilon*cos_theta+2*cos_theta**2-1)/ell**2
    emit('wall_equations', {'variable': 'v=cot(theta/2)', 'kappa_squared': kap2,
        'theta_prime_squared': theta_prime_squared, 'theta_second': theta_second,
        'potential_first': potential_first,
        'EOM_residual': sp.factor(theta_second-potential_first),
        'first_integral_residual': sp.factor(theta_prime_squared/2-potential),
        'scalar_SL_potential': sp.factor(potential_second),
        'scalar_SL_asymptotic_potential': sp.limit(potential_second, v, sp.oo),
        'scalar_SL_operator': '-d_w^2 + (epsilon cos(theta0)+cos(2 theta0))/ell^2 on the full real line',
        'vector_SL_operator': '-d_w(Z(theta0) d_w a)=m_KK^2 Z(theta0) a',
        'H_eff_over_ell': 2*sp.asinh(1/sp.sqrt(epsilon)),
        'Z_support_width_over_ell': 2*sp.asinh(sp.sqrt((1+epsilon)/epsilon))/sp.sqrt(1+epsilon)})

    mp.mp.dps = 80
    for n in (2, 3):
        numerical = mp.quad(lambda t: (-mp.expm1(-t))**n/t**2, [0, 1, mp.inf])
        closed = sum((-1)**j*mp.binomial(n, j)*j*mp.log(j) for j in range(1, n+1))
        emit('I1_smooth_n'+str(n), {'quadrature': mp.nstr(numerical, 65),
             'closed_form_value': mp.nstr(closed, 65), 'difference': mp.nstr(numerical-closed, 8)})
    pv_numerical = mp.quad(lambda t: (-mp.expm1(-2*t))**3/t**2, [0, 1, mp.inf])
    emit('I1_PV_massless', {'quadrature': mp.nstr(pv_numerical, 65),
         'closed_form_value': mp.nstr(6*mp.log(mp.mpf(4)/3), 65),
         'difference': mp.nstr(pv_numerical-6*mp.log(mp.mpf(4)/3), 8)})
    emit('I1_sharp_massless', {'closed_form_value': '1', 'integrand': '1/t^2', 'interval': '[1,infinity)'})
    for eps_text in ('0.1', '0.01', '0.001'):
        eps = mp.mpf(eps_text)
        emit('wall_numeric_'+eps_text, {'epsilon': eps_text,
             'H_eff_over_ell': mp.nstr(2*mp.asinh(1/mp.sqrt(eps)), 65),
             'Z_support_width_over_ell': mp.nstr(2*mp.asinh(mp.sqrt((1+eps)/eps))/mp.sqrt(1+eps), 65),
             'scalar_continuum_threshold_m2_ell2': mp.nstr(1+eps, 65)})
    emit('coverage', {'full_nonlocal_form_factors': 'not computed',
        'direct_stress_tensor_route': 'not computed', 'KK_spectra': 'not computed',
        'pole_census': 'not computed', 'retarded_response': 'not computed',
        'Lorentz_portal_loop': 'not defined by supplied interaction data',
        'stage_complete': False})


if __name__ == '__main__':
    main()
