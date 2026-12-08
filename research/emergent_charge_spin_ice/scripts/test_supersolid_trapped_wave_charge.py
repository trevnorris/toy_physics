#!/usr/bin/env python3
"""Direct mechanical tests of Direction 1 (trapped standing waves) and Direction 2 (superfluid defects)
for electric charge inside a 4D supersolid-brane / superfluid-bulk model.
(Revised after blind Codex audit: fixed CRITICAL sign error on parallel coaxial vortex rings,
computed exact Bjerknes force zero roots tan(x) = -1/x, restored rho_0*omega^2 volume-amplitude
convention, and properly scoped 1-hedgehog IR divergence and 2D vortex orbital dynamics.)"""

import json
import math
import numpy as np
import sympy as sp
from scipy.optimize import brentq


def test_1a_bjerknes_standing_waves():
    """Time-averaged 3D Bjerknes force between two oscillating volume-monopole cavities."""
    k0, d, dphi, V1, V2, rho0, omega = sp.symbols('k_0 d dphi V1 V2 rho_0 omega', positive=True, real=True)
    wt = sp.Symbol('wt', real=True)
    r = sp.Symbol('r', positive=True, real=True)
    # Volume oscillations V_1(t) = V1 cos(wt), V_2(t) = V2 cos(wt + dphi):
    # Retarded acoustic pressure p_1 = rho_0 * d_t^2 V_1(t - r/c) / (4 pi r) = -(rho_0 omega^2 V1 / (4 pi r)) cos(wt - k0 r)
    # Time-averaged force on cavity 2: F_2r = -<V_2(t) * d_r p_1(r, t)>_t
    p1 = -(rho0 * omega**2 * V1 / (4 * sp.pi * r)) * sp.cos(wt - k0 * r)
    V2_t = V2 * sp.cos(wt + dphi)
    F_inst = -V2_t * sp.diff(p1, r)
    F_avg = sp.simplify(sp.integrate(F_inst, (wt, 0, 2 * sp.pi)) / (2 * sp.pi)).subs(r, d)
    # Check in-phase (dphi = 0) and antiphase (dphi = pi) near-field limits:
    F_inphase = sp.simplify(F_avg.subs(dphi, 0))
    F_near_inphase = sp.simplify(F_avg.subs({k0: 0, dphi: 0}))
    F_near_antiphase = sp.simplify(F_avg.subs({k0: 0, dphi: sp.pi}))

    # Exact roots of in-phase force zero condition cos(x) + x*sin(x) = 0  <=>  tan(x) = -1/x (x = k0 * d):
    roots_x = []
    for n in range(1, 5):
        lo = (n - 0.5) * math.pi + 1e-4
        hi = n * math.pi - 1e-4
        xr = brentq(lambda x: math.cos(x) + x * math.sin(x), lo, hi)
        roots_x.append(float(xr))

    # Illustrative example using electron Compton wavelength lambda_C = h / (m_e c):
    h_planck = 6.62607015e-34
    m_e = 9.1093837015e-31
    c_light = 299792458.0
    lambda_C = h_planck / (m_e * c_light)
    first_flip_d_m = (roots_x[0] / (2.0 * math.pi)) * lambda_C

    osc_samples = []
    for ratio in [0.01, 0.25, 0.5, 0.75, 1.0]:
        kd = 2.0 * math.pi * ratio
        val = -(math.cos(kd) + kd * math.sin(kd))
        osc_samples.append({
            'd_over_lambda': ratio,
            'normalized_force_inphase': val,
            'sign': 'repulsive (+)' if val > 0 else 'attractive (-)',
        })

    return {
        'F_avg_3d_volume_amplitudes': str(F_avg),
        'F_inphase_3d': str(F_inphase),
        'near_field_inphase_like_F': str(F_near_inphase),
        'near_field_antiphase_opp_F': str(F_near_antiphase),
        'exact_inphase_zero_roots_x_eq_k0d': roots_x,
        'asymptotic_root_spacing_x': math.pi,
        'illustrative_Compton_wavelength_m': lambda_C,
        'illustrative_first_sign_flip_m': first_flip_d_m,
        'inphase_force_oscillation_samples': osc_samples,
    }


def test_1b_crystal_eshelby_and_rotation():
    """Static 3D isotropic crystal strain (Eshelby theorem) + 180-degree rotation test on 3D vector arrows."""
    x, y, z, C = sp.symbols('x y z C', real=True)
    r = sp.sqrt(x**2 + y**2 + z**2)
    u = [C * x / r**3, C * y / r**3, C * z / r**3]
    div_u = sp.simplify(sp.diff(u[0], x) + sp.diff(u[1], y) + sp.diff(u[2], z))
    curl_u = [
        sp.simplify(sp.diff(u[2], y) - sp.diff(u[1], z)),
        sp.simplify(sp.diff(u[0], z) - sp.diff(u[2], x)),
        sp.simplify(sp.diff(u[1], x) - sp.diff(u[0], y)),
    ]
    R_180_x = sp.Matrix([[1, 0, 0], [0, -1, 0], [0, 0, -1]])
    S_vec = sp.Matrix([0, 0, sp.Symbol('S_z')])
    S_rot = R_180_x * S_vec
    return {
        'dilation_center_div_u_for_r_gt_0': str(div_u),
        'dilation_center_curl_u_for_r_gt_0': [str(v) for v in curl_u],
        'Eshelby_isotropic_infinite_homogeneous_E_int': '0 (zero exterior volumetric strain for isotropic point dilations)',
        'z_arrow_under_180_deg_x_rotation': [str(v) for v in S_rot],
        'rotation_verdict': 'Any 3D arrow perpendicular to the rotation axis flips sign under 180-deg 3D rotation; scalar electric charge does not.',
    }


def test_2a_superfluid_sources():
    """3D irrotational superfluid sources/sinks under fixed-rate reduced Lagrangian L_int = +T_int."""
    rho0, Q1, Q2, d = sp.symbols('rho_0 Q1 Q2 d', positive=True, real=True)
    T_int = rho0 * Q1 * Q2 / (4 * sp.pi * d)
    U_eff = -T_int
    F_like = sp.simplify(-sp.diff(U_eff, d))
    F_opp = sp.simplify(F_like.subs(Q2, -Q2))
    return {
        'assumption': 'fixed-rate reduced Lagrangian L_int = +T_int (dynamical mouth motion also requires momentum-flux balance and inertial mass)',
        'U_eff_like_sources_or_drains': str(U_eff),
        'F_like_pp_or_mm': str(F_like),
        'F_opp_pm': str(F_opp),
        'sign_verdict': 'Like fixed-rate sources/drains attract (-), source+drain repel (+); irrotational v_s has curl=0.',
    }


def test_2b_vortices_2d_vs_3d():
    """Compare 2D point vortices (energy gradient + orbital dynamics) vs. 3D parallel coaxial vortex rings (1/d^4)."""
    rho_s, kap1, kap2, d, a, R0 = sp.symbols('rho_s kappa_1 kappa_2 d a R_0', positive=True, real=True)
    # 2D point vortices: E_2D = -(rho_s kap1 kap2 / (2 pi)) ln(d / a)
    E_2d_int = -(rho_s * kap1 * kap2 / (2 * sp.pi)) * sp.log(d / a)
    dE_2d_neg_dd = sp.simplify(-sp.diff(E_2d_int, d))

    # 3D parallel coaxial thin vortex rings (fixed circulation kap_i, dipole moment m_i = kap_i * pi * R0^2):
    # Mutual kinetic energy T_12 = rho_s * kap1 * kap2 * oint oint (dl1 . dl2) / (4 pi |r1 - r2|)
    # Verify exact far-field expansion directly in SymPy!
    phi1, phi2 = sp.symbols('phi_1 phi_2', real=True)
    # Ring 1 at z = 0, Ring 2 at z = d:
    # dl1 . dl2 = R0^2 * cos(phi2 - phi1) dphi1 dphi2, |r1 - r2|^2 = d^2 + 2 R0^2 (1 - cos(phi2 - phi1))
    # Set u = phi2 - phi1 (by rotational symmetry, int dphi1 = 2*pi):
    u = sp.Symbol('u', real=True)
    eps = sp.Symbol('eps', positive=True, real=True)  # eps = R0 / d << 1
    inv_dist = sp.series(1 / sp.sqrt(1 + 2 * eps**2 * (1 - sp.cos(u))), eps, 0, 5).removeO()
    T12_integrand = (rho_s * kap1 * kap2 / (4 * sp.pi)) * (2 * sp.pi) * (R0**2 * sp.cos(u) / d) * inv_dist
    T12_expanded = sp.simplify(sp.integrate(T12_integrand, (u, 0, 2 * sp.pi)).subs(eps, R0 / d))
    # Verify against +rho_s * m1 * m2 / (2 * pi * d^3):
    m1 = kap1 * sp.pi * R0**2
    m2 = kap2 * sp.pi * R0**2
    U_3d_coaxial = sp.simplify(+rho_s * m1 * m2 / (2 * sp.pi * d**3))
    sign_check_diff = sp.simplify(T12_expanded - U_3d_coaxial)
    F_3d_fixed_radii = sp.simplify(-sp.diff(U_3d_coaxial, d))

    return {
        '2D_point_vortex_E_int': str(E_2d_int),
        '2D_point_vortex_minus_dE_dd': str(dE_2d_neg_dd),
        '2D_verdict': 'Energy gradient is +1/d for like vortices; under ideal first-order vortex dynamics like vortices orbit at constant separation.',
        '3D_vortex_ring_T12_sympy_integral': str(T12_expanded),
        '3D_vortex_ring_E_int_coaxial_corrected_sign': str(U_3d_coaxial),
        '3D_vortex_ring_formula_residual': str(sign_check_diff),
        '3D_vortex_ring_fixed_radii_minus_dE_dd': str(F_3d_fixed_radii),
        '3D_verdict': 'In 3D, closed vortex rings have dipole 1/d^3 mutual kinetic energy (1/d^4 fixed-radii derivative; actual ring motion evolves axial positions and conjugate impulses), NOT 1/d^2 monopoles.',
    }


def test_2c_3d_hedgehog():
    """3D topological point charge of a unit vector n_hat = r_hat in S^2 (single-defect IR energy)."""
    x, y, z, r, R, a, J = sp.symbols('x y z r R a J', positive=True, real=True)
    rad = sp.sqrt(x**2 + y**2 + z**2)
    n = [x / rad, y / rad, z / rad]
    grad_n_sq = sp.simplify(sum(
        sp.diff(comp, coord)**2 for comp in n for coord in (x, y, z)
    ))
    grad_n_sq_r = sp.simplify(grad_n_sq.subs(x**2 + y**2 + z**2, r**2))
    E_ball = sp.integrate(sp.Rational(1, 2) * J * grad_n_sq_r * 4 * sp.pi * r**2, (r, a, R))
    return {
        'grad_n_hat_squared': str(grad_n_sq_r),
        'single_hedgehog_E_inside_R': str(sp.simplify(E_ball)),
        'verdict': 'Single-hedgehog energy diverges linearly E(R) = 4 pi J (R - a) (IR power counting; pair interaction requires explicit two-defect minimization).',
    }


def test_summary_energy_scaling():
    """Single-defect 3D radial energy-density IR power counting: int_a^R u(r) * 4 pi r^2 dr."""
    r, a, R = sp.symbols('r a R', positive=True, real=True)
    return {
        'u_r_minus_2_hedgehog': str(sp.simplify(sp.integrate(4 * sp.pi * r**2 / r**2, (r, a, R)))),
        'u_r_minus_4_Coulomb': str(sp.simplify(sp.integrate(4 * sp.pi * r**2 / r**4, (r, a, R)))),
        'u_r_minus_6_dipole': str(sp.simplify(sp.integrate(4 * sp.pi * r**2 / r**6, (r, a, R)))),
    }


def main():
    out = {
        'test_1a_bjerknes_standing_waves': test_1a_bjerknes_standing_waves(),
        'test_1b_crystal_eshelby_and_rotation': test_1b_crystal_eshelby_and_rotation(),
        'test_2a_superfluid_sources': test_2a_superfluid_sources(),
        'test_2b_vortices_2d_vs_3d': test_2b_vortices_2d_vs_3d(),
        'test_2c_3d_hedgehog': test_2c_3d_hedgehog(),
        'summary_energy_scaling': test_summary_energy_scaling(),
    }
    print(json.dumps(out, indent=2))


if __name__ == '__main__':
    main()
