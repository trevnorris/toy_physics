#!/usr/bin/env python3
"""First-principles test of (x,y,z)-w rotational tilt / shear as E, B, and +/-w electric charge.
(Revised after blind Codex audit to fix smeared Yukawa comparison, k=0 sinc integration,
and explicit scoping of smooth-curl / fixed-polarity filament assumptions.)

Tests four concrete mechanical models:
  1. Ordinary 4D elastic slab on w in [-H/2, +H/2] (free faces): (i,w) thickness-shear vs. bending vs. in-plane shear.
  2. 4D purely rotational (MacCullagh) slab on w in [-H/2, +H/2]: exact symbolic + finite-difference spectrum under
     free/melted faces (Omega_{iw}|_{+-H/2} = 0), clamped faces (u_par|_{+-H/2} = 0), and no-wall (d_w = 0) limit.
  3. Independent SO(4) micro-rotation (Cosserat) fields: (P, T, W) symmetry check, static two-defect cross-energy
     for pure-E^2 / pure-gradient / independent massive-scalar-propagator laws, and 5D Maxwell J^0 vs J^w sign check.
  4. 3D MacCullagh rotational brane + fixed-polarity +/-w flux-tube Gauss-law algebra: exact smooth identities
     and prescribed-source Poynting/Lorentz momentum identity (endpoint mechanics not derived here).
"""

import json
import math
import numpy as np
import sympy as sp


def test_1_elastic_slab():
    """Ordinary 4D isotropic elastic slab with stress-free faces at w = +-H/2."""
    x, w, t, k, omega, H, mu, rho, cT = sp.symbols(
        'x w t k omega H mu rho c_T', positive=True, real=True
    )
    # 1a. Antisymmetric (y, w) thickness-shear mode: u_y(x,w,t) = sin(pi*w/H) * exp(i*(k*x - omega*t))
    uy_shear = sp.sin(sp.pi * w / H) * sp.exp(sp.I * (k * x - omega * t))
    stress_yw_top = sp.simplify((mu * sp.diff(uy_shear, w)).subs(w, H / 2))
    stress_yw_bot = sp.simplify((mu * sp.diff(uy_shear, w)).subs(w, -H / 2))
    eom_shear = sp.simplify(
        (rho * sp.diff(uy_shear, t, 2) - mu * (sp.diff(uy_shear, x, 2) + sp.diff(uy_shear, w, 2)))
        / uy_shear
    )
    omega2_shear = sp.simplify(sp.solve(eom_shear.subs(mu, rho * cT**2), omega**2)[0])
    mass_gap_shear = sp.simplify(sp.sqrt(omega2_shear.subs(k, 0)))

    # 1b. Uniform in-plane shear mode: u_y(x,w,t) = exp(i*(k*x - omega*t))
    uy_unif = sp.exp(sp.I * (k * x - omega * t))
    eom_unif = sp.simplify(
        (rho * sp.diff(uy_unif, t, 2) - mu * (sp.diff(uy_unif, x, 2) + sp.diff(uy_unif, w, 2)))
        / uy_unif
    )
    omega2_unif = sp.simplify(sp.solve(eom_unif.subs(mu, rho * cT**2), omega**2)[0])
    tilt_unif = sp.simplify(sp.diff(uy_unif, w))

    # 1c. Kirchhoff-Love flexural kinematics: u_w = h(x,y,z), u_i = -w * d_i h
    # (kinematic shear-free check; exact free-face flexural eigenmode also requires normal traction balance)
    y, z = sp.symbols('y z', real=True)
    h = sp.Function('h')(x, y, z)
    u_vec = [-w * sp.diff(h, x), -w * sp.diff(h, y), -w * sp.diff(h, z), h]
    coords = [x, y, z, w]
    eps_iw = [sp.simplify(sp.Rational(1, 2) * (sp.diff(u_vec[3], coords[i]) + sp.diff(u_vec[i], w))) for i in range(3)]
    rot_iw = [sp.simplify(sp.Rational(1, 2) * (sp.diff(u_vec[3], coords[i]) - sp.diff(u_vec[i], w))) for i in range(3)]
    curl_rot_iw = [
        sp.simplify(sp.diff(rot_iw[2], y) - sp.diff(rot_iw[1], z)),
        sp.simplify(sp.diff(rot_iw[0], z) - sp.diff(rot_iw[2], x)),
        sp.simplify(sp.diff(rot_iw[1], x) - sp.diff(rot_iw[0], y)),
    ]

    return {
        'thickness_shear_bc_top': str(stress_yw_top),
        'thickness_shear_bc_bot': str(stress_yw_bot),
        'thickness_shear_omega2': str(omega2_shear),
        'thickness_shear_mass_gap': str(mass_gap_shear),
        'uniform_inplane_omega2': str(omega2_unif),
        'uniform_inplane_w_tilt': str(tilt_unif),
        'bending_kinematics_symmetric_strain_eps_iw': [str(v) for v in eps_iw],
        'bending_kinematics_rotation_omega_iw': [str(v) for v in rot_iw],
        'bending_kinematics_curl_of_omega_iw': [str(v) for v in curl_rot_iw],
    }


def test_2_maccullagh_4d_slab():
    """4D purely rotational (MacCullagh) slab: symbolic decomposition + finite-difference spectrum."""
    t, x, y, z, rho, kappa = sp.symbols('t x y z rho kappa', positive=True, real=True)
    ux = sp.Function('u_x')(t, x, y, z)
    uy = sp.Function('u_y')(t, x, y, z)
    uz = sp.Function('u_z')(t, x, y, z)
    uw = sp.Function('u_w')(t, x, y, z)
    u3 = [ux, uy, uz]

    curl3 = [
        sp.diff(uz, y) - sp.diff(uy, z),
        sp.diff(ux, z) - sp.diff(uz, x),
        sp.diff(uy, x) - sp.diff(ux, y),
    ]
    grad_uw = [sp.diff(uw, x), sp.diff(uw, y), sp.diff(uw, z)]

    L_full = (
        sp.Rational(1, 2) * rho * (sum(sp.diff(ui, t)**2 for ui in u3) + sp.diff(uw, t)**2)
        - sp.Rational(1, 2) * kappa * sum(ci**2 for ci in curl3)
        - sp.Rational(1, 2) * kappa * sum(gi**2 for gi in grad_uw)
    )
    L_3d_maxwell = (
        sp.Rational(1, 2) * rho * sum(sp.diff(ui, t)**2 for ui in u3)
        - sp.Rational(1, 2) * kappa * sum(ci**2 for ci in curl3)
    )
    L_uw_scalar = (
        sp.Rational(1, 2) * rho * sp.diff(uw, t)**2
        - sp.Rational(1, 2) * kappa * sum(gi**2 for gi in grad_uw)
    )
    decoupling_residual = sp.simplify(L_full - (L_3d_maxwell + L_uw_scalar))
    curl_of_iw_tilt_dw0 = [
        sp.simplify(sp.diff(grad_uw[2], y) - sp.diff(grad_uw[1], z)),
        sp.simplify(sp.diff(grad_uw[0], z) - sp.diff(grad_uw[2], x)),
        sp.simplify(sp.diff(grad_uw[1], x) - sp.diff(grad_uw[0], y)),
    ]

    w = sp.symbols('w', real=True)
    Ux = sp.Function('U_x')(t, x, w)
    Uw = sp.Function('U_w')(t, x, w)
    Om_xw = sp.diff(Uw, x) - sp.diff(Ux, w)
    c = sp.symbols('c', positive=True, real=True)
    eom_Om_rhs = sp.simplify(sp.diff(c**2 * sp.diff(Om_xw, x), x) - sp.diff(-c**2 * sp.diff(Om_xw, w), w))
    eom_Om_expected = sp.simplify(c**2 * (sp.diff(Om_xw, x, 2) + sp.diff(Om_xw, w, 2)))
    eom_Om_diff = sp.simplify(eom_Om_rhs - eom_Om_expected)

    H_num = 1.0
    N = 120
    dw = H_num / N
    k_test = 0.1

    D_free = np.zeros((N - 1, N))
    for i in range(N - 1):
        D_free[i, i] = -1.0 / dw
        D_free[i, i + 1] = +1.0 / dw

    M_trans_free = (k_test**2) * np.eye(N) + D_free.T @ D_free
    evals_tf, evecs_tf = np.linalg.eigh(M_trans_free)
    w_trans_free = np.sqrt(np.maximum(evals_tf[:4], 0.0))
    tilt_frac_tf = [float(np.linalg.norm(D_free @ evecs_tf[:, j])) for j in range(4)]

    A_free = np.hstack([-D_free, k_test * np.eye(N - 1)])
    M_xw_free = A_free.T @ A_free
    evals_xwf = np.linalg.eigvalsh(M_xw_free)
    n_zero_xwf = int(np.sum(evals_xwf < 1e-10))
    phys_xwf = np.sqrt(evals_xwf[evals_xwf >= 1e-10][:4])

    D_clamp = np.zeros((N, N - 1))
    for i in range(N - 1):
        D_clamp[i, i] = +1.0 / dw
        D_clamp[i + 1, i] = -1.0 / dw

    M_trans_clamp = (k_test**2) * np.eye(N - 1) + D_clamp.T @ D_clamp
    w_trans_clamp = np.sqrt(np.linalg.eigvalsh(M_trans_clamp)[:4])

    A_clamp = np.hstack([-D_clamp, k_test * np.eye(N)])
    M_xw_clamp = A_clamp.T @ A_clamp
    evals_xwc = np.linalg.eigvalsh(M_xw_clamp)
    n_zero_xwc = int(np.sum(evals_xwc < 1e-10))
    phys_xwc = np.sqrt(evals_xwc[evals_xwc >= 1e-10][:4])

    exact_gap_1 = math.sqrt(k_test**2 + (math.pi / H_num)**2)
    exact_gap_2 = math.sqrt(k_test**2 + (2 * math.pi / H_num)**2)

    return {
        'dw0_decoupling_residual': str(decoupling_residual),
        'dw0_curl_of_iw_tilt': [str(v) for v in curl_of_iw_tilt_dw0],
        'omega_xw_wave_pde_diff': str(eom_Om_diff),
        'num_k': k_test,
        'num_H': H_num,
        'exact_massless_omega': k_test,
        'exact_n1_gapped_omega': exact_gap_1,
        'exact_n2_gapped_omega': exact_gap_2,
        'free_faces_transverse_omega': [float(v) for v in w_trans_free],
        'free_faces_transverse_iw_tilt_norm': tilt_frac_tf,
        'free_faces_xw_zero_stiffness_count': n_zero_xwf,
        'free_faces_xw_physical_omega': [float(v) for v in phys_xwf],
        'clamped_faces_transverse_omega': [float(v) for v in w_trans_clamp],
        'clamped_faces_xw_zero_stiffness_count': n_zero_xwc,
        'clamped_faces_xw_physical_omega': [float(v) for v in phys_xwc],
    }


def smeared_yukawa(d, m, sigma):
    """Exact 3D Fourier transform of exp(-sigma^2 k^2) / (k^2 + m^2)."""
    a_minus = m * sigma - d / (2.0 * sigma)
    a_plus = m * sigma + d / (2.0 * sigma)
    return (
        math.exp((m * sigma)**2)
        / (8.0 * math.pi * d)
        * (math.exp(-m * d) * math.erfc(a_minus) - math.exp(m * d) * math.erfc(a_plus))
    )


def test_3_so4_cosserat_and_force_laws():
    """SO(4) (P,T,W) symmetry, static two-defect cross-energy kernels, and 5D J^0 vs J^w sign."""
    symmetries = {
        'real_EM': {'E': {'P': -1, 'T': +1, 'C': -1}, 'B': {'P': +1, 'T': -1, 'C': -1}},
        'static_SO4_angles': {
            'theta_iw': {'P': -1, 'T': +1, 'W': -1},
            'theta_ij': {'P': +1, 'T': +1, 'W': +1},
            'Faraday_Ampere_T_consistent': False,
            'W_matches_C_on_both': False,
        },
        'MacCullagh_3D_axial_phi': {
            'E_eq_curl_phi': {'P': -1, 'T': +1},
            'B_eq_dot_phi': {'P': +1, 'T': -1},
            'Faraday_Ampere_T_consistent': True,
        },
    }

    # Static cross-energies for prescribed Gaussian-smeared radial 1/r^2 profiles (sigma = 0.25)
    # plus an independent massive scalar exchange comparator 1/(k^2 + m^2) with m = 1.
    sigma = 0.25
    m_yuk = 1.0
    d_values = [0.5, 1.0, 2.0, 4.0, 8.0]
    k_grid = np.linspace(0.0, 50.0, 100001)
    gauss = np.exp(-(sigma**2) * (k_grid**2))

    # Exact symbolic Fourier check of Gaussian contact cross-energy int |grad F_1 . grad F_2|
    k_s, d_s, sig_s = sp.symbols('k d sigma', positive=True, real=True)
    contact_sym = sp.simplify(
        (1 / (2 * sp.pi**2)) * sp.integrate(k_s**2 * sp.sin(k_s * d_s) / (k_s * d_s) * sp.exp(-sig_s**2 * k_s**2), (k_s, 0, sp.oo))
    )

    force_law_table = []
    for d in d_values:
        # np.sinc(x) = sin(pi*x)/(pi*x), exact at k = 0!
        sinc = np.sinc(k_grid * d / math.pi)
        u_e2 = float(np.trapz((1.0 / (2.0 * math.pi**2)) * sinc * gauss, k_grid))
        u_e2_exact = math.erf(d / (2.0 * sigma)) / (4.0 * math.pi * d)
        u_grad = float(np.trapz((1.0 / (2.0 * math.pi**2)) * (k_grid**2) * sinc * gauss, k_grid))
        u_grad_exact = math.exp(-(d**2) / (4.0 * sigma**2)) / ((4.0 * math.pi * sigma**2) ** 1.5)
        u_yuk = float(np.trapz((1.0 / (2.0 * math.pi**2)) * (k_grid**2 / (k_grid**2 + m_yuk**2)) * sinc * gauss, k_grid))
        u_yuk_exact_smeared = smeared_yukawa(d, m_yuk, sigma)
        u_yuk_far_smeared = math.exp((m_yuk * sigma)**2) * math.exp(-m_yuk * d) / (4.0 * math.pi * d)
        force_law_table.append({
            'd': d,
            'U_E2_num': u_e2,
            'U_E2_exact_smeared_Coulomb': u_e2_exact,
            'U_E2_rel_err': abs(u_e2 - u_e2_exact) / abs(u_e2_exact),
            'U_gradF_num': u_grad,
            'U_gradF_exact_contact': u_grad_exact,
            'U_gradF_note': 'Numerically resolves d=0.5, 1.0, 2.0; at d>=4 exact Gaussian is <1e-27 (below float64 quadrature floor).',
            'U_independent_massive_scalar_m1_num': u_yuk,
            'U_independent_massive_scalar_m1_exact_smeared': u_yuk_exact_smeared,
            'U_independent_massive_scalar_m1_far_exp_m2sig2': u_yuk_far_smeared,
            'U_yuk_rel_err': abs(u_yuk - u_yuk_exact_smeared) / abs(u_yuk_exact_smeared),
        })

    # Exterior harmonicity check for a single radial 1/r^2 field (does not solve two-sphere boundary conditions)
    x, y, z, a_rad, alpha0 = sp.symbols('x y z a alpha_0', positive=True, real=True)
    r = sp.sqrt(x**2 + y**2 + z**2)
    alpha_vec = [alpha0 * a_rad**2 * c_i / r**3 for c_i in (x, y, z)]
    lap_alpha = [sp.simplify(sp.diff(comp, x, 2) + sp.diff(comp, y, 2) + sp.diff(comp, z, 2)) for comp in alpha_vec]

    # 3c. Exact 5D Maxwell static interaction sign for fixed sources/currents (A_B J^B = -phi J^0 + A_i J^i + A_w J^w, A_0 = -phi)
    phi_k, Aw_k, rho_k, Jw_k, k2 = sp.symbols('phi_k Aw_k rho_k Jw_k k2', positive=True, real=True)
    L0_k = sp.Rational(1, 2) * k2 * phi_k**2 - rho_k * phi_k
    phi_sol = sp.solve(sp.diff(L0_k, phi_k), phi_k)[0]
    H0_on_shell = sp.simplify(-L0_k.subs(phi_k, phi_sol))

    Lw_k = -sp.Rational(1, 2) * k2 * Aw_k**2 + Jw_k * Aw_k
    Aw_sol = sp.solve(sp.diff(Lw_k, Aw_k), Aw_k)[0]
    Hw_on_shell = sp.simplify(-Lw_k.subs(Aw_k, Aw_sol))

    return {
        'symmetries': symmetries,
        'sympy_exact_contact_kernel': str(contact_sym),
        'force_law_table': force_law_table,
        'exterior_laplacian_of_single_radial_tilt': [str(v) for v in lap_alpha],
        '5D_Maxwell_J0_H_on_shell': str(H0_on_shell),
        '5D_Maxwell_Jw_H_on_shell': str(Hw_on_shell),
        '5D_Maxwell_J0_like_sign': 'repulsive (+)',
        '5D_Maxwell_Jw_like_sign': 'attractive (-)',
    }


def test_4_maccullagh_3d_plus_w_filament():
    """Verify smooth 3D MacCullagh identities, prescribed-source Maxwell stress identity, and fixed-polarity slab Gauss algebra."""
    t, x, y, z, c = sp.symbols('t x y z c', positive=True, real=True)
    px = sp.Function('phi_x')(t, x, y, z)
    py = sp.Function('phi_y')(t, x, y, z)
    pz = sp.Function('phi_z')(t, x, y, z)
    phi = [px, py, pz]
    coords = [x, y, z]

    def curl(v):
        return [
            sp.diff(v[2], y) - sp.diff(v[1], z),
            sp.diff(v[0], z) - sp.diff(v[2], x),
            sp.diff(v[1], x) - sp.diff(v[0], y),
        ]

    def div(v):
        return sp.diff(v[0], x) + sp.diff(v[1], y) + sp.diff(v[2], z)

    def cross(a, b):
        return [
            a[1] * b[2] - a[2] * b[1],
            a[2] * b[0] - a[0] * b[2],
            a[0] * b[1] - a[1] * b[0],
        ]

    E = [c * ci for ci in curl(phi)]
    B = [sp.diff(pi, t) for pi in phi]

    ampere_res = [sp.simplify(sp.diff(E[i], t) - c * curl(B)[i]) for i in range(3)]
    gauss_res = sp.simplify(div(E))
    # Euler-Lagrange equation d_t B = -c curl(E) implies d_t (div B) == 0 (requires initial constraint div B(t=0) = 0)
    dt_div_B_from_faraday = sp.simplify(div([-c * ci for ci in curl(E)]))

    # Prescribed sourced Maxwell stress-momentum identity (does not derive mechanical endpoint dynamics):
    Ex, Ey, Ez = [sp.Function(n)(t, x, y, z) for n in ('E_x', 'E_y', 'E_z')]
    Bx, By, Bz = [sp.Function(n)(t, x, y, z) for n in ('B_x', 'B_y', 'B_z')]
    Jx, Jy, Jz = [sp.Function(n)(t, x, y, z) for n in ('J_x', 'J_y', 'J_z')]
    Ef, Bf, Jf = [Ex, Ey, Ez], [Bx, By, Bz], [Jx, Jy, Jz]

    curlB, curlE = curl(Bf), curl(Ef)
    divE, divB = div(Ef), div(Bf)

    dEdt = [c * curlB[i] - Jf[i] for i in range(3)]
    dBdt = [-c * curlE[i] for i in range(3)]
    dgdt = [sp.expand((cross(dEdt, Bf)[i] + cross(Ef, dBdt)[i]) / c) for i in range(3)]

    E2 = sum(e**2 for e in Ef)
    B2 = sum(b**2 for b in Bf)
    div_sigma = []
    for i in range(3):
        s_i = 0
        for j in range(3):
            T_ij = Ef[i] * Ef[j] + Bf[i] * Bf[j] - (sp.Rational(1, 2) * (E2 + B2) if i == j else 0)
            s_i += sp.diff(T_ij, coords[j])
        div_sigma.append(sp.expand(s_i))

    JxB = cross(Jf, Bf)
    lorentz_res = [
        sp.simplify(dgdt[i] - (div_sigma[i] - divE * Ef[i] - divB * Bf[i] - JxB[i] / c))
        for i in range(3)
    ]

    # Slab 4D Gauss law for integrated face flux Phi = int E_w d^3x with PRESCRIBED fixed +w filament polarity:
    # Note: an ordinary polar bulk vector under w -> -w flips both faces and E_w sign, leaving E_w(-) - E_w(+) invariant!
    Phi = sp.symbols('Phi', positive=True, real=True)
    Q_from_minus_w = -(0 - Phi)
    Q_to_plus_w = -(Phi - 0)
    Q_pass_through = -(Phi - Phi)

    return {
        'smooth_ampere_maxwell_identity_residual': [str(v) for v in ampere_res],
        'smooth_3d_gauss_residual': str(gauss_res),
        'faraday_dt_div_B_residual_needs_init_constraint': str(dt_div_B_from_faraday),
        'prescribed_source_poynting_lorentz_residual': [str(v) for v in lorentz_res],
        'fixed_polarity_slab_gauss_Q_from_minus_w': str(Q_from_minus_w),
        'fixed_polarity_slab_gauss_Q_to_plus_w': str(Q_to_plus_w),
        'fixed_polarity_slab_gauss_Q_pass_through': str(Q_pass_through),
        'scope_note': 'Verifies continuum smooth identities and prescribed-source stress balance; endpoint force dynamics require an explicit defect action.',
    }


def main():
    results = {
        'test_1_elastic_slab': test_1_elastic_slab(),
        'test_2_maccullagh_4d_slab': test_2_maccullagh_4d_slab(),
        'test_3_so4_cosserat_and_force_laws': test_3_so4_cosserat_and_force_laws(),
        'test_4_maccullagh_3d_plus_w_filament': test_4_maccullagh_3d_plus_w_filament(),
    }
    print(json.dumps(results, indent=2))


if __name__ == '__main__':
    main()
