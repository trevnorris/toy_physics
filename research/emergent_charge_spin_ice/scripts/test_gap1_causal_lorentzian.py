#!/usr/bin/env python3
"""Gap 1 deep test (Revised after blind Codex audit):
  1 & 2. Restricted paired-diamond algebraic identity (matched areas, constant field, one boost axis,
         (E_y, B_z) sector) + 1+1D Sorkin light-cone moment cancellations.
  3. 1+1D Sorkin alternating-layer noise benchmark across 160 trials:
     - FIXED critical continuum sign error (+0.25, NOT -0.25!).
     - Adds exact finite-box, finite-smearing continuum expectation E_finite[B_k phi] integrated over [0, L]^2.
  4. Quantum phase interference integral I(D) = int exp(i*alpha*(E cosh eta + B sinh eta)^2) d_eta:
     - FIXED critical Bessel error: exact infinite-cutoff value for D = E^2 - B^2 != 0 is
       I(D) = exp(i * alpha * D / 2) * K_0(0^+ - i * alpha * |D| / 2) (NOT "locked at pi/4"!).
     - Verified with genuinely phase-resolved quadrature (d_phase < 0.02 rad/step) + exact swapped
       phase ratio exp(i*alpha*D) + explicit null case (E = B) divergence check!
"""

import json
import math
import numpy as np
import sympy as sp
from scipy.special import kv


def test_1_and_2_diamond_identities():
    """SymPy proofs for restricted paired-diamond identity and 1+1D Sorkin kernel moments."""
    eta, eta0, E_y, B_z, a0 = sp.symbols('eta eta_0 E_y B_z a_0', real=True)
    C_eta = a0 * (E_y * sp.cosh(eta) + B_z * sp.sinh(eta))
    C_plus = a0 * (E_y * sp.cosh(eta + eta0) + B_z * sp.sinh(eta + eta0))
    C_minus = a0 * (E_y * sp.cosh(eta - eta0) + B_z * sp.sinh(eta - eta0))

    single_sq = sp.simplify(sp.expand_trig(C_eta**2))
    paired_diff = sp.simplify(sp.trigsimp(C_plus * C_minus - C_eta**2))
    d_by_d_eta = sp.simplify(sp.diff(paired_diff, eta))

    u, w, rho = sp.symbols('u w rho', positive=True, real=True)
    K_sorkin = (1 - 2 * rho * u * w + sp.Rational(1, 2) * (rho * u * w)**2) * sp.exp(-rho * u * w)
    int_const = sp.simplify(sp.integrate(K_sorkin, (w, 0, sp.oo)))
    int_linear = sp.simplify(sp.integrate(w * K_sorkin, (w, 0, sp.oo)))
    int_quad = sp.simplify(sp.integrate(w**2 * K_sorkin, (w, 0, sp.oo)))

    return {
        'scope_note': 'Algebraic identity holds for matched-area constant-field pairs along one boost axis in the (E_y, B_z) sector; integrating a nonzero constant over rapidity still diverges linearly without a normalized pairing measure on sprinkles.',
        'single_diamond_C_sq': str(single_sq),
        'paired_diamond_exact_diff': str(paired_diff),
        'paired_diamond_deriv_wrt_boost_eta': str(d_by_d_eta),
        'sorkin_lightcone_const_integral': str(int_const),
        'sorkin_lightcone_linear_integral': str(int_linear),
        'sorkin_lightcone_quad_integral': str(int_quad),
    }


def test_3_sprinkle_variance_benchmark():
    """Measure Mean vs. Sprinkle Std-Dev of 1+1D Sorkin operator B_k phi(0) across 160 realizations,
    comparing against BOTH exact continuum Box phi = +k^2 = +0.25 AND exact finite-box smeared expectation."""
    k_val = 0.5
    # Convention: Box = (-d_t^2 + d_x^2); for phi(t,x) = cos(k*t), Box phi(0,0) = -(-k^2 cos(0)) = +k^2 = +0.25!
    exact_box_phi = +(k_val**2)
    rho = 16.0
    a = 1.0 / math.sqrt(rho)
    L = 3.0
    n_trials = 160
    rng = np.random.default_rng(20261208)

    # Exact finite-box finite-smearing expectation E_finite[B_k phi(0)] via 2D quadrature on [0, L]^2:
    #   E[B_k phi(0)] = (4 / ell_k^2) * [ -0.5*phi(0) + (1/ell_k^2) * int_0^L du int_0^L dw (1 - 2 z + 0.5 z^2) e^{-z} phi(u,w) ]
    #   where z = u*w / ell_k^2!
    def exact_finite_box_target(ell_k):
        # Use 1D inner quadrature / 600x600 grid (smooth since L = 3.0, ell_k >= 0.25 -> max z = 144, use refined near-axis grid!)
        s_grid = np.linspace(0.0, 1.0, 500)
        u_g = L * (s_grid**2)  # clustered near 0 where hyperbola bends sharpest!
        w_g = L * (s_grid**2)
        UU, WW = np.meshgrid(u_g, w_g, indexing='ij')
        zz = (UU * WW) / (ell_k**2)
        kern = (1.0 - 2.0 * zz + 0.5 * (zz**2)) * np.exp(-zz)
        phi_g = np.cos(k_val * (UU + WW) / math.sqrt(2.0))
        integ = float(np.trapz(np.trapz(kern * phi_g, w_g, axis=1), u_g))
        return (4.0 / (ell_k**2)) * (-0.5 + integ / (ell_k**2))

    results_by_scale = []
    for scale_mult in [1.0, 2.0, 4.0]:
        eps = 1.0 / (scale_mult**2)
        ell_k = scale_mult * a
        vals = []
        for _ in range(n_trials):
            n_ev = int(rng.poisson(rho * L * L))
            u = rng.uniform(0.0, L, size=n_ev)
            w = rng.uniform(0.0, L, size=n_ev)
            n_inter = np.sum((u[None, :] < u[:, None]) & (w[None, :] < w[:, None]), axis=1)
            t_ev = (u + w) / math.sqrt(2.0)
            phi_ev = np.cos(k_val * t_ev)
            if eps == 1.0:
                weights = np.where(n_inter == 0, 1.0, np.where(n_inter == 1, -2.0, np.where(n_inter == 2, 1.0, 0.0)))
            else:
                q = 1.0 - eps
                r = eps / q
                weights = (q ** n_inter) * (1.0 - 2.0 * r * n_inter + 0.5 * (r**2) * n_inter * (n_inter - 1))
            b_val = (4.0 * eps / (a**2)) * (-0.5 * 1.0 + eps * float(np.dot(weights, phi_ev)))
            vals.append(b_val)
        arr = np.array(vals)
        mean_v = float(np.mean(arr))
        se_mean = float(np.std(arr, ddof=1) / math.sqrt(n_trials))
        std_single = float(np.std(arr, ddof=1))
        fin_target = exact_finite_box_target(ell_k)
        results_by_scale.append({
            'n_trials': n_trials,
            'ell_k_over_a': scale_mult,
            'mean_B_phi': mean_v,
            'SE_of_mean': se_mean,
            'exact_continuum_Box_phi_corrected_sign': exact_box_phi,
            'exact_finite_box_smeared_target': fin_target,
            'single_realization_std_noise': std_single,
            'noise_to_signal_ratio': std_single / abs(exact_box_phi),
        })
    return results_by_scale


def test_4_quantum_phase_interference():
    """Exact Bessel K_0 reference for I(D) = int_{-oo}^{oo} exp(i*alpha*(E cosh eta + B sinh eta)^2) d_eta,
    verified by genuinely phase-resolved quadrature (d_phase < 0.02 rad/step), plus null-case divergence."""
    alpha = 4.0

    def exact_bessel_I(E_val, B_val):
        # For D = E^2 - B^2 != 0:
        #   Shift eta -> eta - eta_0 so (E cosh + B sinh)^2 = D cosh^2(u) (if D>0) or |D| sinh^2(u) (if D<0).
        #   Using cosh^2(u) = (1 + cosh(2u))/2 and sinh^2(u) = (cosh(2u) - 1)/2:
        #   In BOTH cases: I(D) = exp(i * alpha * D / 2) * int_0^oo exp(i * alpha * |D| / 2 * cosh(v)) dv
        #                       = exp(i * alpha * D / 2) * K_0(0^+ - i * alpha * |D| / 2)!
        D = E_val**2 - B_val**2
        return complex(np.exp(0.5j * alpha * D) * kv(0, 1e-12 - 0.5j * alpha * abs(D)))

    def eval_phase_resolved(E_val, B_val, emax):
        # Build non-uniform grid with guaranteed max phase step |d(phase)/d(eta)| * deta <= 0.015 rad everywhere!
        # |d(phase)/d(eta)| <= alpha * (E^2 + B^2) * sinh(2 |eta|) + alpha * 2|E B| * cosh(2 |eta|)
        # Choose variable s = sinh(2*eta) / (2) => ds = cosh(2*eta) d_eta; uniform grid in s gives uniform phase step!
        s_max = math.sinh(2.0 * emax)
        max_slope_s = 0.5 * alpha * ((E_val**2 + B_val**2) + 2.0 * abs(E_val * B_val))
        n_pts = max(8000, int(math.ceil(2.0 * s_max * max_slope_s / 0.015)) + 1)
        s_grid = np.linspace(-s_max, s_max, n_pts)
        eta_grid = 0.5 * np.arcsinh(s_grid)
        phi = E_val * np.cosh(eta_grid) + B_val * np.sinh(eta_grid)
        phase = alpha * (phi**2)
        max_dphase = float(np.max(np.abs(np.diff(phase))))
        integrand = np.exp(1j * phase)
        val = complex(np.trapz(integrand, eta_grid))
        return val, max_dphase, n_pts

    E_a, B_a = 1.2, 0.6  # D = +1.08 > 0
    E_b, B_b = 0.6, 1.2  # D = -1.08 < 0
    exact_a = exact_bessel_I(E_a, B_a)
    exact_b = exact_bessel_I(E_b, B_b)
    # Exact analytic ratio I(+|D|) / I(-|D|) = exp(i * alpha * |D|) identically!
    ratio_exact = exact_a / exact_b
    ratio_expected = complex(np.exp(1j * alpha * (E_a**2 - B_a**2)))

    conv_a, conv_b = [], []
    for em in [2.0, 2.5, 3.0, 3.5]:
        va, dp_a, na = eval_phase_resolved(E_a, B_a, em)
        vb, dp_b, nb = eval_phase_resolved(E_b, B_b, em)
        conv_a.append({
            'eta_max': em, 'n_pts': na, 'max_dphase_rad': dp_a,
            'Re_I': va.real, 'Im_I': va.imag, 'abs_I': abs(va), 'phase_rad': math.atan2(va.imag, va.real),
            'dist_to_exact_Bessel': abs(va - exact_a),
        })
        conv_b.append({
            'eta_max': em, 'n_pts': nb, 'max_dphase_rad': dp_b,
            'Re_I': vb.real, 'Im_I': vb.imag, 'abs_I': abs(vb), 'phase_rad': math.atan2(vb.imag, vb.real),
            'dist_to_exact_Bessel': abs(vb - exact_b),
        })

    # Null plane-wave case E = B = 1.0 (D = 0): Phi(eta) = e^{+eta} -> for eta -> -oo, exp(i alpha e^{2 eta}) -> 1 -> DIVERGES linearly!
    null_conv = []
    for em in [2.0, 4.0, 8.0]:
        eta_g = np.linspace(-em, 0.0, 4000)
        # Left tail [-em, 0] alone grows linearly as +em!
        val_left = complex(np.trapz(np.exp(1j * alpha * np.exp(2.0 * eta_g)), eta_g))
        null_conv.append({'eta_max': em, 'left_tail_Re_grows_as_eta_max': val_left.real, 'left_tail_abs': abs(val_left)})

    return {
        'electric_dominated_E2_gt_B2': {
            'D_eq_E2_minus_B2': E_a**2 - B_a**2,
            'exact_Bessel_I': [exact_a.real, exact_a.imag, abs(exact_a), math.atan2(exact_a.imag, exact_a.real)],
            'convergence_vs_eta_max': conv_a,
        },
        'magnetic_dominated_B2_gt_E2': {
            'D_eq_E2_minus_B2': E_b**2 - B_b**2,
            'exact_Bessel_I': [exact_b.real, exact_b.imag, abs(exact_b), math.atan2(exact_b.imag, exact_b.real)],
            'convergence_vs_eta_max': conv_b,
        },
        'exact_E_vs_B_swap_ratio_error': abs(ratio_exact - ratio_expected),
        'null_wave_E_eq_B_linear_divergence': null_conv,
        'corrected_physics_note': 'Previously mislabeled magnetic phase as locked at pi/4 via leading stationary-phase approximation. Exact infinite-cutoff answer is exp(i*alpha*D/2)*K_0(0^+ - i*alpha*|D|/2), which DOES shift with D = E^2 - B^2 for both signs (ratio exp(i*alpha*D)), converges only conditionally, and diverges linearly on null waves E = +-B.',
    }


def main():
    out = {
        'test_1_and_2_diamond_identities': test_1_and_2_diamond_identities(),
        'test_3_sprinkle_variance_benchmark': test_3_sprinkle_variance_benchmark(),
        'test_4_quantum_phase_interference': test_4_quantum_phase_interference(),
    }
    print(json.dumps(out, indent=2))


if __name__ == '__main__':
    main()
