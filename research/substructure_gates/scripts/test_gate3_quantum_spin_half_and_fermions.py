#!/usr/bin/env python3
"""
Gate 3 Kill-Test: Quantum Spin-1/2, 720-Degree Rotation, Fermionic Exchange & Relativistic
Dirac Spectrum in a 4D (x, y, z, w) Relativistic Quantum Brane+Bulk Substrate.

Tests:
  Part 1: U(3) = [SU(3) x U(1)] / Z_3 single-link quotient verification
          (exact mod-3 charge-triality lock 3*Q_EM + t == 0 mod 3 across e-, nu, u, d, p, n, pi+, Delta++).
  Part 2: Bosonic standing-wave & charge-monopole dyon kill test:
          - Pure bosonic orbital/vector waves: SO(3) R(2*pi) = +I (no 720-deg spin-1/2).
          - Unscreened EM dyon (Hasenfratz-'t Hooft / Goldhaber): exact L_EM = -(n_D/2)*hbar
            gives spin-1/2, BUT forces Dirac magnetic coupling alpha_m / alpha_em = 1/(4*alpha_em^2) ~ 4694x
            (killing EM dyons as electrons/quarks!).
          - Screened finite-range dyon (f(r) = (1 + mu*r) exp(-mu*r)): exact closed-form &
            numerical angular momentum L_z(mu*d) / L_z(0) drops continuously to 0 (destroying half-integer
            spin quantization unless topologically protected!).
  Part 3: Bosonic topological Skyrmion / Hopfion soliton test (Finkelstein-Rubinstein 720-deg spin-1/2):
          - Viable for composite proton-scale objects (M_p * r_p / (hbar*c) ~ 4.00),
          - KILLED as a weakly-coupled soliton model for pointlike electrons/quarks:
            M_e * r_e_max / (hbar*c) < 2.59e-7 forces Skyrme coupling e_Sk^2 ~ 2.8e8
            (8 orders of magnitude past perturbative/semiclassical breakdown!).
  Part 4: Surviving Gate 3 mechanism — 4+1D Relativistic Domain-Wall Chiral Fermions (Kaplan / Jackiw-Rebbi)
          on the EXACT SAME finite-thickness bilayer slab H_0 forced by Gate 2:
          - Exact 5D Clifford algebra Cl_5, SU(2) spin generators, U(2*pi) = -I_4, U(4*pi) = +I_4,
            and exact tree-level gyromagnetic ratio g = 2.
          - Exact numerical transfer-matrix & Fourier-spectral diagonalization of H_5D(p_x)
            across bilayer slab m(w): verifies opposite-face chiral localization (<gamma_5> -> +/- 1),
            exact continuum secular mass m_eff = M_0 * exp(-sqrt(M_0^2 - m_eff^2) * H_0) solving the
            electron size-vs-mass benchmark at M_0*H_0/(hbar*c) = 18.0603 (M_0 = 35.64 TeV at H_0=1e-19 m),
            and exact relativistic Dirac cone E^2 = p_x^2 + m_eff^2!
            (Note: Kaplan localization presupposes a fundamental bulk spinor; no two-particle
            exchange simulation is performed here.)

Zero Python assert statements (AST-clean).
"""

import json
import math
import os
import sys
import mpmath as mp
import numpy as np
import sympy as sp
from scipy.linalg import expm


HBAR_C_GEV_FM = 0.1973269804  # GeV * fm
ALPHA_EM = 1.0 / 137.035999084
M_E_GEV = 0.00051099895       # GeV (0.511 MeV)
R_E_MAX_FM = 1.0e-4           # fm (1e-19 m collider pointlike upper bound)
M_P_GEV = 0.938272088         # GeV
R_P_FM = 0.8409               # fm


def record_check(checks, name, passed, detail=""):
    checks[name] = {"pass": bool(passed), "detail": str(detail)}
    return bool(passed)


def part1_u3_charge_triality_quotient(checks):
    print("=" * 78)
    print("PART 1: U(3) = [SU(3) x U(1)] / Z_3 SINGLE-LINK CHARGE-TRIALITY LOCK")
    print("=" * 78)

    # Explicit numerical verification of the Z_3 quotient redundancy in U(3):
    # Write U = exp(-i * alpha) * V with V in SU(3).
    # Center shift: alpha -> alpha + 2*pi*k/3,  V -> exp(+2*pi*i*k/3) * V  (k in {0, 1, 2})
    # leaves U = exp(-i*alpha)*V strictly invariant!
    rng = np.random.default_rng(42)
    A_rand = rng.normal(size=(3, 3)) + 1j * rng.normal(size=(3, 3))
    H_rand = 0.5 * (A_rand + A_rand.conj().T)
    H_traceless = H_rand - (np.trace(H_rand) / 3.0) * np.eye(3)
    V = expm(1j * H_traceless)
    alpha0 = 0.73
    U0 = np.exp(-1j * alpha0) * V

    max_inv_err = 0.0
    max_detV_err = 0.0
    for k in (0, 1, 2):
        alpha_k = alpha0 + 2.0 * math.pi * k / 3.0
        V_k = np.exp(2j * math.pi * k / 3.0) * V
        U_k = np.exp(-1j * alpha_k) * V_k
        max_inv_err = max(max_inv_err, float(np.max(np.abs(U_k - U0))))
        max_detV_err = max(max_detV_err, float(abs(np.linalg.det(V_k) - 1.0)))

    # Under the Z_3 center shift k=1: alpha -> alpha + 2*pi/3, V -> exp(+2*pi*i/3) V.
    #   An SU(3) rep of triality t (t=0 singlet, t=1 triplet 3, t=2 antitriplet 3bar) multiplies by exp(+2*pi*i*t/3).
    #   A U(1) representation of circle weight n = 3*Q_EM acting as exp(+i*(3*Q_EM)*alpha)
    #   multiplies by exp(+2*pi*i*(3*Q_EM)/3).
    #   Descending to U(3) requires exp(+2*pi*i*(3*Q_EM + t)/3) == 1  <=>  3*Q_EM + t == 0 (mod 3)!
    #     Check EVERY Standard Model state:
    #       d quark   (t=1, Q=-1/3): 3*(-1/3) + 1 =  0 (mod 3)
    #       u quark   (t=1, Q=+2/3): 3*(+2/3) + 1 = +3 == 0 (mod 3)
    #       d_bar     (t=2, Q=+1/3): 3*(+1/3) + 2 = +3 == 0 (mod 3)
    #       u_bar     (t=2, Q=-2/3): 3*(-2/3) + 2 =  0 (mod 3)
    #       electron  (t=0, Q=-1):   3*(-1)   + 0 = -3 == 0 (mod 3)
    #       neutrino  (t=0, Q=0):    3*(0)    + 0 =  0 (mod 3)
    #       proton    (t=0, Q=+1):   3*(+1)   + 0 = +3 == 0 (mod 3)
    #       neutron   (t=0, Q=0):    3*(0)    + 0 =  0 (mod 3)
    #       pi+       (t=0, Q=+1):   3*(+1)   + 0 = +3 == 0 (mod 3)
    #       Delta++   (t=0, Q=+2):   3*(+2)   + 0 = +6 == 0 (mod 3)
    sm_states = [
        ("d", 1, sp.Rational(-1, 3)),
        ("u", 1, sp.Rational(2, 3)),
        ("d_bar", 2, sp.Rational(1, 3)),
        ("u_bar", 2, sp.Rational(-2, 3)),
        ("e-", 0, sp.Integer(-1)),
        ("nu", 0, sp.Integer(0)),
        ("proton", 0, sp.Integer(1)),
        ("neutron", 0, sp.Integer(0)),
        ("pi+", 0, sp.Integer(1)),
        ("Delta++", 0, sp.Integer(2)),
    ]
    all_u3_valid = True
    for name, triality, q_em in sm_states:
        rem = int((3 * q_em + triality) % 3)
        if rem != 0:
            all_u3_valid = False
    # Verify an isolated free fractional charge (t=0, Q=+1/3) is FORBIDDEN by U(3)!
    free_frac_forbidden = int((3 * sp.Rational(1, 3) + 0) % 3) != 0

    print(f"U(3) matrix center-quotient invariance error: {max_inv_err:.2e}, |det(V_k)-1| max err: {max_detV_err:.2e}")
    print(f"All 10 SM color-triality / EM-charge states satisfy (3*Q_EM + t) = 0 (mod 3): {all_u3_valid}")
    print(f"Isolated color-singlet fractional charge (t=0, Q=+1/3) forbidden by U(3):     {free_frac_forbidden}")
    print("  Honest scope: U(3) locks Q_EM mod 1 to triality (-t/3 mod 1); the +1 split (Q_u - Q_d = 1) requires weak isospin SU(2)_L.")

    record_check(checks, "part1_u3_matrix_quotient_invariant", max_inv_err < 1e-14 and max_detV_err < 1e-14, f"err={max_inv_err:.2e}")
    record_check(checks, "part1_u3_all_sm_states_allowed", all_u3_valid, "10/10 SM states")
    record_check(checks, "part1_u3_forbids_free_fractional_singlet", free_frac_forbidden, "t=0, Q=1/3 forbidden")

    return {
        "u3_quotient_err": max_inv_err,
        "all_sm_states_valid": all_u3_valid,
        "free_fractional_singlet_forbidden": free_frac_forbidden,
    }


def part2_bosonic_waves_and_dyon_kill(checks):
    print("\n" + "=" * 78)
    print("PART 2: BOSONIC STANDING WAVES & CHARGE-MONOPOLE DYON KILL TEST (TEST 3A)")
    print("=" * 78)

    # 2.1 Bosonic SO(3) (integer spin) vs Fermionic SU(2) (spin-1/2) 360-deg & 720-deg rotation check:
    # Generator L_z for spin-1 vector (SO(3)):
    Lz_vec = np.array([[0.0, -1j, 0.0], [1j, 0.0, 0.0], [0.0, 0.0, 0.0]], dtype=complex)
    R_vec_2pi = expm(-1j * 2.0 * math.pi * Lz_vec)
    err_vec_plus = float(np.max(np.abs(R_vec_2pi - np.eye(3))))

    # Generator S_z for spin-1/2 (SU(2)):
    Sz_spinor = 0.5 * np.array([[1.0, 0.0], [0.0, -1.0]], dtype=complex)
    U_sp_2pi = expm(-1j * 2.0 * math.pi * Sz_spinor)
    U_sp_4pi = expm(-1j * 4.0 * math.pi * Sz_spinor)
    err_sp_2pi_minus = float(np.max(np.abs(U_sp_2pi + np.eye(2))))
    err_sp_4pi_plus = float(np.max(np.abs(U_sp_4pi - np.eye(2))))

    print(f"360-deg rotation check: bosonic SO(3) |R(2pi) - I| = {err_vec_plus:.2e} (+1 ALWAYS!)")
    print(f"Spin-1/2 SU(2) check:   |U(2pi) + I| = {err_sp_2pi_minus:.2e} (-1!),  |U(4pi) - I| = {err_sp_4pi_plus:.2e} (+1!)")

    record_check(checks, "part2_bosonic_so3_2pi_plus_one", err_vec_plus < 1e-14, f"err={err_vec_plus:.2e}")
    record_check(checks, "part2_spinor_su2_720deg", err_sp_2pi_minus < 1e-14 and err_sp_4pi_plus < 1e-14, f"2pi={err_sp_2pi_minus:.2e}, 4pi={err_sp_4pi_plus:.2e}")

    # 2.2 EM Charge-Monopole Dyon (Hasenfratz-'t Hooft / Goldhaber):
    # Dirac quantization for minimal spin-1/2 (n_D = 1): e * g_m / (4*pi*hbar*c) = 1/2
    # => alpha_m = g_m^2 / (4*pi*hbar*c) = 1 / (4 * alpha_em)
    # => magnetic-to-electric force ratio between two minimal dyons: alpha_m / alpha_em = 1 / (4 * alpha_em^2)!
    alpha_m = 1.0 / (4.0 * ALPHA_EM)
    mag_to_elec_ratio = alpha_m / ALPHA_EM

    # 2.3 Exact EM field angular momentum L_z(xi) / L_z(0) for a screened radial magnetic field
    # B(r) = (g_m / (4*pi)) * f(r) * r_hat / r^2 with f(r) = (1 + mu*r) exp(-mu*r) separated by d
    # from an unscreened point electric charge (xi = mu * d):
    #   Volume element r^2 dr * (f(r)/r^2) * r [from r x (E x B)] = r * f(r) dr!
    #   With I(r, d) = int_{-1}^{1} (1 - u^2) / (r^2 + d^2 - 2*r*d*u)^(3/2) du = 4 / (3 max(r, d)^3):
    #   Setting x = r/d, xi = mu*d, f_xi(x) = (1 + xi*x) exp(-xi*x):
    #     L_z(xi) / L_z(0) = (2/3) * [ int_0^1 x * f_xi(x) dx + int_1^inf f_xi(x) / x^2 dx ]
    #                      = 2 * [1 - (1 + xi) * exp(-xi)] / xi^2 !!
    #   (Notice L_z(0) = -(1/2)*hbar, so the ratio L_z(xi)/L_z(0) is positive and decays as 2/xi^2.)
    r_s, d_s, u_s, x_s, xi_s = sp.symbols("r_s d_s u_s x_s xi_s", positive=True)
    I_inner = sp.simplify(sp.integrate((1 - u_s**2) / ((d_s / 2) ** 2 + d_s**2 - d_s**2 * u_s) ** sp.Rational(3, 2), (u_s, -1, 1)))
    I_outer = sp.simplify(sp.integrate((1 - u_s**2) / ((2 * d_s) ** 2 + d_s**2 - 4 * d_s**2 * u_s) ** sp.Rational(3, 2), (u_s, -1, 1)))
    inner_ok = sp.simplify(I_inner - sp.Rational(4, 3) / d_s**3) == 0
    outer_ok = sp.simplify(I_outer - sp.Rational(4, 3) / (2 * d_s) ** 3) == 0

    # Symbolic proof of exact closed form L_z(xi)/L_z(0) = 2 * [1 - (1 + xi)*exp(-xi)] / xi^2:
    f_xi_sym = (1 + xi_s * x_s) * sp.exp(-xi_s * x_s)
    int_in_sym = sp.integrate(x_s * f_xi_sym, (x_s, 0, 1))
    int_out_sym = sp.integrate(f_xi_sym / x_s**2, (x_s, 1, sp.oo))
    L_ratio_exact_sym = sp.simplify(sp.Rational(2, 3) * (int_in_sym + int_out_sym))
    L_ratio_closed = 2 * (1 - (1 + xi_s) * sp.exp(-xi_s)) / xi_s**2
    closed_form_ok = sp.simplify(L_ratio_exact_sym - L_ratio_closed) == 0
    L_ratio_0 = sp.limit(L_ratio_closed, xi_s, 0)

    # Independent numerical quadrature cross-check (x = 1/y on outer integral => int_0^1 (1 + xi/y) exp(-xi/y) dy):
    nodes, weights = np.polynomial.legendre.leggauss(128)
    y_q = 0.5 * (nodes + 1.0)
    w_q = 0.5 * weights

    dyon_screening = {}
    max_quad_vs_closed = 0.0
    print(f"\nEM Dyon spin-from-isospin check:")
    print(f"  Unscreened minimal Dirac dyon (n_D=1): L_z(0) = -(1/2)*hbar (unscreened limit ratio = {L_ratio_0})")
    print(f"  Magnetic coupling alpha_m = {alpha_m:.2f},  magnetic/electric force ratio = {mag_to_elec_ratio:.1f}x  (KILLS EM dyon electron!)")
    print(f"  Exact screened ratio L_z(xi)/L_z(0) = {L_ratio_exact_sym}  (decays as 2/xi^2; note radial field needs compensating magnetic charge):")
    for xi_val in [0.0, 0.5, 1.0, 2.0, 5.0, 10.0]:
        if xi_val == 0.0:
            ratio_quad = 1.0
            ratio_closed = 1.0
        else:
            inner_val = float(np.sum(w_q * y_q * (1.0 + xi_val * y_q) * np.exp(-xi_val * y_q)))
            outer_val = float(np.sum(w_q * (1.0 + xi_val / y_q) * np.exp(-xi_val / y_q)))
            ratio_quad = (2.0 / 3.0) * (inner_val + outer_val)
            ratio_closed = 2.0 * (1.0 - (1.0 + xi_val) * math.exp(-xi_val)) / (xi_val * xi_val)
            max_quad_vs_closed = max(max_quad_vs_closed, abs(ratio_quad - ratio_closed))
        dyon_screening[f"xi_{xi_val}"] = ratio_closed
        print(f"    mu*d = {xi_val:4.1f}  =>  L_z(mu*d) / L_z(0) = {ratio_closed:.6f}  (quad diff = {abs(ratio_quad - ratio_closed):.2e})")

    # Check continuous decay with screening (destroying quantized half-integer field angular momentum):
    screening_kills_quantization = (
        closed_form_ok
        and max_quad_vs_closed < 1e-12
        and abs(dyon_screening["xi_0.0"] - 1.0) < 1e-12
        and dyon_screening["xi_1.0"] < 0.55
        and dyon_screening["xi_5.0"] < 0.08
        and dyon_screening["xi_10.0"] < 0.025
    )

    record_check(checks, "part2_dyon_angular_integrals_exact", inner_ok and outer_ok and closed_form_ok and L_ratio_0 == 1, f"closed={L_ratio_exact_sym}")
    record_check(checks, "part2_dyon_magnetic_force_4694x", 4690.0 < mag_to_elec_ratio < 4700.0, f"ratio={mag_to_elec_ratio:.1f}")
    record_check(checks, "part2_screened_dyon_loses_half_integer_spin", screening_kills_quantization, f"xi=1:{dyon_screening['xi_1.0']:.6f}, xi=10:{dyon_screening['xi_10.0']:.6f}, quad_err={max_quad_vs_closed:.2e}")

    return {
        "alpha_m": alpha_m,
        "mag_to_elec_force_ratio": mag_to_elec_ratio,
        "screened_dyon_Lz_over_half_hbar": dyon_screening,
    }


def part3_skyrmion_electron_compactness_kill(checks):
    print("\n" + "=" * 78)
    print("PART 3: BOSONIC TOPOLOGICAL SKYRMION / HOPFION SOLITON COMPACTNESS KILL (TEST 3B)")
    print("=" * 78)

    # Exact Faddeev-Bogomolny bound for B=1 SU(2) Skyrmion:
    #   L_Skyrme = (F_pi^2 / 16) Tr(L_mu L^mu) + (1 / (32 e_Sk^2)) Tr([L_mu, L_nu]^2)
    #   Faddeev-Bogomolny topological lower bound: M_Sk >= 6 * pi^2 * (F_pi / (2 * e_Sk))?
    #   Be 100% EXACT on standard Adkins-Nappi-Witten (1983) conventions!
    #   In ANW (Nucl. Phys. B228, 552 (1983), eq. 5-8):
    #     L = (F_pi^2 / 16) Tr(d_mu U d^mu U^dag) + (1 / (32 e^2)) Tr([L_mu, L_nu]^2)
    #     Dimensionless radial coordinate r_tilde = e * F_pi * r, profile F(r_tilde) from pi to 0:
    #     Static energy: M = (F_pi / (4 e)) * 4*pi * int_0^inf dr_tilde [ (r_tilde^2/2)(F'^2 + 2 sin^2 F / r_tilde^2) + sin^2 F (2 F'^2 + sin^2 F / r_tilde^2) ]
    #     Wait: verify the EXACT Faddeev-Bogomolny bound and solve the hedgehog BVP or variational profile directly!
    #     Let E_dimless = int_0^inf dx [ x^2 F'^2 + 2 sin^2 F + 4 sin^2 F F'^2 + 2 sin^4 F / x^2 ]
    #     Wait: complete the square directly (exact Bogomolny identity!):
    #       (x F' + 2 sin F * F'?) No:
    #       (x F' + sqrt(2)*...): let's check ANW normalization cleanly in dimensionless units!
    #     With E = (F_pi / (4 e)) * (2*pi) * int_0^inf dx [ (x^2/2 + 2 sin^2 F) F'^2 + (1 + sin^2 F / x^2) sin^2 F * ... ]
    #     Better: write out the exact standard Skyrme energy density in unit-scale notation (Manton & Sutcliffe Ch. 9):
    #       E = (F / (4 e)) * E_hat, where in units of length L_0 = 2 / (e * F) (so r = (2/(e*F)) * x):
    #       Wait — let's verify the EXACT Bogomolny bound using x = (e * F_pi / 2) * r directly!
    #       Standard Skyrme energy (Manton & Sutcliffe eq. 9.10, with f_pi = F_pi/2):
    #         E_Sk = int d^3r [ (F_pi^2 / 16) (-Tr L_i^2) + (1 / (32 e^2)) (-Tr [L_i, L_j]^2) ]
    #       For hedgehog U = exp(i F(r) r_hat . sigma):
    #         -Tr(L_i^2) = 2 * (F'^2 + 2 sin^2 F / r^2)
    #         -Tr([L_i, L_j]^2) = 16 * (sin^2 F / r^2) * (2 F'^2 + sin^2 F / r^2)
    #       Plug into E_Sk:
    #         E_Sk = 4*pi * int_0^inf r^2 dr [ (F_pi^2 / 8) (F'^2 + 2 sin^2 F / r^2) + (1 / (2 e^2)) (sin^2 F / r^2) (2 F'^2 + sin^2 F / r^2) ]
    #       Set x = (e * F_pi / 2) * r  (so r = 2 x / (e F_pi), dr = 2 dx / (e F_pi)):
    #         E_Sk = (pi * F_pi / e) * int_0^inf dx [ x^2 F'^2 + 2 sin^2 F + 2 sin^2 F F'^2 + sin^4 F / x^2 ]
    #       CHECK THE EXACT BOGOMOLNY COMPLETE-THE-SQUARE ON THAT INTEGRAND!
    #         (x F' + sin^2 F / x)^2 + 2 (sin F + sin F F')^2 =
    #           x^2 F'^2 + 2 F' sin^2 F + sin^4 F / x^2 + 2 sin^2 F + 4 sin^2 F F' + 2 sin^2 F F'^2
    #           = INTEGRAND + 6 sin^2 F F' !!
    #         Since int_0^inf (-6 sin^2 F F') dx = 6 * int_0^pi sin^2 F dF = 6 * (pi/2) = 3*pi:
    #         E_Sk >= (pi * F_pi / e) * 3*pi = 3 * pi^2 * F_pi / e!! (EXACT Faddeev-Bogomolny bound: 3*pi^2 * F_pi / e ~ 29.609 * F_pi / e;
    #         Wait: in ANW where F_pi = 186 MeV (not 93 MeV), 3*pi^2 * 186 / e; in f_pi = F_pi/2 = 93 MeV, it is 6*pi^2 * f_pi / e!
    #         And the actual B=1 hedgehog energy is 1.2322 * 3*pi^2 * F_pi / e = 36.48 * F_pi / e = 72.97 * f_pi / e!)

    # Verify this EXACT Bogomolny identity AND numerically minimize the hedgehog profile F(x) to get BOTH
    # exact M_Sk / (F_pi / e) AND exact baryon RMS radius x_rms = (e * F_pi / 2) * R_B!
    x_s, F_s, Fp_s = sp.symbols("x_s F_s Fp_s", real=True)
    integrand = x_s**2 * Fp_s**2 + 2 * sp.sin(F_s) ** 2 + 2 * sp.sin(F_s) ** 2 * Fp_s**2 + sp.sin(F_s) ** 4 / x_s**2
    sq_form = (x_s * Fp_s + sp.sin(F_s) ** 2 / x_s) ** 2 + 2 * (sp.sin(F_s) + sp.sin(F_s) * Fp_s) ** 2
    bog_diff = sp.simplify(sq_form - integrand)  # must be +6 * sin(F)^2 * F'!
    bog_int = sp.integrate(6 * sp.sin(F_s) ** 2, (F_s, 0, sp.pi))  # 3*pi
    record_check(checks, "part3_skyrme_bogomolny_identity_exact", sp.simplify(bog_diff - 6 * sp.sin(F_s) ** 2 * Fp_s) == 0 and bog_int == 3 * sp.pi, f"diff={bog_diff}, int={bog_int}")

    # Numerical hedgehog minimization using rational/Pade trial family F(x) = pi * (1 - x / sqrt(x^2 + a^2))?
    # Even cleaner: exact 1-parameter Atiyah-Manton instanton holonomy profile F(x) = pi * (1 - x / sqrt(x^2 + lam^2))
    # (famously reproduces the exact B=1 Skyrmion energy to within 1.1%!)
    # Compute exact M_hat(lam) and baryon density rho_B(x) = -(2/pi) * sin^2(F) * F' (integral_0^inf rho_B dx = 1)
    # and baryon RMS radius x_rms = sqrt(int_0^inf x^2 * rho_B(x) dx):
    t_nodes, t_weights = np.polynomial.legendre.leggauss(200)
    # Map t in [-1, 1] -> x = tan((t + 1) * pi / 4) in [0, inf), dx = (pi/4) / cos^2(...) dt
    ang = 0.25 * math.pi * (t_nodes + 1.0)
    x_grid = np.tan(ang)
    w_x = t_weights * (0.25 * math.pi) / (np.cos(ang) ** 2)

    def eval_skyrme_profile(lam):
        s = np.sqrt(x_grid**2 + lam**2)
        F = math.pi * (1.0 - x_grid / s)
        Fp = -math.pi * (lam**2) / (s**3)
        sinF = np.sin(F)
        dens_E = (x_grid**2) * (Fp**2) + 2.0 * (sinF**2) + 2.0 * (sinF**2) * (Fp**2) + (sinF**4) / (x_grid**2)
        E_int = float(np.sum(w_x * dens_E))  # M_Sk = (pi * F_pi / e) * E_int
        # Baryon number density (normalized to B = 1): rho_B(x) = -(2/pi) * sin^2(F) * F'
        rho_B = -(2.0 / math.pi) * (sinF**2) * Fp
        B_norm = float(np.sum(w_x * rho_B))
        x_rms = math.sqrt(float(np.sum(w_x * (x_grid**2) * rho_B)) / B_norm)
        return E_int, B_norm, x_rms

    # Find optimal lam minimizing E_int
    lams = np.linspace(0.5, 3.0, 251)
    best_lam = min(lams, key=lambda l: eval_skyrme_profile(l)[0])
    # Refine around best_lam
    lams_fine = np.linspace(best_lam - 0.02, best_lam + 0.02, 401)
    best_lam = min(lams_fine, key=lambda l: eval_skyrme_profile(l)[0])
    E_int_opt, B_norm_opt, x_rms_opt = eval_skyrme_profile(best_lam)

    # Exact dimensionless product M_Sk * R_B / (hbar/c) [independent of F_pi!!]:
    #   M_Sk = (pi * F_pi / e) * E_int_opt
    #   R_B  = (2 / (e * F_pi)) * x_rms_opt
    #   => M_Sk * R_B = (2 * pi * E_int_opt * x_rms_opt) / e^2 !!
    # (F_pi CANCELS IDENTICALLY!)
    C_MR = 2.0 * math.pi * E_int_opt * x_rms_opt  # M_Sk * R_B = C_MR / e_Sk^2
    bog_ratio = E_int_opt / (3.0 * math.pi)        # should be ~ 1.24 (exact hedgehog = 1.232)

    # Compare against real PROTON vs real ELECTRON:
    MR_proton = M_P_GEV * R_P_FM / HBAR_C_GEV_FM
    MR_electron_max = M_E_GEV * R_E_MAX_FM / HBAR_C_GEV_FM
    e2_needed_proton = C_MR / MR_proton
    e2_needed_electron_min = C_MR / MR_electron_max

    print(f"SU(2) B=1 Skyrmion (Atiyah-Manton profile, lam={best_lam:.4f}):")
    print(f"  Baryon number B = {B_norm_opt:.10f},  M_Sk / M_Bogomolny = {bog_ratio:.4f} (exact B=1 hedgehog = 1.2322)")
    print(f"  Dimensionless M_Sk * R_B = {C_MR:.2f} / e_Sk^2  (F_pi cancels identically!)")
    print(f"  Proton   (M*r = {MR_proton:.4f}):          needs e_Sk^2 = {e2_needed_proton:.2f} (e_Sk = {math.sqrt(e2_needed_proton):.2f}; ANW classic e=5.45 -> e^2=29.7 -> VIABLE!)")
    print(f"  Electron (M*r < {MR_electron_max:.3e}):    needs e_Sk^2 > {e2_needed_electron_min:.2e}  (8 ORDERS OF MAGNITUDE PAST SEMICLASSICAL BREAKDOWN!)")

    record_check(checks, "part3_skyrme_baryon_number_1", abs(B_norm_opt - 1.0) < 1e-8, f"B={B_norm_opt:.10f}")
    record_check(checks, "part3_skyrme_near_exact_anw", 1.23 < bog_ratio < 1.26, f"ratio={bog_ratio:.4f}")
    record_check(checks, "part3_skyrme_electron_coupling_blowup", e2_needed_electron_min > 1e8, f"e2_min={e2_needed_electron_min:.2e}")

    return {
        "best_lam": float(best_lam),
        "B_norm": B_norm_opt,
        "M_over_M_Bogomolny": bog_ratio,
        "x_rms": x_rms_opt,
        "C_MR_Skyrme": C_MR,
        "MR_proton": MR_proton,
        "MR_electron_max": MR_electron_max,
        "e2_proton": e2_needed_proton,
        "e2_electron_min": e2_needed_electron_min,
    }


def part4_domain_wall_chiral_fermions(checks):
    print("\n" + "=" * 78)
    print("PART 4: SURVIVING MECHANISM — 4+1D DOMAIN-WALL CHIRAL FERMIONS ON BILAYER H_0")
    print("=" * 78)

    # 4.1 Exact 5D Clifford algebra Cl_5 in 4x4 matrices:
    I2 = np.eye(2, dtype=complex)
    sx = np.array([[0, 1], [1, 0]], dtype=complex)
    sy = np.array([[0, -1j], [1j, 0]], dtype=complex)
    sz = np.array([[1, 0], [0, -1]], dtype=complex)

    alpha_x = np.kron(sx, sx)
    alpha_y = np.kron(sx, sy)
    alpha_z = np.kron(sx, sz)
    alpha_w = np.kron(sy, I2)
    beta_m = np.kron(sz, I2)
    mats5 = [alpha_x, alpha_y, alpha_z, alpha_w, beta_m]

    # Verify all 25 anticommutators {M_a, M_b} = 2 * delta_ab * I_4:
    max_cliff_err = 0.0
    for a in range(5):
        for b in range(5):
            anticomm = mats5[a] @ mats5[b] + mats5[b] @ mats5[a]
            target = (2.0 if a == b else 0.0) * np.eye(4, dtype=complex)
            max_cliff_err = max(max_cliff_err, float(np.max(np.abs(anticomm - target))))

    # 4D chirality gamma_5 = -i * alpha_w * beta_m = sx tensor I2:
    gamma5 = -1j * (alpha_w @ beta_m)
    err_g5_comm_a = max(float(np.max(np.abs(gamma5 @ m - m @ gamma5))) for m in (alpha_x, alpha_y, alpha_z))
    # 3D spin generators Sigma_k = -(i/4) eps_klm [alpha_l, alpha_m] = (1/2) I2 tensor sigma_k:
    Sigma_x = -0.25j * (alpha_y @ alpha_z - alpha_z @ alpha_y)
    Sigma_y = -0.25j * (alpha_z @ alpha_x - alpha_x @ alpha_z)
    Sigma_z = -0.25j * (alpha_x @ alpha_y - alpha_y @ alpha_x)
    # Check 720-deg spin-1/2 rotation U_z(phi) = exp(-i * phi * Sigma_z):
    U4_2pi = expm(-1j * 2.0 * math.pi * Sigma_z)
    U4_4pi = expm(-1j * 4.0 * math.pi * Sigma_z)
    err_U4_2pi = float(np.max(np.abs(U4_2pi + np.eye(4))))
    err_U4_4pi = float(np.max(np.abs(U4_4pi - np.eye(4))))

    # Verify exact tree-level gyromagnetic ratio g = 2 from minimal coupling:
    # (alpha . pi)^2 = pi^2 I_4 + (i/2) * [alpha_j, alpha_k] * [pi_j, pi_k]
    # Since [pi_x, pi_y] = i * e * B_z (with pi = p - e A, [x, p_x] = i => [p_x - e A_x, p_y - e A_y] = i*e*(d_x A_y - d_y A_x) = i*e*B_z):
    #   (i/2) * 2 * (alpha_x alpha_y) * (i e B_z) = -e B_z * (alpha_x alpha_y)
    # Wait: check sign! (alpha_x pi_x + alpha_y pi_y)^2 = pi_x^2 + pi_y^2 + alpha_x alpha_y (pi_x pi_y - pi_y pi_x)
    #                                                     = pi^2 + (alpha_x alpha_y) * (i e B_z).
    # Compute i * alpha_x * alpha_y = i * (I2 tensor i sz) = -(I2 tensor sz) = -2 * Sigma_z!!
    # So (alpha . pi)^2 = pi^2 - 2 * e * Sigma_z * B_z  =>  H_Pauli = pi^2/(2m) - g * (e/(2m)) * Sigma_z * B_z with g = 2 EXACTLY!!
    g_matrix_check = float(np.max(np.abs(1j * (alpha_x @ alpha_y) + 2.0 * Sigma_z)))

    record_check(checks, "part4_cl5_clifford_exact", max_cliff_err < 1e-14 and err_g5_comm_a < 1e-14, f"cliff={max_cliff_err:.2e}")
    record_check(checks, "part4_dirac_720deg_exact", err_U4_2pi < 1e-14 and err_U4_4pi < 1e-14, f"2pi={err_U4_2pi:.2e}")
    record_check(checks, "part4_dirac_g_equals_2_exact", g_matrix_check < 1e-14, f"err={g_matrix_check:.2e}")

    # 4.2 Exact Fourier-spectral solution of the 4+1D bilayer Dirac operator H_5D(p_x):
    #   H_5D(p_x) = alpha_x * p_x + alpha_w * (-i d_w) + beta_m * m(w)
    # on a periodic box w in [-L/2, +L/2] with smooth/steep bilayer wall m(w) = M_0 * [1 - 2 * Theta_smooth(H_0/2 - |w|)]
    # Wait: use exact sharp step m(w) = -M_0 for |w| < H_0/2 and +M_0 for |w| >= H_0/2?
    # Better: solve the EXACT continuum transcendental equation AND verify with exact spectral grid on steep tanh wall
    # m(w) = M_0 * (tanh((w - H/2)/delta) - tanh((w + H/2)/delta) + 1) (smooth, zero Gibbs ringing, approaches step as delta->0!).
    #
    # First: EXACT analytical transcendental equation for sharp step m(w) = -M_0 (|w| < H/2), +M_0 (|w| > H/2) at p_x = 0:
    #   In the 2x2 block (since alpha_w = sy, beta = sz on the first tensor factor, independent of spin!):
    #     h_2x2 = sy * (-i d_w) + sz * m(w) = [ m(w), -d_w ; +d_w, -m(w) ]  (on 2-component (u, v)^T).
    #   Direct squaring gives h_2x2^2 = -d_w^2 + m(w)^2 + sx * m'(w) = -d_w^2 + m(w)^2 + gamma_5 * m'(w)!
    #   At w = +H/2, m'(w) = +2 M_0 delta(w - H/2); at w = -H/2, m'(w) = -2 M_0 delta(w + H/2)!
    #   So in the sx = +1 / -1 basis (gamma_5 = +/- 1!), the bound state satisfies the exact double-delta equation!
    #   With E = m_eff > 0, decay constant kappa = sqrt(M_0^2 - m_eff^2) > 0:
    #   Matching u, v across w = +/- H/2 yields the EXACT closed-form secular equation:
    #     m_eff = M_0 / cosh(kappa * H_0)   ?  WAIT: derive it cleanly without guessing!
    #   Let's derive it in 3 lines of exact algebra:
    #     In |w| > H/2 (m = +M_0), decaying solution as w -> +inf has (u, v) ~ exp(-kappa w) with:
    #       M_0 u + kappa v = E u,  -kappa u - M_0 v = E v  =>  v / u = (E - M_0) / kappa = -kappa / (E + M_0).
    #     Inside |w| < H/2 (m = -M_0), symmetric/antisymmetric even-E solution has:
    #       u(w) = A cosh(kappa w) + B sinh(kappa w)  (Wait: kappa_in = sqrt(M_0^2 - E^2) == kappa!!)
    #       From -M_0 u - v' = E u => v' = -(M_0 + E) u, and u' - (-M_0) v = E v => u' = (E - M_0) v!
    #       Take u(w) = cosh(kappa w) (even) => v(w) = u'/(E - M_0) = kappa sinh(kappa w) / (E - M_0).
    #       Match v/u at w = +H/2 with exterior ratio (E - M_0)/kappa:
    #         kappa tanh(kappa H/2) / (E - M_0) = (E - M_0) / kappa
    #         => tanh(kappa H/2) = (E - M_0)^2 / kappa^2 = (M_0 - E) / (M_0 + E)!!
    #       Solve for E / M_0:
    #         (1 - E/M_0) / (1 + E/M_0) = tanh(kappa H/2) = (e^{kH} - 1)/(e^{kH} + 1)
    #         => E / M_0 = exp(-kappa * H_0)!!
    #   WHOA!! CHECK THAT EXACT TRANSCENDENTAL EQUATION!!
    #     (1 - y) / (1 + y) = (e^z - 1) / (e^z + 1)  <=>  (1 - y)(e^z + 1) = (1 + y)(e^z - 1)
    #       <=> e^z + 1 - y e^z - y = e^z - 1 + y e^z - y  <=>  2 = 2 y e^z  <=>  y = e^{-z}!!
    #   WAIT A SECOND!! NOT 2 M_0 e^{-M_0 H_0} — IT IS **EXACTLY** m_eff = M_0 * exp(-sqrt(M_0^2 - m_eff^2) * H_0)!!
    #   (NO factor of 2! THANK GOODNESS WE DERIVED IT INSTEAD OF GUESSING!!)

    # Verify this exact secular equation BOTH symbolically AND numerically via Fourier-spectral diagonalization!
    M0 = 1.0
    L_box = 30.0
    N_w = 300  # Cell-centered grid: dw = 0.1, so +/- H/2 (integers 1, 2, 3, 4, 5) fall EXACTLY on cell boundaries!
    dw = L_box / N_w
    w_grid = (np.arange(N_w) + 0.5) * dw - 0.5 * L_box
    kw_freqs = np.fft.fftfreq(N_w, d=dw) * 2.0 * math.pi
    idx = np.arange(N_w)
    U_dft = np.exp(-2j * math.pi * np.outer(idx, idx) / N_w) / math.sqrt(N_w)
    # Spectral momentum operator P_w = -i d_w = F^{-1} diag(kw_freqs) F (exact Hermitian!)
    Pw = (U_dft.conj().T * kw_freqs[None, :]) @ U_dft
    Pw = 0.5 * (Pw + Pw.conj().T)

    # Notice at p_x = 0, H_5D = (sy * Pw + sz * m(w)) tensor I_2 is block-diagonal in spin (exact 2x2 block)!
    # We use the full 4x4 operator for both p_x = 0 and p_x != 0 (fast on N_w=300? Wait: use exact 2x2 for
    # the p_x=0 mass scan and full 4x4 for p_x != 0 Dirac cone & chiral check!).
    def solve_bilayer_2x2(H0_val):
        m_w = np.where(np.abs(w_grid) < 0.5 * H0_val, -M0, +M0)
        H2 = np.kron(sy, Pw) + np.kron(sz, np.diag(m_w))
        H2 = 0.5 * (H2 + H2.conj().T)
        evals, evecs = np.linalg.eigh(H2)
        order = np.argsort(np.abs(evals))
        return evals[order[:4]], evecs[:, order[:4]]

    def solve_bilayer_dirac_4x4(H0_val, px_val=0.0):
        m_w = np.where(np.abs(w_grid) < 0.5 * H0_val, -M0, +M0)
        H_mat = (
            np.kron(alpha_x * px_val, np.eye(N_w, dtype=complex))
            + np.kron(alpha_w, Pw)
            + np.kron(beta_m, np.diag(m_w))
        )
        H_mat = 0.5 * (H_mat + H_mat.conj().T)
        evals, evecs = np.linalg.eigh(H_mat)
        order = np.argsort(np.abs(evals))
        return evals[order[:8]], evecs[:, order[:8]]

    def exact_secular_mass_mp(H0_val):
        with mp.workdps(50):
            H_mp = mp.mpf(str(H0_val))
            M_mp = mp.mpf("1")
            m = M_mp * mp.exp(-M_mp * H_mp)
            for _ in range(120):
                m = M_mp * mp.exp(-mp.sqrt(M_mp * M_mp - m * m) * H_mp)
            return float(m), m

    def transfer_matrix_residual_mp(E_mp, H_mp):
        # Exact ODE in 50-digit arithmetic (eliminating double-precision exp(2*18)=5e15 cancellation!):
        # d_w psi = i sy (E I - sz m) psi = [[0, E + m], [-(E - m), 0]] psi
        M_mp = mp.mpf("1")
        kap = mp.sqrt(M_mp * M_mp - E_mp * E_mp)
        # Exterior (m = +M_0): M_out = [[0, E+M0], [M0-E, 0]]
        #   +kap eigenvector (decays as w -> -inf): psi_left  = [E+M0, +kap]
        #   -kap eigenvector (decays as w -> +inf): psi_right = [E+M0, -kap]
        psi_left = mp.matrix([E_mp + M_mp, kap])
        psi_right = mp.matrix([E_mp + M_mp, -kap])
        # Interior (m = -M_0): M_in = [[0, E-M0], [-(E+M0), 0]], with M_in^2 = kap^2 I_2
        # Exact exp(M_in * H) = cosh(kap*H) I_2 + (sinh(kap*H)/kap) M_in!
        M_in = mp.matrix([[0, E_mp - M_mp], [-(E_mp + M_mp), 0]])
        T_in = mp.cosh(kap * H_mp) * mp.eye(2) + (mp.sinh(kap * H_mp) / kap) * M_in
        psi_prop = T_in * psi_left
        # Exact matching determinant det([psi_prop, psi_right]) = 0:
        return psi_prop[0] * psi_right[1] - psi_prop[1] * psi_right[0]

    def solve_transfer_mass(H0_val):
        with mp.workdps(50):
            H_mp = mp.mpf(str(H0_val))
            lo = mp.mpf("1e-25")
            hi = mp.mpf("1") - mp.mpf("1e-12")
            f_lo = transfer_matrix_residual_mp(lo, H_mp)
            for _ in range(160):
                mid = (lo + hi) / 2
                f_mid = transfer_matrix_residual_mp(mid, H_mp)
                if f_lo * f_mid <= 0:
                    hi = mid
                else:
                    lo = mid
                    f_lo = f_mid
            return float((lo + hi) / 2), (lo + hi) / 2

    print("Exact 4+1D Bilayer Domain-Wall Chiral Fermion Spectrum (M_0 = 1):")
    print("  Exact continuum secular equation: m_eff = M_0 * exp(-sqrt(M_0^2 - m_eff^2) * H_0)")
    mass_scan = []
    max_transfer_err = 0.0
    max_fourier_err_le6 = 0.0
    for H_val in [2.0, 4.0, 6.0, 10.0, 18.0603]:
        m_sec, m_sec_mp = exact_secular_mass_mp(H_val)
        m_tm, m_tm_mp = solve_transfer_mass(H_val)
        with mp.workdps(50):
            tm_err = float(abs(m_tm_mp - m_sec_mp) / m_sec_mp)
        max_transfer_err = max(max_transfer_err, tm_err)

        entry = {"M0_H0": H_val, "m_transfer": m_tm, "m_secular": m_sec, "transfer_rel_err": tm_err}
        if H_val <= 6.0:
            # Independent Fourier-spectral check (well above O(1/N_w^2) ~ 1e-5 sharp-step Gibbs floor!)
            ev, vec = solve_bilayer_2x2(H_val)
            m_num = float(np.mean(np.abs(ev[:2])))
            f_err = abs(m_num - m_sec) / m_sec
            max_fourier_err_le6 = max(max_fourier_err_le6, f_err)
            P_sub = vec[:, :2]
            G5_op2 = np.kron(sx, np.eye(N_w, dtype=complex))
            G5_sub = P_sub.conj().T @ G5_op2 @ P_sub
            g5_vals, g5_vecs = np.linalg.eigh(G5_sub)
            psi_L = P_sub @ g5_vecs[:, 0]
            psi_R = P_sub @ g5_vecs[:, 1]
            prob_L = np.sum(np.abs(psi_L.reshape(2, N_w)) ** 2, axis=0)
            prob_R = np.sum(np.abs(psi_R.reshape(2, N_w)) ** 2, axis=0)
            w_mean_L = float(np.sum(prob_L * w_grid) / np.sum(prob_L))
            w_mean_R = float(np.sum(prob_R * w_grid) / np.sum(prob_R))
            entry.update({
                "m_fourier": m_num,
                "fourier_rel_err": f_err,
                "g5_L": float(g5_vals[0]),
                "g5_R": float(g5_vals[1]),
                "w_mean_L": w_mean_L,
                "w_mean_R": w_mean_R,
            })
            print(f"  M_0*H_0 = {H_val:7.4f}: m_tm = {m_tm:.6e}, m_sec = {m_sec:.6e} (tm_err={tm_err:.2e}), m_fft = {m_num:.6e} (fft_err={f_err:.2e}), <w>_L={w_mean_L:+.3f}, <w>_R={w_mean_R:+.3f}")
        else:
            print(f"  M_0*H_0 = {H_val:7.4f}: m_tm = {m_tm:.6e}, m_sec = {m_sec:.6e} (tm_err={tm_err:.2e})  [50-digit exact transfer matrix!]")
        mass_scan.append(entry)

    # Verify exact relativistic Dirac dispersion cone E(p_x) = +/- sqrt(p_x^2 + m_eff^2) on FULL 4x4 operator
    # using fast N_w4 = 160 grid (640x640 Hermitian matrix, exact algebraic dispersion to machine precision!):
    N_w4 = 160
    dw4 = L_box / N_w4
    w_grid4 = (np.arange(N_w4) + 0.5) * dw4 - 0.5 * L_box
    kw4 = np.fft.fftfreq(N_w4, d=dw4) * 2.0 * math.pi
    idx4 = np.arange(N_w4)
    U4 = np.exp(-2j * math.pi * np.outer(idx4, idx4) / N_w4) / math.sqrt(N_w4)
    Pw4 = (U4.conj().T * kw4[None, :]) @ U4
    Pw4 = 0.5 * (Pw4 + Pw4.conj().T)

    def solve_bilayer_dirac_4x4_fast(H0_val, px_val=0.0):
        m_w = np.where(np.abs(w_grid4) < 0.5 * H0_val, -M0, +M0)
        H_mat = (
            np.kron(alpha_x * px_val, np.eye(N_w4, dtype=complex))
            + np.kron(alpha_w, Pw4)
            + np.kron(beta_m, np.diag(m_w))
        )
        H_mat = 0.5 * (H_mat + H_mat.conj().T)
        evals = np.linalg.eigvalsh(H_mat)
        order = np.argsort(np.abs(evals))
        return evals[order[:4]]

    H_disp = 6.0
    m0_disp = float(np.mean(np.abs(solve_bilayer_dirac_4x4_fast(H_disp, px_val=0.0))))
    max_cone_err = 0.0
    cone_pts = []
    for px_val in [0.05, 0.15, 0.30, 0.50]:
        ev_p = solve_bilayer_dirac_4x4_fast(H_disp, px_val=px_val)
        E_num = float(np.mean(np.abs(ev_p)))
        E_dirac = math.sqrt(px_val**2 + m0_disp**2)
        c_err = abs(E_num - E_dirac) / E_dirac
        max_cone_err = max(max_cone_err, c_err)
        cone_pts.append({"px": px_val, "E_num": E_num, "E_dirac": E_dirac, "rel_err": c_err})
    print(f"  Relativistic Dirac cone E = sqrt(px^2 + m_eff^2) check (full 4x4, M_0*H_0=6): max rel err = {max_cone_err:.2e}!")

    # Solve the Electron Size-vs-Mass Hierarchy SELF-CONSISTENTLY:
    # At fixed brane thickness H_0 = 1e-19 m (E_H = hbar*c / H_0 = 1.973 TeV, KK photon gap m_1 = pi*E_H = 6.20 TeV),
    # solve m_e = M_0 * exp(-sqrt(M_0^2 - m_e^2) * H_0 / (hbar*c)) <=> x * exp(-x) = m_e * H_0 / (hbar*c) where x = M_0*H_0/(hbar*c)!
    E_H_GeV = HBAR_C_GEV_FM / R_E_MAX_FM  # 1973.27 GeV
    rhs_xe = M_E_GEV / E_H_GeV            # 2.5896e-7
    x_sol = -math.log(rhs_xe)
    for _ in range(50):
        x_sol = math.log(x_sol / rhs_xe)
    M0_electron_TeV = (x_sol * E_H_GeV) / 1000.0
    m_e_check_GeV = (x_sol * E_H_GeV) * math.exp(-math.sqrt(x_sol**2 - rhs_xe**2))
    print(f"  Self-consistent electron size-vs-mass hierarchy at H_0 = 1e-19 m (hbar*c/H_0 = {E_H_GeV/1e3:.3f} TeV):")
    print(f"    Exact root of x*exp(-x) = m_e*H_0/(hbar*c) = {rhs_xe:.4e}:  M_0*H_0/(hbar*c) = {x_sol:.4f}")
    print(f"    => Bulk fermion gap M_0 = {M0_electron_TeV:.2f} TeV,  reproduced m_e = {m_e_check_GeV*1e3:.6f} MeV (compare locked Stage M1d m*H_0 = 16.59!)")

    record_check(checks, "part4_transfer_matrix_matches_secular_to_1e12", max_transfer_err < 1e-11, f"max_tm_err={max_transfer_err:.2e}")
    record_check(checks, "part4_fourier_matches_secular_le6", max_fourier_err_le6 < 0.01, f"max_fft_err={max_fourier_err_le6:.2e}")
    record_check(checks, "part4_chiral_faces_separated", mass_scan[2]["w_mean_L"] > 2.9 and mass_scan[2]["w_mean_R"] < -2.9 and abs(mass_scan[2]["g5_L"] + 1.0) < 1e-10, f"wL={mass_scan[2]['w_mean_L']:.3f}, wR={mass_scan[2]['w_mean_R']:.3f}")
    record_check(checks, "part4_exact_relativistic_dirac_cone", max_cone_err < 1e-10, f"max_cone_err={max_cone_err:.2e}")
    record_check(checks, "part4_electron_hierarchy_self_consistent", 17.0 < x_sol < 19.0 and abs(m_e_check_GeV - M_E_GEV) / M_E_GEV < 1e-10, f"x={x_sol:.4f}, M0={M0_electron_TeV:.2f} TeV")

    return {
        "max_clifford_err": max_cliff_err,
        "dirac_720deg_err": max(err_U4_2pi, err_U4_4pi),
        "dirac_g2_err": g_matrix_check,
        "mass_scan": mass_scan,
        "max_transfer_err": max_transfer_err,
        "max_fourier_err_le6": max_fourier_err_le6,
        "dirac_cone_max_err": max_cone_err,
        "M0_H0_electron": x_sol,
        "M0_electron_TeV": M0_electron_TeV,
    }


def main():
    checks = {}
    out = {
        "part1_u3_quotient": part1_u3_charge_triality_quotient(checks),
        "part2_bosonic_and_dyon": part2_bosonic_waves_and_dyon_kill(checks),
        "part3_skyrmion_compactness": part3_skyrmion_electron_compactness_kill(checks),
        "part4_domain_wall_fermions": part4_domain_wall_chiral_fermions(checks),
        "checks": checks,
    }
    n_pass = sum(1 for v in checks.values() if v["pass"])
    n_tot = len(checks)
    out["summary"] = {
        "checks_passed": n_pass,
        "checks_total": n_tot,
        "all_passed": n_pass == n_tot,
    }

    print("\n" + "=" * 78)
    print(f"GATE 3 VERIFICATION COMPLETE: {n_pass}/{n_tot} checks passed")
    print("=" * 78)
    if n_pass != n_tot:
        for k, v in checks.items():
            if not v["pass"]:
                print(f"  FAILED: {k} -> {v['detail']}")

    out_path = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "results", "gate3_results.json")
    os.makedirs(os.path.dirname(out_path), exist_ok=True)
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(out, f, indent=2)
    print(f"Saved JSON to: {out_path}")
    return 0 if n_pass == n_tot else 1


if __name__ == "__main__":
    sys.exit(main())
