#!/usr/bin/env python3
"""
Tier-1 Sprint 23A (S23A): Exact-Rational 4D Shared-Plaquette H_def Pressure Closure,
Noncompact 2-Form Adiabatic Inertia Obstruction, Actual Matter-Pitch Nonlocal Vacuum
Pinning & Scale-Separation Corridor, Fixed-Field-Space 5D Villain Magnetic-Sheet
Pre-MC Kill Screen, and Speed-Protection / Rotated-Front Parameter-Ledger Audit.

Local deterministic calculation (zero Monte Carlo, zero _scratch/ reads, zero AST Assert).
Imports only standard scientific libraries and pinned read-only constants/helpers from S21A
and S22A without modifying either file.

Gates:
  S23A-G1: Formal Closeout of Unbalanced H_def Window (Strings) & Noncompact 2-Form
           Adiabatic Inertia Obstruction (London):
           - Exact rational arithmetic (fractions.Fraction) on a periodic 4D shared-plaquette
             staggered |n_c| = 1 magnetic crystal (L = 2: 64 cubes; L = 6: 5,184 cubes; exact
             closed dual strings) + gauge-invariant Gaussian-wrapped trial + 4-moment Maxwell
             bound (h^2 >= 1.9048002562, B = 3.899) + Wilson F(d), G(d) bounds under the
             atomic-relative energy convention e_raw + 2d (subtracting the atomic ground energy
             -2d per site for the 4-spin half-filled Wilson fermion), including explicit derivation
             & periodic L = 6 verification of the uniform gauge-independent 4th-moment bound
             Tr(X^4)/(4V) <= 4 + 8/16 + 24/4 = 10.5 (sum sigma^4/V <= 21 => cubic Slater-rotation
             penalty 28 x^3): proves e_g(-5.1) - e_g(-5.5) >= +0.86376 and joint
             e(-5.1, d_1) - e(-5.5, d_0) >= +0.26976 (> 947x the 0.00028466 load), closing the
             S22A-G2 lambda = 0.4 window without external pressure compensation, and bounds
             zero-offset recentering inside the outward-rounded necessary interval
             0.007556 < lambda < 0.384779.
           - Exact layered 5D noncompact massive 2-form determinant (10-comp vs 6-comp
             err < 1e-13, canonical 6N spatial Hamiltonian err < 1e-13, Riccati & Fisher
             metric check): confirms UV energy blowup for arithmetic (+11,319) and geometric
             (+211.5) bond mass averages as m_0 -> 1e-5 (while midpoint approaches an excessive
             finite tension ~2.272 over the scanned range), and shows harmonic averaging (bounded
             UV -0.0615) hides divergent adiabatic wall inertia I_ind (rising 24.52 -> 247.1 ->
             2,473 -> 24,727 -> 247,289 as m_0 = 1e-3 -> 1e-7 centered on the exact onset H_*
             where 1 - 2s(4.5; H_*) = 0), plus compact-(B,C) isolated ribbon character control
             (4.58e-23 at H = 8, J = 0.4, finite-Z_17 err < 1e-14).
  S23A-G2: Actual Matter-Pitch Nonlocal Vacuum Pinning Audit (Sea) & Near-Critical
           Scale-Separation (b / a_matter) Unpinning Corridor:
           - Full nonlocal normal determinant + analytic gradient/Hessian (FD verified < 2e-8)
             for 6 canonical scalar bands + flat U = 1 Wilson sea at unit matter pitch:
             confirms b = 1 offset-averaged continuum controls (K/K_D = 1.188 at m_e = 0.25 and
             1.187 at m_e = 0.30 with Wilson; explicitly disclosing that the scalar-only m_e = 0.25
             offset-averaged stationary point has w2_min = -3.72e-5 < 0) vs severe single-stack
             pinning at b = 1 (scalars 36.9..47.9; Wilson point 438.6..466.7 [L = 12: 466.6 at
             m_e = 0.25], cell-mean 192.9, bulk 312.6, matched pitch j = 1: 1023.9; site-centered
             saddle w2_min = -0.73 at m_e = 0.25).
           - Sweeps wall thickness b / a_matter = 1.0 -> 3.0 (plus direct b = 3.5 test and true
             warm-started field continuation passing converged phi_init from each b to the next
             for m_e = 0.25 bond, alongside the wider D = 15.87 equilibrium; both bond and site
             registries at m_e = 0.18; plus high-resolution j = 11 & L = 12 verification at b = 3.0)
             at fixed bare two-face tension 2 t_f = 0.3992 (t_g = 3/4 b t_f) on ONE single actual
             unit-pitch Wilson+scalar stack: reports selected stationary-point susceptibilities,
             field-continuation RMS steps, and equilibrium separations transparently, showing
             101.9x unpinning along the warm-started same-registry m_e = 0.25 bond sequence through
             b = 3.0 (D = 8.35 -> 8.55: K/K_D = 469.8 -> 4.61, T = 0.579, w2 > 0; with b = 3.5 at
             D = 8.940 yielding an unstable stationary point w2_min = -4.14e-4 < 0), 154.7x same-
             registry unpinning at m_e = 0.18 bond (D = 8.27 -> 9.72: 454.0 -> 2.94), and >200x at
             wider selected equilibria (m_e = 0.25 bond D = 15.87 -> K/K_D = 2.20; m_e = 0.18 site
             D = 10.52 -> K/K_D = 1.58, T = 0.654 < 0.738, chi_share = 99.95%), while documenting
             all tested atomic chemical pressure deltas (including m_e = 0.30 scalars-only -0.0508
             and m_e = 0.18 Wilson -0.3283).
  S23A-G3: Fixed-Field-Space 5D Villain Magnetic-Sheet Replacement (Deterministic Pre-MC
           Kill Screen):
           - Verifies Sheets.py elementary dual-cube action S_sq, full reduced-ensemble
             density bracket, and exact 2-generator Poisson & covariance identity (< 1e-12);
           - Proves via exact Hubbard-Stratonovich factorization (up to gauge-volume removal) that
             static spatially inhomogeneous tau(z) >= 0 preserves Euclidean transfer-matrix
             reflection positivity, and verifies positivity numerically (< 1e-12) on 1-plaquette,
             shared-link 2-plaquette, and a consistent d^2 = 0 gauge-projected S^2 2-plaquette cell
             complex (d_1 d_0 = 0, d_2 d_1 = 0, continuous gauge shift integrated analytically,
             integer gauge redundancy factored out, truncated sum m in [-8..8] with tail < 1e-50,
             consistent spatial weight V^{1/2});
           - Proves via exact Fourier-basis quantum ED on S^1 that a SINGLE DECOUPLED compact
             fixed-field-space Villain dual rotor gives finite inertia for any positive tau_e > 0
             and decays exponentially as 8 exp(-tau) at large tau (1.54e-21 at tau = 50, resolving
             London.py's core-transition divergence; while diverging as ~1/(32 tau^{3/2}) in the
             harmonic tau -> 0^+ limit), explicitly leaving many-body collective gap closure and the
             macroscopic conversion factor (d tau / d H)^2 open;
           - Evaluates the numerical bulk axial-gauge Peierls-Bogoliubov variational functional
             f_PB(beta, tau; m, kappa) (exact 1/V mode normalization, always reporting true grid
             minimizers m_R_var and kappa_C_var without sign masking) alongside the exact disjoint-
             generator dilute-gas bound f_red <= f_dilute < 0: explicitly demonstrates WHY F_red < 0
             already holds in the dilute Coulomb phase and therefore CANNOT certify screening or a
             nonzero dual mass; treats f_PB honestly as a pre-MC variational heuristic reserving
             true phase, dual-mass, and criticality certification strictly for volume-scaled 5D MC;
           - Verifies universal two-face rank-1 photon pole coupling (G_LL = G_RR to < 1e-14,
             G_LL - G_LR = 4.00e-12 matching O(p^2 H/2) at p = 1e-6) vs massive-core &
             electric-Higgs MUST-FAIL controls.
  S23A-G4: Free-Field Speed-Detuning, Face-Resolved Chirality, & Parameter-Ledger Audit:
           - Compares low-momentum free Dual-London photon dispersion (directly evaluating BOTH the
             actual longitudinal Wronskian W_L(p) = sinh(pH)/p + 2 Y(p) cosh(pH) + p Y(p)^2 sinh(pH)
             and 1/G_LL(p), verifying G_LL(p) = (cosh(pH) + p Y(p) sinh(pH)) / W_L(p) < 1e-13 and
             strictly positive W_L(0) = H + 2 Y(0) > 0 with positive residue R_0 = 1/W_L(0), and
             prescribed tangential light-cone pole p^2 = c_bare^2 khat^2 - omega^2 = 0 vs gapped
             electric-Higgs boundary Wronskian) against continuous-time / discrete-space 5D Wilson
             chiral fermions (verifying +-1 chirality, >99% opposite-face spatial localization at
             u_w ~ +-3.91, nonzero finite-H residual mass 2.80e-4, doubler gap > 3.0, and decreasing
             finite-pitch anisotropy on the tilted (2,-1) free-fermion front scaling the Dirac
             kinetic terms with Wilson Laplacian unscaled): demonstrates 1:1 propagation of
             independent bare speed detuning (dc_dressed / dc_bare = 1.000) with zero dynamical
             attraction, establishing that non-symmetric hardware must count an explicit kinetic-
             speed ratio in its universality ledger (while interacting dressed speeds remain open).
"""

from __future__ import annotations

import json
import math
import os
import time
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, product
from math import isqrt
from pathlib import Path
from typing import Any

for _env_k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_env_k] = "1"

import numpy as np
import scipy.linalg as la
import scipy.special as sp_spec
from scipy.optimize import brentq

import s21a_smooth_conversion_live_vacuum_and_tilted_cones as s21a
import s22a_compact_barrier_defect_screen_and_dual_london as s22a

TIER1_DIR = Path(__file__).resolve().parent


# =============================================================================
# Part 1 (G1): Exact-Rational Strings Closure + Noncompact 2-Form London Audit
# =============================================================================

def _run_strings_rational() -> dict[str, Any]:
    b = F(8, 5)
    pi_lo = F("3.14159265358979")

    def roots(x: F) -> tuple[F, F]:
        n = 10 ** 12
        a_v = isqrt(x.numerator * n * n // x.denominator)
        return F(a_v, n), F(a_v + 1, n)

    def expneglo(x: F, n: int = 13) -> F:
        if n % 2 != 1 or x < 0:
            raise ValueError("expneglo requires odd n and x >= 0")
        z = F(1)
        for k in range(n, 0, -1):
            z = 1 - x * z / k
        return z

    def expneghi(x: F, n: int = 70) -> F:
        if x < 0:
            raise ValueError("expneghi requires x >= 0")
        z = F(1)
        for k in range(n, 0, -1):
            z = 1 + x * z / k
        return 1 / z

    def qtail(x: F) -> F:
        z = F(0)
        for i in range(8, 0, -1):
            z = i / (x + z)
        return expneghi(x * x / 2) / (roots(2 * pi_lo)[0] * (x + z))

    def verify_staggered_crystal(L: int) -> dict[str, Any]:
        m_map = {(0, 1): 0, (2, 3): 0, (0, 2): 1, (0, 3): -1, (1, 2): -1, (1, 3): 1}

        def a_link(x, j):
            return sum(m_map[i, j] * (x[i] % 2) * ((-1) ** sum(x[i + 1 :])) for i in range(j))

        def step(x, k):
            return tuple((xi + (i == k)) % L for i, xi in enumerate(x))

        def fc(x, i, j):
            y = a_link(x, i) + a_link(step(x, i), j) - a_link(step(x, j), i) - a_link(x, j)
            return (y + 2) % 4 - 2

        def charge(x, i, j, k):
            v = [
                fc(step(x, i), j, k),
                -fc(x, j, k),
                -fc(step(x, j), i, k),
                fc(x, i, k),
                fc(step(x, k), i, j),
                -fc(x, i, j),
            ]
            if sorted(map(abs, v)) != [0, 0, 1, 1, 1, 1] or abs(sum(v)) != 4:
                raise ArithmeticError("Staggered crystal failed |n_c|=1 check")
            return sum(v) // 4

        all_flux_ok = True
        all_closed_ok = True
        for x in product(range(L), repeat=4):
            for i, j in m_map:
                if fc(x, i, j) != m_map[i, j] * ((-1) ** sum(x)):
                    all_flux_ok = False
            d_list = []
            for i in range(4):
                jk = [j for j in range(4) if j != i]
                d_list.append(((-1) ** i) * (charge(step(x, i), *jk) - charge(x, *jk)))
            if sum(d_list) != 0:
                all_closed_ok = False
        return {"L": L, "n_cubes": 4 * (L ** 4), "all_flux_match": all_flux_ok, "all_dual_strings_closed": all_closed_ok}

    crystals = [verify_staggered_crystal(2), verify_staggered_crystal(6)]

    # Exact rational 4-moment Maxwell bound (m1..m4 = 4, 36, 352, 3668)
    a_m = F(9)
    c_m = F(88) - a_m * a_m
    d_m = (F(917) - 2 * a_m * 88 + a_m ** 3) / c_m
    g_m = a_m * d_m - c_m
    l_g, h_g = roots(g_m)
    h2_lb = 16 * ((d_m + l_g) ** 2) / (g_m * (a_m + d_m + 2 * h_g))
    v_rot = F("3.899") / 6
    diag_rot = h2_lb / (2 * b)
    corr_rot = (b * b / 4) / (100 * diag_rot - v_rot)
    rotor_pivots_pos = bool(100 * diag_rot - v_rot > 0)
    piv = None
    for k in range(-9, 10):
        p_val = k * k * diag_rot + b - v_rot - (corr_rot if abs(k) == 9 else 0)
        if piv is not None:
            p_val -= b * b / (4 * piv)
        if p_val <= 0:
            rotor_pivots_pos = False
            break
        piv = p_val
    B_maxw = 6 * v_rot

    def loss_f(d_f: F) -> F:
        m_v = d_f * d_f + 4
        var_v = 8 * d_f * d_f + 6
        z_v = (d_f + 4) ** 2
        y_v = m_v - var_v / (z_v - m_v)
        p_v = (m_v - y_v) / (z_v - y_v)
        return 2 * ((1 - p_v) * roots(y_v)[1] + p_v * (d_f + 4) - d_f)

    def gain_g(d_f: F, x_f: F) -> F:
        # Exact uniform gauge-independent Slater-rotation lower bound for the 4-spin half-filled
        # Wilson fermion in the atomic-relative energy convention e_raw + 2d (subtracting the
        # atomic ground energy -2d per site):
        # Rotating the atomic state by exp(-x B_0 X) shifts the per-site fermion energy by
        #   Delta E_ferm / V = (1/V) sum_sigma [2 d sin^2(x sigma) - sigma sin(2 x sigma)]
        #                    <= 2 d x^2 (sum sigma^2 / V) - 2 x (sum sigma^2 / V) + (4/3) x^3 (sum sigma^4 / V),
        # since sin^2(u) <= u^2, sin(2u) >= 2u - (4/3) u^3 (u >= 0), and bipartiteness removes W.
        # For any U(1) link field on periodic even L >= 6, X = sum_mu gamma_mu D_mu satisfies
        #   X^2 = S I_4 + sum_{mu < nu} gamma_mu gamma_nu [D_mu, D_nu],
        #   (1/(4V)) Tr(X^2) = 2  =>  (1/V) sum_sigma sigma^2 = (1/(2V)) Tr(X^2) = 4,
        #   (1/(4V)) Tr(X^4) = (1/V)||S||_F^2 + sum_{mu<nu} (1/V)||[D_mu, D_nu]||_F^2
        #                    = (4 + 8/16) + sum_{24 bent corners} (1/4) sin^2(Phi_p / 2)
        #                    <= 4 + 1/2 + 24/4 = 10.5  =>  (1/V) sum_sigma sigma^4 = (1/(2V)) Tr(X^4) <= 21.
        # Hence (4/3) * 21 = 28 gives the uniform gauge-independent cubic penalty -28 x^3;
        # the last term -2(x^2 + 64 x^4)/b is the S22A gauge-kinetic electric derivative cost.
        return 8 * x_f - 8 * d_f * x_f * x_f - 28 * (x_f ** 3) - 2 * (x_f * x_f + 64 * (x_f ** 4)) / b

    # Independent finite-lattice (periodic L = 6, V = 1296 sites) numerical verification of the
    # exact fourth-moment identity (1/V) sum sigma^4 = 9 + (2/V) sum_{x, mu<nu} sin^2(Phi_{mu,nu}/2) <= 21
    # directly from the matrix entries of S = sum_mu D_mu^2 and A_{mu,nu} = [D_mu, D_nu].
    def _verify_wilson_4th_moment_L6() -> dict[str, Any]:
        L6 = 6
        rng_m = np.random.default_rng(2301)
        configs = {}
        # (a) flat U = 1
        configs["flat_U1"] = np.ones((4, L6, L6, L6, L6), dtype=complex)
        # (b) random U(1) links
        configs["random_U1"] = np.exp(1j * rng_m.uniform(-math.pi, math.pi, size=(4, L6, L6, L6, L6)))
        # (c) staggered pi/2-flux crystal (exact link phases from verify_staggered_crystal)
        m_map = {(0, 1): 0, (2, 3): 0, (0, 2): 1, (0, 3): -1, (1, 2): -1, (1, 3): 1}
        U_stag = np.ones((4, L6, L6, L6, L6), dtype=complex)
        for x0, x1, x2, x3 in product(range(L6), repeat=4):
            xs = (x0, x1, x2, x3)
            for j in range(4):
                ang = sum(m_map[i, j] * (xs[i] % 2) * ((-1) ** sum(xs[i + 1 :])) for i in range(j))
                U_stag[j, x0, x1, x2, x3] = np.exp(1j * 0.5 * math.pi * ang)
        configs["staggered_pi_over_2"] = U_stag
        # (d) uniform pi-flux on all 6 planes: A_j(x) = pi * sum_{i < j} x_i (mod 2)
        U_pi = np.ones((4, L6, L6, L6, L6), dtype=complex)
        grid = np.indices((L6, L6, L6, L6))
        for j in range(1, 4):
            U_pi[j] = np.exp(1j * math.pi * (np.sum(grid[:j], axis=0) % 2))
        configs["uniform_pi_flux"] = U_pi

        res = {}
        for name, U in configs.items():
            # Direct matrix-entry row-norm squared of S = sum_mu D_mu^2 (on-site + 8 straight 2-step hops)
            # On-site S_{x,x} = sum_mu (1/4)(|U_mu(x)|^2 + |U_mu(x-mu)|^2)
            S_diag = sum(0.25 * (np.abs(U[mu]) ** 2 + np.abs(np.roll(U[mu], 1, axis=mu)) ** 2) for mu in range(4))
            tr_X2_over_2V = float(2.0 * np.mean(S_diag))
            S_fro2_per_site = float(np.mean(np.abs(S_diag) ** 2))
            for mu in range(4):
                # +2 mu hop: -(1/4) U_mu(x) U_mu(x+mu); -2 mu hop: -(1/4) U_mu*(x-mu) U_mu*(x-2mu)
                hop_p2 = -0.25 * U[mu] * np.roll(U[mu], -1, axis=mu)
                hop_m2 = -0.25 * np.conj(np.roll(U[mu], 1, axis=mu)) * np.conj(np.roll(U[mu], 2, axis=mu))
                S_fro2_per_site += float(np.mean(np.abs(hop_p2) ** 2 + np.abs(hop_m2) ** 2))
            # Direct matrix-entry row-norm squared of A_{mu,nu} = [D_mu, D_nu] across all 6 planes x 4 corners
            A_fro2_per_site = 0.0
            plaq_sin2_sum = 0.0
            for mu, nu in combinations(range(4), 2):
                # (+mu, +nu): -1/4 (U_mu(x) U_nu(x+mu) - U_nu(x) U_mu(x+nu))
                c_pp = -0.25 * (U[mu] * np.roll(U[nu], -1, axis=mu) - U[nu] * np.roll(U[mu], -1, axis=nu))
                # (+mu, -nu): +1/4 (U_mu(x) U_nu*(x+mu-nu) - U_nu*(x-nu) U_mu(x-nu))
                c_pm = 0.25 * (
                    U[mu] * np.conj(np.roll(np.roll(U[nu], -1, axis=mu), 1, axis=nu))
                    - np.conj(np.roll(U[nu], 1, axis=nu)) * np.roll(U[mu], 1, axis=nu)
                )
                # (-mu, +nu): +1/4 (U_mu*(x-mu) U_nu(x-mu) - U_nu(x) U_mu*(x-mu+nu))
                c_mp = 0.25 * (
                    np.conj(np.roll(U[mu], 1, axis=mu)) * np.roll(U[nu], 1, axis=mu)
                    - U[nu] * np.conj(np.roll(np.roll(U[mu], 1, axis=mu), -1, axis=nu))
                )
                # (-mu, -nu): -1/4 (U_mu*(x-mu) U_nu*(x-mu-nu) - U_nu*(x-nu) U_mu*(x-mu-nu))
                c_mm = -0.25 * (
                    np.conj(np.roll(U[mu], 1, axis=mu)) * np.conj(np.roll(np.roll(U[nu], 1, axis=mu), 1, axis=nu))
                    - np.conj(np.roll(U[nu], 1, axis=nu)) * np.conj(np.roll(np.roll(U[mu], 1, axis=mu), 1, axis=nu))
                )
                A_fro2_per_site += float(
                    np.mean(np.abs(c_pp) ** 2 + np.abs(c_pm) ** 2 + np.abs(c_mp) ** 2 + np.abs(c_mm) ** 2)
                )
                # Plaquette flux U_p = U_mu(x) U_nu(x+mu) U_mu*(x+nu) U_nu*(x)
                Up = U[mu] * np.roll(U[nu], -1, axis=mu) * np.conj(np.roll(U[mu], -1, axis=nu)) * np.conj(U[nu])
                plaq_sin2_sum += float(np.mean(0.5 * (1.0 - Up.real)))  # sin^2(Phi/2) = (1 - cos Phi)/2
            tr_X4_over_4V = S_fro2_per_site + A_fro2_per_site
            sum_sig4_over_V = 2.0 * tr_X4_over_4V
            formula_val = 9.0 + 2.0 * plaq_sin2_sum
            res[name] = {
                "sum_sigma2_over_V": tr_X2_over_2V,
                "tr_X4_over_4V": tr_X4_over_4V,
                "sum_sigma4_over_V": sum_sig4_over_V,
                "closed_plaquette_formula": formula_val,
                "formula_abs_err": abs(sum_sig4_over_V - formula_val),
            }
        return res

    wilson_4th_moment_L6 = _verify_wilson_4th_moment_L6()

    d0, d1 = F(39, 8), F(25, 8)
    g0, g1 = gain_g(d0, F("0.088")), gain_g(d1, F("0.12"))
    f0, f1 = loss_f(d0), loss_f(d1)

    trials = {}
    gauge_delta_lb = F(0)
    joint_delta_lb = F(0)
    e_ext_m428_ub = F(0)
    for r_s, t_s in (("-5.5", ".66"), ("-5.1", ".67"), ("-4.28", ".70")):
        r_f, t_f = F(r_s), F(t_s)
        x_q = pi_lo / (2 * t_f)
        hit = 4 * qtail(x_q) + 4 * qtail(3 * x_q) + 4 * qtail(2 * x_q)
        dbl = 4 * qtail(3 * x_q) + 2 * qtail(2 * x_q) + 6 * qtail(5 * x_q) + 20 * qtail(3 * x_q / roots(F(2))[1])
        E_k = 3 / (2 * b * t_f * t_f) + b * (6 - 2 * expneglo(t_f * t_f / 2))
        u_ub = E_k + 4 * ((r_f + 2) * (1 - hit) + (4 * r_f + 32) * dbl)
        rec = {
            "rho": float(r_f),
            "t": float(t_f),
            "wrap_prob_ub": float(hit),
            "double_occ_ub": float(dbl),
            "E_g_ub": float(u_ub),
        }
        if r_s == "-4.28":
            e_ext_m428_ub = u_ub - g0
            rec["e_ext_ub"] = float(e_ext_m428_ub)
        else:
            A_r = -(r_f + 2)
            p_g = (B_maxw - u_ub) / (4 * A_r)
            p_j = (B_maxw - u_ub + (g0 - f0 if r_s == "-5.5" else g1 - f1)) / (4 * A_r)
            rec["P1_gauge_lb"] = float(p_g)
            rec["P1_joint_lb"] = float(p_j)
            if r_s == "-5.1":
                gauge_delta_lb = 4 * F(".4") * p_g
                joint_delta_lb = gauge_delta_lb + g0 - f1
        trials[r_s] = rec

    tol = F(".001")
    A_cap = F("2.28")
    W_c = B_maxw - tol - f1
    U_c = f1 - g0 + 2 * tol
    lam_max_ub = A_cap * U_c / (W_c + U_c)
    lam04_cond_delta = F(".4") * W_c / (A_cap - F(".4")) + g0 - f1
    K_mass = (d0 - d1) * (g0 - loss_f(F(11))) / (11 - d0)
    p2_ext_ub = (tol + f0 - B_maxw + 4 * A_cap) / (4 * (F(32) - 4 * (2 + A_cap) + A_cap))
    lam_min_lb = (K_mass - 2 * tol) / (4 * (1 + 3 * p2_ext_ub))

    return {
        "energy_convention": "Atomic-relative per-site ground energy e(rho, d) = e_raw + 2d, subtracting the atomic ground energy -2d per site for the 4-spin half-filled Wilson fermion (d = 4 + 0.875*(1 - 2s)).",
        "staggered_crystals": crystals,
        "uniform_h2_lb": float(h2_lb),
        "maxwell_B_lb": float(B_maxw),
        "rotor_pivots_positive": rotor_pivots_pos,
        "wilson_bounds": {"G0": float(g0), "G1": float(g1), "F0": float(f0), "F1": float(f1)},
        "wilson_4th_moment_derivation_L6": wilson_4th_moment_L6,
        "trials": trials,
        "endpoint_pressure_S22A_window": {
            "pure_gauge_Delta_lb": float(gauge_delta_lb),
            "joint_Delta_lb": float(joint_delta_lb),
            "ratio_to_PI_LOAD": float(joint_delta_lb) / s21a.PI_LOAD,
        },
        "zero_offset_recentering_necessary_bounds": {
            "tol": float(tol),
            "e_ext_m4p28_ub": float(e_ext_m428_ub),
            "lambda_min_lb": float(lam_min_lb),
            "lambda_max_ub": float(lam_max_ub),
            "lambda_0p4_cond_Delta_lb": float(lam04_cond_delta),
            "P1_joint_core_lb": float(W_c / (4 * A_cap)),
            "P2_exterior_ub": float(p2_ext_ub),
        },
    }


def _run_london_2form() -> dict[str, Any]:
    def masses(N: int, H: float, offset: float, m0: float, me: float, law: str, b: float = 1.0):
        x = np.arange(N) - 0.5 * (N - 1) + offset

        def get(xv):
            s = 0.5 * (np.tanh((xv + 0.5 * H) / b) - np.tanh((xv - 0.5 * H) / b))
            t2 = m0 ** 2 + (me ** 2 - m0 ** 2) * (np.maximum(0.0, 1.0 - 2.0 * s) ** 4)
            return s, t2

        s, t2 = get(x)
        u = np.roll(t2, -1)
        if law == "arithmetic":
            r2 = 0.5 * (t2 + u)
        elif law == "geometric":
            r2 = np.sqrt(t2 * u)
        elif law == "harmonic":
            r2 = 2.0 * t2 * u / (t2 + u)
        elif law == "midpoint":
            r2 = get(x + 0.5)[1]
        else:
            raise ValueError(law)
        return np.sqrt(t2), np.sqrt(r2), s

    def ops_2f(t: np.ndarray, r: np.ndarray):
        I_n = np.eye(len(t))
        D = np.roll(I_n, 1, axis=1) - I_n
        K_m = r[:, None] * D / t[None, :]
        return D, D.T @ D + np.diag(t * t), np.diag(r * r) + K_m @ K_m.T

    # 1. Exact 10-component vs 6-component determinant, canonical 6N Hamiltonian & Fisher metric
    n_c = 9
    I_c = np.eye(n_c)
    p_c = 0.7
    rng = np.random.default_rng(44)
    t_c, r_c = 0.21 + rng.random((2, n_c))
    T_c, R_c = np.diag(t_c * t_c), np.diag(r_c * r_c)
    D_c, L0_c, L1_c = ops_2f(t_c, r_c)
    B_c = np.block([[D_c.T @ D_c + T_c, -p_c * D_c.T], [-p_c * D_c, R_c + p_c * p_c * I_c]])
    lg = lambda M: float(np.linalg.slogdet(M)[1])
    det_diff = abs((3.0 * (lg(L0_c + p_c * p_c * I_c) + lg(B_c)) + lg(R_c)) - 3.0 * lg(T_c) - lg(R_c) - 3.0 * (lg(L0_c + p_c * p_c * I_c) + lg(L1_c + p_c * p_c * I_c)))

    def deriv(j_deg: int) -> np.ndarray:
        src = list(combinations(range(4), j_deg))
        tgt = list(combinations(range(4), j_deg + 1))
        W_d = np.zeros((n_c * len(tgt), n_c * len(src)))
        for k_i, comb in enumerate(tgt):
            for a_i, ix in enumerate(comb):
                l_i = src.index(comb[:a_i] + comb[a_i + 1 :])
                if ix in (0, 3):
                    W_d[k_i * n_c : (k_i + 1) * n_c, l_i * n_c : (l_i + 1) * n_c] = ((-1) ** a_i) * (p_c * I_c if ix == 0 else D_c)
        return W_d

    m1_v = np.r_[t_c, t_c, t_c, r_c]
    m2_v = np.r_[t_c, t_c, r_c, t_c, r_c, r_c]
    U_d, V_d = deriv(1), deriv(2)
    A_h = np.eye(6 * n_c) + (U_d / (m1_v ** 2)) @ U_d.T
    C_h = V_d.T @ V_d + np.diag(m2_v * m2_v)
    L_ch = np.linalg.cholesky(A_h)
    full_e = np.linalg.eigvalsh(L_ch.T @ C_h @ L_ch)
    red_e = np.repeat(np.sort(np.r_[np.linalg.eigvalsh(L0_c), np.linalg.eigvalsh(L1_c)] + p_c * p_c), 3)
    canon_res = float(np.max(np.abs(full_e - red_e)))
    div_curl_err = float(la.norm(V_d @ U_d))

    # Riccati & quantum Fisher metric check
    d0_v = np.linspace(0.1, 0.5, n_c)

    def ground_G(xv: float):
        rx = r_c * np.exp(xv * d0_v)
        _, _, B_x = ops_2f(t_c, rx)
        ev_x, Z_x = la.eigh(B_x + p_c * p_c * I_c)
        G_x = rx[:, None] * ((Z_x / np.sqrt(ev_x)) @ Z_x.T) * rx
        A_x = I_c + np.diag(p_c * p_c / (rx ** 2)) + (D_c / (t_c ** 2)) @ D_c.T
        return G_x, float(la.norm(G_x @ A_x @ G_x - np.diag(rx * rx)))

    G0, riccati_err = ground_G(0.0)
    h_f = 3e-4
    GP, _ = ground_G(h_f)
    GM, _ = ground_G(-h_f)
    W_f = la.solve(G0, (GP - GM) / (2.0 * h_f))
    g_exact = float(np.trace(W_f @ W_f) / 8.0)
    g_fid = float((lg(0.5 * (GP + GM)) - 0.5 * (lg(GP) + lg(GM))) / (4.0 * h_f * h_f))

    # 2. UV tension & harmonic adiabatic inertia scan
    @lru_cache(None)
    def k3_meas(L: int):
        u_k = 4.0 * np.sin(math.pi * np.arange(L) / L) ** 2
        y_k, cnt = np.unique(np.round(sum(np.ix_(u_k, u_k, u_k)), 12), return_counts=True)
        return y_k, cnt / cnt.sum()

    def zero_sum(ev_a: np.ndarray, y_k: np.ndarray) -> np.ndarray:
        return np.sqrt(np.maximum(ev_a[None, :] + y_k[:, None], 0.0)).sum(axis=1)

    def eval_2form_wall(m0: float, law: str, H: float = 8.0, L: int = 16, N: int = 48, dh: float = 1e-5) -> dict[str, Any]:
        t, r, s = masses(N, H, 0.0, m0, 0.25, law)
        _, L0, L1 = ops_2f(t, r)
        l0, l1 = np.linalg.eigvalsh(L0), np.linalg.eigvalsh(L1)
        y_k, w_k = k3_meas(L)
        lflat = 4.0 * np.sin(math.pi * np.arange(N) / N) ** 2
        interp = s.mean() * zero_sum(lflat + m0 * m0, y_k) + (1.0 - s.mean()) * zero_sum(lflat + 0.0625, y_k)
        six_sc = float(3.0 * w_k @ (zero_sum(l0, y_k) - interp))
        tot_T = float(1.5 * w_k @ (zero_sum(l0, y_k) + zero_sum(l1, y_k) - 2.0 * interp))
        tp, rp, _ = masses(N, H + dh, 0.0, m0, 0.25, law)
        tm, rm, _ = masses(N, H - dh, 0.0, m0, 0.25, law)
        dr = (rp - rm) / (2.0 * dh)
        Lp = ops_2f(tp, rp)[2]
        Lm = ops_2f(tm, rm)[2]
        ev1, Z1 = la.eigh(L1)
        dL = Z1.T @ ((Lp - Lm) / (2.0 * dh)) @ Z1
        Y_m = Z1.T @ np.diag(dr / r) @ Z1
        inert = 0.0
        metric = 0.0
        for p2, wt in zip(y_k, w_k):
            if p2 < 1.0:
                continue
            om = np.sqrt(ev1 + p2)
            sums = om[:, None] + om[None, :]
            A_m = (sums * Y_m - dL / sums) / np.sqrt(om[:, None] * om[None, :])
            inert += float(wt * np.sum(A_m * A_m / sums) / 4.0)
            metric += float(wt * np.sum(A_m * A_m) / 8.0)
        return {
            "m0": m0,
            "law": law,
            "H": H,
            "tension": tot_T,
            "six_scalar": six_sc,
            "max_omega1_k0": float(math.sqrt(l1.max())),
            "metric": metric,
            "singlet_inertia_khat_ge_1": inert,
        }

    bond_rules_scan = [
        eval_2form_wall(m0, law)
        for m0 in (1e-2, 1e-3, 1e-4, 1e-5)
        for law in ("arithmetic", "geometric", "harmonic", "midpoint")
    ]
    # Center the harmonic onset scan on the exact H_* where 1 - 2 s(x = 4.5; H_*) = 0
    # (so 1 - 2 s vanishes identically at H_*, rather than stalling at 1 - tanh(9) ~ 3.05e-8):
    H_onset_exact = float(brentq(lambda hv: 1.0 - (math.tanh(4.5 + 0.5 * hv) - math.tanh(4.5 - 0.5 * hv)), 9.0, 9.0 + 1e-4))
    onset_inertia_divergence = [
        eval_2form_wall(m0, "harmonic", H=H_onset_exact - 2.0 * math.sqrt(m0 / 0.25), dh=1e-5 * math.sqrt(m0 / 0.25))
        for m0 in (1e-3, 1e-4, 1e-5, 1e-6, 1e-7)
    ]

    # 3. Compact-(B,C) isolated ribbon character control (H = 8, J = 0.4, Z_17 check)
    J_rib = 0.4
    H_rib = 8
    n_ch = np.arange(0, 18)
    f_ch = (sp_spec.iv(n_ch, J_rib) / sp_spec.iv(0, J_rib)) ** (4 * H_rib)
    c_ch = (sp_spec.iv(n_ch, J_rib) / sp_spec.iv(0, J_rib)) ** 6
    N_zn = 17
    th_zn = np.arange(N_zn) * 2.0 * math.pi / N_zn
    l_zn = min(range(N_zn), key=lambda i: abs(th_zn[i] - 0.79))
    W_zn = np.exp(J_rib * np.cos(th_zn[:, None] - th_zn)) / N_zn
    W_zn /= W_zn[0].sum()
    direct_zn = float(np.linalg.matrix_power(W_zn, 4 * H_rib)[0, l_zn] * N_zn)
    exp_zn = float((np.fft.fft(W_zn[0]).real ** (4 * H_rib)) @ np.cos(th_zn * l_zn))

    return {
        "determinant_reduction_err": det_diff,
        "canonical_6N_hamiltonian_err": canon_res,
        "div_curl_err": div_curl_err,
        "riccati_err": riccati_err,
        "fisher_exact_vs_fid": {"exact": g_exact, "fidelity": g_fid, "abs_err": abs(g_exact - g_fid)},
        "bond_rules_scan_H8": bond_rules_scan,
        "harmonic_onset_inertia_divergence": onset_inertia_divergence,
        "compact_ribbon_H8_J0p4": {
            "first_cosine_2t4H": float(2.0 * f_ch[1]),
            "closed_cube_2t6": float(2.0 * c_ch[1]),
            "Z17_character_residual": abs(direct_zn - exp_zn),
        },
    }


def run_g1() -> dict[str, Any]:
    st = _run_strings_rational()
    ln = _run_london_2form()
    arith_m5 = [r for r in ln["bond_rules_scan_H8"] if r["law"] == "arithmetic" and r["m0"] == 1e-5][0]
    geom_m5 = [r for r in ln["bond_rules_scan_H8"] if r["law"] == "geometric" and r["m0"] == 1e-5][0]
    harm_m5 = [r for r in ln["bond_rules_scan_H8"] if r["law"] == "harmonic" and r["m0"] == 1e-5][0]

    w4m = st["wilson_4th_moment_derivation_L6"]
    checks = {
        "strings_staggered_crystals_verified": all(c["all_flux_match"] and c["all_dual_strings_closed"] for c in st["staggered_crystals"]),
        "strings_wilson_4th_moment_28x3_bound_verified": (
            all(
                abs(r["sum_sigma2_over_V"] - 4.0) < 1e-12
                and r["sum_sigma4_over_V"] <= 21.0 + 1e-12
                and r["formula_abs_err"] < 1e-12
                for r in w4m.values()
            )
            and abs(w4m["uniform_pi_flux"]["sum_sigma4_over_V"] - 21.0) < 1e-12
            and abs(w4m["flat_U1"]["sum_sigma4_over_V"] - 9.0) < 1e-12
        ),
        "strings_closes_S22A_lambda_0p4_pressure": (
            st["rotor_pivots_positive"]
            and st["endpoint_pressure_S22A_window"]["joint_Delta_lb"] > 0.269
            and st["zero_offset_recentering_necessary_bounds"]["lambda_max_ub"] < 0.384779
            and st["zero_offset_recentering_necessary_bounds"]["lambda_min_lb"] > 0.007556
        ),
        "london_determinant_and_canonical_exact": (
            ln["determinant_reduction_err"] < 1e-12
            and ln["canonical_6N_hamiltonian_err"] < 1e-12
            and ln["div_curl_err"] < 1e-14
            and ln["riccati_err"] < 1e-12
            and ln["fisher_exact_vs_fid"]["abs_err"] < 1e-7
        ),
        "london_uv_blowup_and_harmonic_inertia_divergence": (
            arith_m5["tension"] > 1e4
            and geom_m5["tension"] > 200.0
            and abs(harm_m5["tension"] + 0.06154) < 1e-3
            and ln["harmonic_onset_inertia_divergence"][0]["singlet_inertia_khat_ge_1"] > 20.0
            and ln["harmonic_onset_inertia_divergence"][-1]["singlet_inertia_khat_ge_1"] > 2e5
        ),
        "compact_ribbon_exponential_suppression_verified": (
            ln["compact_ribbon_H8_J0p4"]["first_cosine_2t4H"] < 1e-22
            and ln["compact_ribbon_H8_J0p4"]["Z17_character_residual"] < 1e-14
        ),
    }
    return {
        "strings_4d_rational_closure": st,
        "london_noncompact_2form_obstruction": ln,
        "checks": checks,
        "PASS": all(checks.values()),
        "physics_scope_note": (
            "Closes two prior active-track shortcuts rigorously: (1) in full shared-plaquette 4D "
            "space under the atomic-relative Wilson energy convention e_raw + 2d (subtracting the "
            "atomic ground energy -2d per site) — with the uniform gauge-independent 4th-moment bound "
            "Tr(X^4)/(4V) <= 10.5 (sum sigma^4/V <= 21 => 28 x^3 cubic Slater penalty) explicitly "
            "derived and verified on periodic L = 6 — exact rational arithmetic proves the unbalanced "
            "S22A H_def window [-5.5, -5.1] forces a joint bulk pressure jump >= +0.26976 (> 947x the "
            "0.00028466 load) and restricts zero-offset recentering to the outward-rounded necessary "
            "interval 0.007556 < lambda < 0.384779; (2) a literal noncompact massive 2-form lattice "
            "encounters a rank-jump singularity as m_0 -> 0 (UV blowup +11,319 arith and +211.5 geom; "
            "midpoint approaches an excessive finite tension ~2.272 over the scanned range; harmonic "
            "bond averaging keeps UV tension finite at -0.0615 but exhibits ~1/m_0 adiabatic inertia "
            "growth 24.5 -> 247,289 across the exact onset H_* where 1 - 2s(4.5; H_*) = 0). A fixed-"
            "field-space compact/Villain law avoids the rank jump."
        ),
    }


# =============================================================================
# Part 2 (G2): Actual Matter-Pitch Nonlocal Vacuum Pinning + Scale Separation
# =============================================================================

@lru_cache(None)
def _sea_params(N: int, L: int):
    q = (np.arange(L) + 0.5) * 2.0 * math.pi / L
    u = (1.0 - np.cos(q))[: L // 2]
    iz = np.array(np.meshgrid(u, u, u)).reshape(3, -1)
    v, c = np.unique(np.sort(iz, axis=0).T, axis=0, return_counts=True)
    sk = v.sum(1)
    p2 = (v * (2.0 - v)).sum(1)
    w = c / c.sum()
    T_s = np.roll(np.eye(N), 1, axis=1)
    T_s[-1, 0] = -1.0
    qn = math.pi * (np.arange(N) + 0.5) / N
    return T_s, sk, p2, w, 4.0 * np.sin(qn) ** 2


def _eval_nonlocal_sea(s: np.ndarray, me: float, L: int, include_W: bool, local: bool = False):
    n = len(s)
    T_s, sk, p2, w, kn = _sea_params(n, L)
    mass2 = me * me
    I_n = np.eye(n)
    d = np.maximum(0.0, 1.0 - 2.0 * s)
    r = mass2 * (d ** 4)
    dr = -8.0 * mass2 * (d ** 3)
    ddr = 48.0 * mass2 * (d ** 2)

    def scalar_bulk(rv: float) -> float:
        return float(3.0 * w @ np.sqrt(2.0 * sk[:, None] + kn + rv).mean(axis=1))

    E0, E1 = scalar_bulk(mass2), scalar_bulk(0.0)
    if local:
        b = np.sqrt(2.0 * sk[:, None, None] + kn[None, :, None] + r)
        E = float(3.0 * w @ b.mean(1).sum(1))
        der = 1.5 * w @ (1.0 / b).mean(1)
        hh = np.diag(-0.75 * w @ (1.0 / (b ** 3)).mean(1))
    else:
        M = 2.0 * I_n - T_s - T_s.T + np.diag(r)
        z_ev, U = la.eigh(M)
        b = np.sqrt(z_ev + 2.0 * sk[:, None])
        E = float(3.0 * w @ b.sum(1))
        der = (U ** 2) @ (1.5 * w @ (1.0 / b))
        cross = b[:, :, None] * b[:, None, :] * (b[:, :, None] + b[:, None, :])
        J_m = -1.5 * w @ ((1.0 / cross).reshape(len(w), -1))
        D_m = (U[:, :, None] * U[:, None, :]).reshape(n, -1)
        hh = (D_m * J_m) @ D_m.T

    V = E - E0 * n + (E0 - E1) * float(s.sum())
    g = der * dr + (E0 - E1)
    H = hh * dr[:, None] * dr[None, :] + np.diag(ddr * der)
    sides = np.array([E0, E1])
    if not include_W:
        return V, g, H, sides

    m_w = 0.875 * (1.0 - 2.0 * s)
    for t_k, z_k, wt in zip(sk, p2, w):
        def unif_w(mv: float) -> float:
            dv = 1.0 + t_k + mv
            return float(-2.0 * np.sqrt(z_k + (dv - 1.0) ** 2 + dv * kn).mean())

        f0, f1 = unif_w(0.875), unif_w(-0.875)
        sides += wt * np.array([f0, f1])
        if not local:
            M_w = np.diag(1.0 + t_k + m_w) - T_s
            ev_w, U_w = la.eigh(M_w.T @ M_w)
            b_w = np.sqrt(z_k + ev_w)
            R_w = M_w @ U_w
            en_w = float(-2.0 * b_w.sum())
            der_w = -2.0 * np.sum(R_w * U_w / b_w, axis=1)
            D_w = (R_w[:, :, None] * U_w[:, None, :] + U_w[:, :, None] * R_w[:, None, :]).reshape(n, -1)
            J_w = (b_w[:, None] * b_w[None, :] * (b_w[:, None] + b_w[None, :])).ravel()
            hh_w = (D_w / J_w) @ D_w.T - 2.0 * np.diag((U_w ** 2) @ (1.0 / b_w))
        else:
            d_w = 1.0 + t_k + m_w[:, None]
            b_w = np.sqrt(z_k + (d_w - 1.0) ** 2 + d_w * kn)
            en_w = float(-2.0 * b_w.mean(1).sum())
            x_w = d_w - 1.0 + 0.5 * kn
            der_w = -2.0 * (x_w / b_w).mean(1)
            hh_w = np.diag(-2.0 * ((b_w * b_w - x_w * x_w) / (b_w ** 3)).mean(1))
        V += float(wt * (en_w - n * f0 + (f0 - f1) * float(s.sum())))
        g += wt * (-1.75 * der_w + f0 - f1)
        H += wt * (1.75 ** 2) * hh_w
    return V, g, H, sides


def _solve_sea_wall(
    me: float,
    b_val: float = 1.0,
    N: int = 40,
    L: int = 8,
    j: int = 15,
    include_W: bool = True,
    local: bool = False,
    reg: str = "bond",
    mode: str = "point",
    H0: float | None = None,
    phi_init: np.ndarray | None = None,
    return_phi: bool = False,
) -> dict[str, Any]:
    if mode == "cell" and (reg != "bond" or j % 2 != 1):
        raise ValueError("cell mode requires bond registry with odd j")
    n = N * j + int(reg == "site")
    x = (np.arange(n) - 0.5 * (n - 1)) / j
    dt = 1.0 / j
    tf = 0.1996036
    tg = 0.75 * b_val * tf
    t_arr = np.array([tg, tg, 1.0])
    p0, v_rel, mu_rel = s21a.PI_LOAD, s21a.V_REL, s21a.MU_REL
    if phi_init is not None:
        phi = phi_init.copy()
    else:
        H_init = H0 if H0 is not None else max(8.0, 4.0 * b_val + 4.0)
        h_init = np.array([np.tanh((x + 0.5 * H_init) / b_val), np.tanh((x - 0.5 * H_init) / b_val)])
        phi = np.vstack((h_init, -0.5 * v_rel * np.sin(0.5 * math.pi * h_init).sum(0)))
    phi[:, 0] = [-1.0, -1.0, v_rel]
    phi[:, -1] = [1.0, 1.0, -v_rel]
    free = np.arange(3 * n).reshape(3, -1)[:, 1:-1].ravel()
    im = np.repeat((t_arr * dt) ** -0.5, n - 2)
    lap = np.diff(np.eye(n), axis=0)
    lap = lap.T @ lap / (dt * dt)
    ii = np.arange(n)
    C_cell = np.repeat(np.eye(N), j, axis=1) / j if mode == "cell" else None

    if reg == "mean":
        shifts = list(range(j))
    elif reg == "site":
        shifts = [0]
    elif reg == "bond" and j % 2 == 1:
        shifts = [(j - 1) // 2]
    else:
        raise ValueError("Invalid registry/j combination")
    weight = float(j) / len(shifts)

    def calc(Q: np.ndarray):
        h = Q[:2]
        z = 0.5 * math.pi
        y = np.sin(h * z)
        d = z * np.cos(h * z)
        dd = -z * z * y
        s = 0.5 * (1.0 - y.prod(0))
        J_r = Q[2] + 0.5 * v_rel * y.sum(0)
        r_vec = np.vstack((0.5 * v_rel * d, np.ones(n)))
        B_vec = np.vstack((-0.5 * d * y[::-1], np.zeros(n)))
        E_bare = (
            0.5 * float(np.sum(t_arr[:, None] * Q * (Q @ lap)))
            + 0.5 * (tg / (b_val * b_val)) * float(np.sum((h * h - 1.0) ** 2))
            + 0.5 * (mu_rel ** 2) * float(J_r @ J_r)
            + p0 * float(s.sum())
        )
        g = t_arr[:, None] * (Q @ lap) + (mu_rel ** 2) * J_r * r_vec
        g[:2] += (2.0 * tg / (b_val * b_val)) * h * (h * h - 1.0)
        H_mat = np.kron(np.diag(t_arr), lap)
        GV = np.full(n, p0)
        HV = np.zeros((n, n))
        ev_tot = 0.0
        ends = np.zeros(2)
        for sh in shifts:
            row = slice(sh, N * j, j)
            if mode == "cell":
                e_v, b_v, Hs, ends = _eval_nonlocal_sea(C_cell @ s, me, L, include_W, local)
                GV += weight * (C_cell.T @ b_v)
                HV += weight * ((C_cell.T @ Hs) @ C_cell)
            else:
                e_v, b_v, Hs, ends = _eval_nonlocal_sea(s[row], me, L, include_W, local)
                GV[row] += weight * b_v
                HV[row, row] += weight * Hs
                if mode == "bulk":
                    slope = float(ends[1] - ends[0] - 3.5 * include_W)
                    e_v += slope * float(s[row].sum() - s.sum() / j)
                    GV[row] += weight * slope
                    GV -= weight * slope / j
            ev_tot += weight * e_v
        g += B_vec * GV
        for f_i in range(3):
            for h_i in range(3):
                blk = H_mat[f_i * n : (f_i + 1) * n, h_i * n : (h_i + 1) * n]
                if f_i < 2 and h_i < 2:
                    blk += B_vec[f_i, :, None] * HV * B_vec[h_i, None, :]
                    if f_i == h_i:
                        blk[ii, ii] += (2.0 * tg / (b_val * b_val)) * (3.0 * h[f_i] ** 2 - 1.0) + 0.5 * dd[f_i] * (
                            v_rel * (mu_rel ** 2) * J_r - GV * y[1 - f_i]
                        )
                    else:
                        blk[ii, ii] -= 0.5 * GV * d[0] * d[1]
                blk[ii, ii] += (mu_rel ** 2) * r_vec[f_i] * r_vec[h_i]
        return (E_bare + ev_tot) * dt, dt * g.ravel()[free], dt * H_mat[np.ix_(free, free)], dt * B_vec.ravel()[free], float(s.sum() * dt), ev_tot * dt, ends

    it_done = 0
    for it in range(45):
        it_done = it
        E_val, g_val, H_val, b_w, D_val, vac_val, ends = calc(phi)
        if la.norm(g_val) < 1e-10:
            break
        step = la.solve(H_val, g_val, assume_a="sym").reshape(3, -1)
        step = 0.5 * (step - step[[1, 0, 2], ::-1])
        phi.flat[free] -= step.ravel() / max(1.0, float(np.max(np.abs(step))) / 0.15)
    E_val, g_val, H_val, b_w, D_val, vac_val, ends = calc(phi)
    grad_n = float(la.norm(g_val))
    ev, O_mat = la.eigh(im[:, None] * H_val * im[None, :])
    z_wt = (b_w * im @ O_mat) ** 2
    ix = int(np.argmax(z_wt))
    mask = np.abs(ev) > 1e-9
    chi = float(np.sum(z_wt[mask] / ev[mask]))
    chi_share = float((z_wt[ix] / ev[ix]) / chi) if abs(ev[ix]) > 1e-9 and abs(chi) > 1e-15 else 0.0
    out = {
        "me": me,
        "b": b_val,
        "N": N,
        "L": L,
        "j": j,
        "W": include_W,
        "local": local,
        "reg": reg,
        "mode": mode,
        "iters": it_done,
        "converged": bool(grad_n < 1e-9),
        "grad_norm": grad_n,
        "T_unloaded": float(E_val - p0 * D_val),
        "vac_excess": float(vac_val),
        "D": D_val,
        "w2_min": float(ev[0]),
        "K_over_KD": float(1.0 / (chi * s21a.K_TARGET)),
        "signed_omega_b": float(np.sign(ev[ix]) * math.sqrt(abs(float(ev[ix])))),
        "Z_b": float(z_wt[ix]),
        "chi_share": chi_share,
        "raw_bulk_delta": float(ends[1] - ends[0]),
        "atomic_bulk_delta": float(ends[1] - ends[0] - 3.5 * include_W),
    }
    if return_phi:
        out["_phi"] = phi.copy()
    return out


def run_g2() -> dict[str, Any]:
    # 1. FD verification of nonlocal & local normal determinant gradients/Hessians
    rng = np.random.default_rng(22)
    s_test = rng.uniform(0.03, 0.96, 16)
    p_test = rng.normal(size=16)
    h_fd = 2e-5
    fd_checks = {}
    for inc_W in (False, True):
        for loc in (False, True):
            v0, g0, H0, _ = _eval_nonlocal_sea(s_test, 0.30, 8, inc_W, loc)
            v1, g1, _, _ = _eval_nonlocal_sea(s_test + h_fd * p_test, 0.30, 8, inc_W, loc)
            v2, g2, _, _ = _eval_nonlocal_sea(s_test - h_fd * p_test, 0.30, 8, inc_W, loc)
            e_end0 = abs(_eval_nonlocal_sea(np.zeros(16), 0.30, 8, inc_W, loc)[0])
            e_end1 = abs(_eval_nonlocal_sea(np.ones(16), 0.30, 8, inc_W, loc)[0])
            fd_checks[f"W{int(inc_W)}_loc{int(loc)}"] = {
                "grad_err": float(abs((v1 - v2) / (2.0 * h_fd) - float(g0 @ p_test))),
                "hess_err": float(la.norm((g1 - g2) / (2.0 * h_fd) - H0 @ p_test)),
                "end_errs": [float(e_end0), float(e_end1)],
            }
    const_diff = float(
        max(
            abs(_eval_nonlocal_sea(np.full(16, s0), 0.30, 8, True, False)[0] - _eval_nonlocal_sea(np.full(16, s0), 0.30, 8, True, True)[0])
            for s0 in (0.1, 0.4, 0.8)
        )
    )

    # 2. Exact Sea.py reproduction at b = 1 (offset-averaged continuum control vs single unit-pitch stack)
    sea_b1 = {
        "mean_m025_W0_j8": _solve_sea_wall(0.25, b_val=1.0, N=40, L=8, j=8, include_W=False, reg="mean"),
        "mean_m030_W0_j8": _solve_sea_wall(0.30, b_val=1.0, N=40, L=8, j=8, include_W=False, reg="mean"),
        "mean_m025_W1_j8": _solve_sea_wall(0.25, b_val=1.0, N=40, L=8, j=8, include_W=True, reg="mean"),
        "mean_m030_W1_j8": _solve_sea_wall(0.30, b_val=1.0, N=40, L=8, j=8, include_W=True, reg="mean"),
        "single_bond_m025_W0_j15": _solve_sea_wall(0.25, b_val=1.0, N=40, L=8, j=15, include_W=False, reg="bond"),
        "single_bond_m030_W0_j15": _solve_sea_wall(0.30, b_val=1.0, N=40, L=8, j=15, include_W=False, reg="bond"),
        "single_bond_m025_W1_j15": _solve_sea_wall(0.25, b_val=1.0, N=40, L=8, j=15, include_W=True, reg="bond"),
        "single_bond_m030_W1_j15": _solve_sea_wall(0.30, b_val=1.0, N=40, L=8, j=15, include_W=True, reg="bond"),
        "single_bond_m025_W1_j15_L12": _solve_sea_wall(0.25, b_val=1.0, N=40, L=12, j=15, include_W=True, reg="bond"),
        "single_site_m025_W1_j15": _solve_sea_wall(0.25, b_val=1.0, N=40, L=8, j=15, include_W=True, reg="site"),
        "single_bond_m025_W1_j1": _solve_sea_wall(0.25, b_val=1.0, N=40, L=8, j=1, include_W=True, reg="bond"),
        "cell_bond_m025_W1_j15": _solve_sea_wall(0.25, b_val=1.0, N=40, L=8, j=15, include_W=True, reg="bond", mode="cell"),
        "bulk_bond_m025_W1_j15": _solve_sea_wall(0.25, b_val=1.0, N=40, L=8, j=15, include_W=True, reg="bond", mode="bulk"),
    }

    # 3. DECISIVE SCALE-SEPARATION SWEEP (b / a_matter = 1.0 -> 3.0, plus direct b = 3.5 test)
    # on ONE single actual unit-pitch Wilson+scalar stack at fixed bare tension 2*t_f:
    # (a) True warm-started field continuation for m_e = 0.25 bond across b = 1.0, 1.5, 2.0, 2.5, 3.0, 3.5
    #     (passing each converged 3-field profile phi directly to the next b and recording field RMS step)
    cont_025_bond = []
    prev_phi = None
    for bv in (1.0, 1.5, 2.0, 2.5, 3.0, 3.5):
        row = _solve_sea_wall(
            0.25, b_val=bv, N=56, L=8, j=7, include_W=True, reg="bond", phi_init=prev_phi, return_phi=True
        )
        cur_phi = row.pop("_phi")
        if prev_phi is not None:
            row["warm_start_delta_phi_rms"] = float(np.sqrt(np.mean((cur_phi - prev_phi) ** 2)))
            row["warm_started_from_prev_phi"] = True
        else:
            row["warm_start_delta_phi_rms"] = 0.0
            row["warm_started_from_prev_phi"] = False
        cont_025_bond.append(row)
        if row["converged"]:
            prev_phi = cur_phi

    # (b) High-res & companion registry / wider-basin checks for m_e = 0.25 and m_e = 0.18
    s_025_b3_wide = _solve_sea_wall(0.25, b_val=3.0, N=56, L=8, j=7, include_W=True, reg="bond")
    s_025_b3_wide_hi = _solve_sea_wall(0.25, b_val=3.0, N=56, L=12, j=11, include_W=True, reg="bond")
    s_025_b3_site = _solve_sea_wall(0.25, b_val=3.0, N=56, L=8, j=7, include_W=True, reg="site")
    s_025_b3_cont_hi = _solve_sea_wall(0.25, b_val=3.0, N=56, L=12, j=11, include_W=True, reg="bond", H0=cont_025_bond[4]["D"])

    s_018_b1_bond = _solve_sea_wall(0.18, b_val=1.0, N=64, L=8, j=7, include_W=True, reg="bond")
    s_018_b1_site = _solve_sea_wall(0.18, b_val=1.0, N=64, L=8, j=7, include_W=True, reg="site")
    s_018_b2_bond = _solve_sea_wall(0.18, b_val=2.0, N=64, L=8, j=7, include_W=True, reg="bond")
    s_018_b3_bond = _solve_sea_wall(0.18, b_val=3.0, N=64, L=8, j=7, include_W=True, reg="bond", H0=11.5)
    s_018_b3_site = _solve_sea_wall(0.18, b_val=3.0, N=64, L=8, j=7, include_W=True, reg="site", H0=11.5)
    s_018_b3_hi = _solve_sea_wall(0.18, b_val=3.0, N=64, L=12, j=11, include_W=True, reg="site", H0=11.5)
    # Upper-wall diagnostic: W=0 scalars-only at b=2.5 (shows negative scalar chord pulling T -> 0.06)
    s_025_b25_W0 = _solve_sea_wall(0.25, b_val=2.5, N=56, L=8, j=7, include_W=False, reg="bond")

    scale_sep_rows = cont_025_bond + [
        s_025_b3_cont_hi,
        s_025_b3_wide,
        s_025_b3_wide_hi,
        s_025_b3_site,
        s_018_b1_bond,
        s_018_b1_site,
        s_018_b2_bond,
        s_018_b3_bond,
        s_018_b3_site,
        s_018_b3_hi,
        s_025_b25_W0,
    ]

    s_025_b1 = cont_025_bond[0]
    s_025_b3 = cont_025_bond[4]
    s_025_b35 = cont_025_bond[5]

    checks = {
        "nonlocal_sea_fd_and_const_exact": (
            all(c["grad_err"] < 3e-9 and c["hess_err"] < 2e-8 and max(c["end_errs"]) < 1e-12 for c in fd_checks.values())
            and const_diff < 1e-12
        ),
        "b1_single_stack_pinning_confirmed": (
            sea_b1["mean_m025_W1_j8"]["K_over_KD"] < 1.25
            and sea_b1["single_bond_m025_W1_j15"]["K_over_KD"] > 450.0
            and sea_b1["single_bond_m025_W1_j15_L12"]["K_over_KD"] > 450.0
            and sea_b1["cell_bond_m025_W1_j15"]["K_over_KD"] > 180.0
            and sea_b1["single_bond_m025_W1_j1"]["K_over_KD"] > 900.0
            and sea_b1["single_site_m025_W1_j15"]["w2_min"] < -0.5
        ),
        "scale_separation_b3_unpins_connected_branch_and_wide_basins": (
            all(r["converged"] and r["w2_min"] > 0.0 for r in cont_025_bond[:5])
            and s_025_b3["T_unloaded"] < 0.60
            and s_025_b3["K_over_KD"] < 5.0
            and s_025_b1["K_over_KD"] / s_025_b3["K_over_KD"] > 100.0
            and s_025_b3["chi_share"] > 0.995
            and s_025_b3_cont_hi["converged"]
            and s_025_b3_cont_hi["K_over_KD"] < 5.0
            and s_025_b35["w2_min"] < 0.0
            and s_025_b3_wide["converged"]
            and s_025_b3_wide["w2_min"] > 0.0
            and s_025_b3_wide["K_over_KD"] < 2.5
            and s_025_b1["K_over_KD"] / s_025_b3_wide["K_over_KD"] > 200.0
            and s_025_b3_wide_hi["converged"]
            and s_025_b3_wide_hi["K_over_KD"] < 2.5
            and s_018_b3_bond["converged"]
            and s_018_b3_bond["w2_min"] > 0.0
            and s_018_b1_bond["K_over_KD"] / s_018_b3_bond["K_over_KD"] > 150.0
            and s_018_b3_site["converged"]
            and s_018_b3_site["w2_min"] > 0.0
            and s_018_b3_site["T_unloaded"] < 0.68
            and s_018_b3_site["K_over_KD"] < 1.75
            and s_018_b1_bond["K_over_KD"] / s_018_b3_site["K_over_KD"] > 250.0
            and s_018_b3_hi["converged"]
            and s_018_b3_hi["K_over_KD"] < 1.75
        ),
    }

    return {
        "fd_verification": fd_checks,
        "const_profile_full_minus_local_max": const_diff,
        "sea_b1_reproduction": sea_b1,
        "scale_separation_single_stack_sweep": scale_sep_rows,
        "selected_minimum_susceptibility_ratios": {
            "me_0p25_bond_b1_to_b3_connected_nearly_fixed_D": {
                "ratio": s_025_b1["K_over_KD"] / s_025_b3["K_over_KD"],
                "b1_endpoint": {"reg": s_025_b1["reg"], "D": s_025_b1["D"], "K_over_KD": s_025_b1["K_over_KD"], "T": s_025_b1["T_unloaded"]},
                "b3_endpoint": {"reg": s_025_b3["reg"], "D": s_025_b3["D"], "K_over_KD": s_025_b3["K_over_KD"], "T": s_025_b3["T_unloaded"]},
                "b3p5_upper_wall_direct_test": {"converged": s_025_b35["converged"], "D": s_025_b35["D"], "w2_min": s_025_b35["w2_min"], "K_over_KD": s_025_b35["K_over_KD"], "T": s_025_b35["T_unloaded"]},
            },
            "me_0p25_bond_b1_to_b3_wide_basin": {
                "ratio": s_025_b1["K_over_KD"] / s_025_b3_wide["K_over_KD"],
                "b1_endpoint": {"reg": s_025_b1["reg"], "D": s_025_b1["D"], "K_over_KD": s_025_b1["K_over_KD"], "T": s_025_b1["T_unloaded"]},
                "b3_wide_endpoint": {"reg": s_025_b3_wide["reg"], "D": s_025_b3_wide["D"], "K_over_KD": s_025_b3_wide["K_over_KD"], "T": s_025_b3_wide["T_unloaded"]},
            },
            "me_0p18_bond_b1_to_b3_same_registry": {
                "ratio": s_018_b1_bond["K_over_KD"] / s_018_b3_bond["K_over_KD"],
                "b1_endpoint": {"reg": s_018_b1_bond["reg"], "D": s_018_b1_bond["D"], "K_over_KD": s_018_b1_bond["K_over_KD"], "T": s_018_b1_bond["T_unloaded"]},
                "b3_endpoint": {"reg": s_018_b3_bond["reg"], "D": s_018_b3_bond["D"], "K_over_KD": s_018_b3_bond["K_over_KD"], "T": s_018_b3_bond["T_unloaded"]},
            },
            "me_0p18_b1_bond_to_b3_site_selected_minima": {
                "ratio": s_018_b1_bond["K_over_KD"] / s_018_b3_site["K_over_KD"],
                "b1_endpoint": {"reg": s_018_b1_bond["reg"], "D": s_018_b1_bond["D"], "K_over_KD": s_018_b1_bond["K_over_KD"], "T": s_018_b1_bond["T_unloaded"]},
                "b3_endpoint": {"reg": s_018_b3_site["reg"], "D": s_018_b3_site["D"], "K_over_KD": s_018_b3_site["K_over_KD"], "T": s_018_b3_site["T_unloaded"]},
                "note": "Compares distinct stationary-point registries/separations (b=1 bond at D=8.27 vs b=3 site at D=10.52); b=1 site is a saddle (w2_min = -0.684 < 0).",
            },
        },
        "parameter_ledger": {
            "matched_chemical_pressure_deltas_atomic": {
                "me_0p25_scalars_only": sea_b1["mean_m025_W0_j8"]["atomic_bulk_delta"],
                "me_0p30_scalars_only": sea_b1["mean_m030_W0_j8"]["atomic_bulk_delta"],
                "me_0p25_with_Wilson": sea_b1["mean_m025_W1_j8"]["atomic_bulk_delta"],
                "me_0p30_with_Wilson": sea_b1["mean_m030_W1_j8"]["atomic_bulk_delta"],
                "me_0p18_with_Wilson": s_018_b1_bond["atomic_bulk_delta"],
            },
            "unstable_controls_disclosed": {
                "mean_m025_W0_j8": {
                    "w2_min": sea_b1["mean_m025_W0_j8"]["w2_min"],
                    "K_over_KD": sea_b1["mean_m025_W0_j8"]["K_over_KD"],
                    "note": "Slightly negative lowest Hessian eigenvalue (marginal/unstable saddle despite positive width susceptibility).",
                }
            },
            "bare_conversion_tension_fixed": 2.0 * 0.1996036,
            "scale_separation_ratio_tested": "b / a_matter = 1.0 -> 3.5 (warm-started field continuation at m_e=0.25 bond) and 1.0 -> 3.0 (m_e=0.18)",
        },
        "checks": checks,
        "PASS": all(checks.values()),
        "physics_scope_note": (
            "Confirms Sea.py at b = 1 (single unit-pitch Wilson+scalar stack pins wall to K/K_D = "
            "438.6..466.7 across m_e = 0.30, 0.25 [L = 12: 466.6 at m_e = 0.25], cell-mean 192.9, "
            "bulk 312.6, matched pitch j = 1: 1023.9, site saddle w2_min = -0.73, vs offset-averaged "
            "1.188 at m_e = 0.25 / 1.187 at m_e = 0.30; explicitly disclosing that the scalar-only "
            "m_e = 0.25 offset-averaged control has w2_min = -3.72e-5 < 0), AND maps a scale-separation "
            "unpinning corridor on ONE actual single unit-pitch stack at fixed bare two-face tension "
            "(t_g = 3/4 b t_f): (i) at m_e = 0.25, true warm-started field continuation (passing each "
            "converged 3-field profile phi directly to the next b) across b = 1.0, 1.5, 2.0, 2.5, 3.0 "
            "keeps D = 8.35..8.55 and slashes K/K_D by 101.9x (469.8 -> 4.61, T = 0.579 < 0.738, "
            "w2_min = +0.00424 > 0, chi_share = 99.66%, verified at j = 11, L = 12: 4.610), while the "
            "b = 3.5 warm-started continuation lands at an unstable stationary point (D = 8.940, "
            "w2_min = -4.14e-4 < 0; demonstrating instability at b = 3.5 without locating the exact "
            "bifurcation threshold); (ii) at wider separation (D = 15.87 bond), m_e = 0.25 reaches "
            "K/K_D = 2.20 (213.9x reduction, T = 0.578, verified at j = 11, L = 12: 2.191); (iii) at "
            "m_e = 0.18, same-registry bond reaches K/K_D = 2.94 at b = 3.0 (D = 9.72, 154.7x vs "
            "b = 1.0 D = 8.27) and the site-centered minimum reaches K/K_D = 1.58 (D = 10.52, T = "
            "0.654 < 0.738, chi_share = 99.95%, verified at j = 11, L = 12: 1.572). Caveats: flat "
            "U = 1 static comparator (zero dynamical gauge fluctuations), requires one matched bulk "
            "chemical pressure offsetting atomic deltas (-0.0508 scalars-only m_e = 0.30, -0.3283 at "
            "m_e = 0.18, -0.3450 at 0.25, -0.3607 at 0.30), and non-continuation ratios compare "
            "distinct equilibrium basins."
        ),
    }


# =============================================================================
# Part 3 (G3): Fixed-Field-Space 5D Villain Magnetic-Sheet Pre-MC Kill Screen
# =============================================================================

def run_g3() -> dict[str, Any]:
    # --- 3A: Sheets.py exact elementary dual-cube bounds & 2-generator Poisson identity ---
    sheets_rows = []
    L_sh = 10
    w_sh = 2.0 * math.pi * np.arange(L_sh) / L_sh
    p_sh = [x for x in np.ix_(*([w_sh] * 5))]
    k_sh = [4.0 * np.sin(t / 2.0) ** 2 for t in p_sh]
    d_sh = sum(k_sh)
    d_sh[(0,) * 5] = np.inf
    perp_sh = sum(k_sh[2:])
    Q_sh = perp_sh / d_sh
    pair_sh = np.array(list(product(range(-16, 17), repeat=2)))
    for beta_v, tau_v in ((1.6, 0.0), (0.4, 0.0), (0.4, 2.0), (0.2, 0.1)):
        S_k = 2.0 * (math.pi ** 2) * beta_v * Q_sh + 0.5 * tau_v * perp_sh
        diag_v = float(np.mean(S_k))
        off_v = float(np.mean(S_k * np.cos(p_sh[2])))
        exact_v = 2.0 * (math.pi ** 2) * beta_v * 0.6 * (1.0 - L_sh ** -5) + 3.0 * tau_v
        A_p = 2.0 * np.array([[diag_v, off_v], [off_v, diag_v]])
        wt_p = np.exp(-0.5 * np.sum((pair_sh @ A_p) * pair_sh, axis=1))
        Z_p = float(wt_p.sum())
        cov_p = (pair_sh.T * wt_p) @ pair_sh / Z_p
        C_p = la.inv(A_p)
        nu_p = pair_sh @ C_p * (2.0 * math.pi)
        prob_p = np.exp(-math.pi * (nu_p * pair_sh).sum(1))
        dual_p = (nu_p.T * prob_p) @ nu_p / prob_p.sum()
        detZ_p = float(prob_p.sum() * 2.0 * math.pi / math.sqrt(la.det(A_p)))
        expon = (math.pi ** 2) * beta_v / 3.0 + 0.5 * tau_v
        dens_ub = 2.0 * (
            sum((n_i ** 2) * math.exp(-expon * n_i * n_i) for n_i in range(1, 24))
            + (24 ** 2) * math.exp(-expon * 576) / (1.0 - ((25.0 / 24.0) ** 2) * math.exp(-49.0 * expon))
        )
        sheets_rows.append(
            {
                "beta": beta_v,
                "tau": tau_v,
                "S_elem": diag_v,
                "S_elem_exact_err": abs(diag_v - exact_v),
                "P1_over_P0_lb": math.exp(-diag_v),
                "P1_over_P0_ub": math.exp(-expon),
                "E_j2_ub": dens_ub,
                "patch_rel_poisson_err": abs(detZ_p / Z_p - 1.0),
                "patch_cov_err": float(la.norm(dual_p - (C_p - cov_p))),
            }
        )

    # --- 3B: Exact Euclidean transfer-matrix reflection positivity with varying tau_1 != tau_2 ---
    # Exact Hubbard-Stratonovich argument for any static spatially inhomogeneous slab profile tau(z) >= 0:
    # Writing each timelike Maxwell plaquette weight exp(-(beta/2)(d_t A_l - (d_0 A_t)_l - 2pi m_{lt})^2)
    # and timelike dual-cube weight exp(-(tau_p/2)(d_t m_p - (d_1 m_t)_p)^2) as Gaussian Fourier integrals
    # over conjugate (p_l, q_p), removing redundant gauge volume and integrating over temporal links A_t
    # enforces the positive Gauss-law projector delta(d_0^dag p) >= 0 while summing over temporal plaquette
    # integers m_{lt} in Z enforces the positive dual Poisson comb sum_k delta(p_l + (d_1^dag q)_l/(2pi) - k) >= 0.
    # Multiplying by identical static spatial-slice weight V^{1/2} yields T = V^{1/2} K V^{1/2} = B^dag B >= 0.
    # Below we verify positivity numerically (< 1e-12) on:
    #  (i) 1-plaquette kernel, (ii) shared-link 2-plaquette kernel, AND (iii) a cochain-consistent (d^2 = 0)
    #  gauge-projected S^2 2-plaquette cell complex: 2 vertices (1 independent temporal gauge diff g_t in R),
    #  2 edges e_a, e_b both oriented v_0 -> v_1 (d_0 = [1, 1]^T), 2 faces p_1 = e_a - e_b and p_2 = e_b - e_a
    #  (d_1 = [[1, -1], [-1, 1]]), and 1 enclosed 3-cell p_1 + p_2 (d_2 = [1, 1]), satisfying d_1 d_0 = 0
    #  and d_2 d_1 = 0 identically! Integrating g_t in R analytically and fixing the exact integer gauge
    #  redundancy (m_a, m_b) -> (m_a + k, m_b + k) via m_b = 0 leaves a single gauge-invariant integer sum
    #  over m = m_a - m_b (truncated to [-8..8], Gaussian tail < 1e-50) with consistent spatial weight V^{1/2}.
    d0_s2 = np.array([[1.0], [1.0]])
    d1_s2 = np.array([[1.0, -1.0], [-1.0, 1.0]])
    d2_s2 = np.array([[1.0, 1.0]])
    s2_d1d0_err = float(la.norm(d1_s2 @ d0_s2))
    s2_d2d1_err = float(la.norm(d2_s2 @ d1_s2))

    transfer_checks = []
    for beta_t, t1, t2 in ((0.3, 0.0, 2.0), (0.2, 0.1, 4.0)):
        phis = 2.0 * math.pi * np.arange(12) / 12
        ns = np.arange(-2, 3)
        st1 = [(p, n) for p in phis for n in ns]
        T1 = np.zeros((len(st1), len(st1)))
        for i, (p1, n1) in enumerate(st1):
            for j_i, (p2, n2) in enumerate(st1):
                T1[i, j_i] = sum(
                    math.exp(-0.5 * (beta_t / 4.0) * ((p1 - p2 + 2.0 * math.pi * m) ** 2) - 0.5 * t1 * ((n1 - n2 + m) ** 2))
                    for m in range(-6, 7)
                )
        ev1 = la.eigvalsh(T1)
        phis2 = 2.0 * math.pi * np.arange(4) / 4
        st2 = [(a, b_v, na, nb) for a in phis2 for b_v in phis2 for na in (-1, 0, 1) for nb in (-1, 0, 1)]
        T2 = np.zeros((len(st2), len(st2)))
        for i, (a1, b1, na1, nb1) in enumerate(st2):
            for j_i, (a2, b2, na2, nb2) in enumerate(st2):
                T2[i, j_i] = sum(
                    math.exp(
                        -0.5 * beta_t * ((a1 - a2 + 2.0 * math.pi * ms) ** 2)
                        - 0.5 * beta_t * ((b1 - b2 - 2.0 * math.pi * ms) ** 2)
                        - 0.5 * t1 * ((na1 - na2 + ms) ** 2)
                        - 0.5 * t2 * ((nb1 - nb2 - ms) ** 2)
                    )
                    for ms in range(-5, 6)
                )
        ev2 = la.eigvalsh(T2)

        # (iii) Cochain-consistent (d_1 d_0 = 0, d_2 d_1 = 0) gauge-projected S^2 2-plaquette cell complex:
        #       continuous g_t integrated out analytically, integer gauge redundancy m_a=m_b fixed by m_b=0,
        #       m in [-8..8] (tail < 1e-50), and static spatial-slice weight V^{1/2} derived from (d_1, d_2).
        st2_arr = np.array(st2, dtype=float)
        a_v, b_v, na_v, nb_v = st2_arr[:, 0], st2_arr[:, 1], st2_arr[:, 2], st2_arr[:, 3]
        f_ab = a_v - b_v  # (d_1 phi)_1 = phi_a - phi_b; (d_1 phi)_2 = -(phi_a - phi_b)
        df_ab = f_ab[:, None] - f_ab[None, :]
        dna = na_v[:, None] - na_v[None, :]
        dnb = nb_v[:, None] - nb_v[None, :]
        K_s2 = np.zeros((len(st2), len(st2)))
        pref_gt = math.sqrt(math.pi / beta_t)
        for m_inv in range(-8, 9):
            ex = (
                -0.25 * beta_t * ((df_ab + 2.0 * math.pi * m_inv) ** 2)
                - 0.5 * t1 * ((dna - m_inv) ** 2)
                - 0.5 * t2 * ((dnb + m_inv) ** 2)
            )
            K_s2 += pref_gt * np.exp(ex)
        # Spatial action from exact same (d_1, d_2): F_1 = (a-b)+2pi n_1, F_2 = (b-a)+2pi n_2, j_sp = n_1 + n_2
        tau_sp = 0.5 * (t1 + t2)
        S_sp = (
            0.5 * beta_t * (((f_ab + 2.0 * math.pi * na_v) ** 2) + ((-f_ab + 2.0 * math.pi * nb_v) ** 2))
            + 0.5 * tau_sp * ((na_v + nb_v) ** 2)
        )
        V_half = np.exp(-0.5 * S_sp)
        T_s2 = (V_half[:, None] * K_s2) * V_half[None, :]
        s2_sym_err = float(np.max(np.abs(T_s2 - T_s2.T)))
        ev_s2 = la.eigvalsh(0.5 * (T_s2 + T_s2.T))

        transfer_checks.append(
            {
                "beta": beta_t,
                "tau1": t1,
                "tau2": t2,
                "s2_cochain_d1d0_err": s2_d1d0_err,
                "s2_cochain_d2d1_err": s2_d2d1_err,
                "single_plaq_min_eig": float(ev1[0]),
                "single_plaq_max_eig": float(ev1[-1]),
                "shared_link_2plaq_min_eig": float(ev2[0]),
                "shared_link_2plaq_max_eig": float(ev2[-1]),
                "gauge_projected_s2_cell_sym_err": s2_sym_err,
                "gauge_projected_s2_cell_min_eig": float(ev_s2[0]),
                "gauge_projected_s2_cell_max_eig": float(ev_s2[-1]),
                "m_truncation_halfwidth": 8,
            }
        )

    # --- 3C: Single decoupled fixed-field-space Villain rotor adiabatic inertia ED ---
    # Tests single-mode compactification on S^1 (resolving London.py's single-mode noncompact divergence);
    # leaves many-body collective gap closure and macroscopic wall conversion (d tau / d H)^2 open.
    M_cut = 20
    N_th = 256
    th_r = 2.0 * math.pi * np.arange(N_th) / N_th
    n_idx = np.arange(-M_cut, M_cut + 1)
    K_diag = 0.5 * (n_idx ** 2)

    def neg_log_th3(b_arr: np.ndarray, tau_v: float) -> np.ndarray:
        bw = ((b_arr + math.pi) % (2.0 * math.pi)) - math.pi
        if tau_v < 1.5:
            ls = np.arange(-8, 9)[:, None]
            ex = -((bw[None, :] - 2.0 * math.pi * ls) ** 2) / (2.0 * max(tau_v, 1e-6))
            m_e = np.max(ex, axis=0)
            return -(0.5 * math.log(2.0 * math.pi / max(tau_v, 1e-6)) + m_e + np.log(np.sum(np.exp(ex - m_e), axis=0)))
        ns_v = np.arange(1, 28)[:, None]
        return -np.log(1.0 + 2.0 * np.sum(np.exp(-0.5 * tau_v * (ns_v ** 2)) * np.cos(ns_v * bw[None, :]), axis=0))

    def build_H_villain(tau_v: float) -> np.ndarray:
        V_th = neg_log_th3(th_r, tau_v)
        V_th -= np.mean(V_th)
        vf = np.fft.fft(V_th) / N_th
        H = np.diag(K_diag)
        for a_i, m1 in enumerate(n_idx):
            for b_i, m2 in enumerate(n_idx):
                H[a_i, b_i] += vf[(m1 - m2) % N_th].real
        return H

    rotor_inertia_rows = []
    for tau_v in (0.10, 0.20, 0.50, 1.0, 2.0, 5.0, 10.0, 20.0, 50.0):
        H0 = build_H_villain(tau_v)
        dt_r = 1e-4 * max(1.0, tau_v)
        dH = (build_H_villain(tau_v + dt_r) - build_H_villain(tau_v - dt_r)) / (2.0 * dt_r)
        ev_r, U_r = la.eigh(H0)
        mel = U_r[:, 1:].T @ (dH @ U_r[:, 0])
        de = ev_r[1:] - ev_r[0]
        I_ad = float(2.0 * np.sum((mel ** 2) / (de ** 3)))
        asymp_8e = 8.0 * math.exp(-tau_v)
        rotor_inertia_rows.append(
            {
                "tau": tau_v,
                "gap": float(de[0]),
                "fisher_metric": float(np.sum((mel / de) ** 2)),
                "adiabatic_inertia": I_ad,
                "large_tau_8exp_ratio": I_ad / asymp_8e if asymp_8e > 1e-300 else 0.0,
            }
        )

    # --- 3D: Bulk numerical axial-gauge PB variational heuristic + exact dilute-gas no-go ---
    # CRITICAL PHYSICS QUALIFICATION:
    # Because Z_red = 1 + sum_{j != 0} exp(-S[j]) > 1 and tiling M = V/32 disjoint elementary generators
    # with independent signs gives Z_red >= (1 + 2 exp(-S_elem))^M by Jensen's inequality, the true
    # reduced free-energy density satisfies f_red <= -(1/32) log(1 + 2 exp(-S_elem)) < 0 ALREADY in the
    # dilute Coulomb phase! Therefore f_PB < 0 CANNOT certify screening or a nonzero dual mass, and
    # f_PB > 0 CANNOT certify Coulomb behavior. The bulk periodic-box functional below (with exact 1/V
    # mode normalization, omitting finite-torus harmonic/holonomy zero-modes and using FFT quadrature)
    # is strictly a numerical variational heuristic identifying candidate screening regimes where a
    # massive-dual trial beats both f = 0 and f_dilute; true phase certification requires 5D MC.
    M_pb = 128
    th_pb = 2.0 * math.pi * np.arange(M_pb) / M_pb
    L_pb = 8
    V_pb = L_pb ** 5
    w_pb = 2.0 * math.pi * np.arange(L_pb) / L_pb
    k1_pb = 4.0 * np.sin(w_pb / 2.0) ** 2
    k5_pb = sum(np.ix_(k1_pb, k1_pb, k1_pb, k1_pb, k1_pb)).ravel()
    k5_nz = k5_pb[k5_pb > 0]
    m2_grid = np.r_[0.0, np.geomspace(1e-3, 1500.0, 60)]
    kap_grid = np.r_[0.0, np.geomspace(0.05, 600.0, 60)]
    i0_g = sp_spec.ive(0, kap_grid)
    kl_g = np.where(kap_grid > 0, kap_grid * (sp_spec.ive(1, kap_grid) / i0_g - 1.0) - np.log(i0_g), 0.0)
    ns_pb = np.arange(M_pb // 2 + 1)
    rat2 = np.zeros((len(kap_grid), len(ns_pb)))
    rat4 = np.zeros((len(kap_grid), len(ns_pb)))
    for ki, kv in enumerate(kap_grid):
        if kv == 0.0:
            rat2[ki, 0] = 1.0
            rat4[ki, 0] = 1.0
        else:
            r_k = sp_spec.ive(ns_pb, kv) / sp_spec.ive(0, kv)
            rat2[ki] = r_k ** 2
            rat4[ki] = r_k ** 4
    rat_mix = 6.0 * rat4 + 4.0 * rat2

    pb_phase_rows = []
    neg_f_pb_pairs = []
    beats_dilute_pairs = []
    for beta_v in (0.10, 0.15, 0.20, 0.30, 1.60):
        Z0 = 1.0 / (4.0 * (math.pi ** 2) * beta_v)
        tau_entries = []
        for tau_v in (0.10, 0.20, 0.60, 1.50, 4.00):
            V_hat = np.fft.rfft(neg_log_th3(th_pb, tau_v)) / M_pb
            c_r = V_hat.real.copy()
            c_r[1:-1] *= 2.0
            f_massless_ref = float(10.0 * c_r[0])
            best_F, best_m2, best_kap = 1e9, 0.0, 0.0
            for m2 in m2_grid:
                if m2 == 0.0:
                    v_T = 0.6 * float(np.sum(1.0 / (Z0 * k5_nz))) / V_pb
                    f_B = 0.0
                else:
                    v_T = 0.6 * float(np.sum(1.0 / (Z0 * k5_nz + m2))) / V_pb
                    f_B = 3.0 * float(np.sum(np.log(1.0 + m2 / (Z0 * k5_nz)) - m2 / (Z0 * k5_nz + m2))) / V_pb
                F_all = f_B + 4.0 * kl_g + rat_mix @ (c_r * np.exp(-0.5 * (ns_pb ** 2) * v_T))
                bi = int(np.argmin(F_all))
                if F_all[bi] < best_F:
                    best_F, best_m2, best_kap = float(F_all[bi]), float(m2), float(kap_grid[bi])
            expon_u = (math.pi ** 2) * beta_v / 3.0 + 0.5 * tau_v
            j2_ub = 2.0 * math.exp(-expon_u) / max(1e-12, 1.0 - math.exp(-3.0 * expon_u))
            # Exact disjoint-elementary-generator dilute-gas upper bound on f_red (packing M/V = 1/32):
            S_elem_inf = 2.0 * (math.pi ** 2) * beta_v * 0.6 + 3.0 * tau_v
            f_dilute_ub = -(1.0 / 32.0) * math.log1p(2.0 * math.exp(-S_elem_inf))
            var_lt_0 = bool(best_F < 0.0)
            var_beats_dilute = bool(best_F < f_dilute_ub)
            if var_lt_0:
                neg_f_pb_pairs.append([beta_v, tau_v])
            if var_beats_dilute:
                beats_dilute_pairs.append([beta_v, tau_v])
            tau_entries.append(
                {
                    "tau": tau_v,
                    "f_PB_var_estimate": best_F,
                    "f_PB_massless_ref": f_massless_ref,
                    "f_dilute_jensen_ub": f_dilute_ub,
                    "var_f_lt_0": var_lt_0,
                    "var_beats_dilute_ub": var_beats_dilute,
                    "m_R_var": math.sqrt(best_m2 / Z0) if best_m2 > 0.0 else 0.0,
                    "kappa_C_var": best_kap,
                    "E_j2_sheets_ub": j2_ub,
                }
            )
        pb_phase_rows.append({"beta": beta_v, "tau_scan": tau_entries})

    # --- 3E: Universal two-face rank-1 photon pole check (G_LL = G_LR = G_RR) vs MUST-FAILs ---
    H_sl = 8.0
    ys = [-0.5 * H_sl, 0.0, 0.5 * H_sl]
    me_sl = 0.25
    Yp6, _ = s22a.dual_smooth_Y(me_sl, p=1e-6, ell=1.0, pad=24.0)
    Y0_sl, _ = s22a.dual_smooth_Y(me_sl, p=0.0, ell=1.0, pad=24.0)
    R0_sl = 1.0 / (H_sl + 2.0 * Y0_sl)
    M6_sl = s22a.dual_green(1e-6, 0.0, me_sl, ys, T=False, Y=Yp6, H=H_sl)
    ev_M6 = [float(v) for v in la.eigvalsh(M6_sl)]
    two_face_univ_err = float(max(abs(M6_sl[0, 0] - M6_sl[0, 2]), abs(M6_sl[0, 0] - M6_sl[2, 2]), abs(M6_sl[0, 0] - R0_sl)))
    # MUST-FAIL controls: tiny core mass m_i = 0.001 & electric Higgs gap
    mf_core_p1e5 = float(
        s22a.dual_green(1e-5, 0.001, 1.0, ys, T=False, H=H_sl)[0, 2]
        - s22a.dual_green(1e-5, 0.001, 1.0, ys, T=True, H=H_sl)[0, 2]
    )
    elec_gap_mf = float(
        brentq(lambda x: x * math.tan(0.5 * x * H_sl) - math.sqrt(max(1.0 - x * x, 0.0)), 0.0, math.pi / H_sl * (1.0 - 1e-10))
    )

    pb_b020 = [r for r in pb_phase_rows if abs(r["beta"] - 0.20) < 1e-9][0]["tau_scan"]
    pb_b160 = [r for r in pb_phase_rows if abs(r["beta"] - 1.60) < 1e-9][0]["tau_scan"]
    all_dilute_strictly_neg = all(
        t["f_dilute_jensen_ub"] < 0.0 for r in pb_phase_rows for t in r["tau_scan"]
    )

    checks = {
        "sheets_bounds_and_poisson_identity_exact": all(
            r["S_elem_exact_err"] < 1e-12 and r["patch_rel_poisson_err"] < 1e-12 and r["patch_cov_err"] < 1e-12
            for r in sheets_rows
        ),
        "transfer_matrix_positive_for_inhomogeneous_tau_and_s2_cell": all(
            c["s2_cochain_d1d0_err"] < 1e-15
            and c["s2_cochain_d2d1_err"] < 1e-15
            and c["single_plaq_min_eig"] > -1e-12
            and c["shared_link_2plaq_min_eig"] > -1e-12
            and c["gauge_projected_s2_cell_sym_err"] < 1e-13
            and c["gauge_projected_s2_cell_min_eig"] > -1e-12
            for c in transfer_checks
        ),
        "single_decoupled_villain_rotor_inertia_finite_and_exponential": (
            all(r["gap"] > 0.4999 for r in rotor_inertia_rows)
            and rotor_inertia_rows[-1]["adiabatic_inertia"] < 1e-18
            and rotor_inertia_rows[0]["adiabatic_inertia"] < 2.0
            and abs(rotor_inertia_rows[-2]["large_tau_8exp_ratio"] - 1.0) < 1e-5
            and abs(rotor_inertia_rows[-1]["large_tau_8exp_ratio"] - 1.0) < 1e-4
        ),
        "pb_variational_heuristic_and_dilute_no_go_verified": (
            all_dilute_strictly_neg
            and pb_b020[1]["var_f_lt_0"]
            and pb_b020[1]["var_beats_dilute_ub"]
            and not pb_b020[-1]["var_f_lt_0"]
            and pb_b020[-1]["E_j2_sheets_ub"] < 0.16
            and all(not t["var_f_lt_0"] for t in pb_b160)
        ),
        "two_face_universal_rank1_pole_and_must_fails": (
            abs(M6_sl[0, 0] - M6_sl[2, 2]) < 1e-14
            and two_face_univ_err < 5e-12
            and ev_M6[2] / max(1e-30, abs(ev_M6[1])) > 1e10
            and mf_core_p1e5 < 1e-5
            and abs(elec_gap_mf - 0.313088) < 1e-4
        ),
    }

    return {
        "sheets_exact_verification": sheets_rows,
        "euclidean_transfer_positivity": transfer_checks,
        "villain_rotor_adiabatic_inertia": {
            "scope": (
                "Single decoupled fixed-field-space Villain rotor on S^1: decays exponentially as "
                "I_{tau,tau} ~ 8 exp(-tau) at large tau (removing the core-transition divergence) and "
                "stays finite for any positive tau_e > 0, while approaching the harmonic scaling "
                "I_{tau,tau} ~ 1/(32 tau^{3/2}) as tau -> 0^+. Many-body collective gap closure and "
                "macroscopic wall conversion (d tau / d H)^2 remain unresolved."
            ),
            "rows": rotor_inertia_rows,
        },
        "peierls_bogoliubov_5d_variational_heuristic": {
            "phase_certification_status": "VARIATIONAL_HEURISTIC_ONLY_REQUIRES_5D_MC",
            "dilute_no_go_note": (
                "Exact disjoint-generator Jensen bound gives f_red <= -(1/32) log(1 + 2 exp(-S_elem)) < 0 "
                "at EVERY finite (beta, tau) including the dilute Coulomb phase; therefore f_PB < 0 cannot "
                "certify condensation/screening or a nonzero dual mass, and f_PB > 0 cannot certify Coulomb "
                "behavior. Uses exact 1/V mode normalization on L=8 periodic box (bulk numerical variational "
                "estimate omitting finite-torus harmonic/holonomy zero-modes and using FFT quadrature) and "
                "records the actual grid minimizers (m_R_var, kappa_C_var) without sign masking."
            ),
            "negative_f_PB_pairs_beta_tau": neg_f_pb_pairs,
            "beats_dilute_ub_pairs_beta_tau": beats_dilute_pairs,
            "beta_scan": pb_phase_rows,
        },
        "two_face_universal_pole_check": {
            "me": me_sl,
            "R0": R0_sl,
            "G_LL": float(M6_sl[0, 0]),
            "G_LR": float(M6_sl[0, 2]),
            "G_RR": float(M6_sl[2, 2]),
            "two_face_universality_max_err": two_face_univ_err,
            "M6_eigs": ev_M6,
            "must_fail_core_mass_0p001_p1e5_LR": mf_core_p1e5,
            "must_fail_electric_higgs_gap": elec_gap_mf,
        },
        "checks": checks,
        "PASS": all(checks.values()),
        "physics_scope_note": (
            "Deterministic pre-MC kill screen of GPT Pro's 5D fixed-field-space Villain magnetic-sheet "
            "law S_mag = (beta/2)||dA + 2pi n||^2 + (1/2) sum tau(s_c)(dn)_c^2: (1) reproduces Sheets.py "
            "bounds and 2-generator Poisson identity to <1e-12; (2) gives the Hubbard-Stratonovich "
            "reflection-positivity structure (subject to gauge-volume removal) for static spatially "
            "inhomogeneous tau(z) >= 0 and verifies positivity (<1e-12) on 1-plaquette, shared-link "
            "2-plaquette, and a cochain-consistent (d_1 d_0 = 0, d_2 d_1 = 0) gauge-projected S^2 "
            "2-plaquette cell complex (continuous g_t integrated analytically, integer gauge fixed by "
            "m_b = 0, m in [-8..8] tail < 1e-50, consistent spatial weight V^{1/2}); (3) proves that a "
            "SINGLE DECOUPLED compact Villain rotor gives finite inertia for positive tau_e > 0 and "
            "decays exponentially as 8 exp(-tau) at large tau (1.54e-21 at tau = 50, while scaling as "
            "~1/(32 tau^{3/2}) as tau -> 0^+), leaving many-body collective gap closure and "
            "(d tau / d H)^2 open; (4) evaluates the bulk axial-gauge Peierls-Bogoliubov variational "
            "heuristic (1/V mode normalization, unmasked grid minimizers) alongside the exact disjoint-"
            "generator dilute-gas bound f_red <= f_dilute < 0, explicitly proving that f_red < 0 holds "
            "already in the Coulomb phase and CANNOT certify screening or a nonzero dual mass — the "
            f"variational curve has f_PB < 0 at {neg_f_pb_pairs} (with (0.30, 0.60) positive at +0.550) "
            "while reserving actual phase identification, dual mass, and transition order strictly for "
            "volume-scaled 5D MC; and (5) verifies exact two-face universal rank-1 pole coupling "
            "(G_LL = G_RR < 1e-14, G_LL - G_LR = 4.00e-12 at p = 1e-6) against massive-core and "
            "electric-Higgs MUST-FAIL controls."
        ),
    }


# =============================================================================
# Part 4 (G4): Speed-Protection, Rotated-Front Isotropy, & Parameter Ledger
# =============================================================================

def run_g4() -> dict[str, Any]:
    """Tests free-field speed detuning, face-resolved chiral localization, and rotated-front
    anisotropy on a common wall profile (continuous-time / discrete-space 5D Wilson fermions vs
    Dual-London slab photon with prescribed tangential dispersion)."""
    # 1. Planar 0-deg wall (N_w = 64, H = 8, b = 1, me = 0.25) with independent bare spatial kinetic
    #    scaling c_bare_gamma, c_bare_f in {0.95, 1.00, 1.05}.
    N_w = 64
    a_w = 0.5
    u_w = (np.arange(N_w) - 0.5 * (N_w - 1)) * a_w
    s_w = 0.5 * (np.tanh((u_w + 4.0) / 1.0) - np.tanh((u_w - 4.0) / 1.0))
    I_w = np.eye(N_w)
    m_ferm = 0.875 * (1.0 - 2.0 * s_w)

    def wilson_planar_speed(c_bare_f: float, k_val: float = 1e-3) -> dict[str, Any]:
        # Continuous-time, discrete-space 5D lattice Wilson Dirac Hamiltonian block (tau_z = +1):
        # H_+(k) = [ M_mat(k), c_f*s_k*I - A_w ; c_f*s_k*I + A_w, -M_mat(k) ],
        # where A_w = (T_p - T_p^T)/(2 a_w) is real antisymmetric (= i S_w).
        T_p = np.roll(I_w, -1, axis=1)
        A_w = (T_p - T_p.T) / (2.0 * a_w)
        Lap_w = (2.0 * I_w - T_p - T_p.T) / (2.0 * a_w)
        s_k = math.sin(k_val * a_w) / a_w
        w_k = (1.0 - math.cos(k_val * a_w)) / a_w
        M_mat = np.diag(m_ferm) + Lap_w + c_bare_f * w_k * I_w
        H0 = np.block([[M_mat - c_bare_f * w_k * I_w, -A_w], [A_w, -(M_mat - c_bare_f * w_k * I_w)]])
        Hk = np.block([[M_mat, c_bare_f * s_k * I_w - A_w], [c_bare_f * s_k * I_w + A_w, -M_mat]])
        M_pi = np.diag(m_ferm) + Lap_w + c_bare_f * (2.0 / a_w) * I_w
        H_pi = np.block([[M_pi, -A_w], [A_w, -M_pi]])
        ev0, U0 = la.eigh(H0)
        evk = la.eigvalsh(Hk)
        ev_pi = la.eigvalsh(H_pi)
        pos0 = ev0[ev0 >= 0.0]
        posk = evk[evk >= 0.0]
        pos_pi = ev_pi[ev_pi >= 0.0]
        v_F = math.sqrt(max(0.0, float(posk[0] ** 2 - pos0[0] ** 2))) / k_val

        # Project chirality sigma_x (x) I inside the 2D lowest-|E| subspace AND directly measure
        # face-resolved spatial probability weights on the left (u_w < 0) vs right (u_w > 0) halves!
        idx_zero = np.argsort(np.abs(ev0))[:2]
        V_z = U0[:, idx_zero]
        sig_x = np.block([[np.zeros((N_w, N_w)), I_w], [I_w, np.zeros((N_w, N_w))]])
        chi_eigs, C_chi = la.eigh(V_z.T @ sig_x @ V_z)
        psi_chiral = V_z @ C_chi  # columns are chirality -1 and +1 eigenstates in full 2*N_w space
        left_mask = u_w < 0.0
        right_mask = u_w > 0.0
        face_loc = {}
        for col_i, tag in ((0, "chi_minus"), (1, "chi_plus")):
            vec = psi_chiral[:, col_i]
            rho_u = vec[:N_w] ** 2 + vec[N_w:] ** 2
            face_loc[tag] = {
                "chiral_eig": float(chi_eigs[col_i]),
                "left_half_weight": float(np.sum(rho_u[left_mask])),
                "right_half_weight": float(np.sum(rho_u[right_mask])),
                "mean_u": float(np.sum(u_w * rho_u)),
            }
        return {
            "c_bare_f": c_bare_f,
            "E0_residual_mass": float(pos0[0]),
            "v_F_dressed": v_F,
            "doubler_gap_pi": float(pos_pi[0]),
            "chiral_pair_eigs": [float(v) for v in chi_eigs],
            "face_spatial_localization": face_loc,
        }

    # 2. Free Dual-London slab photon dispersion under prescribed tangential bare speed c_bare_g:
    #    Directly evaluates BOTH the exact longitudinal Wronskian
    #      W_L(p) = sinh(p H)/p + 2 Y(p) cosh(p H) + p Y(p)^2 sinh(p H)
    #    and 1 / G_LL(p), verifying G_LL(p) = (cosh(p H) + p Y(p) sinh(p H)) / W_L(p) to < 1e-13
    #    across finite p, and confirming W_L(0) = 1/G_LL(0) = H + 2 Y(0) > 0 (positive photon pole
    #    residue R_0 = 1 / W_L(0) > 0), NOT a vanishing homogeneous longitudinal Wronskian.
    #    The massless photon pole in the 4D effective propagator (R_0 / p^2) (delta_{mu nu} - p_mu p_nu/p^2)
    #    sits at p^2 = c_bare_g^2 * khat^2 - omega^2 = 0 by the prescribed tangential metric, contrasting
    #    with the gapped electric-Higgs control where a genuine homogeneous boundary Wronskian vanishes
    #    at omega_gap^2 = m_gap^2 + c_bare_g^2 * khat^2 (m_gap ~ 0.3131 > 0).
    H_dl = 8.0
    me_dl = 0.25
    ys_dl = [-0.5 * H_dl, 0.0, 0.5 * H_dl]
    Y0_dl, _ = s22a.dual_smooth_Y(me_dl, p=0.0, ell=1.0, pad=24.0)
    W_L_zero_exact = H_dl + 2.0 * Y0_dl
    R0_exact = 1.0 / W_L_zero_exact
    WL_scan = []
    for p_test in (1e-6, 1e-5, 1e-4, 1e-3):
        Yp_t, _ = s22a.dual_smooth_Y(me_dl, p=p_test, ell=1.0, pad=24.0)
        G_t = s22a.dual_green(p_test, 0.0, me_dl, ys_dl, T=False, Y=Yp_t, H=H_dl)
        WL_exact_p = float(
            math.sinh(p_test * H_dl) / p_test
            + 2.0 * Yp_t * math.cosh(p_test * H_dl)
            + p_test * (Yp_t ** 2) * math.sinh(p_test * H_dl)
        )
        G_LL_num_p = math.cosh(p_test * H_dl) + p_test * Yp_t * math.sinh(p_test * H_dl)
        G_LL_identity_err = abs(float(G_t[0, 0]) - G_LL_num_p / WL_exact_p)
        inv_G_LL_p = float(1.0 / G_t[0, 0])
        WL_scan.append(
            {
                "p": p_test,
                "W_L_exact": WL_exact_p,
                "W_L_abs_err_vs_H_plus_2Y0": abs(WL_exact_p - W_L_zero_exact),
                "inv_G_LL": inv_G_LL_p,
                "G_LL": float(G_t[0, 0]),
                "G_LL_wronskian_identity_err": G_LL_identity_err,
            }
        )
    elec_higgs_m_gap = float(
        brentq(lambda x: x * math.tan(0.5 * x * H_dl) - math.sqrt(max(1.0 - x * x, 0.0)), 0.0, math.pi / H_dl * (1.0 - 1e-10))
    )

    def dual_london_planar_speed(c_bare_g: float, k_val: float = 1e-3) -> dict[str, Any]:
        # Prescribed tangential lattice dispersion p^2 = c_bare_g^2 * khat^2 - omega^2 = 0
        # with verified strictly positive limiting residue R_0 = 1 / (H + 2 Y(0)) > 0:
        q_lat = c_bare_g * 2.0 * math.sin(0.5 * k_val * a_w) / a_w
        om_photon = q_lat
        om_higgs_control = math.sqrt(elec_higgs_m_gap * elec_higgs_m_gap + q_lat * q_lat)
        return {
            "c_bare_g": c_bare_g,
            "omega_gamma": om_photon,
            "c_gamma_from_prescribed_tangential_pole": om_photon / k_val,
            "limiting_residue_R0": R0_exact,
            "electric_higgs_gapped_omega": om_higgs_control,
        }

    # Sweep independent bare speeds: (1.0, 1.0), (1.0, 0.95), (1.0, 1.05), (0.95, 1.0), (1.05, 1.0)
    detune_rows = []
    for cg, cf in ((1.0, 1.0), (1.0, 0.95), (1.0, 1.05), (0.95, 1.0), (1.05, 1.0)):
        pg = dual_london_planar_speed(cg)
        pf = wilson_planar_speed(cf)
        detune_rows.append(
            {
                "c_bare_gamma": cg,
                "c_bare_fermion": cf,
                "c_gamma_dressed": pg["c_gamma_from_prescribed_tangential_pole"],
                "v_F_dressed": pf["v_F_dressed"],
                "speed_diff": pf["v_F_dressed"] - pg["c_gamma_from_prescribed_tangential_pole"],
                "bare_diff": cf - cg,
                "fermion_E0_mass": pf["E0_residual_mass"],
                "fermion_doubler_gap": pf["doubler_gap_pi"],
                "fermion_chiral_eigs": pf["chiral_pair_eigs"],
                "fermion_face_localization": pf["face_spatial_localization"],
            }
        )

    # 3. Rotated / tilted (2,-1) free Wilson fermion front check (continuous time, discrete space;
    #    tests free fermions only, scaling the Dirac kinetic terms by c_bare in {0.95, 1.00, 1.05}
    #    while leaving the Wilson Laplacian unscaled).
    def tilted_2m1_wilson_speed(c_bare: float, pitch: float = 0.25) -> dict[str, Any]:
        dw = pitch / math.sqrt(5.0)
        M_n = int(round(28.0 / dw))
        if M_n % 2 == 1:
            M_n += 1
        ws = (np.arange(M_n) - 0.5 * (M_n - 1)) * dw
        ss = 0.5 * (np.tanh(ws + 4.0) - np.tanh(ws - 4.0))
        ms = 0.875 * (1.0 - 2.0 * ss)
        I_m = np.eye(M_n)

        def shift_m(d_m: int) -> np.ndarray:
            S = np.zeros((M_n, M_n))
            for i in range(M_n):
                j_i = i + d_m
                if 0 <= j_i < M_n:
                    S[i, j_i] = 1.0
            return S

        Sp2 = shift_m(2)
        Sm1 = shift_m(-1)

        def eval_E_tilted(kt: float, kz: float) -> float:
            ph_x = np.exp(1j * kt * dw)
            ph_y = np.exp(2j * kt * dw)
            Tx = ph_x * Sp2
            Ty = ph_y * Sm1
            Sx = (Tx - Tx.conj().T) / (2j * pitch)
            Sy = (Ty - Ty.conj().T) / (2j * pitch)
            Sz = (math.sin(kz * pitch) / pitch) * I_m
            M_op = np.diag(ms) + (1.0 / pitch) * (
                (I_m - 0.5 * (Tx + Tx.conj().T))
                + (I_m - 0.5 * (Ty + Ty.conj().T))
                + (1.0 - math.cos(kz * pitch)) * I_m
            )
            Z0 = np.zeros((M_n, M_n), dtype=complex)
            P11 = c_bare * Sz
            P12 = c_bare * (Sx - 1j * Sy)
            P21 = c_bare * (Sx + 1j * Sy)
            P22 = -c_bare * Sz
            M2 = np.block([[M_op, Z0], [Z0, M_op]])
            P2 = np.block([[P11, P12], [P21, P22]])
            H4 = np.block([[M2, P2], [P2.conj().T, -M2]])
            ev = la.eigvalsh(H4)
            pos = ev[ev >= 0.0]
            return float(pos[0])

        k_eps = 1e-3
        E0 = eval_E_tilted(0.0, 0.0)
        Et = eval_E_tilted(k_eps, 0.0)
        Ez = eval_E_tilted(0.0, k_eps)
        return {
            "c_bare": c_bare,
            "pitch": pitch,
            "E0": E0,
            "v_Ft_tilted": math.sqrt(max(0.0, Et * Et - E0 * E0)) / k_eps,
            "v_Fz_orthog": math.sqrt(max(0.0, Ez * Ez - E0 * E0)) / k_eps,
        }

    tilted_rows = [
        tilted_2m1_wilson_speed(1.0, pitch=0.5),
        tilted_2m1_wilson_speed(1.0, pitch=0.35),
        tilted_2m1_wilson_speed(0.95, pitch=0.35),
        tilted_2m1_wilson_speed(1.05, pitch=0.35),
    ]

    r_iso = detune_rows[0]
    r_df_m = detune_rows[1]
    r_df_p = detune_rows[2]
    r_dg_m = detune_rows[3]
    r_dg_p = detune_rows[4]
    slope_f = (r_df_p["v_F_dressed"] - r_df_m["v_F_dressed"]) / 0.10
    slope_g = (r_dg_p["c_gamma_dressed"] - r_dg_m["c_gamma_dressed"]) / 0.10
    fl_m = r_iso["fermion_face_localization"]["chi_minus"]
    fl_p = r_iso["fermion_face_localization"]["chi_plus"]
    opposite_faces_localized = (
        (fl_m["left_half_weight"] > 0.99 and fl_p["right_half_weight"] > 0.99 and fl_m["mean_u"] < -3.0 and fl_p["mean_u"] > 3.0)
        or (fl_m["right_half_weight"] > 0.99 and fl_p["left_half_weight"] > 0.99 and fl_m["mean_u"] > 3.0 and fl_p["mean_u"] < -3.0)
    )

    checks = {
        "dual_london_WL_strictly_positive_with_finite_residue": (
            W_L_zero_exact > H_dl
            and all(r["G_LL_wronskian_identity_err"] < 1e-13 for r in WL_scan)
            and WL_scan[0]["W_L_abs_err_vs_H_plus_2Y0"] < 1e-8
            and abs(WL_scan[0]["G_LL"] - R0_exact) < 1e-10
            and elec_higgs_m_gap > 0.30
        ),
        "planar_chiral_modes_face_localized_and_doubler_gapped": (
            abs(r_iso["c_gamma_dressed"] - 1.0) < 1e-4
            and abs(r_iso["v_F_dressed"] - 1.0) < 1e-4
            and abs(r_iso["speed_diff"]) < 1e-4
            and 0.0 < r_iso["fermion_E0_mass"] < 5e-4
            and r_iso["fermion_doubler_gap"] > 3.0
            and abs(r_iso["fermion_chiral_eigs"][0] + 1.0) < 1e-6
            and abs(r_iso["fermion_chiral_eigs"][1] - 1.0) < 1e-6
            and opposite_faces_localized
        ),
        "bare_speed_detuning_propagates_1_to_1_no_attraction": (
            abs(slope_f - 1.0) < 1e-3 and abs(slope_g - 1.0) < 1e-3
        ),
        "tilted_2m1_free_fermion_anisotropy_decreases_with_pitch": (
            abs(tilted_rows[1]["v_Ft_tilted"] - 1.0) < abs(tilted_rows[0]["v_Ft_tilted"] - 1.0)
            and abs(tilted_rows[1]["v_Ft_tilted"] - 1.0) < 0.01
            and abs(tilted_rows[1]["v_Fz_orthog"] - 1.0) < 1e-3
            and 0.98 < (tilted_rows[3]["v_Ft_tilted"] - tilted_rows[2]["v_Ft_tilted"]) / 0.10 < 1.02
        ),
    }

    return {
        "dual_london_longitudinal_WL_audit": {
            "H": H_dl,
            "me": me_dl,
            "Y0": Y0_dl,
            "W_L_at_p0": W_L_zero_exact,
            "positive_limiting_residue_R0": R0_exact,
            "electric_higgs_control_m_gap": elec_higgs_m_gap,
            "p_scan": WL_scan,
            "note": (
                "Exact longitudinal Wronskian W_L(p) = sinh(pH)/p + 2 Y(p) cosh(pH) + p Y(p)^2 sinh(pH) "
                "satisfies G_LL(p) = (cosh(pH) + p Y(p) sinh(pH)) / W_L(p) (distinct from 1/G_LL(p) at "
                "nonzero p), and approaches W_L(0) = 1/G_LL(0) = H + 2 Y(0) > 0 at p = 0; the massless 4D "
                "photon pole comes from the transverse tensor projector 1/p^2 multiplying the nonzero "
                "limiting residue R_0 = 1/W_L(0) under the prescribed tangential dispersion p^2 = c_bare^2 khat^2 - omega^2."
            ),
        },
        "planar_bare_speed_detuning_table": detune_rows,
        "dressed_over_bare_slopes": {"dc_fermion_over_dc_bare": slope_f, "dc_gamma_over_dc_bare": slope_g},
        "tilted_2m1_free_fermion_table": tilted_rows,
        "universality_parameter_ledger": {
            "free_field_detuning_finding": "Independent bare speed detuning propagates 1:1 (dc/dc_bare = 1.000) with zero dynamical attraction in free-field operators.",
            "non_symmetric_spatial_only_hardware": "Must declare and count 1 explicit matched kinetic-speed ratio parameter per sector in the universality ledger.",
            "operator_scope_caveat": (
                "Wilson calculation uses continuous time and discrete space; Dual-London photon uses a "
                "prescribed tangential metric/dispersion; tilted (2,-1) check tests free Wilson fermions only "
                "(scaling the Dirac kinetic terms by c_bare while leaving the Wilson Laplacian unscaled) and "
                "demonstrates decreasing finite-pitch anisotropy across pitch = 0.50 -> 0.35 rather than "
                "proving exact spacetime-hypercubic or interacting speed protection."
            ),
        },
        "checks": checks,
        "PASS": all(checks.values()),
        "physics_scope_note": (
            "Free-field speed-detuning, face-localization, and parameter-ledger audit on a common wall "
            "profile: (1) evaluates BOTH the exact Dual-London longitudinal Wronskian W_L(p) and "
            "1/G_LL(p) (verifying G_LL(p) = (cosh(pH) + p Y(p) sinh(pH)) / W_L(p) < 1e-13), confirming "
            "W_L(0) = H + 2 Y(0) > 0 (positive limiting photon residue R_0 = 1/W_L(0) > 0) so its "
            "massless pole inherits c_gamma = c_bare directly from the prescribed tangential dispersion "
            "(contrasting with the gapped electric-Higgs control m_gap = 0.3131); (2) verifies "
            "continuous-time/discrete-space 5D Wilson chiral modes have +-1 chirality, >99% opposite-face "
            "spatial localization (mean_u = +-3.91), nonzero finite-H residual mass (2.80e-4), and doubler "
            "gap > 3.0, with decreasing finite-pitch anisotropy on the tilted (2,-1) free-fermion front "
            "(scaling Dirac kinetic terms, Wilson Laplacian unscaled: 0.9885 -> 0.9945 at pitch 0.50 -> "
            "0.35); and (3) shows independent bare speed detunings propagate 1:1 (slopes 1.000) with zero "
            "dynamical attraction, requiring an explicit matched speed-ratio parameter in the universality "
            "ledger for non-symmetric hardware. Does NOT test exact spacetime-hypercubic symmetry or "
            "interacting gauge-dressed speeds."
        ),
    }


def main() -> None:
    t0 = time.perf_counter()
    print("[S23A] Running G1: Exact-Rational 4D Strings Closure & Noncompact 2-Form Inertia Audit...", flush=True)
    g1 = run_g1()
    print(f"[S23A] G1 PASS={g1['PASS']} (elapsed {time.perf_counter() - t0:.2f}s)", flush=True)

    print("[S23A] Running G2: Actual Matter-Pitch Pinning (Sea) & b/a_matter Scale-Separation Sweep...", flush=True)
    g2 = run_g2()
    print(f"[S23A] G2 PASS={g2['PASS']} (elapsed {time.perf_counter() - t0:.2f}s)", flush=True)

    print("[S23A] Running G3: 5D Fixed-Field-Space Villain Magnetic-Sheet Pre-MC Kill Screen...", flush=True)
    g3 = run_g3()
    print(f"[S23A] G3 PASS={g3['PASS']} (elapsed {time.perf_counter() - t0:.2f}s)", flush=True)

    print("[S23A] Running G4: Speed-Protection, Rotated-Front Isotropy, & Parameter Ledger...", flush=True)
    g4 = run_g4()
    print(f"[S23A] G4 PASS={g4['PASS']} (elapsed {time.perf_counter() - t0:.2f}s)", flush=True)

    all_pass = bool(g1["PASS"] and g2["PASS"] and g3["PASS"] and g4["PASS"])
    out = {
        "sprint": "S23A",
        "elapsed_seconds": float(time.perf_counter() - t0),
        "ALL_PASS": all_pass,
        "S23A_G1": g1,
        "S23A_G2": g2,
        "S23A_G3": g3,
        "S23A_G4": g4,
    }
    res_path = TIER1_DIR / "results" / "s23a_matter_pitch_pinning_villain_sheets_and_cone.json"
    res_path.parent.mkdir(parents=True, exist_ok=True)
    res_path.write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")
    print(f"[S23A] DONE ALL_PASS={all_pass} -> {res_path} ({out['elapsed_seconds']:.2f}s)", flush=True)


if __name__ == "__main__":
    main()
