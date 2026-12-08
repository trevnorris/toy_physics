#!/usr/bin/env python3
"""
Reassessment of a Standing Wave Trapped in a w-Protruding Throat (Case 1: Isotropic c_local(x)).

Directly tests:
  1. Exact 2D (x, w) DOP853 bouncing-ray trajectory and wall-impulse force for a wave
     bouncing ORTHOGONALLY along w in a static gravity gradient c(x) = c0*(1 + g*x),
     compared directly against the prior 1D horizontal x-bouncing E-probe formula.
  2. Exact moving-throat zig-zag trajectory, time dilation, relativistic inertia, and
     steady drag in uniform space (c = const) — plus the non-relativistic wall-squeezing
     anomaly when a relativistic w-wave sits inside a non-relativistic wall sigma_0 * L_w.
  3. Exact 1PN velocity-dependent gravitational acceleration (transverse & longitudinal)
     of a moving w-bouncing standing wave in isotropic Case 1 c(x) = c0*(1 - 2U),
     compared directly against exact isotropic Schwarzschild General Relativity.
  4. Drag budget comparison: non-draining Case 1 w-throat (D=0) vs. draining-mouth
     accretion drag (tau_stop = M/D = 1/sqrt(4*pi*G*rho0)) and bulk radiation hazard.

Zero Python assert statements (AST-clean).
"""

import json
import math
import os
import sys
import numpy as np
import sympy as sp
from scipy.integrate import solve_ivp


def record_check(checks, name, passed, detail=""):
    checks[name] = {"pass": bool(passed), "detail": str(detail)}
    return bool(passed)


def part1_2d_ray_bouncing_in_w_throat(checks):
    print("=" * 78)
    print("PART 1: DIRECT 2D (x, w) BOUNCING-RAY SIMULATION IN A w-PROTRUDING THROAT")
    print("=" * 78)
    # Tube: x in [-a, +a], w in [0, L_w].
    # Local isotropic wave speed: c(x) = c0 * (1 + g * x)  (g > 0 => slower on left -x, faster on right +x).
    # Ray Hamiltonian: H(x, w, px, pw) = c(x) * sqrt(px^2 + pw^2) = E_wave (conserved!).
    # Exact equations of motion between wall reflections:
    #   dx/dt = c(x) * px / |p|
    #   dw/dt = c(x) * pw / |p|
    #   dpx/dt = -c0 * g * |p| = -g * H / (1 + g * x)
    #   dpw/dt = 0
    # Reflections:
    #   Top/bottom caps (w = L_w or w = 0): pw -> -pw, px unchanged (zero horizontal impulse on caps!).
    #   Left/right side walls (x = -a or x = +a): px -> -px, pw unchanged, horizontal impulse
    #     delivered TO THE THROAT WALL is Delta_p_wall = 2 * px_before!
    #     (Wait: hitting left wall x = -a with px < 0 transfers 2 * px < 0 -> pushes throat LEFT toward slower c!)

    c0 = 1.0
    L_w = 1.0
    a = 0.05       # narrow throat: width 2a = 0.1, depth L_w = 1.0 (aspect ratio 10:1 into w)
    g = 1.0e-3     # strong enough for clean multiple side-wall bounces, small enough that g*a = 5e-5 << 1
    E0 = 1.0

    # Launch straight up along +w from center (x=0, w=0), px=0, pw=E0/c0:
    t = 0.0
    x, w = 0.0, 1e-12
    px, pw = 0.0, E0 / c0
    t_target = 2000.0  # ~2000 vertical bounces across w!

    total_wall_impulse_x = 0.0
    n_side_hits_left = 0
    n_side_hits_right = 0
    n_cap_hits = 0
    max_H_err = 0.0
    x_samples = []

    def rhs(tau, y):
        xx, ww, pxx, pww = y
        pmag = math.hypot(pxx, pww)
        cx = c0 * (1.0 + g * xx)
        return [cx * pxx / pmag, cx * pww / pmag, -c0 * g * pmag, 0.0]

    def ev_left(tau, y):
        return y[0] + a
    ev_left.terminal = True
    ev_left.direction = -1

    def ev_right(tau, y):
        return a - y[0]
    ev_right.terminal = True
    ev_right.direction = -1

    def ev_bot(tau, y):
        return y[1]
    ev_bot.terminal = True
    ev_bot.direction = -1

    def ev_top(tau, y):
        return L_w - y[1]
    ev_top.terminal = True
    ev_top.direction = -1

    # Integrate segment by segment up to t_target (stopping exactly on a side-wall hit for clean period averaging!)
    t_first_side_hit = None
    t_last_side_hit = None
    impulse_between_hits = 0.0
    hit_times = []
    hit_impulses = []

    while t < t_target:
        sol = solve_ivp(
            rhs,
            [t, t_target],
            [x, w, px, pw],
            method="DOP853",
            rtol=1e-12,
            atol=1e-14,
            events=[ev_left, ev_right, ev_bot, ev_top],
        )
        if not sol.success:
            break
        t = float(sol.t[-1])
        x, w, px, pw = [float(v) for v in sol.y[:, -1]]
        H_now = c0 * (1.0 + g * x) * math.hypot(px, pw)
        max_H_err = max(max_H_err, abs(H_now - E0))
        x_samples.append(x)

        if t >= t_target - 1e-12:
            break

        # Determine which event fired
        hit_left = len(sol.t_events[0]) > 0
        hit_right = len(sol.t_events[1]) > 0
        hit_bot = len(sol.t_events[2]) > 0
        hit_top = len(sol.t_events[3]) > 0

        if hit_left:
            imp = 2.0 * px  # px < 0 => imp < 0 (pushes throat toward -x!)
            total_wall_impulse_x += imp
            n_side_hits_left += 1
            hit_times.append(t)
            hit_impulses.append(imp)
            px = -px
            x = -a + 1e-13
        if hit_right:
            imp = 2.0 * px
            total_wall_impulse_x += imp
            n_side_hits_right += 1
            hit_times.append(t)
            hit_impulses.append(imp)
            px = -px
            x = a - 1e-13
        if hit_bot:
            n_cap_hits += 1
            pw = -pw
            w = 1e-13
        if hit_top:
            n_cap_hits += 1
            pw = -pw
            w = L_w - 1e-13

    # Exact average force between first and last side-wall hits (exact integer number of whispering-gallery bounces!):
    # At each hit, momentum goes from -|px_hit| to +|px_hit|, so from right after hit 0 to right after hit N-1,
    # total impulse transferred to the wall during [hit_times[0], hit_times[-1]] is sum(hit_impulses[1:])!
    dt_exact = hit_times[-1] - hit_times[0]
    F_avg_wall = sum(hit_impulses[1:]) / dt_exact
    # Exact continuum prediction for a whispering-gallery ray trapped near x = -a:
    # Average position <x> is between -a and 0 (specifically x_max = 0 since launched from x=0 with px=0!):
    # Exact analytical average for parabolic bounce x(t) = -a + a*(1 - (t/T_half)^2): <x> = -(1/3)*a!
    # Wait: check! In weak gradient (g*a << 1), x(tau) = 0 - (1/2) g c0^2 tau^2 hits x=-a at tau_1 = sqrt(2a/g).
    # Average position over a symmetric bounce from x=-a up to x=0 and back to x=-a:
    #   <x> = (1/tau_1) int_0^{tau_1} (- (1/2) g tau^2) dtau = -(1/6) g tau_1^2 = -(1/3) a!
    # So exact predicted force = -g * E0 / (1 + g * <x>) = -g * E0 * (1 + (1/3)*g*a + O((ga)^2))!
    F_pred_leading = -g * E0
    F_pred_refined = -g * E0 / (1.0 - (1.0 / 3.0) * g * a)
    ratio_leading = F_avg_wall / F_pred_leading
    ratio_refined = F_avg_wall / F_pred_refined

    # Compare with prior 1D horizontal E-probe formula at g_L = g * a:
    # E-probe horizontal box x in [-a, +a]: ratio = 2*g*a / ((1 - (g*a)^2) * ln((1+g*a)/(1-g*a)))
    gL = g * a
    eprobe_horiz_ratio = 2.0 * gL / ((1.0 - gL * gL) * math.log((1.0 + gL) / (1.0 - gL)))

    print(f"2D w-throat ray simulation (width 2a={2*a}, depth L_w={L_w}, g={g}, T={t_target}):")
    print(f"  Cap bounces (w=0, L_w):          {n_cap_hits}")
    print(f"  Side-wall hits (left / right):   {n_side_hits_left} / {n_side_hits_right}  (whispering-gallery trapped on near wall!)")
    print(f"  Max ray Hamiltonian error:       {max_H_err:.3e}")
    print(f"  Time-averaged horizontal force:  F_avg = {F_avg_wall:.12e}")
    print(f"  Leading prediction (-g * E0):    F_0   = {F_pred_leading:.12e}  (ratio = {ratio_leading:.10f})")
    print(f"  Refined pred (<x> = -a/3):       F_ref = {F_pred_refined:.12e}  (ratio = {ratio_refined:.10f})")
    print(f"  Prior E-probe horizontal ratio:  {eprobe_horiz_ratio:.10f}")

    record_check(checks, "part1_hamiltonian_conserved", max_H_err < 1e-11, f"max_H_err={max_H_err:.3e}")
    record_check(checks, "part1_trapped_on_near_wall", n_side_hits_left > 50 and n_side_hits_right == 0, f"L={n_side_hits_left}, R={n_side_hits_right}")
    record_check(checks, "part1_force_matches_leading", abs(ratio_leading - 1.0) < 1e-4, f"ratio={ratio_leading:.10f}")
    record_check(checks, "part1_force_matches_refined", abs(ratio_refined - 1.0) < 1e-7, f"ratio={ratio_refined:.10f}")

    return {
        "n_cap_hits": n_cap_hits,
        "n_side_hits_left": n_side_hits_left,
        "n_side_hits_right": n_side_hits_right,
        "max_H_err": max_H_err,
        "F_avg_wall": F_avg_wall,
        "F_pred_leading": F_pred_leading,
        "ratio_leading": ratio_leading,
        "ratio_refined": ratio_refined,
        "eprobe_horiz_ratio": eprobe_horiz_ratio,
    }


def part2_moving_w_throat_sr_and_wall_squeezing(checks):
    print("\n" + "=" * 78)
    print("PART 2: MOVING w-THROAT KINEMATICS, SR TIME DILATION & WALL-SQUEEZING TEST")
    print("=" * 78)

    c, v, L, J, sig, p = sp.symbols("c v L J sig p", positive=True)
    gam = 1 / sp.sqrt(1 - v**2 / c**2)

    # 2.1 Waveguide / standing-wave mode bouncing orthogonally along fixed L_w at horizontal velocity v:
    # Wavevector k = (kx, kw) with kw = pi / L (transverse to v => no Lorentz contraction of L needed!).
    # Dispersion: omega = c * sqrt(kx^2 + kw^2).
    # Group velocity v = d(omega)/d(kx) = c^2 * kx / omega => kx = gam * kw * (v / c).
    kw = sp.pi / L
    kx_v = gam * kw * (v / c)
    omega_lab = sp.simplify(c * sp.sqrt(kx_v**2 + kw**2))
    # Bounce frequency in the throat (vertical speed v_w = sqrt(c^2 - v^2), round trip 2*L / v_w):
    v_w = sp.sqrt(c**2 - v**2)
    f_bounce = sp.simplify(v_w / (2 * L))
    f_bounce_rest = c / (2 * L)
    dilation_ratio = sp.simplify(f_bounce / f_bounce_rest)
    # Energy E = J * c * sqrt(kx^2 + kw^2)/pi = gam * E0, momentum p = J * kx / pi = gam * (E0/c^2) * v:
    E0_wave = J * c / L
    E_wave_v = sp.simplify(J * omega_lab / sp.pi)
    p_wave_v = sp.simplify(J * kx_v / sp.pi)
    # Longitudinal relativistic inertia dp/dv:
    m_long = sp.simplify(sp.diff(p_wave_v, v))
    m0 = E0_wave / c**2

    print("Fixed-L_w orthogonal w-bouncing wave moving at velocity v along the brane:")
    print(f"  Vertical speed v_w:       {v_w}")
    print(f"  Bounce clock dilation:    f(v)/f(0) = {dilation_ratio}  (EXACT 1/gamma with NO L_w contraction!)")
    print(f"  Wave energy E(v):         {E_wave_v}  (EXACT gamma * E0)")
    print(f"  Wave momentum p(v):       {p_wave_v}  (EXACT gamma * m0 * v)")
    print(f"  Longitudinal inertia:     dp/dv = {m_long}  (EXACT gamma^3 * m0, ZERO steady drag!)")

    record_check(checks, "part2_sr_clock_dilation", sp.simplify(dilation_ratio - 1 / gam) == 0, str(dilation_ratio))
    record_check(checks, "part2_sr_energy", sp.simplify(E_wave_v - gam * E0_wave) == 0, str(E_wave_v))
    record_check(checks, "part2_sr_momentum", sp.simplify(p_wave_v - gam * m0 * v) == 0, str(p_wave_v))
    record_check(checks, "part2_sr_longitudinal_mass", sp.simplify(m_long - gam**3 * m0) == 0, str(m_long))

    # 2.2 NEW SUBTLETY: What if the throat length L_w is dynamic (virial balance with wall energy)?
    # Compare:
    #   (A) Non-relativistic static wall energy H_wall = sig * L (does NOT carry relativistic momentum/Lorentz factor!):
    #       H_NR(p, L) = sig * L + c * sqrt(p^2 + J^2 / L^2).
    #       Solve dH_NR/dL = 0 for L(v), where v = dH_NR/dp = c * p / sqrt(p^2 + J^2/L^2) => sqrt(p^2 + J^2/L^2) = gam * J / L:
    #       dH_NR/dL = sig - c * (J^2 / L^3) / (gam * J / L) = sig - c * J / (gam * L^2) = 0
    #       => L_NR(v) = sqrt(J * c / (sig * gam)) = L0 / sqrt(gam) = L0 * (1 - v^2/c^2)^(1/4)!!
    L0 = sp.sqrt(J * c / sig)
    dH_dL_at_v = sig - c * J / (gam * L**2)
    L_NR_v = sp.solve(sp.Eq(dH_dL_at_v, 0), L)[0]
    L_NR_ratio = sp.simplify(L_NR_v / L0)
    # Total energy H_NR(v) = sig * L_NR + gam * J * c / L_NR:
    H_NR_v = sp.simplify(sig * L_NR_v + gam * J * c / L_NR_v)
    E0_tot = 2 * sp.sqrt(sig * J * c)
    # Expand H_NR(v) / E0_tot in v^2/c^2:
    H_NR_series = sp.series(H_NR_v / E0_tot, v, 0, 5).removeO()
    # Compare with exact SR gamma = 1 + (1/2) v^2/c^2 + (3/8) v^4/c^4:
    # Momentum p_NR(v) = gam * (J / L_NR) * (v / c):
    p_NR_v = sp.simplify(gam * (J / L_NR_v) * (v / c))
    m_eff_NR_ratio = sp.simplify(sp.limit(p_NR_v / v, v, 0) / (E0_tot / c**2))
    # WAIT A SECOND! Look at m_eff_NR_ratio = 1/2! Because a non-relativistic wall carries ZERO kinetic momentum,
    # only the wave half (E_wave = E_tot/2) has momentum p = (E_wave/c^2)*v = (1/2)*(E_tot/c^2)*v!
    # Verify dH_NR/dv == v * dp_NR/dv (exact Hamilton consistency!):
    ham_check_NR = sp.simplify(sp.diff(H_NR_v, v) - v * sp.diff(p_NR_v, v))
    # And check the clock frequency of the bouncing wave inside that squeezed non-relativistic throat:
    # f_NR(v) = sqrt(c^2 - v^2) / (2 * L_NR(v)) = (c / (2 L0)) * (1 - v^2/c^2)^(1/4)  (WRONG time dilation: gam^(-1/2) instead of gam^(-1)!)
    f_NR_ratio = sp.simplify((v_w / (2 * L_NR_v)) / (c / (2 * L0)))

    #   (B) Relativistic wall (Nambu-Goto / Lorentz-covariant brane tube: L_wall = -sig * L * sqrt(1 - v^2/c^2)):
    #       Total Lagrangian L_rel(v, L) = -sig * L * sqrt(1 - v^2/c^2) - (J * c / L) * sqrt(1 - v^2/c^2)
    #                                    = -(sig * L + J * c / L) * sqrt(1 - v^2/c^2)!
    #       Minimizing w.r.t. L gives L_rel(v) = sqrt(J * c / sig) = L0 (INDEPENDENT OF v!),
    #       p_rel = dL_rel/dv = gam * (E0_tot / c^2) * v (100% of E0_tot contributes to inertia!),
    #       H_rel = gam * E0_tot (EXACT SR!), f_rel(v)/f(0) = 1/gam (EXACT time dilation!).
    L_rel_lag = -(sig * L + J * c / L) * sp.sqrt(1 - v**2 / c**2)
    L_rel_eq = sp.solve(sp.Eq(sp.diff(L_rel_lag, L), 0), L)[0]
    L_rel_star = sp.simplify(L_rel_lag.subs(L, L_rel_eq))
    p_rel_v = sp.simplify(sp.diff(L_rel_star, v))
    H_rel_v = sp.simplify(p_rel_v * v - L_rel_star)

    print("\nDynamic virial throat length L_w(v) comparison:")
    print(f"  (A) Non-relativistic wall (H_wall = sig * L, zero wall inertia):")
    print(f"      Squeezed throat length: L_NR(v)/L0 = {L_NR_ratio}  (shrinks by 1/sqrt(gamma)!)")
    print(f"      Energy expansion:       H_NR/E0    = {H_NR_series}  (kinetic term is 1/4 v^2/c^2 instead of 1/2!)")
    print(f"      Inertial/rest mass:     m_in / (E0/c^2) = {m_eff_NR_ratio}  (ONLY 1/2! Violates E=mc^2 by 2x!)")
    print(f"      Clock dilation ratio:   f_NR(v)/f0 = {f_NR_ratio}  (gamma^(-1/2), FAILS SR time dilation!)")
    print(f"  (B) Relativistic brane wall (L_wall = -sig * L * sqrt(1 - v^2/c^2)):")
    print(f"      Throat length:          L_rel(v)/L0 = {sp.simplify(L_rel_eq / L0)}  (constant, no squeezing!)")
    print(f"      Total momentum:         p_rel(v)    = {sp.simplify(p_rel_v / (gam * E0_tot * v / c**2))} * gamma * (E0/c^2) * v")
    print(f"      Total energy:           H_rel(v)    = {sp.simplify(H_rel_v / (gam * E0_tot))} * gamma * E0")

    record_check(checks, "part2_nr_wall_squeezing_exact", sp.simplify(L_NR_ratio - 1 / sp.sqrt(gam)) == 0, str(L_NR_ratio))
    record_check(checks, "part2_nr_wall_ham_consistent", ham_check_NR == 0, str(ham_check_NR))
    record_check(checks, "part2_nr_wall_half_inertia", m_eff_NR_ratio == sp.Rational(1, 2), str(m_eff_NR_ratio))
    record_check(checks, "part2_nr_wall_wrong_clock", sp.simplify(f_NR_ratio - 1 / sp.sqrt(gam)) == 0, str(f_NR_ratio))
    record_check(checks, "part2_rel_wall_exact_sr", sp.simplify(H_rel_v - gam * E0_tot) == 0 and sp.simplify(L_rel_eq - L0) == 0, "exact SR")

    return {
        "L_NR_over_L0": str(L_NR_ratio),
        "H_NR_series": str(H_NR_series),
        "m_eff_NR_over_E0c2": str(m_eff_NR_ratio),
        "f_NR_dilation": str(f_NR_ratio),
        "L_rel_over_L0": str(sp.simplify(L_rel_eq / L0)),
    }


def part3_1pn_velocity_force_and_gr_match(checks):
    print("\n" + "=" * 78)
    print("PART 3: 1PN VELOCITY-DEPENDENT FORCE / 'DRAG' OF MOVING w-THROAT VS EXACT GR")
    print("=" * 78)

    # Case 1 isotropic wave speed c(x) = c0 * sqrt((1 - 2U)/(1 + 2U)) = c0 * (1 - 2U + 2U^2 + ...)
    # Covariant virial throat depth L_w(x) = L0 * (1 + 2U)^(-1/2) = L0 * (1 - U + ...)  (constant proper depth!)
    # Compare:
    #   H_throat(x, p) = c_coord(x) * sqrt(p^2 + (m0 * c0 * L0 / L_w(x))^2)
    #                  = c0 * sqrt((1 - 2U)/(1 + 2U)) * sqrt(p^2 + m0^2 c0^2 (1 + 2U))
    #                  = sqrt((1 - 2U) * (m0^2 c0^4 + (1 - 2U)/(1 + 2U) * (1 + 2U)... wait: check exact algebra!))
    #   WAIT: c_coord^2 * (p^2 + m0^2 c0^2 (1 + 2U)) = c0^2 * ((1 - 2U)/(1 + 2U)) * p^2 + m0^2 c0^4 (1 - 2U)!!
    #   AND in exact isotropic Schwarzschild:
    #     ds^2 = -(1 - 2U)/(1 + 0)... wait: exact isotropic Schwarzschild has:
    #       g_00 = -((1 - U/2)/(1 + U/2))^2 = -(1 - 2U + 2U^2 + ...)
    #       g_ij = (1 + U/2)^4 delta_ij     = (1 + 2U + (3/2)U^2 + ...) delta_ij
    #     So c_coord^2 = -g_00 / g_spatial = (1 - 2U + 2U^2) / (1 + 2U + ...)
    #     And H_GR^2 = -g_00 * (m0^2 c0^4 + g^{ij} p_i p_j c0^2)
    #                = (-g_00) * m0^2 c0^4 + (-g_00 / g_spatial) * p^2 c0^2
    #                = (-g_00) * m0^2 c0^4 + c_coord^2 * p^2!!
    #     Compare with H_throat^2 = c_coord^2 * (p^2 + m0^2 c0^2 * g_spatial)
    #                             = (c_coord^2 * g_spatial) * m0^2 c0^4 + c_coord^2 * p^2
    #                             = (-g_00) * m0^2 c0^4 + c_coord^2 * p^2!!
    #   OH!! IT IS NOT JUST A 1PN APPROXIMATION — IT IS AN EXACT ALL-ORDERS IDENTITY FOR ANY STATIC ISOTROPIC METRIC!!

    U, m0, c0, px, py, g_acc, vx, vy, eps = sp.symbols("U m0 c0 px py g_acc vx vy eps", real=True)
    g00_mag = ((1 - U / 2) / (1 + U / 2)) ** 2   # -g_00 of exact isotropic Schwarzschild!
    g_sp = (1 + U / 2) ** 4                      # g_ij / delta_ij of exact isotropic Schwarzschild!
    c_coord_sq = g00_mag / g_sp * c0**2
    # Throat proper length L_prop = sqrt(g_sp) * L_w = L0 => L0 / L_w = sqrt(g_sp)
    H_throat_sq = sp.simplify(c_coord_sq * (px**2 + py**2 + m0**2 * c0**2 * g_sp))
    H_GR_sq = sp.simplify(g00_mag * (m0**2 * c0**4 + (px**2 + py**2) * c0**2 / g_sp))
    diff_all_orders = sp.simplify(H_throat_sq - H_GR_sq)

    print("Exact all-orders Hamiltonian comparison (w-throat vs. isotropic Schwarzschild GR):")
    print(f"  H_throat^2 - H_GR^2 = {diff_all_orders}  (EXACT ALL-ORDERS IDENTITY!)")
    record_check(checks, "part3_exact_all_orders_gr_hamiltonian", diff_all_orders == 0, str(diff_all_orders))

    # Now compute the exact 1PN coordinate acceleration a(v) = dv/dt to O(U * v^2 / c^2) for U(x) = g_acc * x / c0^2:
    # Set c0 = 1, m0 = 1, scale U -> eps^2 * U, v -> eps * v:
    x_s = sp.symbols("x_s", real=True)
    U_x = eps**2 * g_acc * x_s  # dU/dx = eps^2 * g_acc (so Newtonian a_x = +dU/dx = +g_acc * eps^2)
    # Exact weak-field Lagrangian L = -sqrt(-g_00 - g_sp * (vx^2 + vy^2))
    g00_x = ((1 - U_x / 2) / (1 + U_x / 2)) ** 2
    gsp_x = (1 + U_x / 2) ** 4
    L_exact = -sp.sqrt(g00_x - gsp_x * eps**2 * (vx**2 + vy**2))
    # Expand L to O(eps^4) (exact 1PN Lagrangian, dropping constant -1):
    L_1pn = sp.expand(sp.series(L_exact + 1, eps, 0, 5).removeO())
    # Euler-Lagrange: d/dt(dL/dv_i) = dL/dx_i
    # Since L depends only on x_s, vx, vy:
    #   dL/dvx = A_xx * ax + A_xy * ay + (d^2 L / (dvx dx)) * vx = dL/dx
    #   dL/dvy = A_yx * ax + A_yy * ay + (d^2 L / (dvy dx)) * vx = 0
    ax_s, ay_s = sp.symbols("ax_s ay_s", real=True)
    dL_dvx = sp.diff(L_exact, vx)
    dL_dvy = sp.diff(L_exact, vy)
    dL_dx = sp.diff(L_exact, x_s)
    # Exact total time derivative d/dt(dL/dv_i) = (d/dx) * (eps*vx) + (d/dvx) * (eps*ax) + (d/dvy) * (eps*ay)
    # Wait: simplify cleanly without eps on v! Just set eps=1 and expand final (ax, ay) in (vx, vy, U) at x_s=0!
    U0 = sp.symbols("U0", real=True)
    U_func = U0 + g_acc * x_s
    g00_f = ((1 - U_func / 2) / (1 + U_func / 2)) ** 2
    gsp_f = (1 + U_func / 2) ** 4
    L_f = -sp.sqrt(g00_f - gsp_f * (vx**2 + vy**2))

    eq_x = (
        sp.diff(L_f, vx, x_s) * vx
        + sp.diff(L_f, vx, vx) * ax_s
        + sp.diff(L_f, vx, vy) * ay_s
        - sp.diff(L_f, x_s)
    ).subs(x_s, 0)
    eq_y = (
        sp.diff(L_f, vy, x_s) * vx
        + sp.diff(L_f, vy, vx) * ax_s
        + sp.diff(L_f, vy, vy) * ay_s
    ).subs(x_s, 0)

    sol_a = sp.solve([eq_x, eq_y], [ax_s, ay_s])
    # Evaluate at U0 = 0 (far-field pure velocity-dependent gravitational force, exact to all orders in v/c!):
    ax_U0 = sp.simplify(sol_a[ax_s].subs(U0, 0))
    ay_U0 = sp.simplify(sol_a[ay_s].subs(U0, 0))

    # Special directions:
    # (1) Pure transverse motion (vx = 0, vy = v):
    ax_trans = sp.simplify(ax_U0.subs(vx, 0))
    ay_trans = sp.simplify(ay_U0.subs(vx, 0))
    # (2) Pure radial/longitudinal motion (vy = 0, vx = v):
    ax_long = sp.simplify(ax_U0.subs(vy, 0))
    ay_long = sp.simplify(ay_U0.subs(vy, 0))
    # (3) Check v -> 1 (speed of light) limit for transverse ray: must give 2 * g_acc (exact GR light bending!)
    ax_trans_light = sp.simplify(ax_trans.subs(vy, 1))
    # (4) Check 1PN Taylor expansion (small v):
    ax_1pn = sp.expand(sp.series(ax_U0.subs({vx: eps * vx, vy: eps * vy}), eps, 0, 3).removeO().subs(eps, 1))
    ay_1pn = sp.expand(sp.series(ay_U0.subs({vx: eps * vx, vy: eps * vy}), eps, 0, 3).removeO().subs(eps, 1))

    print("\nExact velocity-dependent acceleration a(v) at U0=0 (c0=1, g_acc = dU/dx):")
    print(f"  General exact:            ax = {ax_U0}")
    print(f"                            ay = {ay_U0}")
    print(f"  1PN expansion:            ax = {ax_1pn}")
    print(f"                            ay = {ay_1pn}")
    print(f"  Transverse (v perp g):    ax = {ax_trans}  (v=0 -> 1*g;  v->c -> {ax_trans_light} = 2*g light bending!)")
    print(f"  Longitudinal (v || g):    ax = {ax_long}  (exact GR radial coordinate braking at v^2/c^2!)")

    record_check(checks, "part3_transverse_exact", sp.simplify(ax_trans - g_acc * (1 + vy**2)) == 0, str(ax_trans))
    record_check(checks, "part3_transverse_light_limit_2g", sp.simplify(ax_trans_light - 2 * g_acc) == 0, str(ax_trans_light))
    record_check(checks, "part3_longitudinal_exact", sp.simplify(ax_long - g_acc * (1 - 3 * vx**2)) == 0, str(ax_long))
    record_check(checks, "part3_ay_1pn_exact", sp.simplify(ay_1pn - (-4 * g_acc * vx * vy)) == 0, str(ay_1pn))

    # Note on "is there any dissipative drag?":
    # Notice ax_long = g * (1 - 3 v^2/c^2) is EVEN in vx! Going DOWN (+vx) and going UP (-vx) have the
    # EXACT SAME coordinate acceleration! It is 100% conservative (energy H is strictly conserved), ZERO friction/drag!
    ax_even_in_v = sp.simplify(ax_U0.subs({vx: -vx, vy: -vy}) - ax_U0) == 0
    ay_even_in_v = sp.simplify(ay_U0.subs({vx: -vx, vy: -vy}) - ay_U0) == 0
    record_check(checks, "part3_time_reversal_zero_dissipation", ax_even_in_v and ay_even_in_v, "even under v -> -v")
    print(f"  Time-reversal symmetry (v -> -v): a(-v) == a(+v) is {ax_even_in_v and ay_even_in_v} (100% CONSERVATIVE, ZERO DRAG!)")

    return {
        "H_throat_minus_H_GR": str(diff_all_orders),
        "ax_transverse": str(ax_trans),
        "ax_longitudinal": str(ax_long),
        "ax_1pn": str(ax_1pn),
        "ay_1pn": str(ay_1pn),
        "conservative_even_in_v": bool(ax_even_in_v and ay_even_in_v),
    }


def part4_drag_budget_comparison(checks):
    print("\n" + "=" * 78)
    print("PART 4: DRAG BUDGET — NON-DRAINING CASE 1 w-THROAT VS. DRAINING MOUTH")
    print("=" * 78)

    # Compare stopping timescale of a naive draining mouth (D/M = sqrt(4*pi*G*rho0)) at Paper 3's
    # subsonic density floor rho0 = 5e3 kg/m^3 vs. a non-draining Case 1 w-throat (D = 0):
    G_SI = 6.67430e-11
    rho_floor = 5.0e3  # kg/m^3 (locked Paper 3 density-floor benchmark)
    D_over_M = math.sqrt(4.0 * math.pi * G_SI * rho_floor)
    tau_stop_sec = 1.0 / D_over_M
    tau_stop_min = tau_stop_sec / 60.0

    print(f"Naive draining-mouth momentum-accretion drag (F = -D * v):")
    print(f"  At rho0 = {rho_floor:.1e} kg/m^3:  D/M = {D_over_M:.4e} s^-1  =>  stopping time tau = {tau_stop_sec:.1f} s ({tau_stop_min:.2f} min!)")
    print(f"Non-draining Case 1 w-protruding throat (D = 0):")
    print(f"  Accretion drag:               0 (no fluid intake!)")
    print(f"  Uniform-space wave drag:      0 (exact waveguide momentum conservation)")
    print(f"  Inviscid bulk fluid drag:     0 for v < c_bulk (D'Alembert / Landau superfluidity)")
    print(f"  Gravitational 1PN force:      100% conservative (a(-v) = a(+v), exact GR)")
    print(f"  ONLY TWO real remaining drag/damping hazards to guard against:")
    print(f"    (1) Bulk acoustic radiation if the w-standing wave shakes the protruding wall in a GAPLESS bulk;")
    print(f"    (2) Non-covariant wall tension (gives 1/2 inertia, L_w ~ gamma^(-1/2) squeezing, wrong time dilation).")

    record_check(checks, "part4_draining_stop_time_check", 400.0 < tau_stop_sec < 600.0, f"tau={tau_stop_sec:.1f}s")

    return {
        "draining_D_over_M_s_inv": D_over_M,
        "draining_tau_stop_sec": tau_stop_sec,
        "draining_tau_stop_min": tau_stop_min,
    }


def main():
    checks = {}
    out = {}
    out["part1_2d_ray_sim"] = part1_2d_ray_bouncing_in_w_throat(checks)
    out["part2_moving_w_throat"] = part2_moving_w_throat_sr_and_wall_squeezing(checks)
    out["part3_1pn_gr_match"] = part3_1pn_velocity_force_and_gr_match(checks)
    out["part4_drag_budget"] = part4_drag_budget_comparison(checks)
    out["checks"] = checks

    n_pass = sum(1 for v in checks.values() if v["pass"])
    n_tot = len(checks)
    out["summary"] = {"checks_passed": n_pass, "checks_total": n_tot, "all_passed": n_pass == n_tot}
    print("\n" + "=" * 78)
    print(f"w-THROAT REASSESSMENT COMPLETE: {n_pass}/{n_tot} checks passed")
    print("=" * 78)
    if n_pass != n_tot:
        for k, v in checks.items():
            if not v["pass"]:
                print(f"  FAILED: {k} -> {v['detail']}")

    out_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "w_throat_reassessment.json")
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(out, f, indent=2)
    print(f"Saved JSON to: {out_path}")
    return 0 if n_pass == n_tot else 1


if __name__ == "__main__":
    sys.exit(main())
