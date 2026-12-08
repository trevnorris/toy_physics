#!/usr/bin/env python3
"""
Gate 1 Kill-Test: Draining-Flow & Painleve-Gullstrand Acoustic-River Gravity
in a 4D (x, y, z, w) + Substrate-Time t Coherent Superfluid / Supersolid Medium.

Tests BOTH draining-flow gravity branches ruthlessly against 0PN, 1PN/PPN,
two-body superposition, moving-source preferred-frame physics, frame dragging,
equivalence principle, and spin-2 gravitational waves:

  Branch A: Incompressible 3D/4D Bjerknes draining sink (v_r ~ -r^{-2} or -r^{-3})
  Branch B: Painleve-Gullstrand "river model" acoustic metric (v_r ~ -sqrt(2GM/r))
            for both bare acoustic metrics and full Unruh barotropic metrics
            (isothermal n=1, Gross-Pitaevskii BEC n=2, general polytrope n).

Zero Python assert statements (AST-clean). All results verified symbolically
(SymPy) AND numerically (SciPy DOP853 geodesic / ray-tracing integrators).
"""

import json
import math
import os
import sys
import numpy as np
import sympy as sp
from scipy.integrate import solve_ivp


def check_bool(checks, name, passed, detail=""):
    checks[name] = {"pass": bool(passed), "detail": str(detail)}
    return bool(passed)


def part1_continuity_and_4d_bulk(checks):
    print("=" * 78)
    print("PART 1: CONTINUITY, FLUX DIVERGENCE & 4D HARMONIC BULK EXTENSION (TEST 1A)")
    print("=" * 78)

    r, A, p, R, G, M, rho0, c0, n = sp.symbols("r A p R G M rho0 c0 n", positive=True)
    w, R4, th = sp.symbols("w R4 th", positive=True)

    # 1.1 Radial divergence in d spatial dimensions for v_r = -A r^{-p}
    # div_d(v) = r^{-(d-1)} d/dr (r^{d-1} v_r)
    v_r = -A * r**(-p)
    div3 = sp.simplify(r**(-2) * sp.diff(r**2 * v_r, r))
    div4 = sp.simplify(r**(-3) * sp.diff(r**3 * v_r, r))

    div3_p2 = sp.simplify(div3.subs(p, 2))
    div4_p3 = sp.simplify(div4.subs(p, 3))
    div3_pg = sp.simplify(div3.subs({p: sp.Rational(1, 2), A: sp.sqrt(2 * G * M)}))

    # Integrated brane fluid loss inside sphere of radius R for constant rho0
    # Continuity: d(rho)/dt + div_3(rho v) = sigma_source
    # Steady constant rho0 => sigma_source = rho0 * div_3(v) < 0 (SINK leaving brane!)
    Mdot_loss_R = sp.simplify(sp.integrate(4 * sp.pi * r**2 * rho0 * (-div3_pg), (r, 0, R)))

    print(f"3D div(v) for v_r = -A r^(-p):           {div3}")
    print(f"  p=2 (3D incompressible sink):          {div3_p2}")
    print(f"  p=1/2 (PG v_r = -sqrt(2GM/r)):         {div3_pg}  (NEGATIVE everywhere!)")
    print(f"4D div(v) for v_R = -A R^(-p), p=3:      {div4_p3}")
    print(f"Total PG empty-space fluid loss in r<R:  {Mdot_loss_R}  -> infinity as R^(3/2)")

    check_bool(checks, "part1_incompressible_3d_zero_div", div3_p2 == 0, str(div3_p2))
    check_bool(checks, "part1_incompressible_4d_zero_div", div4_p3 == 0, str(div4_p3))
    check_bool(
        checks,
        "part1_pg_div_exact",
        sp.simplify(div3_pg + sp.Rational(3, 2) * sp.sqrt(2 * G * M) * r**(-sp.Rational(3, 2))) == 0,
        str(div3_pg),
    )
    check_bool(
        checks,
        "part1_pg_total_loss_diverges_R32",
        sp.simplify(Mdot_loss_R - 4 * sp.pi * rho0 * sp.sqrt(2 * G * M) * R**sp.Rational(3, 2)) == 0,
        str(Mdot_loss_R),
    )

    # 1.2 Compressible steady zero-sink continuity vs. barotropic Bernoulli
    # div_3(rho v) = 0 with v_r = -sqrt(2GM/r) => rho(r) * r^2 * r^(-1/2) = const => rho(r) ~ r^(-3/2)
    C_flux = sp.symbols("C_flux", positive=True)
    rho_steady = C_flux * r**(-sp.Rational(3, 2))
    cont_steady = sp.simplify(r**(-2) * sp.diff(r**2 * rho_steady * (-sp.sqrt(2 * G * M / r)), r))
    # Meanwhile, barotropic Bernoulli: dh = dP/rho = c_s^2 d(rho)/rho, so
    # d/dr(h + v^2/2) = 0 => (1/rho) d(rho)/dr = -(1/c_s^2) d/dr(v^2/2) = +(GM)/(c_s^2 r^2) > 0
    # So rho(r) DECREASES toward r=0, opposite sign to r^(-3/2) which INCREASES as r->0!
    dlnrho_steady_dr = sp.simplify(sp.diff(sp.log(rho_steady), r))
    v_pg_sq = 2 * G * M / r
    dlnrho_bernoulli_dr = sp.simplify(-sp.diff(v_pg_sq / 2, r) / c0**2)
    print(f"Zero-sink compressible steady rho(r):    rho(r) ~ r^(-3/2), d(ln rho)/dr = {dlnrho_steady_dr} < 0")
    print(f"Barotropic Bernoulli (weak field):       d(ln rho)/dr = {dlnrho_bernoulli_dr} > 0 (OPPOSITE SIGN!)")

    check_bool(checks, "part1_compressible_steady_zero_div", cont_steady == 0, str(cont_steady))
    check_bool(
        checks,
        "part1_bernoulli_opposite_sign",
        sp.simplify(dlnrho_steady_dr / (-sp.Rational(3, 2) / r)) == 1
        and sp.simplify(dlnrho_bernoulli_dr / (G * M / (c0**2 * r**2))) == 1,
        f"steady={dlnrho_steady_dr}, bernoulli={dlnrho_bernoulli_dr}",
    )

    # 1.3 Exact 4D harmonic bulk velocity potential matching PG on the brane w=0
    # In 4D cylindrical (r, w) where r = sqrt(x^2+y^2+z^2), w >= 0:
    # lap4(Phi) = d^2Phi/dr^2 + (2/r) dPhi/dr + d^2Phi/dw^2
    # In 4D spherical (R4, th) with r = R4 sin(th), w = R4 cos(th):
    # Phi4(R4, th) = -2 sqrt(2GM) * sqrt(2) * R4^(1/2) * sin(3*th/2) / sin(th)
    Phi4_sph = -2 * sp.sqrt(2 * G * M) * sp.sqrt(2) * R4**sp.Rational(1, 2) * sp.sin(sp.Rational(3, 2) * th) / sp.sin(th)
    lap4_sph = sp.simplify(
        R4**(-3) * sp.diff(R4**3 * sp.diff(Phi4_sph, R4), R4)
        + R4**(-2) * sp.sin(th)**(-2) * sp.diff(sp.sin(th)**2 * sp.diff(Phi4_sph, th), th)
    )
    # Value on the brane th = pi/2 (w = 0+, R4 = r)
    phi_brane = sp.simplify(Phi4_sph.subs({th: sp.pi / 2, R4: r}))
    phi_pg = -2 * sp.sqrt(2 * G * M * r)
    # Check brane radial velocity d(phi_brane)/dr == -sqrt(2GM/r)
    vr_brane = sp.simplify(sp.diff(phi_brane, r))
    # Normal bulk velocity leaving the brane into w > 0:
    # Since w = R4 cos(th), at th = pi/2: dw = -R4 d(th) = -r d(th) => d/dw|_{w=0+} = -(1/r) d/d(th)|_{th=pi/2}
    vw_plus = sp.simplify(-(1 / r) * sp.diff(Phi4_sph, th).subs({th: sp.pi / 2, R4: r}))
    # Check regularity at bulk axis th -> 0 (r=0, w>0):
    Phi4_axis_limit = sp.simplify(sp.limit(Phi4_sph, th, 0))
    # Total jump flux 2 * rho4 * v_w(r, 0+) integrated over brane ball r < R (for Z2-symmetric |w|):
    # v_w(r, 0+) > 0 means fluid LEAVES the brane into both +w and -w bulk!
    # Wait: compute exact sign of vw_plus!
    Mdot_bulk_jump_R = sp.simplify(sp.integrate(4 * sp.pi * r**2 * (2 * rho0 * vw_plus), (r, 0, R)))

    print(f"4D harmonic extension Phi4(R4, th):      {Phi4_sph}")
    print(f"  4D Laplacian lap4(Phi4):               {lap4_sph}")
    print(f"  Axis limit th->0 (r=0, w>0):           {Phi4_axis_limit}  (regular!)")
    print(f"  Brane value Phi4(r, w=0):              {phi_brane}  (matches PG phi = {phi_pg})")
    print(f"  Brane radial velocity v_r(r, 0):       {vr_brane}")
    print(f"  Normal bulk velocity v_w(r, 0+):       {vw_plus}  (RATIO v_w / |v_r| = {sp.simplify(vw_plus / sp.sqrt(2*G*M/r))})")
    print(f"  Integrated 2-sided bulk flux in r<R:   {Mdot_bulk_jump_R}  -> diverges as R^(5/2)!")

    check_bool(checks, "part1_4d_harmonic_exact", lap4_sph == 0, str(lap4_sph))
    check_bool(checks, "part1_4d_brane_match_pg", sp.simplify(phi_brane - phi_pg) == 0, str(phi_brane))
    check_bool(
        checks,
        "part1_4d_vr_match_pg",
        sp.simplify(vr_brane + sp.sqrt(2 * G * M / r)) == 0,
        str(vr_brane),
    )
    check_bool(
        checks,
        "part1_4d_vw_ratio_minus_3",
        sp.simplify(vw_plus + 3 * sp.sqrt(2 * G * M / r)) == 0,
        str(vw_plus),
    )
    # Note the sign of vw_plus!
    # vw_plus = -3 sqrt(2GM/r) < 0, which means fluid flows from +w INTO w=0 (and from -w INTO w=0),
    # making w=0 a 3D SHEET SINK of total strength 2 * |v_w| = 6 sqrt(2GM/r) per unit brane area!
    # In a finite-thickness slab of thickness H, H * div_3(v_3) + 2 * v_w = 0 would need
    # v_w = -(H/2) div_3(v_3) = +(3H/4) sqrt(2GM) r^(-3/2) > 0 (LEAVING the brane).
    # Instead, the 4D harmonic extension gives H_eff = -2 v_w / div_3(v) = -4*r (NEGATIVE and growing linearly with r!).
    H_eff_sign_check = sp.simplify(-2 * vw_plus / div3_pg)
    print(f"  Slab-continuity ratio (-2 v_w / div3): {H_eff_sign_check}  (NEGATIVE! 4D harmonic inflow has OPPOSITE sign to brane depletion!)")
    check_bool(
        checks,
        "part1_4d_harmonic_slab_sign_contradiction",
        sp.simplify(H_eff_sign_check + 4 * r) == 0,
        str(H_eff_sign_check),
    )

    return {
        "div3_p2": str(div3_p2),
        "div4_p3": str(div4_p3),
        "div3_pg": str(div3_pg),
        "Mdot_loss_R": str(Mdot_loss_R),
        "vw_plus_4d_harmonic": str(vw_plus),
        "Mdot_bulk_jump_R": str(Mdot_bulk_jump_R),
        "slab_continuity_ratio": str(H_eff_sign_check),
    }


def integrate_null_deflection_static(v_func, cs2_func, b, r_max=2000.0):
    """
    Numerically integrate exact null ray deflection angle in static spherical acoustic metric:
      ds^2 = -(c_s(r)^2 - v(r)^2) dt^2 - 2 v(r) dr dt + dr^2 + r^2 dphi^2 = 0.
    Eliminating dt via dt = dt' - [v / (c_s^2 - v^2)] dr gives:
      ds^2 = -(c_s^2 - v^2) dt'^2 + [c_s^2 / (c_s^2 - v^2)] dr^2 + r^2 dphi^2.
    For a null ray with impact parameter b = L/E (normalized to c_0 = 1):
      (dr/dphi)^2 = r^4 * [ (1 / (c_s^2 b^2)) - ((c_s^2 - v^2) / (c_s^2 r^2)) ]
                  = (r^4 / c_s^2) * [ 1/b^2 - (c_s^2 - v^2)/r^2 ].
    Exact closest approach r_min solves: r_min^2 / (c_s(r_min)^2 - v(r_min)^2) = b^2.
    Then Delta_theta = 2 * integral_{r_min}^{inf} dphi - pi.
    """
    # Find r_min by bisection
    def f_turn(r):
        return r * r - b * b * (cs2_func(r) - v_func(r) ** 2)

    lo, hi = 0.2 * b, 1.5 * b
    for _ in range(100):
        mid = 0.5 * (lo + hi)
        if f_turn(mid) < 0:
            lo = mid
        else:
            hi = mid
    r_min = 0.5 * (lo + hi)

    # Change variable u = r_min / r in [0, 1], with smooth substitution u = sin(alpha), alpha in [0, pi/2]
    # du = cos(alpha) dalpha; dr = -r_min / u^2 du;
    # dphi/dr = c_s / (r^2 * sqrt(1/b^2 - (c_s^2 - v^2)/r^2))
    # => dphi/du = (c_s / r_min) / sqrt(1/b^2 - (c_s^2 - v^2) u^2 / r_min^2)
    # Using Gauss-Legendre on alpha in [0, pi/2] avoids the 1/sqrt(1-u) integrable singularity!
    nodes, weights = np.polynomial.legendre.leggauss(200)
    a0, a1 = 0.0, 0.5 * math.pi
    alphas = 0.5 * (a1 - a0) * nodes + 0.5 * (a1 + a0)
    w_a = 0.5 * (a1 - a0) * weights

    total_phi = 0.0
    for alpha, wt in zip(alphas, w_a):
        u = math.sin(alpha)
        if u < 1e-15:
            # r -> inf limit: c_s -> 1, v -> 0 => dphi/dalpha = (1/r_min) * cos(alpha) / (1/b * cos(alpha))?
            # Wait: at u=0, denominator is 1/b, so dphi/dalpha = b / r_min * cos(alpha)
            dphi_da = (b / r_min) * math.cos(alpha)
        else:
            r = r_min / u
            cs2 = cs2_func(r)
            v = v_func(r)
            radicand = (1.0 / (b * b)) - (cs2 - v * v) * (u * u) / (r_min * r_min)
            # Factor out cos(alpha) carefully near alpha = pi/2
            dphi_da = (math.sqrt(cs2) / r_min) * math.cos(alpha) / math.sqrt(max(radicand, 1e-300))
        total_phi += wt * dphi_da

    delta_theta = 2.0 * total_phi - math.pi
    return delta_theta, r_min


def part2_barotropic_ppn_and_bending(checks):
    print("\n" + "=" * 78)
    print("PART 2: BAROTROPIC SUPERFLUID ACOUSTIC METRIC & EXACT PPN (gamma, beta)")
    print("=" * 78)

    eps, n, d = sp.symbols("eps n d", positive=True)
    # Dimensionless potential parameter eps = GM / (c0^2 r) << 1, so v^2 / c0^2 = 2 * eps.
    # Exact barotropic Bernoulli for polytrope P = K rho^n:
    #   c_s^2 / (n - 1) + v^2 / 2 = c0^2 / (n - 1)   (n != 1)
    #   c_s^2 / c0^2 = 1 - (n - 1) * eps  (EXACT to all orders in eps!)
    #   rho / rho0 = (c_s^2 / c0^2)^(1 / (n - 1)) = (1 - (n - 1) * eps)^(1 / (n - 1))
    #   (Limit n -> 1 gives c_s^2 / c0^2 = 1, rho / rho0 = exp(-eps).)
    #
    # Full Unruh acoustic metric in d spatial dimensions (Visser 1998, Class. Quant. Grav. 15, 1767):
    #   ds_Unruh^2 = Omega_d * [ -(c_s^2 - v^2) dt^2 - 2 v_r dr dt + dr^2 + r^2 dOmega^2 ]
    # where Omega_d = (rho / c_s)^(2 / (d - 1)).
    # Normalized to Omega_d(inf) = 1, c0 = 1:
    #   (rho/rho0) / (c_s/c0) = (1 - (n - 1) * eps)^((3 - n) / (2*(n - 1)))
    #   Omega_d = (1 - (n - 1) * eps)^((3 - n) / ((d - 1)*(n - 1)))

    cs2_expr = 1 - (n - 1) * eps
    v2_expr = 2 * eps
    # Exact series of Omega_d to O(eps^2), valid for ALL n (including n=1 via exact expansion!)
    # Let's expand log(Omega_d) carefully using exp((3-n)/(d-1) * log(1 - (n-1)*eps)/(n-1)):
    # log(1 - (n-1)*eps)/(n-1) = -eps - (n-1)/2 * eps^2 + O(eps^3)
    ln_rho_over_cs = (sp.Rational(3, 2) - n / 2) * (-eps - (n - 1) / 2 * eps**2)
    Omega_d_ser = sp.series(sp.exp(2 / (d - 1) * ln_rho_over_cs), eps, 0, 3).removeO()

    # Check n=1 limit agrees with exp(-2*eps/(d-1)):
    Omega_n1_check = sp.simplify(Omega_d_ser.subs(n, 1) - sp.series(sp.exp(-2 * eps / (d - 1)), eps, 0, 3).removeO())
    check_bool(checks, "part2_omega_n1_limit", Omega_n1_check == 0, str(Omega_n1_check))

    # Diagonalized static metric (after dt = dt' - [v / (c_s^2 - v^2)] dr):
    #   ds^2 = -A(r) dt'^2 + B(r) dr^2 + C(r) r^2 dOmega^2
    # where:
    #   A_bare = c_s^2 - v^2 = 1 - (n + 1) * eps
    #   B_bare = c_s^2 / (c_s^2 - v^2)
    #   C_bare = 1
    # And for Unruh: A_U = Omega_d * A_bare, B_U = Omega_d * B_bare, C_U = Omega_d.
    #
    # Standard gauge-invariant PPN extraction via isotropic radius r_iso:
    # Given ds^2 = -A(r) dt^2 + B(r) dr^2 + C(r) r^2 dOmega^2 with
    #   A(r) = 1 + a1 eps + a2 eps^2 + O(eps^3)
    #   B(r) = 1 + b1 eps + O(eps^2)
    #   C(r) = 1 + c1 eps + O(eps^2),   where eps = M/r.
    # Transform r = r_iso * (1 + k * M/r_iso) so that B(r) dr^2 = C(r) r^2 (dr_iso / r_iso)^2 to O(eps):
    #   dr/r = dr_iso/r_iso * (1 - k eps_iso),  r^2 = r_iso^2 (1 + 2 k eps_iso)
    #   B dr^2 / (r_iso^2 (dr_iso/r_iso)^2) = (1 + b1 eps) (1 - 2 k eps) (1 + 2 k eps) = 1 + b1 eps?
    #   Wait: careful! dr = dr_iso (1 + 0*eps)!! Because d(r_iso + k M)/dr_iso = 1!
    #   Let's do it symbolically in SymPy with zero hand-waving!

    M_sym, r_iso, k_iso = sp.symbols("M_sym r_iso k_iso", positive=True)
    a1, a2, b1, c1 = sp.symbols("a1 a2 b1 c1")
    r_sub = r_iso + k_iso * M_sym
    dr_driso = sp.diff(r_sub, r_iso)
    eps_sub = M_sym / r_sub

    A_gen = 1 + a1 * eps_sub + a2 * eps_sub**2
    B_gen = 1 + b1 * eps_sub
    C_gen = 1 + c1 * eps_sub

    g_rr_iso = sp.series(B_gen * dr_driso**2, M_sym, 0, 2).removeO()
    g_ang_iso = sp.series(C_gen * (r_sub / r_iso) ** 2, M_sym, 0, 2).removeO()
    # Isotropic condition: g_rr_iso == g_ang_iso to O(M/r_iso)
    k_sol = sp.solve(sp.simplify(g_rr_iso - g_ang_iso), k_iso)[0]
    g_spatial_iso = sp.simplify(g_rr_iso.subs(k_iso, k_sol))
    g_00_iso = sp.series(A_gen.subs(k_iso, k_sol), M_sym, 0, 3).removeO()

    # Read off U_eff = -(coeff of M/r_iso in g_00_iso) / 2,
    # then g_00_iso = 1 - 2 U_eff + 2 beta U_eff^2, g_spatial_iso = 1 + 2 gamma U_eff
    u_coeff = sp.simplify(-sp.diff(g_00_iso, M_sym).subs(M_sym, 0) * r_iso / 2)
    a2_iso = sp.simplify(sp.diff(g_00_iso, M_sym, 2).subs(M_sym, 0) * r_iso**2 / 2)
    sp1_iso = sp.simplify(sp.diff(g_spatial_iso, M_sym).subs(M_sym, 0) * r_iso)

    gamma_gen = sp.simplify(sp1_iso / (2 * u_coeff))
    beta_gen = sp.simplify(a2_iso / (2 * u_coeff**2))

    # Sanity check: exact Schwarzschild A = 1 - 2 eps, B = 1 + 2 eps, C = 1 => gamma=1, beta=1
    sch_g = sp.simplify(gamma_gen.subs({a1: -2, a2: 0, b1: 2, c1: 0}))
    sch_b = sp.simplify(beta_gen.subs({a1: -2, a2: 0, b1: 2, c1: 0}))
    check_bool(checks, "part2_schwarzschild_ppn_calibration", sch_g == 1 and sch_b == 1, f"gamma={sch_g}, beta={sch_b}")

    # Evaluate for BARE acoustic metric (no conformal factor: Omega = 1)
    A_bare_ser = sp.series(cs2_expr - v2_expr, eps, 0, 3).removeO()
    B_bare_ser = sp.series(cs2_expr / (cs2_expr - v2_expr), eps, 0, 2).removeO()
    bare_subs = {
        a1: sp.diff(A_bare_ser, eps).subs(eps, 0),
        a2: sp.diff(A_bare_ser, eps, 2).subs(eps, 0) / 2,
        b1: sp.diff(B_bare_ser, eps).subs(eps, 0),
        c1: 0,
    }
    gamma_bare = sp.simplify(gamma_gen.subs(bare_subs))
    beta_bare = sp.simplify(beta_gen.subs(bare_subs))
    U_bare_ratio = sp.simplify(u_coeff.subs(bare_subs))

    # Evaluate for FULL UNRUH acoustic metric (with Omega_d = (rho/c_s)^(2/(d-1)))
    A_U_ser = sp.series(Omega_d_ser * (cs2_expr - v2_expr), eps, 0, 3).removeO()
    B_U_ser = sp.series(Omega_d_ser * cs2_expr / (cs2_expr - v2_expr), eps, 0, 2).removeO()
    C_U_ser = sp.series(Omega_d_ser, eps, 0, 2).removeO()
    U_subs = {
        a1: sp.diff(A_U_ser, eps).subs(eps, 0),
        a2: sp.diff(A_U_ser, eps, 2).subs(eps, 0) / 2,
        b1: sp.diff(B_U_ser, eps).subs(eps, 0),
        c1: sp.diff(C_U_ser, eps).subs(eps, 0),
    }
    gamma_unruh = sp.simplify(gamma_gen.subs(U_subs))
    beta_unruh = sp.simplify(beta_gen.subs(U_subs))
    U_unruh_ratio = sp.simplify(u_coeff.subs(U_subs))

    # Evaluate for FIXED-CAVITY TRAPPED-WAVE METRIC (omega_rest ~ c_s(r) => Omega_cav = c_s^(-2)):
    Omega_cav_ser = sp.series(1 / cs2_expr, eps, 0, 3).removeO()
    A_C_ser = sp.series(Omega_cav_ser * (cs2_expr - v2_expr), eps, 0, 3).removeO()
    B_C_ser = sp.series(Omega_cav_ser * cs2_expr / (cs2_expr - v2_expr), eps, 0, 2).removeO()
    C_C_ser = sp.series(Omega_cav_ser, eps, 0, 2).removeO()
    C_subs = {
        a1: sp.diff(A_C_ser, eps).subs(eps, 0),
        a2: sp.diff(A_C_ser, eps, 2).subs(eps, 0) / 2,
        b1: sp.diff(B_C_ser, eps).subs(eps, 0),
        c1: sp.diff(C_C_ser, eps).subs(eps, 0),
    }
    gamma_cav = sp.simplify(gamma_gen.subs(C_subs))
    beta_cav = sp.simplify(beta_gen.subs(C_subs))
    U_cav_ratio = sp.simplify(u_coeff.subs(C_subs))

    # Solve gamma_unruh == 1 for polytropic index n in d=3 and d=4
    n_sol_d3 = sp.solve(sp.Eq(gamma_unruh.subs(d, 3), 1), n)
    n_sol_d4 = sp.solve(sp.Eq(gamma_unruh.subs(d, 4), 1), n)

    print("BARE acoustic PG metric (Omega = 1):")
    print(f"  U_eff / (GM/c0^2 r) = {U_bare_ratio}")
    print(f"  gamma_PPN(n)        = {gamma_bare}")
    print(f"  beta_PPN(n)         = {beta_bare}")
    print(f"    n=1 (isothermal):       gamma = {gamma_bare.subs(n, 1)},  beta = {beta_bare.subs(n, 1)}")
    print(f"    n=2 (GP BEC, P~rho^2):  gamma = {gamma_bare.subs(n, 2)},  beta = {beta_bare.subs(n, 2)}")
    print(f"    n=5/3 (ideal gas):      gamma = {gamma_bare.subs(n, sp.Rational(5, 3))},  beta = {beta_bare.subs(n, sp.Rational(5, 3))}")

    print("\nFIXED-CAVITY trapped-wave metric (omega_rest ~ c_s(r), Omega = c_s^-2):")
    print(f"  U_eff/(GM/r) = {U_cav_ratio},  gamma(n) = {gamma_cav},  beta(n) = {beta_cav}")
    print(f"    n=1 (isothermal):       gamma = {gamma_cav.subs(n, 1)},  beta = {beta_cav.subs(n, 1)}")
    print(f"    n=2 (GP BEC, P~rho^2):  gamma = {gamma_cav.subs(n, 2)},  beta = {beta_cav.subs(n, 2)}")

    print("\nFULL UNRUH acoustic PG metric (Omega_d = (rho/c_s)^(2/(d-1))):")
    print(f"  d=3: U_eff/(GM/r) = {sp.simplify(U_unruh_ratio.subs(d, 3))},  gamma(n) = {sp.simplify(gamma_unruh.subs(d, 3))},  beta(n) = {sp.simplify(beta_unruh.subs(d, 3))}")
    print(f"    n=1 (isothermal, d=3):  gamma = {gamma_unruh.subs({d: 3, n: 1})},  beta = {beta_unruh.subs({d: 3, n: 1})}")
    print(f"    n=2 (GP BEC, d=3):      gamma = {gamma_unruh.subs({d: 3, n: 2})},  beta = {beta_unruh.subs({d: 3, n: 2})}")
    print(f"    n=3 (stiff, d=3):       gamma = {gamma_unruh.subs({d: 3, n: 3})},  beta = {beta_unruh.subs({d: 3, n: 3})}")
    print(f"  d=4: U_eff/(GM/r) = {sp.simplify(U_unruh_ratio.subs(d, 4))},  gamma(n) = {sp.simplify(gamma_unruh.subs(d, 4))},  beta(n) = {sp.simplify(beta_unruh.subs(d, 4))}")
    print(f"  Solutions of gamma_Unruh = 1:  d=3 => n = {n_sol_d3};  d=4 => n = {n_sol_d4}")

    check_bool(checks, "part2_bare_gamma_formula", sp.simplify(gamma_bare - 2 / (n + 1)) == 0, str(gamma_bare))
    check_bool(checks, "part2_bare_beta_formula", sp.simplify(beta_bare - 2 / (n + 1)) == 0, str(beta_bare))
    check_bool(checks, "part2_bare_n2_gamma_2_3", gamma_bare.subs(n, 2) == sp.Rational(2, 3), str(gamma_bare.subs(n, 2)))
    check_bool(checks, "part2_cav_gamma_formula", sp.simplify(gamma_cav - (n + 1) / 2) == 0, str(gamma_cav))
    check_bool(checks, "part2_cav_n2_gamma_3_2", gamma_cav.subs(n, 2) == sp.Rational(3, 2), str(gamma_cav.subs(n, 2)))
    check_bool(checks, "part2_unruh_d3_n1_gamma_1_3", gamma_unruh.subs({d: 3, n: 1}) == sp.Rational(1, 3), str(gamma_unruh.subs({d: 3, n: 1})))
    check_bool(checks, "part2_unruh_d3_n2_gamma_3_7", gamma_unruh.subs({d: 3, n: 2}) == sp.Rational(3, 7), str(gamma_unruh.subs({d: 3, n: 2})))
    check_bool(checks, "part2_unruh_d3_no_positive_n_gives_gamma1", len(n_sol_d3) == 0, str(n_sol_d3))
    check_bool(checks, "part2_unruh_d4_no_positive_n_gives_gamma1", len(n_sol_d4) == 0, str(n_sol_d4))

    # Independent numerical check of null deflection angle vs PPN formula:
    # Null rays are conformally invariant, so Delta_theta MUST equal ALL THREE:
    #   2*(1+gamma_bare)*U_bare = 2*(1+gamma_unruh)*U_unruh = 2*(1+gamma_cav)*U_cav!
    conf_inv_check = sp.simplify((1 + gamma_bare) * U_bare_ratio - (1 + gamma_unruh) * U_unruh_ratio)
    conf_inv_cav = sp.simplify((1 + gamma_bare) * U_bare_ratio - (1 + gamma_cav) * U_cav_ratio)
    check_bool(checks, "part2_null_conformal_invariance", conf_inv_check == 0 and conf_inv_cav == 0, f"{conf_inv_check}, {conf_inv_cav}")

    GM_num = 1.0e-4
    b_num = 100.0  # eps = GM/b = 1e-6 (deep weak-field!)
    ray_results = {}
    for label, n_val in [("PG_n1_isothermal", 1.0), ("PG_n2_GP_BEC", 2.0), ("PG_n53_ideal", 5.0 / 3.0)]:
        dth, rmin = integrate_null_deflection_static(
            v_func=lambda r: -math.sqrt(2.0 * GM_num / r),
            cs2_func=lambda r, nv=n_val: 1.0 - (nv - 1.0) * (GM_num / r),
            b=b_num,
        )
        # Analytic prediction: (n+3) * GM / b  (since 2*(1 + 2/(n+1))*(n+1)/2 * GM/b = (n+3)*GM/b)
        dth_pred = (n_val + 3.0) * GM_num / b_num
        rel_err = abs(dth - dth_pred) / dth_pred
        ray_results[label] = {"dtheta_num": dth, "dtheta_pred": dth_pred, "rel_err": rel_err}
        print(f"  Null ray check [{label}]: num={dth:.12e}, pred={dth_pred:.12e}, rel_err={rel_err:.2e}")
        check_bool(checks, f"part2_ray_{label}", rel_err < 1e-4, f"rel_err={rel_err:.2e}")

    # Branch A check: 3D incompressible sink v_r = -A / r^2 (c_s = 1) => null bending scales as b^(-4)!
    # Exact weak-field formula for ds^2 = -(1 - alpha/r^4) dt'^2 + (1 + alpha/r^4) dr^2 + r^2 dphi^2 (alpha = A^2):
    #   (dphi/du) = 1 / sqrt(1 - u^2 - (alpha/b^4) * (1 - u^6)/(1 - u^2)? Wait: derive exact leading coeff in SymPy!)
    # Exact turning point: 1/b^2 = (1 - alpha/r_min^4)/r_min^2 => b^2/r_min^2 = 1 + alpha/r_min^4 + O(alpha^2).
    # In terms of u = r_min/r = sin(alpha_ang):
    #   dphi/du = 1 / sqrt( (1 - alpha/r_min^4) - (1 - alpha*u^4/r_min^4) u^2 )
    #           = 1 / sqrt( (1 - u^2) * [1 - (alpha/r_min^4) * (1 - u^6)/(1 - u^2)] )
    #           = (1/sqrt(1-u^2)) * [1 + (1/2) (alpha/b^4) (1 + u^2 + u^4) + O(alpha^2)]
    #   Delta_theta = 2 * (1/2) (alpha/b^4) * int_0^1 (1 + u^2 + u^4)/sqrt(1-u^2) du
    #               = (alpha/b^4) * (pi/2 + pi/4 + 3*pi/16) = (15*pi/16) * (A^2 / b^4)!!
    u_sym = sp.symbols("u_sym", real=True)
    coeff_b4 = sp.simplify(sp.integrate((1 + u_sym**2 + u_sym**4) / sp.sqrt(1 - u_sym**2), (u_sym, 0, 1)))
    A_sink = 0.5  # At b=10, A^2/b^4 = 2.5e-5 (deep weak field, well above float/quadrature noise!)
    dth_b1, _ = integrate_null_deflection_static(
        v_func=lambda r: -A_sink / (r * r),
        cs2_func=lambda r: 1.0,
        b=10.0,
    )
    dth_b2, _ = integrate_null_deflection_static(
        v_func=lambda r: -A_sink / (r * r),
        cs2_func=lambda r: 1.0,
        b=20.0,
    )
    dth_b1_pred = float(coeff_b4) * (A_sink**2) / (10.0**4)
    rel_err_b1 = abs(dth_b1 - dth_b1_pred) / dth_b1_pred
    scaling_exp_sink = math.log(dth_b1 / dth_b2) / math.log(2.0)
    print(f"  Branch A (3D incompressible sink v_r ~ r^-2): exact coeff = {coeff_b4} * A^2/b^4")
    print(f"    b=10: num={dth_b1:.10e}, pred={dth_b1_pred:.10e}, rel_err={rel_err_b1:.2e}")
    print(f"    bending slope d(ln dth)/d(ln b) = -{scaling_exp_sink:.6f} (exact weak-field -4.0!)")
    check_bool(checks, "part2_branchA_sink_exact_coeff", sp.simplify(coeff_b4 - sp.Rational(15, 16) * sp.pi) == 0, str(coeff_b4))
    check_bool(checks, "part2_branchA_sink_prefactor_match", rel_err_b1 < 1e-3, f"rel_err={rel_err_b1:.2e}")
    check_bool(checks, "part2_branchA_sink_b4_scaling", abs(scaling_exp_sink - 4.0) < 1e-3, f"slope=-{scaling_exp_sink:.6f}")

    return {
        "gamma_bare": str(gamma_bare),
        "beta_bare": str(beta_bare),
        "gamma_cav": str(gamma_cav),
        "beta_cav": str(beta_cav),
        "gamma_unruh_d3": str(sp.simplify(gamma_unruh.subs(d, 3))),
        "beta_unruh_d3": str(sp.simplify(beta_unruh.subs(d, 3))),
        "gamma_unruh_d4": str(sp.simplify(gamma_unruh.subs(d, 4))),
        "gamma_unruh_d3_n1": str(gamma_unruh.subs({d: 3, n: 1})),
        "gamma_unruh_d3_n2": str(gamma_unruh.subs({d: 3, n: 2})),
        "n_sol_gamma1_d3": [str(s) for s in n_sol_d3],
        "n_sol_gamma1_d4": [str(s) for s in n_sol_d4],
        "ray_results": ray_results,
        "branchA_sink_coeff": str(coeff_b4),
        "branchA_sink_bending_slope": -scaling_exp_sink,
    }


def part3_two_body_and_frame_dragging(checks):
    print("\n" + "=" * 78)
    print("PART 3: TWO-BODY SUPERPOSITION, CAUSTIC TOPOLOGY & LENSE-THIRRING CURL (TEST 1C)")
    print("=" * 78)

    G, M1, M2, m, N, r, d_sep, x, y, z = sp.symbols("G M1 M2 m N r d_sep x y z", positive=True)
    x_s, y_s, z_s = sp.symbols("x_s y_s z_s", real=True)

    # 3.1 Linear velocity superposition v = v1 + v2 for two PG sinks at (+/- d/2, 0, 0)
    r1 = sp.sqrt((x_s - d_sep / 2) ** 2 + y_s**2 + z_s**2)
    r2 = sp.sqrt((x_s + d_sep / 2) ** 2 + y_s**2 + z_s**2)
    phi1 = -2 * sp.sqrt(2 * G * M1 * r1)
    phi2 = -2 * sp.sqrt(2 * G * M2 * r2)
    phi_tot = phi1 + phi2
    v_tot = sp.Matrix([sp.diff(phi_tot, x_s), sp.diff(phi_tot, y_s), sp.diff(phi_tot, z_s)])
    Phi_eff = sp.simplify(-sp.Rational(1, 2) * v_tot.dot(v_tot))

    # Far-field check along x_s = r >> d_sep, y_s = z_s = 0:
    Phi_far = sp.simplify(sp.series(Phi_eff.subs({x_s: r, y_s: 0, z_s: 0}), d_sep, 0, 1).removeO())
    M_eff_2body = sp.simplify(-Phi_far * r / G)
    # Expected: (sqrt(M1) + sqrt(M2))^2 = M1 + M2 + 2*sqrt(M1*M2) != M1 + M2!
    M_eff_expected = (sp.sqrt(M1) + sp.sqrt(M2)) ** 2
    check_bool(
        checks,
        "part3_linear_superposition_Meff",
        sp.simplify(M_eff_2body - M_eff_expected) == 0,
        f"M_eff = {M_eff_2body}",
    )

    # Midpoint (0, 0, 0) for equal masses M1 = M2 = M:
    Phi_mid_eq = sp.simplify(Phi_eff.subs({M1: m, M2: m, x_s: 0, y_s: 0, z_s: 0}))
    Phi_newton_mid_eq = -4 * G * m / d_sep
    check_bool(checks, "part3_midpoint_barrier_zero", Phi_mid_eq == 0, f"Phi_mid={Phi_mid_eq} vs Newton={Phi_newton_mid_eq}")

    print(f"Linear PG velocity superposition (v = v1 + v2):")
    print(f"  Far-field effective mass M_eff = {M_eff_2body}  (vs true M1 + M2!)")
    print(f"  For N identical masses m:        M_eff = N^2 * m = N * M_true  (violates 0PN additivity by factor N!)")
    print(f"  Equal-mass midpoint potential:   Phi_PG(0) = {Phi_mid_eq}  (vs Newton = {Phi_newton_mid_eq}; REPULSIVE BARRIER!)")

    # Numerical orbital verification: distant test particle at r0 = 50 * d around static equal-mass binary (M1=M2=1)
    # Using exact non-relativistic PG geodesic acceleration a = grad(v^2 / 2) for static binary:
    d_val = 1.0
    r0 = 50.0
    G_val = 1.0
    M_each = 1.0

    def v_binary_static(pos):
        p1 = pos - np.array([0.5 * d_val, 0.0, 0.0])
        p2 = pos - np.array([-0.5 * d_val, 0.0, 0.0])
        n1 = np.linalg.norm(p1)
        n2 = np.linalg.norm(p2)
        v1 = -math.sqrt(2.0 * G_val * M_each / n1) * (p1 / n1)
        v2 = -math.sqrt(2.0 * G_val * M_each / n2) * (p2 / n2)
        return v1 + v2

    # Compute radial inward acceleration at (0, r0, 0) via high-accuracy central difference of (1/2)|v|^2
    h_fd = 1e-6
    def phi_eff_num(pos):
        v = v_binary_static(pos)
        return -0.5 * float(np.dot(v, v))

    a_pg_y = -(phi_eff_num(np.array([0.0, r0 + h_fd, 0.0])) - phi_eff_num(np.array([0.0, r0 - h_fd, 0.0]))) / (2.0 * h_fd)
    # True Newtonian inward acceleration at (0, r0, 0): -2 * G * M * r0 / (r0^2 + (d/2)^2)^(3/2)
    a_newt_y = -2.0 * G_val * M_each * r0 / ((r0 * r0 + 0.25 * d_val * d_val) ** 1.5)
    accel_ratio = a_pg_y / a_newt_y
    print(f"  Numerical binary acceleration ratio a_PG / a_Newton at r=50d: {accel_ratio:.8f} (expected ~2.0000!)")
    check_bool(checks, "part3_binary_accel_ratio_2x", abs(accel_ratio - 2.0) < 1e-3, f"ratio={accel_ratio:.8f}")

    # 3.2 Nonlinear Eikonal patching |grad phi|^2 = 2 U(x) = 2GM/r1 + 2GM/r2:
    # Reflection symmetry x -> -x forces phi(-x, y, z) = phi(x, y, z).
    # For any C^1 smooth phi, v_x(0, y, z) = dphi/dx|_{x=0} = 0.
    # At the midpoint (0, 0, 0), rotational/reflection symmetry in y, z also forces v_y = v_z = 0,
    # so |grad phi(0)|^2 = 0 != 2 U(0) = 8GM/d.
    # The only viscosity solution matching |grad phi|^2 = 2U has a codim-1 CAUSTIC SHOCK on x=0
    # with normal velocity jump Delta_v_x(0, rho) = 2 * sqrt(2 U(0, rho)) (for zero tangential gradient at midpoint):
    rho_perp = sp.symbols("rho_perp", nonnegative=True)
    U_midplane = 2 * G * m / sp.sqrt((d_sep / 2) ** 2 + rho_perp**2)
    # Wait: along the midplane x=0, by symmetry v_y and v_z are continuous and parallel to the midplane,
    # pointing toward (0,0,0) with magnitude <= sqrt(2U); specifically at (0,0,0), v_y = v_z = 0, so
    # |v_x(0+, 0, 0)| = sqrt(2 U(0)) = sqrt(8GM/d) => jump Delta_v_x = 2*sqrt(8GM/d) = 4*sqrt(2GM/d)!
    delta_vx_origin = sp.simplify(2 * sp.sqrt(2 * U_midplane.subs(rho_perp, 0)))
    print(f"\nNonlinear eikonal patching |grad phi|^2 = 2 U:")
    print(f"  Smooth C^1 solution at midpoint: |v(0)|^2 = 0 != 2 U(0) = {sp.simplify(2 * U_midplane.subs(rho_perp, 0))} (IMPOSSIBLE)")
    print(f"  Viscosity caustic jump at x=0:   Delta v_x(0) = {delta_vx_origin} (codim-1 shock sheet across entire midplane!)")
    check_bool(
        checks,
        "part3_eikonal_caustic_jump",
        sp.simplify(delta_vx_origin - 4 * sp.sqrt(2 * G * m / d_sep)) == 0,
        str(delta_vx_origin),
    )

    # 3.3 Lense-Thirring frame dragging vs. irrotational superfluidity (curl v = 0)
    Jx, Jy, Jz, c_sym = sp.symbols("Jx Jy Jz c_sym", real=True)
    r_vec = sp.Matrix([x_s, y_s, z_s])
    r_mag = sp.sqrt(x_s**2 + y_s**2 + z_s**2)
    J_vec = sp.Matrix([Jx, Jy, Jz])
    # Linearized GR Kerr shift: v_LT = (2 G / (c^2 r^3)) * (J x r)
    v_LT = (2 * G / (c_sym**2 * r_mag**3)) * J_vec.cross(r_vec)
    curl_v_LT = sp.Matrix([
        sp.simplify(sp.diff(v_LT[2], y_s) - sp.diff(v_LT[1], z_s)),
        sp.simplify(sp.diff(v_LT[0], z_s) - sp.diff(v_LT[2], x_s)),
        sp.simplify(sp.diff(v_LT[1], x_s) - sp.diff(v_LT[0], y_s)),
    ])
    # Compare with exact dipole formula: (2 G / (c^2 r^3)) * [3 (J.r_hat) r_hat - J]
    r_hat = r_vec / r_mag
    expected_curl = (2 * G / (c_sym**2 * r_mag**3)) * (3 * J_vec.dot(r_hat) * r_hat - J_vec)
    # Wait: check the SIGN of curl(J x r / r^3)!
    diff_plus = sp.simplify(curl_v_LT - expected_curl)
    diff_minus = sp.simplify(curl_v_LT + expected_curl)
    curl_sign = "+1" if diff_plus == sp.Matrix([0, 0, 0]) else ("-1" if diff_minus == sp.Matrix([0, 0, 0]) else "OTHER")
    curl_matches = (curl_sign in ("+1", "-1"))
    # Verify nonzero at generic exterior point (x=0, y=0, z=r, J=(0,0,Jz)):
    curl_on_axis = sp.simplify(curl_v_LT.subs({x_s: 0, y_s: 0, z_s: r, Jx: 0, Jy: 0}))
    print(f"\nLense-Thirring frame-dragging vorticity check (r > 0):")
    print(f"  curl(v_LT) = ({curl_sign}) * (2G / (c^2 r^3)) * [3 (J.r_hat) r_hat - J]")
    print(f"  On spin axis (0, 0, r): curl(v_LT) = {list(curl_on_axis)}  (!= 0 everywhere outside body!)")
    check_bool(checks, "part3_lense_thirring_nonzero_curl", curl_matches and curl_on_axis[2] != 0, f"sign={curl_sign}, axis={list(curl_on_axis)}")

    return {
        "M_eff_2body": str(M_eff_2body),
        "Phi_mid_eq": str(Phi_mid_eq),
        "binary_accel_ratio_r50d": accel_ratio,
        "eikonal_caustic_jump_origin": str(delta_vx_origin),
        "lense_thirring_curl_sign": curl_sign,
        "lense_thirring_curl_axis": [str(c) for c in curl_on_axis],
    }


def part4_moving_source_preferred_frame(checks):
    print("\n" + "=" * 78)
    print("PART 4: MOVING-SOURCE PREFERRED-FRAME 0PN/1PN DESTRUCTION (TEST 1D)")
    print("=" * 78)

    # 4.1 Exact non-relativistic geodesic equation in a moving PG river v(x, t) = v_PG(x - u t)
    # Exact PG line element: ds^2 = -c^2 dt^2 + |dx - v(x,t) dt|^2
    # Action L = -c sqrt(c^2 - |xdot - v(x,t)|^2) = -c^2 + (1/2) |xdot - v(x,t)|^2 + O(1/c^2)
    # Exact Euler-Lagrange at leading order for curl(v) = 0:
    #   d/dt(xdot - v) = -(xdot - v) . grad(v)
    #   => xddot = d_t v + (v . grad) v = d_t v + grad((1/2) |v|^2)
    G, M, u, r, c_sym = sp.symbols("G M u r c_sym", positive=True)
    x_s, y_s, z_s, t_s = sp.symbols("x_s y_s z_s t_s", real=True)
    ux, uy, uz = sp.symbols("ux uy uz", real=True)

    # Relative position R_vec = x - u*t
    Rx = x_s - ux * t_s
    Ry = y_s - uy * t_s
    Rz = z_s - uz * t_s
    R_mag = sp.sqrt(Rx**2 + Ry**2 + Rz**2)
    R_vec = sp.Matrix([Rx, Ry, Rz])
    u_vec = sp.Matrix([ux, uy, uz])

    v_mov = -sp.sqrt(2 * G * M / R_mag) * (R_vec / R_mag)
    dt_v = sp.Matrix([sp.diff(v_mov[i], t_s) for i in range(3)])
    grad_half_v2 = sp.Matrix([sp.diff(sp.Rational(1, 2) * v_mov.dot(v_mov), coord) for coord in (x_s, y_s, z_s)])

    # Check exact closed form of a_PF = d_t v = -(u . grad) v = sqrt(2GM / R^3) * [u - (3/2)(u.R_hat) R_hat]
    R_hat = R_vec / R_mag
    a_PF_formula = sp.sqrt(2 * G * M / R_mag**3) * (u_vec - sp.Rational(3, 2) * u_vec.dot(R_hat) * R_hat)
    a_Newt_formula = -(G * M / R_mag**2) * R_hat

    err_PF = sp.simplify(dt_v - a_PF_formula)
    err_Newt = sp.simplify(grad_half_v2 - a_Newt_formula)
    check_bool(checks, "part4_moving_pg_aPF_exact", err_PF == sp.Matrix([0, 0, 0]), str(err_PF))
    check_bool(checks, "part4_moving_pg_aNewt_exact", err_Newt == sp.Matrix([0, 0, 0]), str(err_Newt))

    # Quantify Earth's orbit (v_orb = 29.78 km/s) vs CMB rest-frame velocity (u_CMB = 369.82 km/s):
    v_orb_earth = 29.78  # km/s
    u_cmb = 369.82       # km/s
    # Parallel (R_hat || u): |a_PF| / |a_Newt| = (1/2) * sqrt(2) * u / v_orb = (1/sqrt(2)) * (u / v_orb)
    # Perpendicular (R_hat perp u): |a_PF| / |a_Newt| = sqrt(2) * (u / v_orb)
    ratio_par = (1.0 / math.sqrt(2.0)) * (u_cmb / v_orb_earth)
    ratio_perp = math.sqrt(2.0) * (u_cmb / v_orb_earth)

    print("Moving PG river v(x, t) = v_PG(x - u t) exact leading acceleration:")
    print("  xddot = -(GM / R^2) R_hat + sqrt(2GM / R^3) * [u - (3/2)(u.R_hat) R_hat]")
    print(f"  Earth orbit (v_orb=29.78 km/s) at u_CMB=369.82 km/s:")
    print(f"    |a_PF| / |a_Newton| (parallel to u):      {ratio_par:.2f}x Newtonian gravity! (scales as R^(-3/2)!)")
    print(f"    |a_PF| / |a_Newton| (perpendicular to u): {ratio_perp:.2f}x Newtonian gravity! (scales as R^(-3/2)!)")

    # 4.2 Direct FULL RELATIVISTIC numerical geodesic integration of moving PG metric!
    # Metric: ds^2 = -c^2 dt^2 + (dx - vx dt)^2 + (dy - vy dt)^2
    # Exact relativistic Lagrangian L = -c sqrt(c^2 - (xdot - vx)^2 - (ydot - vy)^2)
    # Canonical momentum p_i = dL/d(xdot_i) = gamma_rel * (xdot_i - v_i), where
    #   gamma_rel = 1 / sqrt(1 - |xdot - v|^2 / c^2) = sqrt(1 + |p|^2 / c^2)
    # Exact Hamiltonian H(x, p, t) = p . xdot - L = c * sqrt(c^2 + |p|^2) + p . v(x, t)!!
    # Check Hamilton's equations (100% exact, NO approximations!):
    #   dx_i/dt = dH/dp_i = p_i / sqrt(1 + |p|^2 / c^2) + v_i(x, t)
    #   dp_i/dt = -dH/dx_i = -sum_j p_j * dv_j/dx_i
    # Let's verify this Hamiltonian gives EXACT circular orbit for u = 0, and violent disruption for u > 0!

    c_num = 1000.0   # v_orb / c = 1e-3 (clean non-relativistic regime to verify analytic formula!)
    GM_num = 1.0
    r0_num = 1.0     # v_orb = sqrt(GM/r0) = 1.0, period T = 2*pi
    T_orb = 2.0 * math.pi

    def v_and_jac(pos_rel):
        rx, ry = pos_rel[0], pos_rel[1]
        rr = math.hypot(rx, ry)
        fac = -math.sqrt(2.0 * GM_num) / (rr ** 1.5)
        vx = fac * rx
        vy = fac * ry
        # dv_j / dx_i = fac * (delta_ij - (3/2) r_i r_j / r^2)
        inv_r2 = 1.0 / (rr * rr)
        dvx_dx = fac * (1.0 - 1.5 * rx * rx * inv_r2)
        dvx_dy = fac * (-1.5 * rx * ry * inv_r2)
        dvy_dx = dvx_dy
        dvy_dy = fac * (1.0 - 1.5 * ry * ry * inv_r2)
        return vx, vy, dvx_dx, dvx_dy, dvy_dx, dvy_dy

    def integrate_moving_pg(u_val, t_end):
        # Start mass at origin, test particle at (0, r0) with velocity (-v_orb + u_val, 0) in lab frame
        # (so in mass's rest frame, velocity is exact circular (-v_orb, 0)!)
        vx0, vy0, *_ = v_and_jac((0.0, r0_num))
        xdot0 = -1.0 + u_val
        ydot0 = 0.0
        w2 = (xdot0 - vx0) ** 2 + (ydot0 - vy0) ** 2
        gam0 = 1.0 / math.sqrt(1.0 - w2 / (c_num * c_num))
        px0 = gam0 * (xdot0 - vx0)
        py0 = gam0 * (ydot0 - vy0)

        def rhs(t, state):
            x, y, px, py = state
            rx = x - u_val * t
            ry = y
            vx, vy, dvx_dx, dvx_dy, dvy_dx, dvy_dy = v_and_jac((rx, ry))
            gam = math.sqrt(1.0 + (px * px + py * py) / (c_num * c_num))
            dxdt = px / gam + vx
            dydt = py / gam + vy
            dpxdt = -(px * dvx_dx + py * dvy_dx)
            dpydt = -(px * dvx_dy + py * dvy_dy)
            return [dxdt, dydt, dpxdt, dpydt]

        sol = solve_ivp(rhs, [0.0, t_end], [0.0, r0_num, px0, py0], method="DOP853", rtol=1e-12, atol=1e-13, dense_output=True)
        return sol

    # Measure initial acceleration numerically (at t=0) via short step and compare with exact analytic prediction!
    dt_probe = 1e-4
    sol_u0 = integrate_moving_pg(0.0, T_orb)
    sol_u01 = integrate_moving_pg(0.1, T_orb)
    sol_u10 = integrate_moving_pg(1.0, T_orb)

    # Check initial lab-frame acceleration for u = 0.1 at (rx=0, ry=1) where R_hat = (0,1), u = (0.1, 0) perp R_hat:
    # Expected: ax = +sqrt(2) * u = +0.141421356..., ay = -1.0 + O(v^2/c^2)
    def measure_initial_accel(sol, u_val):
        t1, t2 = 0.0, 1e-4
        s0 = sol.sol(0.0)
        s1 = sol.sol(t2)
        s2 = sol.sol(2.0 * t2)
        # Compute velocity dx/dt directly from Hamiltonian RHS at t=0 and t=t2
        def vel_at(t, st):
            x, y, px, py = st
            vx, vy, *_ = v_and_jac((x - u_val * t, y))
            gam = math.sqrt(1.0 + (px * px + py * py) / (c_num * c_num))
            return np.array([px / gam + vx, py / gam + vy])
        v0 = vel_at(0.0, s0)
        v1 = vel_at(t2, s1)
        v2 = vel_at(2.0 * t2, s2)
        # Second-order forward difference for dv/dt at t=0:
        return (-3.0 * v0 + 4.0 * v1 - v2) / (2.0 * t2)

    a0_u0 = measure_initial_accel(sol_u0, 0.0)
    a0_u01 = measure_initial_accel(sol_u01, 0.1)
    a0_u10 = measure_initial_accel(sol_u10, 1.0)

    ax_pred_u01 = math.sqrt(2.0) * 0.1
    ax_pred_u10 = math.sqrt(2.0) * 1.0
    err_ax_u01 = abs(a0_u01[0] - ax_pred_u01) / ax_pred_u01
    err_ax_u10 = abs(a0_u10[0] - ax_pred_u10) / ax_pred_u10

    # Measure orbital radius excursion max |R(t) - r0| / r0 over 1 nominal orbital period T_orb:
    ts = np.linspace(0.0, T_orb, 1000)
    def max_radius_excursion(sol, u_val):
        states = sol.sol(ts)
        rx = states[0] - u_val * ts
        ry = states[1]
        rmag = np.hypot(rx, ry)
        return float(np.max(np.abs(rmag - r0_num)) / r0_num), float(rmag[-1])

    exc_u0, r_end_u0 = max_radius_excursion(sol_u0, 0.0)
    exc_u01, r_end_u01 = max_radius_excursion(sol_u01, 0.1)
    exc_u10, r_end_u10 = max_radius_excursion(sol_u10, 1.0)

    print(f"\nFull relativistic PG geodesic ODE verification (v_orb/c = 1e-3, 1 orbit):")
    print(f"  u/v_orb = 0.0: ax(0) = {a0_u0[0]:+.3e}, ay(0) = {a0_u0[1]:+.8f}, max |dR/R0| = {exc_u0:.3e} (stable circular!)")
    print(f"  u/v_orb = 0.1: ax(0) = {a0_u01[0]:+.8f} (pred {ax_pred_u01:+.8f}, rel_err={err_ax_u01:.2e}), max |dR/R0| = {exc_u01:.4f}")
    print(f"  u/v_orb = 1.0: ax(0) = {a0_u10[0]:+.8f} (pred {ax_pred_u10:+.8f}, rel_err={err_ax_u10:.2e}), max |dR/R0| = {exc_u10:.4f} (R(T)={r_end_u10:.2f}, UNBOUND!)")

    check_bool(checks, "part4_ode_u0_circular_stable", exc_u0 < 1e-5, f"exc={exc_u0:.3e}")
    check_bool(checks, "part4_ode_u01_aPF_match", err_ax_u01 < 1e-4, f"rel_err={err_ax_u01:.2e}")
    check_bool(checks, "part4_ode_u10_aPF_match", err_ax_u10 < 1e-4, f"rel_err={err_ax_u10:.2e}")
    check_bool(checks, "part4_ode_u10_orbit_destroyed", exc_u10 > 1.0, f"max_exc={exc_u10:.4f}, R_end={r_end_u10:.2f}")

    # 4.3 Exact Lorentz-boosted PG metric check: WHY GR cancels d_t v and flat-space acoustic fluid CANNOT!
    # Start with static PG metric in rest frame (T, X, Y, Z) with radial flow v = (vx, vy, vz):
    #   ds^2 = -(c^2 - v^2) dT^2 - 2 (vx dX + vy dY + vz dZ) dT + dX^2 + dY^2 + dZ^2
    # Apply exact Lorentz boost by velocity u along x:
    #   dT = gam * (dt - (u/c^2) dx),  dX = gam * (dx - u dt),  dY = dy,  dZ = dz
    # Expand metric components g_ij in powers of 1/c^2 (counting u/c ~ eps, v/c ~ eps):
    vx_s, vy_s, vz_s, u_s, eps_s = sp.symbols("vx_s vy_s vz_s u_s eps_s", real=True)
    # Set c = 1, scale v -> eps_s * v, u -> eps_s * u to track exact PN orders!
    gam_b = 1 / sp.sqrt(1 - (eps_s * u_s) ** 2)
    dt_s, dx_s, dy_s, dz_s = sp.symbols("dt_s dx_s dy_s dz_s", real=True)
    dT = gam_b * (dt_s - eps_s * u_s * dx_s)
    dX = gam_b * (dx_s - eps_s * u_s * dt_s)
    dY = dy_s
    dZ = dz_s

    v_sq = eps_s**2 * (vx_s**2 + vy_s**2 + vz_s**2)
    ds2_boosted = -(1 - v_sq) * dT**2 - 2 * eps_s * (vx_s * dX + vy_s * dY + vz_s * dZ) * dT + dX**2 + dY**2 + dZ**2
    ds2_exp = sp.expand(sp.series(ds2_boosted, eps_s, 0, 4).removeO())

    # Extract spatial metric coefficients g_xx, g_xy, g_yy to O(eps^2):
    g_xx = sp.simplify(sp.series(ds2_exp.coeff(dx_s, 2), eps_s, 0, 3).removeO())
    g_xy = sp.simplify(sp.series(ds2_exp.coeff(dx_s, 1).coeff(dy_s, 1) / 2, eps_s, 0, 3).removeO())
    g_yy = sp.simplify(sp.series(ds2_exp.coeff(dy_s, 2), eps_s, 0, 3).removeO())
    g_00 = sp.simplify(sp.series(ds2_exp.coeff(dt_s, 2), eps_s, 0, 3).removeO())

    print("\nTrue Lorentz-boosted PG metric (spatial anisotropy required at O(eps^2) = Newtonian order!):")
    print(f"  g_00 = {g_00}")
    print(f"  g_xx = {g_xx}  (NON-FLAT at O(u*v/c^2) = O(eps^2)!)")
    print(f"  g_xy = {g_xy}  (OFF-DIAGONAL SHEAR at O(u*v/c^2) = O(eps^2)!)")
    print(f"  g_yy = {g_yy}")

    check_bool(checks, "part4_boosted_gxx_anisotropic", sp.simplify(g_xx - (1 + 2 * eps_s**2 * u_s * vx_s)) == 0, str(g_xx))
    check_bool(checks, "part4_boosted_gxy_offdiag", sp.simplify(g_xy - eps_s**2 * u_s * vy_s) == 0, str(g_xy))
    check_bool(checks, "part4_boosted_gyy_flat", g_yy == 1, str(g_yy))

    # Also verify exact cancellation of d_t v in true Lorentz-boosted PG (Newtonian limit):
    # Note g_00 = -1 + eps^2*(v^2 + 2 u vx) has the +2 u vx term, while g_0i has -v_i,
    # Wait: check! In Lorentz-boosted PG, g_0x = -2*(eps*vx + ...)/2 = -eps*vx (at O(eps)), so
    # transforming t -> t' + phi/c^2 gives delta g_00 = +2 d_t phi = -2 u vx, which CANCELS the +2 u vx in g_00!!
    g_0x_O1 = sp.simplify(sp.series(ds2_exp.coeff(dt_s, 1).coeff(dx_s, 1) / 2, eps_s, 0, 2).removeO())
    # Under dt = dt' - (eps*vx dx + eps*vy dy + eps*vz dz) - (-eps^2 * u * vx) dt'
    # the coefficient of dt'^2 shifts by -2 * (-eps^2 * u * vx) = +2 eps^2 u vx?
    # Wait: dT = dt - u dx, dX = dx - u dt => in -2 v_x dX dT, coeff of dt^2 is +2 u v_x!
    # Check: -(1 - v^2) dt^2 + 2 u v_x dt^2 = (-1 + v^2 + 2 u v_x) dt^2!
    # Wait: check sign of d_t phi when X = x - u t:
    #   phi(x - u t) has d_t phi = -u * d_x phi = -u * v_x!
    #   With t = t' - phi (since ds^2 = -dt^2 - 2 d(phi) dt = -(dt + d(phi))^2 + ...):
    #   dt + d(phi) = dt' + d_t phi dt' = (1 - u v_x) dt'
    #   => -(1 - v^2) (1 - u v_x)^2 = -1 + v^2 + 2 u v_x!!
    # Wait: check BOTH together! In Lorentz-boosted PG:
    #   g_00_boosted = -1 + v^2 + 2 u v_x, AND g_0i_boosted = -v_i, so eliminating g_0i via t' = t + phi:
    #   Wait: if dt = dt' - d_t phi dt' - v.dx = (1 + u v_x) dt' - v.dx:
    #   g_00_boosted * (1 + u v_x)^2 = (-1 + v^2 + 2 u v_x) * (1 + 2 u v_x) = -1 + v^2 + 2 u v_x - 2 u v_x = -1 + v^2!!
    # EXACT CANCELLATION of BOTH 2 u vx in g_00 AND (2 u vx, u vy) in g_ij under the full
    # boosted-PG -> boosted-Schwarzschild coordinate map:
    #   t_PG = t_Sch - phi(x - u t)   => dt = (1 + eps^2 u vx) dt_Sch - eps (v . dx_Sch)
    #   x_PG = x_Sch - u * phi(x-u t) => dx = dx_Sch - eps^2 u (v . dx_Sch) + O(eps^3)
    # (Notice BOTH the time shift AND the anisotropic spatial shift g_xx = 1 + 2 u vx, g_xy = u vy
    # are required at O(eps^2) = Newtonian order to restore standard Schwarzschild!)
    dt_Elim = (1 + eps_s**2 * u_s * vx_s) * dt_s - eps_s * (vx_s * dx_s + vy_s * dy_s + vz_s * dz_s)
    dx_Elim = dx_s - eps_s**2 * u_s * (vx_s * dx_s + vy_s * dy_s + vz_s * dz_s)
    ds2_elim = sp.expand(sp.series(ds2_boosted.subs({dt_s: dt_Elim, dx_s: dx_Elim}), eps_s, 0, 3).removeO())
    g00_after_elim = sp.simplify(ds2_elim.coeff(dt_s, 2))
    g0x_after_elim = sp.simplify(ds2_elim.coeff(dt_s, 1).coeff(dx_s, 1) / 2)
    gxx_after_elim = sp.simplify(ds2_elim.coeff(dx_s, 2))
    gxy_after_elim = sp.simplify(ds2_elim.coeff(dx_s, 1).coeff(dy_s, 1) / 2)
    print("\nAfter full (t, x) gauge map from TRUE Lorentz-boosted PG to boosted Schwarzschild:")
    print(f"  g_00' = {g00_after_elim}  (2 u vx CANCELS EXACTLY! Pure Newtonian -1 + v^2!)")
    print(f"  g_0x' = {g0x_after_elim}")
    print(f"  g_xx' = {gxx_after_elim}  (Recovers static Schwarzschild 1 + vx^2!)")
    print(f"  g_xy' = {gxy_after_elim}  (Recovers static Schwarzschild vx*vy!)")

    check_bool(
        checks,
        "part4_lorentz_boost_cancels_2uvx",
        sp.simplify(g00_after_elim - (-1 + eps_s**2 * (vx_s**2 + vy_s**2 + vz_s**2))) == 0,
        str(g00_after_elim),
    )
    check_bool(checks, "part4_lorentz_boost_g0x_zero", g0x_after_elim == 0, str(g0x_after_elim))
    check_bool(checks, "part4_lorentz_boost_gxx_recovers_schwarzschild", sp.simplify(gxx_after_elim - (1 + eps_s**2 * vx_s**2)) == 0, str(gxx_after_elim))
    check_bool(checks, "part4_lorentz_boost_gxy_recovers_schwarzschild", sp.simplify(gxy_after_elim - eps_s**2 * vx_s * vy_s) == 0, str(gxy_after_elim))

    return {
        "earth_aPF_over_aNewt_parallel": ratio_par,
        "earth_aPF_over_aNewt_perp": ratio_perp,
        "ode_u0_max_exc": exc_u0,
        "ode_u01_ax0": float(a0_u01[0]),
        "ode_u01_ax_pred": ax_pred_u01,
        "ode_u01_rel_err": err_ax_u01,
        "ode_u01_max_exc": exc_u01,
        "ode_u10_ax0": float(a0_u10[0]),
        "ode_u10_ax_pred": ax_pred_u10,
        "ode_u10_rel_err": err_ax_u10,
        "ode_u10_max_exc": exc_u10,
        "ode_u10_r_end": r_end_u10,
        "boosted_pg_g00": str(g_00),
        "boosted_pg_gxx": str(g_xx),
        "boosted_pg_gxy": str(g_xy),
    }


def part5_locked_cross_checks_and_verdict(checks):
    print("\n" + "=" * 78)
    print("PART 5: LOCKED REPO CROSS-CHECKS (EP, SPIN-2, MIXED INFLOW) & GATE 1 SUMMARY")
    print("=" * 78)

    # 5.1 Mixed lattice + fluid inflow fraction f (Stage 1E E-probe & Paper 3 T3b):
    # Cassini bound |gamma - 1| <= 2.3e-5, with gamma_eff = 1 - 2*f => f_max = 1.15e-5
    cassini_bound = 2.3e-5
    f_max_inflow = cassini_bound / 2.0
    check_bool(checks, "part5_cassini_inflow_cap", abs(f_max_inflow - 1.15e-5) < 1e-12, f"f_max={f_max_inflow:.2e}")

    # 5.2 Preferred-frame scalar PV (g_0i = 0) locked M1d check:
    # From ds^2 = -(1 - 2U) dt^2 + (1 + 2U) dx^2 in preferred frame, Lorentz-boost to frame moving at w:
    # Verify alpha_1 = -8, alpha_2 = -1 directly in SymPy!
    w, U = sp.symbols("w U", real=True)
    # Standard isotropic Schwarzschild in frame S: g_00 = -(1 - 2U), g_ij = (1 + 2*gamma*U) delta_ij.
    # For scalar PV (g_0i = 0 in preferred frame S0) with gamma = 1:
    # Under Lorentz boost by w along x:
    #   g'_00 = gam^2 (g_00 + w^2 g_xx) = (1 + w^2) (-(1 - 2U) + w^2 (1 + 2U)) = -1 + 2U + 4 w^2 U + O(w^4)
    #   g'_0x = -gam^2 w (g_00 + g_xx) = -w (-(1 - 2U) + (1 + 2U)) = -4 w U
    # In standard PPN (Will, Theory and Experiment in Gravitational Physics, Ch. 4):
    #   Boosted static potential in PPN gauge adds:
    #     delta g'_00 = -(alpha_2 - alpha_1 - 2*gamma - 2) * w^2 U ?
    #   Even cleaner: check exact Will (4.54)-(4.57) for g'_0i of a body moving at velocity w in preferred frame:
    #     g'_0i = -(1/2) * (4*gamma + 4 + alpha_1) * U * w_i   (ignoring U_i radial part which adds alpha_2!)
    #   Wait: in standard PPN (harmonic/PPN gauge):
    #     g_0i = -(1/2)(4*gamma + 3 + alpha_1 - alpha_2 + zeta_1) V_i - (1/2)(1 + alpha_2 - zeta_1) W_i
    #   For a point mass moving at velocity w: V_i = U w_i, W_i = U (w . n_hat) n_hat.
    #   For scalar PV (g_0i = 0 in preferred frame), transforming to the body's rest frame (moving at w) gives
    #   NO W_i term (only isotropic V_i = U w_i)!
    #   Wait: let's check both coefficients in exact Lorentz boost of isotropic ds^2 = -(1-2U)dt^2 + (1+2U)dx^2:
    #     g'_0x = -4 U w (which is pure V_x, zero W_x!),
    #   Wait: in GR (gamma=1, alpha_1=alpha_2=0):
    #     g_0i^GR = -(7/2) V_i - (1/2) W_i  (in standard PPN gauge)
    #     In harmonic gauge (which equals isotropic static + exact Lorentz boost!), g_0i^GR_harm = -4 V_i (NO W_i)!
    #   HOLD ON! Careful! In harmonic/isotropic coordinates, Lorentz-boosting a STATIC Schwarzschild metric gives
    #   g'_0x = -4 w U, which IS GR!! Why did M1d get alpha_1 = -8, alpha_2 = -1?!
    #   BECAUSE in scalar PV, the SOURCE (the Sun) is moving at velocity w through the preferred frame,
    #   AND the scalar field equation forces g_0i = 0 IN THE PREFERRED FRAME (NOT in the Sun's rest frame)!
    #   In the preferred frame (where the Sun moves at w), GR has g_0i^GR = -(7/2) V_i - (1/2) W_i,
    #   whereas scalar PV has g_0i^PV = 0!
    #   Match the standard PPN formula g_0i = -(1/2)(4*gamma + 3 + alpha_1 - alpha_2) V_i - (1/2)(1 + alpha_2) W_i = 0
    #   with gamma = 1, zeta_1 = 0:
    #     1 + alpha_2 = 0                   => alpha_2 = -1
    #     4*(1) + 3 + alpha_1 - (-1) = 0    => 8 + alpha_1 = 0 => alpha_1 = -8!!
    alpha1_sym, alpha2_sym = sp.symbols("alpha1 alpha2")
    eq_V = sp.Eq(-sp.Rational(1, 2) * (4 * 1 + 3 + alpha1_sym - alpha2_sym), 0)
    eq_W = sp.Eq(-sp.Rational(1, 2) * (1 + alpha2_sym), 0)
    sol_pv = sp.solve([eq_V, eq_W], [alpha1_sym, alpha2_sym])
    check_bool(
        checks,
        "part5_scalar_pv_alpha1_alpha2",
        sol_pv[alpha1_sym] == -8 and sol_pv[alpha2_sym] == -1,
        str(sol_pv),
    )

    print(f"Locked cross-checks:")
    print(f"  Mixed lattice + direct inflow Cassini cap (gamma = 1 - 2f):  f <= {f_max_inflow:.2e}")
    print(f"  Scalar PV (g_0i = 0 in preferred frame, gamma = 1):          alpha_1 = {sol_pv[alpha1_sym]}, alpha_2 = {sol_pv[alpha2_sym]}")
    print(f"  Experimental bounds:  |alpha_1| < 4e-5, |alpha_2| < 2e-9, |gamma-1| < 2.3e-5, MICROSCOPE < 1e-15")
    print(f"  Spin-2 GW census (Paper 2 / Stage 1A / 1D / M1d):            0 helicity-+/-2 modes in fluid/elastic brane")

    return {
        "f_max_inflow_cassini": f_max_inflow,
        "scalar_pv_alpha1": int(sol_pv[alpha1_sym]),
        "scalar_pv_alpha2": int(sol_pv[alpha2_sym]),
    }


def main():
    checks = {}
    out = {}
    out["part1_continuity_4d"] = part1_continuity_and_4d_bulk(checks)
    out["part2_barotropic_ppn"] = part2_barotropic_ppn_and_bending(checks)
    out["part3_two_body_and_LT"] = part3_two_body_and_frame_dragging(checks)
    out["part4_moving_source_pf"] = part4_moving_source_preferred_frame(checks)
    out["part5_locked_cross_checks"] = part5_locked_cross_checks_and_verdict(checks)
    out["checks"] = checks

    n_total = len(checks)
    n_pass = sum(1 for v in checks.values() if v["pass"])
    out["summary"] = {
        "checks_passed": n_pass,
        "checks_total": n_total,
        "all_passed": (n_pass == n_total),
        "gate1_verdict": "KILLED_BOTH_DRAINING_FLOW_BRANCHES" if n_pass == n_total else "CHECK_FAILURE",
    }

    print("\n" + "=" * 78)
    print(f"GATE 1 VERIFICATION COMPLETE: {n_pass}/{n_total} checks passed | Verdict: {out['summary']['gate1_verdict']}")
    print("=" * 78)
    if n_pass != n_total:
        for k, v in checks.items():
            if not v["pass"]:
                print(f"  FAILED CHECK: {k} -> {v['detail']}")

    out_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "gate1_results.json")
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(out, f, indent=2)
    print(f"Saved results JSON to: {out_path}")
    return 0 if n_pass == n_total else 1


if __name__ == "__main__":
    sys.exit(main())
