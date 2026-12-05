"""Blind A2 parent consistency measurements. Run via the pooled guard."""
import itertools
import json
import math
import sys
from pathlib import Path

import sympy as s


def main(path):
    def emit(name, values):
        line = json.dumps({"object": name, "value": values}, default=str)
        with path.open("a") as stream:
            stream.write(line + "\n")
        print(line, flush=True)

    path.touch(exist_ok=False)
    emit("engine", s.__version__)
    vol, n, a = s.symbols("v N a", positive=True)
    q, qmin, q0, phi, beta, eps0, xi, shift, flux, mu = s.symbols(
        "q q_min q_0 phi beta eps_0 chi_inv Delta F0123 mu"
    )
    eps = eps0 + xi * (q-qmin)**2/2
    metric = [n**2, -a**2, -a**2, -a**2]
    # Choose the orientation of the E2 upper alternating symbol, then lower all four indices.
    up = 1 / s.sqrt(-s.prod(metric))
    down = up * s.prod(metric)
    contraction = sum(
        s.LeviCivita(*p)**2 * up * down for p in itertools.permutations(range(4))
    )
    q_at_flux = flux / down.subs(n, vol/a**3)
    ef_over_24 = up.subs(n, vol/a**3) * flux
    lag = -vol * (eps.subs(q, q_at_flux) + shift + beta*phi*ef_over_24)
    at_q = {flux: s.solve(q_at_flux-q, flux)[0]}
    momentum = s.factor(s.diff(lag,flux).subs(at_q))
    metric_energy = -s.diff(lag,vol).subs(at_q)
    requested = s.diff(eps,q) + beta*phi
    emit("four_form", {"upper0123": up, "lower0123": down, "eps_eps": contraction,
         "q_at_fixed_F": q_at_flux, "L_density": lag, "dL_dF": momentum,
         "requested_first_integral": requested, "actual_minus_requested": s.simplify(momentum-requested),
         "minus_dL_dvolume_fixed_F": s.expand(metric_energy)})
    # Legendre transform before elimination at fixed flux momentum (no change of mu).
    q_branch = s.solve(momentum-mu,q)[0]
    potential = s.factor((-(lag-mu*flux)/vol).subs(at_q).subs(q,q_branch))
    f2, m = s.symbols("f2 m", positive=True)
    potential += f2*m**2*phi**2/2
    fixed = {mu: xi*(q0-qmin), phi: 0}
    emit("four_form_scalar", {"q_at_fixed_mu": q_branch, "V_fixed_mu": potential,
         "dV_dphi_initial": s.factor(s.diff(potential,phi).subs(fixed)),
         "Vpp_over_f2": s.factor(s.diff(potential,phi,2)/f2),
         "V_shift_partial": s.diff(potential,shift),
         "scalar_force_from_uneliminated_action": s.factor((s.diff(lag,phi)/vol).subs(at_q))})
    kap, lam, v, acc, h, gam = s.symbols("K lambda4 v_q acc H gamma_b",real=True)
    vacuum = s.expand(eps - q*s.diff(eps,q) + shift)
    potential_q = vacuum + lam*(q*q-q0*q0)**2/4
    ell = a**3 * n * (kap*v**2/(2*n**2) - potential_q)
    el = s.diff(ell,v,v)*acc + s.diff(ell,v,a)*a*h - s.diff(ell,q)
    density = s.expand((-s.diff(ell,n)/a**3).subs(n,1))
    pressure = s.expand((s.diff(ell,a)/(3*a*a)).subs(n,1))
    eom = s.factor(el.subs(n,1)/a**3)
    continuity = s.diff(density,q)*v + s.diff(density,v)*acc + 3*h*(density+pressure)
    damped = s.solve(eom+3*gam*h*kap*v,acc)[0]
    emit("scalar_q", {"lagrangian": ell, "euler_lagrange": eom,
        "rho": density, "P": pressure, "rho_prime_at_q0": s.factor(s.diff(potential_q,q).subs(q,q0)),
        "curvature_over_K": s.factor(s.diff(potential_q,q,2)/kap),
        "continuity_off_shell": s.factor(continuity),
        "bianchi_residual": s.factor(continuity-v*eom),
        "damped_brane_flux": s.factor(continuity.subs(acc,damped)),
        "vacuum_shift_partial": s.diff(potential_q,shift)})
    rate = s.symbols("Gamma_q", positive=True)
    flow = -rate/xi*(s.diff(eps,q)-xi*(q0-qmin))
    emit("chemical_q", {"flow": flow, "flow_at_initial": s.factor(flow.subs(q,q0)),
        "linear_response_rate": s.diff(flow,q), "brane_flux": s.factor(s.diff(vacuum,q)*flow),
        "initial_gravitating_energy_shift_derivative": s.diff(vacuum.subs(q,q0),shift)})
    # Differentiate the Einstein constraint and eliminate H' using its spatial equation.
    A, k, hb_dot, rb_dot, rho, pres, J = s.symbols("A k Hdot rhob_dot rho_b p_b J")
    rr, rm, rv, pv = s.symbols("rho_r rho_m rho_v p_v")
    dF = 12*A*h*(hb_dot-k/a**2) + 4*h*rr + 3*h*rm - (J-3*h*(rv+pv))
    ray = k/a**2 - (4*rr/3+rm+rv+pv)/(4*A)
    source_only = s.factor(dF.subs(hb_dot,ray))
    total = s.factor((dF-rb_dot).subs(hb_dot,ray-(rho+pres)/(4*A)))
    emit("einstein_constraint", {"F": 6*A*(h*h+k/a**2)-rr-rm-rv,
         "brane_continuity_supply": J, "dF_brane_only": source_only,
         "dF_with_bulk": total, "required_bulk_density_derivative": s.solve(total,rb_dot),
         "coefficient_matrix_bulk_unknowns_rhodot_P": [s.diff(total,rb_dot), s.diff(total,pres)]})
    inv, sigma, gamma, r0, r = s.symbols("chi_b_inv sigma Gamma rho_0 rho")
    feedback = gamma*(mu-(mu+inv*(r-r0)))*sigma
    emit("freezing", {"Q": s.factor(feedback), "Q_initial": s.factor(feedback.subs(r,r0+shift)),
         "linear_density_exponent_at_P_minus_rho": s.diff(feedback,r),
         "constant_density_required_Q": s.factor(3*h*(r+pv)),
         "fixed_thickness_alpha_ratio": s.cancel((1/vol)/(1/vol)),
         "stretch_alpha_ratio": s.cancel((1/(vol/a**3))/(1/vol)),
         "R4_in_Hubble_lengths_at_limit": 1/s.sqrt(s.Rational(4,1000)),
         "rate_ratio_for_unit_gain": s.Rational(10)**(-18)/s.Integer(10)**43})
    M,L,T,C = (s.eye(4)[:,j] for j in range(4))
    ed, dq, speed = M-L-2*T, M-3*L, L-T
    dmu, area, chi_inv = ed-dq, ed+2*L, ed-2*dq
    K = ed-2*dq+2*L
    rows = {}
    def dim(name, value, target):
        rows[name] = {"value":list(value),"target":list(target),"residual":list(value-target)}
    dim("AR",area-2*L,ed)
    dim("quartic",(ed-4*dq)+4*dq,ed)
    dim("eps_q_quadratic",chi_inv+2*dq,ed)
    dim("kinetic_q",K+2*dq-2*L,ed)
    dim("scalar_coupling",dmu+dq,ed)
    dim("f2_grad_phi",area-2*L,ed)
    dim("f2_m2_phi2_wavenumber",area-2*L,ed)
    dim("wave_force",ed-dq-K,dq-2*L)
    dim("wave_drag_unit_four_velocity",-2*L+dq,dq-2*L)
    dim("chemical_evolution_proper_time",-T-chi_inv+dmu,dq-T)
    dim("chemical_evolution_unit_u_requires_Gamma_per_length",-L-chi_inv+dmu,dq-L)
    dim("FLRW_constraint",area-2*L,ed)
    dim("Q_freeze_dimensionless_mu",-T+ed,ed-T)
    dim("Q_freeze_if_mu_has_E2_units",-T+dmu+ed,ed-T)
    dim("J_x0_for_Q_per_time",ed-T-speed,ed-L)
    dim("rate_over_c_by_thickness",-T-(speed-L),s.zeros(4,1))
    hh = M+2*L-T
    dim("alpha_fixed_Z0",speed+2*C-hh-(speed+2*C-hh-L)-L,s.zeros(4,1))
    emit("dimension_vectors_MLTQ",rows)


if __name__ == "__main__":
    main(Path(sys.argv[1]))
