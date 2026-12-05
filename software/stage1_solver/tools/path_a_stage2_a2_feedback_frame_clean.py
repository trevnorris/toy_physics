"""Emit the two supplemental A2 objects from the written feedback and scalar laws."""
import json
from pathlib import Path
import sys

import sympy as s


def feedback_local_frame():
    rate, rho, delta_rho, velocity = s.symbols("eta rho_v drho_v v")
    exponent, enthalpy, w = s.symbols("s enthalpy w")
    k = s.symbols("k", nonzero=True)
    exchange = -rate * rho
    temporal = exponent * delta_rho - s.diff(exchange, rho) * delta_rho
    spatial = s.I * k * delta_rho + exchange * velocity
    localized = s.solve([temporal, spatial.subs(rho, 0)], delta_rho, dict=True)
    fluid = s.Matrix([[exponent, s.I * k * enthalpy],
                      [s.I * k * w, enthalpy * exponent]])
    return {
        "vacuum_temporal": s.factor(temporal),
        "vacuum_spatial": spatial,
        "reaction_exponent": s.solve(temporal, exponent),
        "empty_background_localized_mode": [root[delta_rho] for root in localized],
        "bare_fluid_principal": s.factor(fluid.det()),
    }


def static_initial_tadpoles():
    q, q0, q_min, xi, quartic = s.symbols("q q0 q_min xi lambda4")
    phi, beta, f2, mass, shift = s.symbols("phi beta f2 m Delta")
    rate, rho, target = s.symbols("eta rho_v rho_target")
    scalar_q = shift + xi * (q_min**2 - q**2) / 2 + quartic * (q**2 - q0**2)**2 / 4
    scalar_phi = shift - beta*q0*phi + (f2*mass**2 - beta**2/xi)*phi**2/2
    epsilon_prime = xi * (q - q_min)
    chemical_flow = -rate * (epsilon_prime - epsilon_prime.subs(q, q0)) / xi
    feedback_flow = -rate * (rho - target)
    return {
        "V1a_cons_or_wave": s.diff(scalar_q, q).subs(q, q0),
        "V1b_written": s.diff(scalar_phi, phi).subs(phi, 0),
        "chemical": chemical_flow.subs(q, q0),
        "V2b_initial_zero_shift": feedback_flow.subs(rho, target + shift).subs(shift, 0),
    }


def main(destination):
    with destination.open("x", encoding="utf-8") as output:
        for derive in (feedback_local_frame, static_initial_tadpoles):
            row = {"object": derive.__name__, "value": derive()}
            line = json.dumps(row, default=str, allow_nan=False)
            print(line, file=output, flush=True)
            print(line, flush=True)


if __name__ == "__main__":
    main(Path(sys.argv[1]))
