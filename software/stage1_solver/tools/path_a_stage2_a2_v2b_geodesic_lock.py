"""V2b on a nonzero-transfer patch, its local scalar modes and the zero-transfer control."""
import json
from pathlib import Path
import sys

import sympy as s


def curved_gradient():
    y = s.Symbol("rho_minus_target", real=True, nonzero=True)
    eta = s.Symbol("eta", nonzero=True)
    potential = -s.log(s.Abs(y))/eta
    b = s.simplify(s.diff(potential, y))
    grad = s.symbols("p:4")
    def hessian(i, j):
        return s.Symbol(f"h{min(i,j)}{max(i,j)}")
    def dg(i, j, direction):
        return s.Symbol(f"dg{min(i,j)}{max(i,j)}_{direction}")
    # A linear change of coordinates sets g(p)=diag(+---) without fixing any metric derivatives.
    signs = (1, -1, -1, -1)
    u = [b*g for g in grad]
    def du(i, j):
        return s.diff(b, y)*grad[i]*grad[j]+b*hessian(i, j)
    def gamma(l, i, j):
        return signs[l]*(dg(l,j,i)+dg(l,i,j)-dg(i,j,l))/2
    acceleration = []
    half_gradient = []
    for j in range(4):
        acceleration.append(sum(signs[i]*u[i]*(du(i,j)-sum(gamma(l,i,j)*u[l] for l in range(4)))
                                for i in range(4)))
        # d g^{-1} = -g^{-1}(d g)g^{-1}
        metric_term = -sum(signs[i]*signs[l]*dg(i,l,j)*u[i]*u[l]
                           for i in range(4) for l in range(4))/2
        half_gradient.append(metric_term+sum(signs[i]*u[i]*du(j,i) for i in range(4)))
    return {"gradient_coefficient": b, "exchange_times_gradient_coefficient": s.factor(-eta*y*b),
            "metric_jets":40, "a_0":s.factor(acceleration[0]), "half_norm_gradient_0":s.factor(half_gradient[0]),
            "a_minus_half_norm_gradient":[s.factor(a-d) for a,d in zip(acceleration,half_gradient)],
            "half_gradient_of_unit_norm":[s.diff(s.S.One,i)/2 for i in grad]}


def transverse_euler():
    t,x,y,z = coords = s.symbols("t x y z")
    v = [s.Function(name)(*coords) for name in ("vx","vy","vz")]
    u = s.Matrix([1,*v]); g = s.diag(1,-1,-1,-1)
    rho = s.Function("rho_p")(*coords); w,Q = s.symbols("w Q")
    mixed = (1+w)*rho*(u*(g*u).T)-w*rho*s.eye(4)
    rest = dict.fromkeys(v,0)
    # A local inertial rest frame has d(u^0)=0 at the event by normalization.
    jets = {s.diff(vi, xmu):s.Symbol(f"dv{j}_d{i}") for j,vi in enumerate(v,1)
            for i,xmu in enumerate(coords)}
    momentum = [sum(s.diff(mixed[i,j],coords[i]) for i in range(4)).xreplace(jets).subs(rest)
                for j in range(1,4)]
    acceleration = [-jets[s.diff(vi,t)] for vi in v]
    projected = [s.simplify(m-(1+w)*rho*a) for m,a in zip(momentum,acceleration)]
    return {"rest_frame_projected_exchange":list((-Q*g*u).subs(rest))[1:],
            "momentum_minus_enthalpy_acceleration":projected,
            "on_geodesic_radiation":[p.subs(w,s.Rational(1,3)) for p in projected],
            "on_geodesic_dust":[p.subs(w,0) for p in projected]}


def modes():
    k, Q = s.symbols("k Q", real=True, nonzero=True)
    eta = s.Symbol("eta", positive=True)
    rate, rdot, h, w = s.symbols("s rho_p_dot enthalpy w")
    dv, dp, v = unknowns = s.symbols("delta_rho_v delta_rho_p velocity")
    # Covariant spatial gradients include the boost of the homogeneous density derivative.
    equations = [(rate+eta)*dv, s.I*k*dv+Q*v, rate*v, w*(s.I*k*dp+rdot*v),
                 rate*dp+s.I*k*h*v-eta*dv]
    matrix = s.Matrix(equations).jacobian(unknowns)
    pressure = matrix.subs(w,s.Rational(1,3))
    minors = [s.factor(pressure.extract(rows,range(3)).det()) for rows in [(0,1,3),(1,2,3)]]
    return {"amplitude_order":list(unknowns),"frozen_system":matrix,"radiation_minors":minors,
            "common_rate_factor":s.gcd(*[s.Poly(m,rate,domain="EX").monic() for m in minors]).as_expr(),
            "dust_static_nullspace":matrix.subs({w:0,rate:0}).nullspace(),
            "static_Q0_spatial_equation":equations[1].subs(Q,0)}


def evolving_supply():
    # Keep the background exchange derivative even in the local zero-expansion limit.
    t, C = s.symbols("t C", real=True)
    k,eta,D,h = s.symbols("k eta D enthalpy", nonzero=True)
    rho_v = D*s.exp(-eta*t); Q = s.diff(rho_v,t)
    dv = C*s.exp(-eta*t)
    v = s.solve(s.I*k*dv+Q*s.Symbol("v"),s.Symbol("v"))[0]
    dp = s.solve(s.I*k*s.Symbol("dp")-Q*v,s.Symbol("dp"))[0]  # rho_p' = -Q here
    residual = s.factor(s.diff(dp,t)+s.I*k*h*v-eta*dv)
    return {"delta_rho_v":dv,"velocity":v,"velocity_derivative":s.diff(v,t),
            "delta_rho_p_from_transverse_gradient":dp,"projected_continuity":residual,
            "amplitude_solutions":s.solve(residual,C)}


if __name__=="__main__":
    previous = {}
    if len(sys.argv) == 3:
        with Path(sys.argv[2]).open() as src:
            previous = {row["object"]:row for row in map(json.loads,src)}
    with Path(sys.argv[1]).open("x") as out:
        for calculation in [curved_gradient, transverse_euler, modes, evolving_supply]:
            key = calculation.__name__
            if previous and key in {"curved_gradient","modes"}:
                row = previous[key]
            else:
                row = {"object":key,"value":calculation()}
            line = json.dumps(row,default=str,allow_nan=False)
            print(line,file=out,flush=True)
            print(line,flush=True)
