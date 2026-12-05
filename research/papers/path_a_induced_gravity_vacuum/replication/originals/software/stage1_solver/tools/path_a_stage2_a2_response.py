"""Local weak-field metric, principal symbols and stationary-field derivatives."""
from itertools import product
import json
from pathlib import Path
import sys

import sympy as s


def main(output):
    output.touch(exist_ok=False)
    def emit(name, values):
        line = json.dumps({"object":name, "value":values}, default=str)
        with output.open("a") as target:
            target.write(line+"\n")
        print(line,flush=True)

    t,x,y,z = coords = s.symbols("x0 x y z", real=True)
    phi = s.Function("Phi")(x,y,z)
    psi = s.Function("Psi")(x,y,z)
    eta = s.diag(1,-1,-1,-1)
    h = s.diag(2*phi,2*psi,2*psi,2*psi)
    def connection(i,j,k):
        return eta[i,i]*(s.diff(h[i,k],coords[j])+s.diff(h[i,j],coords[k])
                         -s.diff(h[j,k],coords[i]))/2
    ric = s.Matrix(4,4,lambda i,j:-sum(s.diff(connection(k,i,j),coords[k])
                       -s.diff(connection(k,i,k),coords[j]) for k in range(4)))
    ein = (ric-eta*(eta*ric).trace()/2).applyfunc(s.simplify)
    emit("static_metric",{"G00":ein[0,0],"Gxy":ein[1,2],"Gii_sum":sum(ein[i,i] for i in [1,2,3]),
         "R00":ric[0,0],"matter_coefficients_for_laplacians": {"Psi_times_4A":"T00","Phi_times_4A":"T00+sum_i Tii"}})
    r, width, mass, a, G = s.symbols("r width M a G",positive=True)
    gaussian = mass*s.exp(-r**2/(2*width**2))/(2*s.pi*width**2)**s.Rational(3,2)
    trial = -G*mass*s.erf(r/(s.sqrt(2)*width))/r
    emit("gaussian",{"density":gaussian,"potential":trial,
         "radial_poisson_residual":s.simplify(s.diff(r*r*s.diff(trial,r),r)/r**2-4*s.pi*G*gaussian)})
    field, K, w, k, hbg, damping, v2 = s.symbols("field K omega k H gamma_b Vpp",real=True)
    dt, gx, gy, gz, dfield = jets = s.symbols("dt gx gy gz dfield")
    gradient = gx*gx+gy*gy+gz*gz
    quadratic = a**3*(K*(dt**2-gradient/a**2)-v2*dfield**2)/2
    hessian = s.hessian(quadratic,jets)
    emit("minimally_coupled_scalar",{"quadratic_fixed_metric":quadratic,
         "kinetic_coefficient":hessian[0,0]/a**3,"sound_speed_squared":s.factor(-a*a*hessian[1,1]/hessian[0,0]),
         "frozen_coefficient_exponents":s.solve(K*(w*w+3*hbg*(1+damping)*w+k*k/a**2)+v2,w),
         "matter_cross_derivative_fixed_metric":s.diff(quadratic,mass,dfield)})
    xx = s.Symbol("X")
    E = s.Function("E")(xx)
    shift = s.Symbol("Delta")
    curve = s.Function("Xstar")(shift)
    potential = E+shift
    branch_derivative = s.diff(potential.subs(xx,curve),shift)
    emit("constant_field_tuning",{"stationarity":s.diff(potential,xx),"metric_constant":potential,
         "on_stationary_branch":branch_derivative.subs(s.Derivative(E,xx).subs(xx,curve),0),
         "full_branch_derivative":branch_derivative})
    # Direct TT metric principal operator from linear Ricci on h12(t,z).
    wave = s.Function("h_plus")(t,z)
    h = s.zeros(4); h[1,2] = h[2,1] = wave
    ric12 = -sum(s.diff(connection(j,1,2),coords[j])-s.diff(connection(j,1,j),y) for j in range(4))
    emit("tensor_local",{"offdiagonal_metric":wave,"linear_Einstein_12":ric12,"kinetic_prefactor_sign_from_EH":"sign(A)"})


if __name__ == "__main__":
    main(Path(sys.argv[1]))
