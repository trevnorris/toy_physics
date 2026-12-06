"""Isolated-source fluxes with two archived BVP grids and a new fine solve."""
import gzip
import json

import mpmath as mp
import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.integrate import solve_bvp
from scipy.interpolate import CubicHermiteSpline
from scipy.special import erf

from common import ROOT, guard, require, write

G = 3 / (8 * np.pi)
FINE_TOL = 1e-11


def stresses():
    with gzip.open(ROOT / "evidence/neutral_up.json.gz") as stream:
        row = json.load(stream)["rows"][0]
    grid = np.array(row["r"])
    y = np.array(row["y"])
    profile = CubicHermiteSpline(grid, y[::2].T, y[1::2].T)

    def defect(r):
        u, f, m, V = profile(r).T
        du, df, dm, dV = profile(r, 1).T
        grad = du**2 / 2 + df**2 + dm**2
        potential = (u*u - 1)**2 / (8 * row["eta"]**2) + u*u * (f*f + m*m)
        time = (row["wp"] - V)**2 * f*f + (row["wm"] + V)**2 * m*m
        field = dV*dV / (2 * row["alpha"])
        return grad + potential + time + field, grad - potential + time - field, -grad - potential + time + field

    radius = 8.
    norm = erf(radius / np.sqrt(2)) - np.sqrt(2 / np.pi) * radius * np.exp(-radius**2 / 2)

    def gaussian(r):
        return np.exp(-r*r/2) / ((2*np.pi)**1.5 * norm), np.zeros_like(r), np.zeros_like(r)

    return [("truncated_gaussian", np.linspace(0, radius, 33), gaussian, None), ("bound_neutral", grid, defect, row)]


def integrate(edges, stress, order):
    nodes, weights = leggauss(order)
    widths = np.diff(edges)
    r = edges[:-1, None] + widths[:, None] * ((1 + nodes) / 2)
    rho, pr, pt = (v.astype(np.longdouble) for v in stress(r.ravel()))
    volume = (2 * np.longdouble(np.pi) * widths[:, None] * weights * r**2).ravel()
    return np.sum(volume * rho), np.sum(volume * (pr + 2*pt)), np.sum(volume * (rho + pr + 2*pt))


def hermite_integrals(row, order):
    """Integrate the stored binary64 spline coefficients with 50-digit arithmetic."""
    nodes, weights = mp.gauss_quadrature(order, "legendre")
    rule = [((x+1)/2, w/2) for x, w in zip(nodes, weights)]
    knots = list(map(mp.mpf, row["r"]))
    y = np.array(row["y"])
    spline = CubicHermiteSpline(row["r"], y[::2].T, y[1::2].T)
    eta, wp, wm, alpha = [mp.mpf(row[key]) for key in ("eta", "wp", "wm", "alpha")]
    mass_terms, trace_terms, active_terms = [], [], []
    for i, left in enumerate(knots[:-1]):
        width = knots[i+1] - left
        coeffs = [[mp.mpf(value)*width**degree for degree,value in enumerate(coefs)]
                  for coefs in spline.c[::-1, i, :].T]
        for t, weight in rule:
            u, f, m, V = [a+t*(b+t*(c+t*d)) for a,b,c,d in coeffs]
            du, df, dm, dV = [(b+t*(2*c+3*t*d))/width for _,b,c,d in coeffs]
            grad = du**2/2+df**2+dm**2
            potential = (u*u-1)**2/(8*eta**2)+u*u*(f*f+m*m)
            time = (wp-V)**2*f*f+(wm+V)**2*m*m
            field = dV**2/(2*alpha)
            volume = 4*mp.pi*(left+width*t)**2 * width*weight
            mass_terms.append(volume*(grad+potential+time+field))
            trace_terms.append(volume*(-grad-3*potential+3*time+field))
            # Independently collect rho + pr + 2pt before radial integration.
            active_terms.append(volume*(-2*potential+4*time+2*field))
    return tuple(map(mp.fsum, (mass_terms, trace_terms, active_terms)))


def extrapolate(values):
    first, second, third = values
    d1, d2 = second - first, third - second
    if d1 == d2 == 0:
        return dict(values=values, limit=third, status="identical")
    if abs(d2) >= abs(d1):
        return dict(values=values, limit=None, status="no decreasing difference")
    return dict(values=values, limit=third + d2*d2/(d1-d2), status="empirical Aitken delta-squared")


def main():
    guard()
    archived = [json.loads(line) for line in (ROOT / "evidence/A2/sources.jsonl").read_bytes().splitlines()]
    unit = next(r["value"]["weak_field_density_unit"] for r in archived if r["object"] == "source_provenance")
    data = {}
    mp.mp.dps = 50
    for name, edges, stress, profile in stresses():
        R = edges[-1]
        grid = np.linspace(0, R, 1025)
        def integrals(order):
            if profile is None:
                return integrate(edges, stress, order)
            return hermite_integrals(profile, order)
        mass, trace, active = integrals(8)
        check_mass, check_trace, check_active = integrals(16)
        mass64 = float(mass)
        # Also exercise the same binary64 stress evaluator used by solve_bvp.
        native8 = integrate(edges, stress, 8)
        native16 = integrate(edges, stress, 16)

        def rhs(r, y):
            density, pr, pt = stress(r)
            return np.array([y[1], 4*np.pi*G*(density + pr + 2*pt), y[3], 4*np.pi*G*density])

        def boundary(left, right):
            return np.array([left[1], left[3], right[0]+R*right[1], right[2]+R*right[3]])

        sol = solve_bvp(rhs, boundary, grid, np.zeros((4, len(grid))), S=np.diag([0,-2,0,-2]),
                        tol=FINE_TOL, max_nodes=50000)
        require(sol.success, sol.message)
        phi, dphi, psi, _ = sol.y[:, -1]
        old = sorted((r["value"] for r in archived if r["object"] == name), key=lambda v: v["grid"])
        archive_values = [dict(grid=v["grid"], energy_scaled=v["E_scaled"],
                               exterior_Geff_over_G=v["exterior_Geff_over_G"]) for v in old]
        # Retain the old exterior flux: only its source-mass denominator changes.
        old_forces = [float(np.longdouble(v["exterior_Geff_over_G"]) * v["E_scaled"] / unit / mass64 - 1) for v in old]
        gamma = extrapolate([v["exterior_gamma_minus_one"] for v in old] + [psi/phi - 1])
        force = extrapolate(old_forces + [float(R*R*dphi / (G*mass64) - 1)])
        product_errors = [float(g + f + g*f) for g, f in zip(gamma["values"], force["values"])]
        hydro = np.expm1(2*(np.log1p(2*unit*phi) - np.log1p(2*unit*sol.y[0,0])))
        # Independent exterior fluxes for the two Poisson equations. For gamma
        # use the 16-point rule on both fields; for force use the 8-point rule.
        exterior_slip = (check_mass - check_active) / check_active
        exterior_force = (active - mass) / mass
        integral_product = exterior_slip + exterior_force + exterior_slip*exterior_force
        data[name] = dict(exterior_quadrature=dict(slip=float(exterior_slip),force=float(exterior_force),
            product_minus_one=float(integral_product)),nodes=[v["nodes"] for v in old]+[len(sol.x)], R=R, gamma=gamma, force=force,
            archived_force_normalization=archive_values, product_minus_one=product_errors,
            fine_tolerance=FINE_TOL, max_residual=float(max(sol.rms_residuals)), central_radiation=hydro,
            energy=float(mass), trace=float(trace), integrated_slip=float(-trace/(mass+trace)),
            integrated_force=float(trace/mass), quadrature=dict(intervals=len(edges)-1, orders=[8,16],
            binary64_trace_ratios=[float(T/M) for M,T,_ in (native8,native16)],
            working_precision=("50 decimal digits" if profile else "binary64 stress; extended accumulation"),
            check_energy=float(check_mass), check_trace=float(check_trace),
            relative_trace_difference=float((check_trace-trace)/trace) if trace else 0.,
            mass_difference_over_mass=float((check_mass-mass)/mass),
            trace_difference_over_mass=float((check_trace-trace)/mass)))
    write(ROOT / "results/radial.json", data)


if __name__ == "__main__":
    main()
