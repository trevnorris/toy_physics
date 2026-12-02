#!/usr/bin/env python3
"""Audit the literal A2 Cosserat term before any dynamical interpretation.

This is a partial Stage 1A preflight, not a mode or loop calculation. The
independent angle dimension is an input from the directive. No unit-angle
conversion or dimensionless-angle convention is inserted into the action.
"""
import argparse
import hashlib
import json
from pathlib import Path

import sympy as sp


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    config = json.loads(args.input.read_text())
    axes = tuple(config["base_dimensions"])
    zero = sp.zeros(len(axes), 1)
    length = sp.Matrix(config["dimensions"]["u"])
    angle = sp.Matrix(config["dimensions"]["theta"])
    energy_density = sp.Matrix(config["dimensions"]["energy_density"])
    x = sp.symbols("x y z", real=True)
    u = sp.Matrix([sp.Function(f"u_{i}")(*x) for i in range(3)])
    theta = sp.Matrix([sp.Function(f"theta_{i}")(*x) for i in range(3)])
    kappa = sp.Symbol("kappa_c", positive=True)
    k_dims = sp.Matrix(sp.symbols("k_M k_L k_T k_Q k_Theta"))
    curl_u = sp.Matrix([
        sum(sp.LeviCivita(i, j, k) * sp.diff(u[k], x[j])
            for j in range(3) for k in range(3))
        for i in range(3)
    ])
    mismatch = theta - curl_u / 2
    parent_term = -kappa * mismatch.dot(mismatch) / 2
    expanded = sp.expand(parent_term)
    # Differentiate the actual parent expression, including its mixed term.
    theta_variation = [sp.expand(sp.diff(parent_term, th)) for th in theta]

    def dimension(expr):
        if expr.is_Number:
            return zero.copy()
        if expr == kappa:
            return k_dims
        if expr in x or expr in u:
            return length
        if expr in theta:
            return angle
        if isinstance(expr, sp.Derivative):
            result = dimension(expr.expr)
            for variable, count in expr.variable_count:
                result = result - count * dimension(variable)
            return result
        if expr.is_Mul:
            return sum((dimension(a) for a in expr.args), zero.copy())
        if expr.is_Pow and expr.exp.is_Number:
            return expr.exp * dimension(expr.base)
        raise TypeError(f"Unregistered expression in monomial: {expr}")

    def record_terms(expression):
        return [{"expression": str(term),
                 "dimension": list(map(str, dimension(term)))}
                for term in sp.Add.make_args(sp.expand(expression))]

    records = record_terms(expanded)
    unique_dims = sorted({tuple(dimension(t)) for t in sp.Add.make_args(expanded)},
                         key=str)
    equations = [component for dims in unique_dims
                 for component in sp.Matrix(dims) - energy_density]
    all_solutions = sp.solve(equations, list(k_dims), dict=True)
    alternatives = []
    for dims in unique_dims:
        solution = sp.solve(list(sp.Matrix(dims) - energy_density),
                            list(k_dims), dict=True)
        alternatives.append({"monomial_dimension": list(map(str, dims)),
                             "required_kappa_dimension":
                             [str(solution[0][d]) for d in k_dims]})
    # A diagnostic projection of the dimension registry, not an action change.
    no_angle_equations = [component for dims in unique_dims
                         for component in (sp.Matrix(dims) - energy_density)[:4]]
    no_angle_solution = sp.solve(no_angle_equations, list(k_dims)[:4], dict=True)
    output = {
        "base_commit": config["base_commit"],
        "scope": "A2 parent Cosserat coupling dimensional preflight only",
        "base_dimensions": axes,
        "input_dimensions": config["dimensions"],
        "parent_term": str(parent_term),
        "expanded_parent_term": str(expanded),
        "curl_u": list(map(str, curl_u)),
        "curl_u_dimensions": [list(map(str, dimension(sp.Add.make_args(v)[0])))
                              for v in curl_u],
        "expanded_monomials": records,
        "kappa_dimension_alternatives": alternatives,
        "simultaneous_kappa_dimension_solutions":
            [{str(k): str(v) for k, v in s.items()} for s in all_solutions],
        "theta_variation_from_parent": [
            {"expression": str(v), "monomials": record_terms(v)}
            for v in theta_variation],
        "MLTQ_projection_only": {
            "action_reinterpreted": False,
            "solutions": [{str(k): str(v) for k, v in s.items()}
                          for s in no_angle_solution],
        },
        "completed_scope": ["literal coupling expansion", "local theta variation",
                            "independent-dimension compatibility equations"],
        "not_evaluated": ["remaining A1/A2 dimensions", "mode spectra",
                          "matter-sourced solutions", "metrics", "equilibria",
                          "cubic vertices", "loop corrections"],
        "versions": {"sympy": sp.__version__},
        "source_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        "config_sha256": hashlib.sha256(args.input.read_bytes()).hexdigest(),
    }
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(output, indent=2) + "\n")
    print(json.dumps(output, sort_keys=True), flush=True)
    # No expected-physics assertion or pass/fail guard. Interpretation is prose.
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(figsize=(8.0, 3.5))
    required = sorted({int(r["required_kappa_dimension"][-1])
                       for r in alternatives})
    ax.scatter(range(len(required)), required, s=90, color="#35658d")
    ax.set_xticks(range(len(required)), [r"$\theta^2$", r"$\theta\,\nabla\times u$",
                                       r"$(\nabla\times u)^2$"])
    ax.set_ylabel(r"Required $\Theta$ exponent of $\kappa_c$")
    ax.set_yticks(required)
    ax.set_ylim(-2.4, 0.4)
    ax.grid(axis="y", alpha=0.25)
    ax.set_title("A2 as written: independent angle dimension")
    fig.text(0.5, 0.015, "One coefficient cannot have three different angle dimensions.",
             ha="center", fontsize=10)
    fig.tight_layout(rect=(0, 0.055, 1, 1))
    figure = Path(config["figure_output"])
    figure.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(figure, dpi=170)
    plt.close(fig)


if __name__ == "__main__":
    main()
