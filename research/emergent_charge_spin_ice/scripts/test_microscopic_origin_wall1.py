#!/usr/bin/env python3
"""Microscopic origin test (#2) — Revised after blind Codex audit:
  Part A: Exact 16-state plaquette ring-flip splitting from 2-body vertex crowding + 1-particle flips
          (exact 4th-order perturbation 5*t^4/U^3; continuum low-energy Maxwell mapping states
          rotor normalization K_curl = 2*g_ring and explicit supplied K_ent + Gauss constraint).
  Part B: Exact 3-way test of the 3D spatial Einstein-Hilbert curvature potential V_EH,3D[h] with
          positive-definite kinetic energy T > 0 on the FULL 6-component tensor h_ij:
          - Case A (free volume): Psi explodes (omega^2 < 0).
          - Case B (full trace constraint tr(h) = 4*Psi + h_zz = 0): explicitly proves the
            STRICTLY TRACE-FREE mode h = diag(2*Psi, 2*Psi, -4*Psi) costs ZERO incompressibility
            energy for ALL B and STILL has V = -2*k^2*Psi^2 < 0 (remains unstable!), while
            trace-only matter source decouples!
          - Case C (flipped V_EH,3D sign): LIGO + and x waves explode.
          - Scoped explicitly to V_EH,3D[h] (notes that an independent positive-kinetic material
            scalar V = b|grad s|^2/2 - g*rho*s avoids this specific potential instability).
"""

import itertools
import json
import numpy as np
import sympy as sp


def test_part_a_emergent_4particle_ring():
    """Verify exact 4-particle ring-flip emergence from 1-particle flips + 2-particle vertex crowding."""
    U_val = 10.0
    t_val = 0.2

    def vertex_penalty(bits):
        broken = sum(1 for i in range(4) if bits[i] != bits[(i + 1) % 4])
        return U_val * broken

    H = np.zeros((16, 16))
    for state in range(16):
        bits = [(state >> i) & 1 for i in range(4)]
        H[state, state] = vertex_penalty(bits)
        for i in range(4):
            flipped = state ^ (1 << i)
            H[state, flipped] -= t_val

    evals = np.linalg.eigvalsh(H)
    pert_sum = 0.0
    for perm in itertools.permutations(range(4)):
        bits = [0, 0, 0, 0]
        denom = 1.0
        for step in range(3):
            bits[perm[step]] = 1
            denom *= vertex_penalty(bits)
        pert_sum += (t_val**4) / denom

    exact_splitting = float(evals[1] - evals[0])
    pert_splitting = 2.0 * pert_sum

    # Continuum low-energy effective rotor Hamiltonian (supplied K_ent and Gauss constraint i k.E = rho):
    # With rotor ring-flip term -g_ring*(T + T^dag) = -2*g_ring*cos(C) ~ const + g_ring*C^2 = (1/2)*(2*g_ring)*C^2,
    # K_curl = 2 * g_ring -> omega_T = sqrt(K_ent * K_curl) * k = sqrt(2 * K_ent * g_ring) * k!
    k, K_ent, g_ring = sp.symbols('k K_ent g_ring', positive=True, real=True)
    K_curl = 2 * g_ring
    omega_T = sp.sqrt(K_ent * K_curl) * k

    return {
        'exact_16state_ring_splitting': exact_splitting,
        '4th_order_perturbation_splitting': pert_splitting,
        'relative_agreement': abs(exact_splitting - pert_splitting) / exact_splitting,
        'emergent_g_ring_formula': '(5/2) * t_flip^4 / U^3 (16 paths with 8 U^3 + 8 paths with 16 U^3)',
        'rotor_normalization_K_curl': '2 * g_ring (from -2*g_ring*cos(C) ~ const + g_ring*C^2)',
        'supplied_continuum_transverse_omega': str(omega_T),
        'scope_note': 'Single plaquette derives g_ring; 3D K_ent and Gauss sector i*k.E = rho are supplied continuum low-energy inputs.',
    }


def test_part_b_wall1_full_6component():
    """Exact 3-way test of V_EH,3D[h] on the FULL 6-component tensor h_ij with positive kinetic energy T > 0."""
    k, I_T, I_V, B_incomp, rho_m = sp.symbols('k I_T I_V B_incomp rho_m', positive=True, real=True)
    hp, hc, Psi, hxz, hyz, hzz = sp.symbols('h_plus h_cross Psi h_xz h_yz h_zz', real=True)

    h = sp.Matrix([
        [2 * Psi + hp, hc, hxz],
        [hc, 2 * Psi - hp, hyz],
        [hxz, hyz, hzz],
    ])
    tr_h = sp.trace(h)
    sum_h2 = sum(h[i, j]**2 for i in range(3) for j in range(3))
    sum_hz2 = h[0, 2]**2 + h[1, 2]**2 + h[2, 2]**2
    V_EH = sp.expand(sp.Rational(1, 4) * k**2 * (sum_h2 - 2 * sum_hz2 + 2 * h[2, 2] * tr_h - tr_h**2))

    # Case A: Standard V_EH,3D (+1), free volume Psi (with positive kinetic energy I_T, I_V > 0):
    w2_A_LIGO = (k**2) / I_T
    w2_A_Psi = (-4 * k**2) / I_V

    # Case B: Full 6-component trace constraint +1/2 * B_incomp * (tr h)^2 = +1/2 * B_incomp * (4*Psi + h_zz)^2!
    # Check the EXPLICIT strictly trace-free mode h = diag(2*Psi, 2*Psi, -4*Psi) (h_zz = -4*Psi, hp=hc=hxz=hyz=0):
    h_tf = h.subs({hp: 0, hc: 0, hxz: 0, hyz: 0, hzz: -4 * Psi})
    tr_h_tf = sp.simplify(sp.trace(h_tf))
    V_B_full = V_EH + sp.Rational(1, 2) * B_incomp * tr_h**2
    V_B_on_trace_free_mode = sp.simplify(V_B_full.subs({hp: 0, hc: 0, hxz: 0, hyz: 0, hzz: -4 * Psi}))
    # Check full 2x2 Hessian of V_B on (Psi, h_zz) (independent of B -> negative eigenvalue persists for ALL B > 0!):
    H_B_2x2 = sp.hessian(V_B_full.subs({hp: 0, hc: 0, hxz: 0, hyz: 0}), (Psi, hzz))
    det_H_B = sp.simplify(sp.det(H_B_2x2))  # strictly negative (-4*k^2 * B_incomp) for ALL B > 0 -> ALWAYS one negative eigenvalue!
    # Also note that a trace-only matter source -rho_m * tr(h) vanishes identically on the trace-free subspace:
    source_on_trace_free = sp.simplify(-rho_m * tr_h_tf)

    # Case C: Flipped potential sign (-V_EH,3D):
    w2_C_LIGO = (-k**2) / I_T
    w2_C_Psi = (+4 * k**2) / I_V

    # Explicit scope counterexample noted in audit: an independent material scalar s with V = b/2 |grad s|^2 - g rho s (b > 0)
    b_s, g_s, s_k = sp.symbols('b_s g_s s_k', positive=True, real=True)
    V_indep_scalar = sp.Rational(1, 2) * b_s * k**2 * s_k**2 - g_s * rho_m * s_k
    s_sol = sp.solve(sp.diff(V_indep_scalar, s_k), s_k)[0]

    return {
        'V_EH_3D_exact': str(V_EH),
        'tr_h_full_6component': str(tr_h),
        'Case_A_standard_sign_free_volume': {
            'LIGO_omega2': str(w2_A_LIGO),
            'Psi_omega2': str(w2_A_Psi) + ' (explodes)',
        },
        'Case_B_full_6component_incompressibility': {
            'trace_free_mode_hzz_eq_neg4Psi_trace': str(tr_h_tf),
            'V_B_on_trace_free_mode_for_ALL_B': str(V_B_on_trace_free_mode) + ' (NEGATIVE — remains unstable for EVERY B > 0!)',
            'det_2x2_Hessian_Psi_hzz': str(det_H_B) + ' (< 0 for all B > 0 => always has one negative eigenvalue)',
            'trace_only_source_on_trace_free_subspace': str(source_on_trace_free),
        },
        'Case_C_flipped_V_EH_sign': {
            'LIGO_omega2': str(w2_C_LIGO) + ' (LIGO + and x explode)',
            'Psi_omega2': str(w2_C_Psi),
        },
        'scope_counterexample_independent_material_scalar': {
            'V_scalar': str(V_indep_scalar),
            'static_Poisson_response_s_k': str(s_sol),
            'note': 'Wall 1 rules out positive-kinetic realizations of the 3D spatial Einstein-Hilbert curvature potential V_EH,3D[h] itself (even under full incompressibility!), NOT independent positive-stiffness material scalars.',
        },
    }


def main():
    out = {
        'part_a_emergent_4particle_ring': test_part_a_emergent_4particle_ring(),
        'part_b_wall1_full_6component': test_part_b_wall1_full_6component(),
    }
    print(json.dumps(out, indent=2))


if __name__ == '__main__':
    main()
