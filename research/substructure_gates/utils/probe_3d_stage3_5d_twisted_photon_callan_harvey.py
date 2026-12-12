#!/usr/bin/env python3
"""
Probe 32 (Stage 3 — 5D Brane-Photon Propagation & Callan-Harvey Bridge to KT-4, v4):
5D 6-Layer Crystal Slab Waveguide (4D 1/r^2 -> 3D 1/r Crossover), Structured Circular-
Corkscrew Photon Slowdown (v_z < c, Rim Spiral v_z^2 + v_phi^2 <= c^2), Live Ranada
Electromagnetic Hopfion Knots (Gauss Linking Lk = +-1), Honest Lab Failures of
Classical Field Splitting (g^(2)_cl >= 1.0 vs Jacques 2007 0.12 +- 0.01) & Vacuum
Light-Bullets, and 5D Callan-Harvey Topological Twist (eps^{MNPQR} A_M F_{NP} F_{QR})
with Live Unitary 5D Domain-Wall Spectral Flow & KT-4 Chiral Anomaly Bridge.

Scope note: First-principles symbolic (SymPy) and live numerical (3D FFT + RK4 Maxwell,
DOP853 field-line Gauss linking, 1D radial Townes ground-state shooting + adaptive quad,
live unitary 5D Kaplan/Geometry-3 domain-wall Dirac-sea spectral flow, and 1+1D spectral
Maxwell + RK4 birefringence) tests of the 5D low-energy brane-photon action on our
surviving N_lay = 6 Planck-thin crystal slab (a^-1 = Lam_grain = sqrt(6) pi M_Pl_red =
1.873805e19 GeV, 1/alpha_bare^MC = 56.56 from Probe 31) sandwiched inside our 3C
dual-Meissner confining bulk (Neumann wall BC F^{w mu}|_wall = 0) with Geometry-3
chiral matter on the +-w faces.

Explicit limitations & open items:
  - P32A & P32B analyze classical 5D/3+1D Maxwell, compact-link O(F^4), Born-Infeld,
    and QED Euler-Heisenberg effective equations. Classical continuous wave equations
    reproduce Giovannini (2015) structured-photon v_z < c slowdown, topological Hopfion
    linking (Lk = +-1), and BS1+BS2 100%/0% interference, while GENUINELY FAILING
    single-photon antibunching (g^(2)_cl >= 1.0 vs Jacques 2007 0.12 +- 0.01) and
    indivisible 10 m vs 48 m single-click detection; resolving single-click
    indivisibility and 18 km Bell entanglement (Open Pillar Q) remains OPEN beyond
    smooth field PDEs.
  - P32A's discrete N=6 slab uses continuous in-plane (x,y,z) and discrete w in 0..5:
    completeness forces G_{ww}(r) -> 1/(4 pi r) as r -> 0, so sub-spacing steepening
    at r ~ a reflects excited KK Yukawa decay rather than a continuum 4D UV regime;
    the cross-face kernel G_{0,5}(r) approaches a finite limit (~0.00362 in lattice
    units) as r -> 0 and converges to 1/(4 pi H_0 r) at large r.
  - P32A's finite-packet J_z / (U <1/omega>) = 1.0000 measures classical circular-
    helicity total angular momentum per unit energy (NOT quantum spin quantization);
    for an infinite cylindrical Bessel beam truncated at a J_1 zero j_{1,4}, the
    analytic interior ratio is (1 - k_z/omega)/omega.
  - P32B's light-bullet comparison contrasts Townes's cubic paraxial focusing threshold
    against head-on counter-propagating QED Euler-Heisenberg and Born-Infeld Kerr scales
    (a single unidirectional null wave has E^2 - c^2 B^2 = E.B = 0, so head-on values
    are strictly optimistic/conservative upper benchmarks) and separately quotes PVLAS's
    published vacuum magnetic birefringence measurement k_CM = (1.92 +- 2.72)e-23 T^-2
    (Ejlli et al., Phys. Rep. 871, 2020, Eq. 214; 95% CL upper scale 7.25e-23 T^-2),
    explicitly noting that isotropic scalar Kerr media like Born-Infeld have zero
    magnetic birefringence.
  - P32C's live unitary 5D Kaplan/Geometry-3 domain-wall spectral flow evolves a FULL
    4-component 5D Wilson-Dirac slab Hamiltonian on our ACTUAL N_w = 6 layers (matching
    Probe 31's 6-layer slab) with an explicit 2D transverse Peierls magnetic operator
    H_perp(B_z) (Landau gauge A_y(x) = (2 pi n_q / N_x) x, discrete plaquette flux
    verified directly) and ramped E_z(t) = -d_t A_z (div B == div E == curl E + dB/dt
    == 0 verified symbolically). It directly projects every |E| < 0.05 zero mode onto
    the Left (w < 3) and Right (w >= 3) faces and gamma_5 to count chiral Landau zero
    modes per face (n_q = 1, 2, 3 -> 1, 2, 3 right-handed chi=+1 modes on Left and
    1, 2, 3 left-handed chi=-1 modes on Right) and verifies signed Callan-Harvey inflow
    (kap_CS = +q^3/(96 pi^2) => J^w_cov = -q^3/(4 pi^2) E.B, predicting Delta Q_R = +n_q
    for int E.B = -4 pi^2 n_q) against live unitary pumping of +1 (n_q = 1, T = 25 &
    adiabatic T = 50) and +2 (n_q = 2) charge quanta toward increasing +w, matched by
    the exact interior midpoint bond current int J^w(+w) dt. Its exposed A_w section
    proves via raw 5D Euler-Lagrange BOTH that Preparation A (non-pure-gauge interior
    A_w(t,w) = phi(t) cos(pi w / H_0), A_0 = 0) obeys F_{w mu}|_wall == 0, has neutral
    interior dipole Gauss-law charge rho_slab = -(pi/H_0) dot(phi) sin(pi w / H_0)
    (int rho_slab dw == 0), and directly generates the bulk CS transverse driving term
    int (delta S_CS5/delta A_i) dw = -24 kap_CS dot(Phi_w) B_i, AND that Preparation B
    (pure-gauge partner A_bg = d Lambda with A_0 = (H_0/pi) dot(phi) sin(pi w / H_0))
    has F_bg == 0, rho_slab == 0, and ZERO bulk linear CS current (any response in Prep B
    would require a separate 4D boundary chiral-anomaly derivation). The 1+1D transverse
    simulation models Preparation A / effective 4D coupling g_ag Phi(t) E.B (verified to
    3rd-order WKB: -g_ag Delta_Phi/2 - g_ag^3 int phidot^3/(16 k^2)) and quotes Planck's
    0.35 +- 0.14 deg measurement (Minami & Komatsu 2020) as a reference benchmark rather
    than a resting-A_w confidence bound.
  - P32C's pi^0 -> gamma gamma bridge explicitly reports BOTH fixed observed quark
    charges (+2/3, -1/3) AND Bar-Wiese (2001) anomaly-shifted charges Q_{u,d}=(+-1+1/Nc)/2
    where N_c(Q_u^2 - Q_d^2) == 1 identically, noting our 5D slab does not yet derive
    f_pi or the pion vertex; non-Abelian 5D SU(2)_L x SU(3)_c MC (KT-4), dynamical
    Volovik q (KT-5), and microscopic link origin / G / 0PN free fall (KT-6) remain OPEN.
"""

from __future__ import annotations

import hashlib
import itertools
import json
import math
import re
import time
import warnings
from pathlib import Path
from typing import Any, Dict, List, Tuple

import numpy as np
import scipy.integrate as spi
import scipy.special as sps
import sympy as sp

PROBE_VERSION = "probe32_v4"

ROOT = Path(__file__).resolve().parents[1]
RESULTS_DIR = ROOT / "results"
RESULTS_JSON = RESULTS_DIR / "probe32_3d_stage3_5d_twisted_photon_callan_harvey_results.json"
STDOUT_TXT = RESULTS_DIR / "probe32_3d_stage3_5d_twisted_photon_callan_harvey_stdout.txt"

# Imported constants (SI / PDG 2024 / Probe 26-31 single-scale Path A assembly)
C_LIGHT = 299792458.0                  # m / s
HBAR_SI = 1.054571817e-34              # J s
EV_J = 1.602176634e-19                 # J / eV
EPS0_SI = 8.8541878128e-12             # F / m
ALPHA_EM = 1.0 / 137.035999084
M_E_KG = 9.1093837015e-31
HBAR_C_MEV_FM = 197.3269804
LAM_GRAIN_GEV = 1.8738053e19           # Probe 26 Hybrid 1C: sqrt(6)*pi*M_Pl_red
INV_ALPHA_BARE_P31_N6 = 56.56          # Probe 31 sharp N=6 FSS bare stiffness
M_PI0_MEV = 134.9768                   # PDG 2024 pi^0 mass
F_PI_MEV = 92.28                       # PDG 2024 pion decay constant
GAMMA_PI0_EXP_EV = 7.80                # PDG 2024 / PrimEx-II pi^0 -> gamma gamma (eV)
GAMMA_PI0_EXP_ERR_EV = 0.12            # eV
JACQUES_2007_ALPHA = 0.12              # Jacques et al., Science 315, 966 (2007) 48 m split
JACQUES_2007_ERR = 0.01
PVLAS_KCM_MEAS_T2 = 1.92e-23           # Ejlli et al., Phys. Rep. 871 (2020), Eq. 214 (12+-17)e-23 at 2.5 T
PVLAS_KCM_ERR_T2 = 2.72e-23            # 1-sigma uncertainty (T^-2)
PVLAS_KCM_95CL_T2 = PVLAS_KCM_MEAS_T2 + 1.96 * PVLAS_KCM_ERR_T2  # 7.2512e-23 T^-2
PLANCK_BIREF_MEAS_DEG = 0.35           # Minami & Komatsu, PRL 125, 221301 (2020)
PLANCK_BIREF_ERR_DEG = 0.14


def compute_script_sha256() -> str:
    return hashlib.sha256(Path(__file__).read_bytes()).hexdigest()


def _to_finite_float(x: Any) -> Tuple[bool, float]:
    if isinstance(x, bool) or not isinstance(x, (int, float)):
        return False, 0.0
    try:
        val = float(x)
    except (OverflowError, ValueError, TypeError):
        return False, 0.0
    if not math.isfinite(val):
        return False, 0.0
    return True, val


def _is_finite_real(x: Any) -> bool:
    ok, _ = _to_finite_float(x)
    return ok


def _is_bool(x: Any, expected: bool | None = None) -> bool:
    if type(x) is not bool:
        return False
    return True if expected is None else (x is expected)


def _exact_keys(d: Any, expected: set[str]) -> bool:
    return isinstance(d, dict) and set(d.keys()) == expected


def _safe_log10_ratio(num: float, den: float) -> Tuple[bool, float]:
    if not (num > 0.0 and den > 0.0):
        return False, 0.0
    try:
        val = math.log10(num) - math.log10(den)
    except (ValueError, OverflowError):
        return False, 0.0
    if not math.isfinite(val):
        return False, 0.0
    return True, val


# =============================================================================
# SHARED 3D MAXWELL & HELICITY UTILITIES
# =============================================================================

def _make_3d_kgrid(nx: int, ny: int, nz: int, lx: float, ly: float, lz: float) -> Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    kx = 2.0 * np.pi * np.fft.fftfreq(nx, d=lx / nx)
    ky = 2.0 * np.pi * np.fft.fftfreq(ny, d=ly / ny)
    kz = 2.0 * np.pi * np.fft.fftfreq(nz, d=lz / nz)
    KX, KY, KZ = np.meshgrid(kx, ky, kz, indexing="ij")
    KMAG = np.sqrt(KX * KX + KY * KY + KZ * KZ)
    return KX, KY, KZ, KMAG


def _project_helicity_k(
    F_k: np.ndarray,
    KX: np.ndarray,
    KY: np.ndarray,
    KZ: np.ndarray,
    KMAG: np.ndarray,
) -> Tuple[np.ndarray, np.ndarray]:
    """
    Split F_k(3, nx, ny, nz) into exact positive/negative helicity eigenmodes of
      d_t F = -i curl F  =>  d_t F_k = +k x F_k = -i |k| (i khat x F_k).
    """
    safe_k = np.where(KMAG > 0.0, KMAG, 1.0)
    hx = np.where(KMAG > 0.0, KX / safe_k, 0.0)
    hy = np.where(KMAG > 0.0, KY / safe_k, 0.0)
    hz = np.where(KMAG > 0.0, KZ / safe_k, 0.0)

    dot = hx * F_k[0] + hy * F_k[1] + hz * F_k[2]
    tx = F_k[0] - dot * hx
    ty = F_k[1] - dot * hy
    tz = F_k[2] - dot * hz

    nz_mask = KMAG > 0.0
    tx = np.where(nz_mask, tx, 0.0)
    ty = np.where(nz_mask, ty, 0.0)
    tz = np.where(nz_mask, tz, 0.0)

    cx = 1j * (hy * tz - hz * ty)
    cy = 1j * (hz * tx - hx * tz)
    cz = 1j * (hx * ty - hy * tx)

    F_plus = np.stack([0.5 * (tx + cx), 0.5 * (ty + cy), 0.5 * (tz + cz)], axis=0)
    F_minus = np.stack([0.5 * (tx - cx), 0.5 * (ty - cy), 0.5 * (tz - cz)], axis=0)
    return F_plus, F_minus


def _evolve_maxwell_fft(
    F0_k: np.ndarray,
    KX: np.ndarray,
    KY: np.ndarray,
    KZ: np.ndarray,
    KMAG: np.ndarray,
    t_eval: float,
) -> np.ndarray:
    Fp, Fm = _project_helicity_k(F0_k, KX, KY, KZ, KMAG)
    Ft_k = Fp * np.exp(-1j * KMAG * t_eval) + Fm * np.exp(1j * KMAG * t_eval)
    # Preserve stationary k = 0 uniform Maxwell field (d_t F(0) = 0 x F(0) = 0), matching RK4!
    Ft_k[:, 0, 0, 0] = F0_k[:, 0, 0, 0]
    return np.stack([np.fft.ifftn(Ft_k[c]) for c in range(3)], axis=0)


def _evolve_maxwell_rk4(
    F0_x: np.ndarray,
    KX: np.ndarray,
    KY: np.ndarray,
    KZ: np.ndarray,
    t_end: float,
    n_steps: int,
) -> np.ndarray:
    """Live RK4 time-stepping of d_t F_k = k x F_k (no analytic exp(+-i |k| t))."""
    dt = t_end / float(n_steps)

    def rhs_k(fk: np.ndarray) -> np.ndarray:
        return np.stack([
            KY * fk[2] - KZ * fk[1],
            KZ * fk[0] - KX * fk[2],
            KX * fk[1] - KY * fk[0],
        ], axis=0)

    fk = np.stack([np.fft.fftn(F0_x[c]) for c in range(3)], axis=0)
    for _ in range(n_steps):
        k1 = rhs_k(fk)
        k2 = rhs_k(fk + 0.5 * dt * k1)
        k3 = rhs_k(fk + 0.5 * dt * k2)
        k4 = rhs_k(fk + dt * k3)
        fk = fk + (dt / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4)
    return np.stack([np.fft.ifftn(fk[c]) for c in range(3)], axis=0)


def _field_observables_3d(
    F_x: np.ndarray,
    X: np.ndarray,
    Y: np.ndarray,
    Z: np.ndarray,
    KX: np.ndarray,
    KY: np.ndarray,
    KZ: np.ndarray,
    KMAG: np.ndarray,
    dv: float,
) -> Dict[str, float]:
    E = np.real(F_x)
    B = np.imag(F_x)
    u = 0.5 * (E[0] ** 2 + E[1] ** 2 + E[2] ** 2 + B[0] ** 2 + B[1] ** 2 + B[2] ** 2)
    Sx = E[1] * B[2] - E[2] * B[1]
    Sy = E[2] * B[0] - E[0] * B[2]
    Sz = E[0] * B[1] - E[1] * B[0]
    S_mag = np.sqrt(Sx * Sx + Sy * Sy + Sz * Sz)

    U_tot = float(np.sum(u) * dv)
    Pz_tot = float(np.sum(Sz) * dv)
    z_mean = float(np.sum(Z * u) * dv / U_tot)
    r2_perp = X * X + Y * Y
    w_rms = float(math.sqrt(max(0.0, float(np.sum(r2_perp * u) * dv / U_tot))))
    r_rms_cent = float(math.sqrt(max(0.0, float(np.sum((r2_perp + (Z - z_mean) ** 2) * u) * dv / U_tot))))
    r_rms_orig = float(math.sqrt(max(0.0, float(np.sum((r2_perp + Z * Z) * u) * dv / U_tot))))
    Jz_tot = float(np.sum((X * Sy - Y * Sx) * dv))

    u_max = float(np.max(u))
    mask = u > 1e-12 * u_max
    v_mag = np.where(mask, S_mag / np.where(mask, u, 1.0), 0.0)
    rho = np.sqrt(r2_perp)
    phi_mask = mask & (rho > 1e-9)
    S_phi = np.where(phi_mask, (-Y * Sx + X * Sy) / np.where(phi_mask, rho, 1.0), 0.0)
    v_phi = np.where(phi_mask, S_phi / np.where(phi_mask, u, 1.0), 0.0)

    Fk = np.stack([np.fft.fftn(F_x[c]) for c in range(3)], axis=0)
    Fp, Fm = _project_helicity_k(Fk, KX, KY, KZ, KMAG)
    n_pts = float(KX.size)
    fp2 = np.sum(np.abs(Fp) ** 2, axis=0)
    fm2 = np.sum(np.abs(Fm) ** 2, axis=0)
    safe_k = np.where(KMAG > 0.0, KMAG, 1.0)
    nz_mask = KMAG > 0.0
    scale_k = 0.5 * dv / n_pts
    H_em = float(scale_k * np.sum(np.where(nz_mask, (fp2 - fm2) / safe_k, 0.0)))
    inv_omega_mean = float(scale_k * np.sum(np.where(nz_mask, (fp2 + fm2) / safe_k, 0.0)) / U_tot)
    kz_over_k_mean = float(scale_k * np.sum(np.where(nz_mask, (fp2 - fm2) * (KZ / safe_k), 0.0)) / U_tot)

    div_k = 1j * (KX * Fk[0] + KY * Fk[1] + KZ * Fk[2])
    div_rel = float(np.sqrt(np.sum(np.abs(div_k) ** 2)) / max(1e-30, np.sqrt(np.sum(np.abs(KMAG * Fk) ** 2))))

    return {
        "energy": U_tot,
        "pz": Pz_tot,
        "z_mean": z_mean,
        "w_rms_perp": w_rms,
        "r_rms_centroid": r_rms_cent,
        "r_rms_origin": r_rms_orig,
        "jz": Jz_tot,
        "helicity_em": H_em,
        "inv_omega_mean": inv_omega_mean,
        "spectral_vg_z": kz_over_k_mean,
        "max_poynting_speed": float(np.max(v_mag)),
        "max_abs_rim_vphi": float(np.max(np.abs(v_phi))),
        "div_rel_err": div_rel,
    }


# =============================================================================
# MODULE P32A: 5D 6-LAYER SLAB 1/r^2 -> 1/r CROSSOVER & STRUCTURED PHOTON RACE
# =============================================================================

def _sympy_p32a_proofs() -> Dict[str, bool]:
    # 1) 5D Maxwell zero-mode consistency under assumed 3C Neumann wall BC F^{w mu}|_wall = 0
    t, x, y, z, w = sp.symbols("t x y z w", real=True)
    Z = sp.Function("Z")(w)
    A0 = sp.Function("A0")(t, x, y, z)
    Ax = sp.Function("Ax")(t, x, y, z)
    Ay = sp.Function("Ay")(t, x, y, z)
    Az = sp.Function("Az")(t, x, y, z)
    Aw = sp.Integer(0)
    coords = (t, x, y, z, w)
    A_cov = [A0, Ax, Ay, Az, Aw]
    eta_inv = [1, -1, -1, -1, -1]
    F_cov = [[sp.diff(A_cov[N], coords[M]) - sp.diff(A_cov[M], coords[N]) for N in range(5)] for M in range(5)]
    F_con = [[eta_inv[M] * eta_inv[N] * F_cov[M][N] for N in range(5)] for M in range(5)]
    fw_zero = all(sp.simplify(F_con[4][mu]) == 0 for mu in range(4))
    el_5d = [sum(sp.diff(Z * F_con[M][N], coords[M]) for M in range(5)) for N in range(5)]
    el_4d = [sum(sp.diff(F_con[mu][nu], coords[mu]) for mu in range(4)) for nu in range(4)]
    zero_mode_reduces = all(sp.simplify(el_5d[nu] - Z * el_4d[nu]) == 0 for nu in range(4)) and sp.simplify(el_5d[4]) == 0
    proof_5d_bc = bool(fw_zero and zero_mode_reduces)

    # 2) Exact midpoint 4D->3D Neumann coth crossover vs broken Dirichlet csch
    r, H0 = sp.symbols("r H0", positive=True)
    G_neu = sp.coth(sp.pi * r / H0) / (4 * sp.pi * H0 * r)
    G_dir = sp.csch(sp.pi * r / H0) / (4 * sp.pi * H0 * r)
    G_4d_exact = 1 / (4 * sp.pi**2 * r**2)
    G_3d_exact = 1 / (4 * sp.pi * H0 * r)
    neu_short = sp.limit(G_neu / G_4d_exact, r, 0)
    dir_short = sp.limit(G_dir / G_4d_exact, r, 0)
    neu_long = sp.limit(G_neu / G_3d_exact, r, sp.oo)
    dir_long = sp.limit(G_dir / (sp.exp(-sp.pi * r / H0) / (2 * sp.pi * H0 * r)), r, sp.oo)
    R = sp.symbols("R", positive=True)
    lap4_G4 = sp.simplify(sp.diff(R**3 * sp.diff(1 / (4 * sp.pi**2 * R**2), R), R) / R**3)
    flux_4d = sp.simplify(-2 * sp.pi**2 * R**3 * sp.diff(1 / (4 * sp.pi**2 * R**2), R))
    proof_coth = bool(
        neu_short == 1 and dir_short == 1 and neu_long == 1 and dir_long == 1
        and lap4_G4 == 0 and flux_4d == 1
    )

    # 3) Exact cylindrical circularly polarized vector-Bessel (m=+1, sigma=+1) Maxwell solution
    rho, phi, zv = sp.symbols("rho phi zv", real=True, positive=True)
    kp, kz, om = sp.symbols("kp kz om", positive=True)
    J1 = sp.Function("J1")
    j1 = J1(rho)
    j1p = sp.diff(j1, rho)
    j1pp = sp.diff(j1, rho, 2)
    j1ppp = sp.diff(j1, rho, 3)
    ode_j1pp = -(j1p / rho) - (kp**2 - 1 / rho**2) * j1
    ode_j1ppp = sp.simplify(sp.diff(ode_j1pp, rho).subs(j1pp, ode_j1pp))

    phase = sp.exp(sp.I * (phi + kz * zv))
    Q_rho = (sp.I / rho * j1 + sp.I * kz / om * j1p) * phase
    Q_phi = (-j1p - kz / (om * rho) * j1) * phase
    Q_z = (kp**2 / om * j1) * phase

    def _apply_ode(expr: sp.Expr) -> sp.Expr:
        e = expr.subs(j1ppp, ode_j1ppp).subs(j1pp, ode_j1pp)
        e = e.subs(kp**2 + kz**2, om**2).subs(kz**2, om**2 - kp**2)
        return sp.simplify(e)

    div_Q = _apply_ode((sp.diff(rho * Q_rho, rho) + sp.diff(Q_phi, phi)) / rho + sp.diff(Q_z, zv))
    curl_rho = _apply_ode(sp.diff(Q_z, phi) / rho - sp.diff(Q_phi, zv) - om * Q_rho)
    curl_phi = _apply_ode(sp.diff(Q_rho, zv) - sp.diff(Q_z, rho) - om * Q_phi)
    curl_z = _apply_ode((sp.diff(rho * Q_phi, rho) - sp.diff(Q_rho, phi)) / rho - om * Q_z)

    vg_exact = sp.simplify(sp.diff(sp.sqrt(kp**2 + kz**2), kz))
    Ex, Ey, Ez, Bx, By, Bz = sp.symbols("Ex Ey Ez Bx By Bz", real=True)
    Ev = sp.Matrix([Ex, Ey, Ez])
    Bv = sp.Matrix([Bx, By, Bz])
    u_em = sp.Rational(1, 2) * (Ev.dot(Ev) + Bv.dot(Bv))
    Sv = Ev.cross(Bv)
    lagrange_id = sp.expand(u_em**2 - Sv.dot(Sv) - (sp.Rational(1, 4) * (Ev.dot(Ev) - Bv.dot(Bv))**2 + (Ev.dot(Bv))**2))
    proof_bessel = bool(
        div_Q == 0 and curl_rho == 0 and curl_phi == 0 and curl_z == 0
        and sp.simplify(vg_exact - kz / sp.sqrt(kp**2 + kz**2)) == 0
        and lagrange_id == 0
    )

    # 4) Exact rim spiral S_phi = A_r C_z, S_rho = 0, and causal bound u_avg^2 - |S_avg|^2 >= 0
    A_r, B_p, C_z = sp.symbols("A_r B_p C_z", real=True)
    Q_vec = sp.Matrix([sp.I * A_r, B_p, C_z])
    Q_conj = sp.Matrix([-sp.I * A_r, B_p, C_z])
    S_avg = sp.Rational(1, 2) * sp.im(Q_conj.cross(Q_vec))
    u_avg = sp.Rational(1, 2) * (A_r**2 + B_p**2 + C_z**2)
    causal_avg = sp.expand(u_avg**2 - S_avg.dot(S_avg) - sp.Rational(1, 4) * (A_r**2 - B_p**2 - C_z**2)**2)
    proof_rim = bool(
        S_avg[0] == 0 and sp.simplify(S_avg[1] - A_r * C_z) == 0
        and sp.simplify(S_avg[2] + A_r * B_p) == 0 and causal_avg == 0
    )

    return {
        "slab_5d_maxwell_zero_mode_bc_consistent": proof_5d_bc,
        "slab_4d_to_3d_midpoint_coth_identity_exact": proof_coth,
        "structured_bessel_maxwell_exact": proof_bessel,
        "bessel_rim_spiral_causal_exact": proof_rim,
    }


def _run_slab_4d_to_3d_crossover() -> Dict[str, Any]:
    H0 = 6.0  # N_lay = 6 crystal layers in lattice units a = 1
    N_lay = 6

    def g_neu_exact(r: float) -> float:
        return float(1.0 / (4.0 * math.pi * H0 * r * math.tanh(math.pi * r / H0)))

    def g_neu_images(r: float, m_max: int = 2000) -> float:
        m = np.arange(1, m_max + 1, dtype=np.float64)
        s = 1.0 / (r * r) + 2.0 * float(np.sum(1.0 / (r * r + (m * H0) ** 2)))
        tail = (2.0 / (r * H0)) * (0.5 * math.pi - math.atan((m_max + 0.5) * H0 / r))
        return float((s + tail) / (4.0 * math.pi * math.pi))

    def g_neu_kk(r: float, n_max: int = 400) -> float:
        k = np.arange(1, n_max + 1, dtype=np.float64)
        s = 1.0 + 2.0 * float(np.sum(np.exp(-2.0 * k * math.pi * r / H0)))
        return float(s / (4.0 * math.pi * H0 * r))

    # Discrete N = 6 Neumann crystal slab (continuous in-plane x,y,z; discrete w in 0..5).
    # Note: completeness sum_n P_{w,n}^2 = 1 gives G_{ww}(r) -> 1/(4 pi r) as r -> 0,
    # while cross-face orthogonality sum_n P_{0,n} P_{5,n} = 0 cancels the 1/r pole so
    # G_{0,5}(r) approaches a finite limit (~0.00362 in lattice units) as r -> 0 and
    # matches 1/(4 pi H0 r) at large r!
    w_idx = np.arange(N_lay, dtype=np.float64)
    modes = []
    masses = []
    for n in range(N_lay):
        if n == 0:
            v = np.ones(N_lay, dtype=np.float64) / math.sqrt(N_lay)
        else:
            v = np.cos(math.pi * n * (w_idx + 0.5) / N_lay) * math.sqrt(2.0 / N_lay)
        modes.append(v)
        masses.append(2.0 * math.sin(math.pi * n / (2.0 * N_lay)))

    def g_discrete_n6(r: float, w1: int, w2: int) -> float:
        val = 0.0
        for n in range(N_lay):
            val += (modes[n][w1] * modes[n][w2]) * math.exp(-masses[n] * r) / (4.0 * math.pi * r)
        return float(val)

    def g_unconfined_4d(r: float) -> float:
        return float(1.0 / (4.0 * math.pi * math.pi * r * r))

    def g_dirichlet_higgs(r: float) -> float:
        x = math.pi * r / H0
        return float(1.0 / (4.0 * math.pi * H0 * r * math.sinh(x)))

    def log_slope(fn, r1: float, r2: float) -> float:
        return float(math.log(fn(r2) / fn(r1)) / math.log(r2 / r1))

    r_short = (0.02 * H0, 0.04 * H0)
    r_mid = (0.5 * H0, 1.0 * H0)
    r_long = (5.0 * H0, 10.0 * H0)

    img_err = max(abs(g_neu_images(rv) - g_neu_exact(rv)) / g_neu_exact(rv) for rv in (0.12, 0.6, 3.0, 24.0))
    kk_err = max(abs(g_neu_kk(rv) - g_neu_exact(rv)) / g_neu_exact(rv) for rv in (0.6, 3.0, 24.0))

    r_3d_ref = 5.0 * H0
    g_3d_ref = 1.0 / (4.0 * math.pi * H0 * r_3d_ref)
    disc_r_inter = (0.35, 0.70)
    disc_r_uv = (1e-4, 2e-4)

    return {
        "h0_layers": float(H0),
        "n_layers": int(N_lay),
        "image_sum_vs_coth_max_rel_err": float(img_err),
        "kk_sum_vs_coth_max_rel_err": float(kk_err),
        "continuum_3c_neumann_midpoint_pass": {
            "slope_short_4d_regime": log_slope(g_neu_exact, *r_short),
            "slope_crossover_regime": log_slope(g_neu_exact, *r_mid),
            "slope_long_3d_regime": log_slope(g_neu_exact, *r_long),
            "ratio_to_3d_coulomb_at_5h0": float(g_neu_exact(r_3d_ref) / g_3d_ref),
        },
        "discrete_n6_slab_pass": {
            "kk_masses_lattice": [float(m) for m in masses],
            "g22_uv_completeness_slope_r1e4": log_slope(lambda rr: g_discrete_n6(rr, 2, 2), *disc_r_uv),
            "g22_kk_decay_slope_r0p35_to_0p70": log_slope(lambda rr: g_discrete_n6(rr, 2, 2), *disc_r_inter),
            "g22_slope_long_3d_regime": log_slope(lambda rr: g_discrete_n6(rr, 2, 2), *r_long),
            "g22_ratio_to_3d_coulomb_at_5h0": float(g_discrete_n6(r_3d_ref, 2, 2) / g_3d_ref),
            "g05_crossface_ratio_at_r1": float(g_discrete_n6(1.0, 0, 5) / (1.0 / (4.0 * math.pi * H0 * 1.0))),
            "g05_crossface_slope_long_3d": log_slope(lambda rr: g_discrete_n6(rr, 0, 5), *r_long),
            "g05_crossface_ratio_to_3d_at_5h0": float(g_discrete_n6(r_3d_ref, 0, 5) / g_3d_ref),
        },
        "unconfined_4d_bulk_mustfail": {
            "slope_short": log_slope(g_unconfined_4d, *r_short),
            "slope_long": log_slope(g_unconfined_4d, *r_long),
            "ratio_to_3d_coulomb_at_5h0": float(g_unconfined_4d(r_3d_ref) / g_3d_ref),
        },
        "broken_dirichlet_higgs_midpoint_mustfail": {
            "slope_short": log_slope(g_dirichlet_higgs, *r_short),
            "slope_long": log_slope(g_dirichlet_higgs, *r_long),
            "ratio_to_3d_coulomb_at_5h0": float(g_dirichlet_higgs(r_3d_ref) / g_3d_ref),
        },
    }


def _run_structured_photon_race() -> Dict[str, Any]:
    # 1) Exact circularly polarized m = +1, sigma = +1 cylindrical Bessel beam profile
    # Integrated to exact 4th zero of J_1 (j_{1,4} = 13.3236919363), where the exact
    # interior Poynting angular momentum ratio is analytically (1 - k_z/om)/om!
    om = 1.0
    kp = 0.30
    kz = math.sqrt(om * om - kp * kp)
    j1_zero4 = float(sps.jn_zeros(1, 4)[-1])
    rho_max = j1_zero4 / kp

    def bessel_densities(rho_arr: np.ndarray) -> Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
        u = kp * rho_arr
        j1 = sps.jv(1, u)
        j1p = 0.5 * (sps.jv(0, u) - sps.jv(2, u))
        A_r = j1 / rho_arr + (kz * kp / om) * j1p
        B_p = -(kp * j1p + (kz / (om * rho_arr)) * j1)
        C_z = (kp * kp / om) * j1
        u_avg = 0.5 * (A_r * A_r + B_p * B_p + C_z * C_z)
        S_phi = A_r * C_z
        S_z = -A_r * B_p
        return u_avg, S_phi, S_z, np.sqrt(S_z * S_z + S_phi * S_phi) / u_avg

    rho_scan = np.linspace(1e-4 / kp, rho_max, 4000)
    u_sc, sp_sc, sz_sc, vtot_sc = bessel_densities(rho_scan)
    vphi_sc = sp_sc / u_sc

    # Adaptive Gauss-Kronrod quadrature on [0, rho_max] for exact aperture integrals
    u_int, _ = spi.quad(lambda rr: float(rr * bessel_densities(np.array([rr]))[0][0]), 1e-10, rho_max, epsabs=1e-12, epsrel=1e-11, limit=200)
    sz_int, _ = spi.quad(lambda rr: float(rr * bessel_densities(np.array([rr]))[2][0]), 1e-10, rho_max, epsabs=1e-12, epsrel=1e-11, limit=200)
    jz_int, _ = spi.quad(lambda rr: float(rr * rr * bessel_densities(np.array([rr]))[1][0]), 1e-10, rho_max, epsabs=1e-12, epsrel=1e-11, limit=200)
    vz_beam_avg = float(sz_int / u_int)
    jz_over_u_j1zero4 = float(jz_int / u_int)
    jz_over_u_j1zero4_exact = float((1.0 - kz / om) / om)

    # Giovannini et al. (Science 347, 857, 2015) fixed-detector delay c * Delta_t = L * (sec(theta) - 1):
    # (a) Published Fig. 3 Bessel comparison: k_perp/k = 0.00450 over L = 0.80 m (pred 8.10 um vs exp 7.7 +- 0.8 um)
    kp_k_pub = 0.00450
    L_pub_m = 0.80
    vz_c_pub = math.sqrt(1.0 - kp_k_pub * kp_k_pub)
    delay_pub_um = L_pub_m * (1.0 / vz_c_pub - 1.0) * 1.0e6
    # (b) Benchmark 4.0 mrad cone over L = 1.0 m (fixed detector sec(theta) - 1 vs equal-time 1 - cos(theta))
    L_1m = 1.0
    th_4mrad = 4.0e-3
    delay_1m_fixed_det_um = L_1m * (1.0 / math.cos(th_4mrad) - 1.0) * 1.0e6
    delay_1m_fixed_det_fs = (L_1m * (1.0 / math.cos(th_4mrad) - 1.0) / C_LIGHT) * 1.0e15
    lag_1m_equal_time_um = L_1m * (1.0 - math.cos(th_4mrad)) * 1.0e6

    # 2) Live 3D periodic FFT Maxwell race: Collimated reference vs Focused Circular-Corkscrew Photon
    nx, ny, nz = 48, 48, 64
    lx, ly, lz = 18.0, 18.0, 24.0
    dv = (lx / nx) * (ly / ny) * (lz / nz)
    x1 = (np.arange(nx) - nx // 2) * (lx / nx)
    y1 = (np.arange(ny) - ny // 2) * (ly / ny)
    z1 = (np.arange(nz) - nz // 2) * (lz / nz)
    X, Y, Z = np.meshgrid(x1, y1, z1, indexing="ij")
    KX, KY, KZ, KMAG = _make_3d_kgrid(nx, ny, nz, lx, ly, lz)

    k0 = 12.0 * (2.0 * np.pi / lz)  # exact harmonic k0 = pi
    sig_z = 1.4
    w0_focus = 1.6
    t_race = 3.2

    env_z = np.exp(-0.5 * (Z / sig_z) ** 2) * np.exp(1j * k0 * Z)
    seed_ref = np.stack([env_z, 1j * env_z, np.zeros_like(env_z)], axis=0)
    Fk_ref_raw = np.stack([np.fft.fftn(seed_ref[c]) for c in range(3)], axis=0)
    Fp_ref, _ = _project_helicity_k(Fk_ref_raw, KX, KY, KZ, KMAG)
    Fp_ref = np.where(KZ > 0.0, Fp_ref, 0.0)
    F_ref_0 = np.stack([np.fft.ifftn(Fp_ref[c]) for c in range(3)], axis=0)
    F_ref_T = _evolve_maxwell_fft(Fp_ref, KX, KY, KZ, KMAG, t_race)

    env_foc = np.exp(-0.5 * (X * X + Y * Y) / (w0_focus * w0_focus)) * env_z
    seed_foc = np.stack([env_foc, 1j * env_foc, np.zeros_like(env_foc)], axis=0)
    Fk_foc_raw = np.stack([np.fft.fftn(seed_foc[c]) for c in range(3)], axis=0)
    Fp_foc, _ = _project_helicity_k(Fk_foc_raw, KX, KY, KZ, KMAG)
    Fp_foc = np.where(KZ > 0.0, Fp_foc, 0.0)
    F_foc_0 = np.stack([np.fft.ifftn(Fp_foc[c]) for c in range(3)], axis=0)
    F_foc_T = _evolve_maxwell_fft(Fp_foc, KX, KY, KZ, KMAG, t_race)

    obs_ref_0 = _field_observables_3d(F_ref_0, X, Y, Z, KX, KY, KZ, KMAG, dv)
    obs_ref_T = _field_observables_3d(F_ref_T, X, Y, Z, KX, KY, KZ, KMAG, dv)
    obs_foc_0 = _field_observables_3d(F_foc_0, X, Y, Z, KX, KY, KZ, KMAG, dv)
    obs_foc_T = _field_observables_3d(F_foc_T, X, Y, Z, KX, KY, KZ, KMAG, dv)

    v_ref_live = (obs_ref_T["z_mean"] - obs_ref_0["z_mean"]) / t_race
    v_foc_live = (obs_foc_T["z_mean"] - obs_foc_0["z_mean"]) / t_race
    lag_foc = obs_foc_T["z_mean"] - obs_ref_T["z_mean"]

    # Independent live RK4 cross-check directly on the EXACT HEADLINE 48x48x64 focused packet!
    t_rk_same = 0.6
    F_foc_fft_sub = _evolve_maxwell_fft(Fp_foc, KX, KY, KZ, KMAG, t_rk_same)
    F_foc_rk4_sub = _evolve_maxwell_rk4(F_foc_0, KX, KY, KZ, t_rk_same, n_steps=48)
    rk4_headline_l2_rel = float(
        np.sqrt(np.sum(np.abs(F_foc_rk4_sub - F_foc_fft_sub) ** 2))
        / max(1e-30, np.sqrt(np.sum(np.abs(F_foc_fft_sub) ** 2)))
    )

    return {
        "exact_bessel_m1_sigma1_j1zero4": {
            "k_perp_over_omega": float(kp / om),
            "aperture_kperp_R": float(j1_zero4),
            "vg_analytic_kz_over_omega": float(kz / om),
            "vz_beam_avg_num": float(vz_beam_avg),
            "max_poynting_speed_num": float(np.max(vtot_sc)),
            # Peak interior azimuthal swirl across the aperture (note J_1(j_{1,4}) = 0 => S_phi = 0 on the rim itself)
            "max_abs_interior_vphi_num": float(np.max(np.abs(vphi_sc))),
            "jz_over_u_at_j1zero4_num": float(jz_over_u_j1zero4),
            "jz_over_u_at_j1zero4_exact": float(jz_over_u_j1zero4_exact),
        },
        "giovannini_2015_benchmark": {
            "published_kp_over_k": float(kp_k_pub),
            "published_L_m": float(L_pub_m),
            "published_fixed_det_delay_um": float(delay_pub_um),
            "published_exp_delay_um": 7.7,
            "published_exp_err_um": 0.8,
            "cone_4mrad_1m_fixed_det_delay_um": float(delay_1m_fixed_det_um),
            "cone_4mrad_1m_fixed_det_delay_fs": float(delay_1m_fixed_det_fs),
            "cone_4mrad_1m_equal_time_lag_um": float(lag_1m_equal_time_um),
        },
        "live_3d_maxwell_race": {
            "grid_shape": [nx, ny, nz],
            "t_race": float(t_race),
            "k0": float(k0),
            "w0_focus": float(w0_focus),
            "ref_v_live": float(v_ref_live),
            "ref_energy_rel_err": float(abs(obs_ref_T["energy"] - obs_ref_0["energy"]) / obs_ref_0["energy"]),
            "ref_div_rel_err": float(obs_ref_T["div_rel_err"]),
            "focused_v_live": float(v_foc_live),
            "focused_spectral_vg_pred": float(obs_foc_0["spectral_vg_z"]),
            "focused_v_vs_pred_err": float(abs(v_foc_live - obs_foc_0["spectral_vg_z"])),
            "focused_lag_behind_ref": float(lag_foc),
            "focused_max_poynting_speed_t0": float(obs_foc_0["max_poynting_speed"]),
            "focused_max_poynting_speed_tT": float(obs_foc_T["max_poynting_speed"]),
            "focused_max_abs_rim_vphi_tT": float(obs_foc_T["max_abs_rim_vphi"]),
            "focused_jz_over_u_t0": float(obs_foc_0["jz"] / obs_foc_0["energy"]),
            "focused_jz_over_u_tT": float(obs_foc_T["jz"] / obs_foc_T["energy"]),
            "focused_inv_omega_mean": float(obs_foc_0["inv_omega_mean"]),
            "focused_classical_jz_over_u_inv_omega_ratio_tT": float((obs_foc_T["jz"] / obs_foc_T["energy"]) / obs_foc_0["inv_omega_mean"]),
            "focused_helicity_rel_err": float(abs(obs_foc_T["helicity_em"] - obs_foc_0["helicity_em"]) / abs(obs_foc_0["helicity_em"])),
            "focused_energy_rel_err": float(abs(obs_foc_T["energy"] - obs_foc_0["energy"]) / obs_foc_0["energy"]),
            "focused_div_rel_err": float(obs_foc_T["div_rel_err"]),
            "focused_w_rms_t0": float(obs_foc_0["w_rms_perp"]),
            "focused_w_rms_tT": float(obs_foc_T["w_rms_perp"]),
            "focused_diffraction_growth_ratio": float(obs_foc_T["w_rms_perp"] / obs_foc_0["w_rms_perp"]),
            "rk4_same_headline_packet_t0p6_l2_rel_err": float(rk4_headline_l2_rel),
        },
    }


def run_p32a() -> Dict[str, Any]:
    sym = _sympy_p32a_proofs()
    xover = _run_slab_4d_to_3d_crossover()
    race = _run_structured_photon_race()

    cn = xover["continuum_3c_neumann_midpoint_pass"]
    dn = xover["discrete_n6_slab_pass"]
    uc = xover["unconfined_4d_bulk_mustfail"]
    dh = xover["broken_dirichlet_higgs_midpoint_mustfail"]
    bs = race["exact_bessel_m1_sigma1_j1zero4"]
    lr = race["live_3d_maxwell_race"]

    passed = bool(
        all(sym.values())
        and xover["image_sum_vs_coth_max_rel_err"] < 1e-10
        and xover["kk_sum_vs_coth_max_rel_err"] < 1e-10
        and abs(cn["slope_short_4d_regime"] + 2.0) < 0.01
        and abs(cn["slope_long_3d_regime"] + 1.0) < 1e-6
        and abs(cn["ratio_to_3d_coulomb_at_5h0"] - 1.0) < 1e-10
        and abs(dn["g22_uv_completeness_slope_r1e4"] + 1.0) < 1e-3
        and dn["g22_kk_decay_slope_r0p35_to_0p70"] < -1.35
        and abs(dn["g22_slope_long_3d_regime"] + 1.0) < 1e-5
        and abs(dn["g05_crossface_slope_long_3d"] + 1.0) < 1e-5
        and abs(dn["g05_crossface_ratio_to_3d_at_5h0"] - 1.0) < 1e-5
        and abs(uc["slope_long"] + 2.0) < 1e-12
        and dh["ratio_to_3d_coulomb_at_5h0"] < 1e-5
        and bs["max_poynting_speed_num"] <= 1.0 + 1e-12
        and bs["max_abs_interior_vphi_num"] <= bs["max_poynting_speed_num"] + 1e-12
        and bs["max_abs_interior_vphi_num"] > 0.20
        and abs(bs["vz_beam_avg_num"] - bs["vg_analytic_kz_over_omega"]) < 1e-9
        and abs(bs["jz_over_u_at_j1zero4_num"] - bs["jz_over_u_at_j1zero4_exact"]) < 1e-9
        and abs(lr["ref_v_live"] - 1.0) < 1e-6
        and lr["focused_v_live"] < 0.99
        and lr["focused_v_vs_pred_err"] < 1e-4
        and lr["focused_lag_behind_ref"] < -0.05
        and lr["focused_max_poynting_speed_t0"] <= 1.0 + 1e-10
        and lr["focused_max_poynting_speed_tT"] <= 1.0 + 1e-10
        and lr["focused_max_abs_rim_vphi_tT"] <= lr["focused_max_poynting_speed_tT"] + 1e-10
        and lr["focused_max_abs_rim_vphi_tT"] > 0.05
        and abs(lr["focused_classical_jz_over_u_inv_omega_ratio_tT"] - 1.0) < 0.02
        and lr["focused_diffraction_growth_ratio"] > 1.05
        and lr["focused_energy_rel_err"] < 1e-11
        and lr["focused_helicity_rel_err"] < 1e-11
        and lr["rk4_same_headline_packet_t0p6_l2_rel_err"] < 1e-6
    )

    return {
        "passed": passed,
        "sympy_p32a": sym,
        "slab_4d_to_3d_crossover": xover,
        "structured_photon_race": race,
    }


# =============================================================================
# MODULE P32B: LIVE RANADA HOPFION, 50/50 SPLITTER MUST-FAIL, & LIGHT-BULLET KILL
# =============================================================================

def _ranada_hopfion_field(
    X: np.ndarray,
    Y: np.ndarray,
    Z: np.ndarray,
    t_val: float,
    a_scale: float = 1.0,
) -> np.ndarray:
    """
    Exact analytic Bateman-Ranada null electromagnetic Hopfion F = E + i B = grad u x grad v
    satisfying div F == 0, d_t F + i curl F == 0, F.F == 0, |u|^2 + |v|^2 == 1.
    """
    xs = X / a_scale
    ys = Y / a_scale
    zs = Z / a_scale
    ts = t_val / a_scale
    r2 = xs * xs + ys * ys + zs * zs
    D = r2 - (ts + 1j) ** 2
    D2 = D * D

    num_u = r2 - ts * ts - 1.0 + 2j * zs
    ux = (2.0 * xs * D - num_u * (2.0 * xs)) / D2
    uy = (2.0 * ys * D - num_u * (2.0 * ys)) / D2
    uz = ((2.0 * zs + 2j) * D - num_u * (2.0 * zs)) / D2

    num_v = 2.0 * (xs + 1j * ys)
    vx = (2.0 * D - num_v * (2.0 * xs)) / D2
    vy = (2j * D - num_v * (2.0 * ys)) / D2
    vz = (-num_v * (2.0 * zs)) / D2

    inv_a2 = 1.0 / (a_scale * a_scale)
    Fx = (uy * vz - uz * vy) * inv_a2
    Fy = (uz * vx - ux * vz) * inv_a2
    Fz = (ux * vy - uy * vx) * inv_a2
    return np.stack([Fx, Fy, Fz], axis=0)


def _sympy_p32b_proofs() -> Dict[str, bool]:
    # 1) Fully symbolic proof of Bateman-Ranada Hopfion Maxwell equations & exact nullity
    t, x, y, z = sp.symbols("t x y z", real=True)
    r2 = x**2 + y**2 + z**2
    D = r2 - (t + sp.I) ** 2
    u = (r2 - t**2 - 1 + 2 * sp.I * z) / D
    v = 2 * (x + sp.I * y) / D

    D_conj = r2 - (t - sp.I) ** 2
    u_conj = (r2 - t**2 - 1 - 2 * sp.I * z) / D_conj
    v_conj = 2 * (x - sp.I * y) / D_conj
    norm_resid = sp.expand(sp.together(u * u_conj + v * v_conj - 1).as_numer_denom()[0])

    num_u = r2 - t**2 - 1 + 2 * sp.I * z
    num_v = 2 * (x + sp.I * y)
    du = [sp.expand(sp.diff(num_u, c) * D - num_u * sp.diff(D, c)) for c in (x, y, z)]
    dv_ = [sp.expand(sp.diff(num_v, c) * D - num_v * sp.diff(D, c)) for c in (x, y, z)]
    F_num = [
        sp.cancel((du[1] * dv_[2] - du[2] * dv_[1]) / D),
        sp.cancel((du[2] * dv_[0] - du[0] * dv_[2]) / D),
        sp.cancel((du[0] * dv_[1] - du[1] * dv_[0]) / D),
    ]
    F = [fn / D**3 for fn in F_num]

    div_F = sp.expand(sp.together(sp.diff(F[0], x) + sp.diff(F[1], y) + sp.diff(F[2], z)).as_numer_denom()[0])
    curl_F = [
        sp.diff(F[2], y) - sp.diff(F[1], z),
        sp.diff(F[0], z) - sp.diff(F[2], x),
        sp.diff(F[1], x) - sp.diff(F[0], y),
    ]
    maxw_res = [sp.expand(sp.together(sp.diff(F[i], t) + sp.I * curl_F[i]).as_numer_denom()[0]) for i in range(3)]
    null_res = sp.expand(F_num[0] ** 2 + F_num[1] ** 2 + F_num[2] ** 2)
    proof_hopfion = bool(norm_resid == 0 and div_F == 0 and all(r == 0 for r in maxw_res) and null_res == 0)

    # 2) Exact energy U = 2 pi^2, signed P_z = +pi^2 (so exact signed v_z = +1/2),
    #    AND direct integration of raw t = 1/2 Hopfion energy density proving
    #    <z>(1/2) = +1/4, <r^2>(1/2) = 5/4, and <|r - z_c|^2>(1/2) = 19/16 (zero inserted 1+t^2!)
    F0_num_sq = sp.expand(sum(sp.expand(fn.subs(t, 0)) * sp.expand(sp.conjugate(fn.subs(t, 0))) for fn in F_num))
    f0_match = sp.expand(F0_num_sq - 32 * (x**2 + y**2 + z**2 + 1) ** 2)
    R, th = sp.symbols("R th", positive=True)
    F0_axi = [fn.subs({t: 0, x: R * sp.sin(th), y: 0, z: R * sp.cos(th)}) for fn in F_num]
    Sz0_axi = sp.simplify(sp.Rational(1, 2) * sp.im(sp.conjugate(F0_axi[0]) * F0_axi[1] - sp.conjugate(F0_axi[1]) * F0_axi[0]) / (1 + R**2) ** 6)
    Pz_exact = sp.integrate(2 * sp.pi * R**2 * sp.sin(th) * Sz0_axi, (th, 0, sp.pi), (R, 0, sp.oo))
    u0_expr = sp.Rational(1, 2) * 32 / (1 + R**2) ** 4
    U_exact = sp.integrate(4 * sp.pi * R**2 * u0_expr, (R, 0, sp.oo))
    R2U_exact = sp.integrate(4 * sp.pi * R**4 * u0_expr, (R, 0, sp.oo))
    r_rms_0_sq = sp.simplify(R2U_exact / U_exact)
    vz_cent_exact = sp.simplify(Pz_exact / U_exact)  # exact signed +1/2!

    # Direct integration of raw t = 1/2 Hopfion energy density u(t=1/2, R, th) via exact
    # upper-half-plane triple-pole Cauchy residues (avoids SymPy 1.12's definite-integration bug
    # on degree-8/degree-12 even rational functions while remaining 100% exact & first-principles)
    R_c = sp.symbols("R_c")
    Fhalf = [fn.subs({t: sp.Rational(1, 2), x: R_c * sp.sin(th), y: 0, z: R_c * sp.cos(th)}) for fn in F_num]
    Dhalf2 = sp.expand((R_c**2 - (sp.Rational(1, 2) + sp.I) ** 2) * (R_c**2 - (sp.Rational(1, 2) - sp.I) ** 2))
    uhalf_num = sp.simplify(sp.Rational(1, 2) * sum(sp.expand(f * sp.conjugate(f.subs(R_c, R)).subs(R, R_c)) for f in Fhalf))
    u_th_num = sp.simplify(sp.integrate(2 * sp.pi * sp.sin(th) * uhalf_num, (th, 0, sp.pi)))
    zu_th_num = sp.simplify(sp.integrate(2 * sp.pi * sp.sin(th) * (R_c * sp.cos(th)) * uhalf_num, (th, 0, sp.pi)))
    roots_dh = sp.solve(Dhalf2, R_c)
    lead_dh = sp.Poly(Dhalf2, R_c).LC()
    dh_fac_ok = (sp.expand(lead_dh * sp.prod(R_c - rt for rt in roots_dh) - Dhalf2) == 0)
    uhp_roots = [rt for rt in roots_dh if sp.im(rt).evalf() > 0]

    def _even_halfline_pole3(num_expr: sp.Expr) -> Tuple[bool, sp.Expr]:
        even_ok = (sp.expand(num_expr.subs(R_c, -R_c) - num_expr) == 0)
        res_sum = sp.Integer(0)
        for rt in uhp_roots:
            other = sp.prod(R_c - r2_rt for r2_rt in roots_dh if r2_rt != rt)
            g_loc = num_expr / (lead_dh**3 * other**3)
            res_sum += sp.diff(g_loc, R_c, 2).subs(R_c, rt) / 2
        return even_ok, sp.simplify(sp.pi * sp.I * res_sum)

    ev_u, U_half = _even_halfline_pole3(R_c**2 * u_th_num)
    ev_z, ZU_half = _even_halfline_pole3(R_c**2 * zu_th_num)
    ev_r2, R2U_half = _even_halfline_pole3(R_c**4 * u_th_num)
    Z_half = sp.simplify(ZU_half / U_half)
    R2_half = sp.simplify(R2U_half / U_half)
    r2_cent_half = sp.simplify(R2_half - Z_half**2)
    proof_energy = bool(
        f0_match == 0 and U_exact == 2 * sp.pi**2 and r_rms_0_sq == 1
        and vz_cent_exact == sp.Rational(1, 2)
        and dh_fac_ok and ev_u and ev_z and ev_r2
        and U_half == 2 * sp.pi**2
        and Z_half == sp.Rational(1, 4)
        and R2_half == sp.Rational(5, 4)
        and r2_cent_half == sp.Rational(19, 16)
    )

    # 3) Exact paraxial Townes critical power, head-on Euler-Heisenberg (parallel & perp),
    #    AND exact head-on Born-Infeld Kerr coefficient (2 / (eps0 c b^2), zero birefringence!)
    lam, n0, n2, I_T = sp.symbols("lam n0 n2 I_T", positive=True)
    k_sym = 2 * sp.pi * n0 / lam
    P_cr_expr = sp.simplify((2 * sp.pi) * (n0 / (2 * k_sym**2 * n2)) * I_T)
    P_cr_expected = I_T * lam**2 / (4 * sp.pi * n0 * n2)

    E1, E2, eps0_s, c_eh, b_bi = sp.symbols("E1 E2 eps0_s c_eh b_bi", positive=True)
    # Head-on parallel (E1+E2, cB=E1-E2) & orthogonal (E=(E1,E2,0), cB=(E2,E1,0)):
    inv1_par = (E1 + E2) ** 2 - (E1 - E2) ** 2
    inv2_par = sp.Integer(0)
    inv1_ort = (E1**2 + E2**2) - (E2**2 + E1**2)
    inv2_ort = 2 * E1 * E2

    # Euler-Heisenberg L_EH = c_eh * (inv1^2 + 7 inv2^2)
    dn_eh_par = sp.simplify(sp.diff(c_eh * (inv1_par**2 + 7 * inv2_par**2), E1, 2) / (2 * eps0_s * E2**2))
    dn_eh_ort = sp.simplify(sp.diff(c_eh * (inv1_ort**2 + 7 * inv2_ort**2), E1, 2) / (2 * eps0_s * E2**2))

    # Standard Born-Infeld: L_BI = -eps0 b^2 [sqrt(1 - inv1/b^2 - inv2^2/(4 b^4)) - 1]
    # Wait: invariant G = c E.B = inv2 / 2! Check: inv2_ort = 2 E1 E2 = 2 c (E.B) => c^2 (E.B)^2 = inv2^2 / 4!
    # Wait: verify inv2_ort carefully! E=(E1,E2,0), cB=(E2,E1,0) => c E.B = E1 E2 + E2 E1 = 2 E1 E2 = inv2_ort!
    # So L_BI = -eps0 b^2 [sqrt(1 - inv1/b^2 - (c E.B)^2/b^4) - 1]
    # Expand sqrt(1 - x - y^2) = 1 - x/2 - y^2/2 - x^2/8 + ... =>
    #   L_BI = (eps0/2) inv1 + (eps0 / (8 b^2)) * [inv1^2 + 4 (c E.B)^2]!!
    # Check BOTH parallel (inv1 = 4 E1 E2, c E.B = 0 -> inv1^2 = 16 E1^2 E2^2)
    # and orthogonal (inv1 = 0, c E.B = 2 E1 E2 -> 4 (c E.B)^2 = 16 E1^2 E2^2)!
    # Both give (eps0/(8 b^2)) * 16 E1^2 E2^2 = (2 eps0 / b^2) E1^2 E2^2!
    # => delta_n / E2^2 = (1 / (2 eps0 E2^2)) * d^2/dE1^2 [(2 eps0 / b^2) E1^2 E2^2] = 2 / b^2!!
    # => n2_BI = (delta_n / E2^2) / (eps0 c) = 2 / (eps0 c b^2) for BOTH polarizations (ZERO birefringence)!
    s_bi = sp.symbols("s_bi", positive=True)
    L_bi_par = -eps0_s * b_bi**2 * (sp.sqrt(1 - s_bi * inv1_par / b_bi**2 - (s_bi * inv2_par)**2 / b_bi**4) - 1)
    L_bi_ort = -eps0_s * b_bi**2 * (sp.sqrt(1 - s_bi * inv1_ort / b_bi**2 - (s_bi * inv2_ort)**2 / b_bi**4) - 1)
    L_bi_par_q = sp.series(L_bi_par, s_bi, 0, 3).removeO().coeff(s_bi, 2)
    L_bi_ort_q = sp.series(L_bi_ort, s_bi, 0, 3).removeO().coeff(s_bi, 2)
    dn_bi_par = sp.simplify(sp.diff(L_bi_par_q, E1, 2) / (2 * eps0_s * E2**2))
    dn_bi_ort = sp.simplify(sp.diff(L_bi_ort_q, E1, 2) / (2 * eps0_s * E2**2))

    proof_kerr = bool(
        sp.simplify(P_cr_expr - P_cr_expected) == 0
        and sp.simplify(dn_eh_par - 16 * c_eh / eps0_s) == 0
        and sp.simplify(dn_eh_ort - 28 * c_eh / eps0_s) == 0
        and sp.simplify(dn_eh_ort / dn_eh_par - sp.Rational(7, 4)) == 0
        and sp.simplify(dn_bi_par - 2 / b_bi**2) == 0
        and sp.simplify(dn_bi_ort - 2 / b_bi**2) == 0
    )

    return {
        "ranada_hopfion_maxwell_and_null_exact": proof_hopfion,
        "ranada_hopfion_energy_momentum_and_rms_exact": proof_energy,
        "townes_eh_and_born_infeld_kerr_exact": proof_kerr,
    }


def _trace_closed_bfield_line(r0: np.ndarray, t_val: float, max_s: float = 25.0) -> Tuple[np.ndarray, float, bool, float]:
    """Trace a closed normalized B-field line of the Ranada Hopfion, certifying solver success & non-degenerate arc length."""
    r0 = np.asarray(r0, dtype=np.float64)

    def b_hat(r_vec: np.ndarray) -> np.ndarray:
        F = _ranada_hopfion_field(
            np.array([r_vec[0]]), np.array([r_vec[1]]), np.array([r_vec[2]]), t_val
        )
        B = np.imag(F[:, 0])
        nrm = float(np.linalg.norm(B))
        return B / max(1e-30, nrm)

    t0_hat = b_hat(r0)

    def rhs(_s: float, y: np.ndarray) -> np.ndarray:
        return b_hat(y)

    def return_plane(s: float, y: np.ndarray) -> float:
        if s < 0.5:
            return 1.0
        return float(np.dot(y - r0, t0_hat))

    return_plane.terminal = True
    return_plane.direction = 1.0

    sol = spi.solve_ivp(rhs, (0.0, max_s), r0, method="DOP853", events=return_plane, rtol=1e-11, atol=1e-13, dense_output=True)
    hit_event = bool(sol.success and sol.t_events is not None and len(sol.t_events[0]) > 0)
    if not hit_event or sol.sol is None:
        return np.zeros((0, 3), dtype=np.float64), float("inf"), False, 0.0
    s_close = float(sol.t_events[0][0])
    s_grid = np.linspace(0.0, s_close, 400, endpoint=False)
    pts = sol.sol(s_grid).T
    pt_end = np.asarray(sol.sol(s_close), dtype=np.float64)
    closure_err = float(np.linalg.norm(pt_end - r0))
    # Measure ACTUAL geometric polyline arc length from pts (not event time s_close),
    # rejecting any constant/degenerate mock returning the seed point everywhere!
    pts_closed = np.vstack([pts, pt_end[None, :]])
    geom_arc_len = float(np.sum(np.linalg.norm(np.diff(pts_closed, axis=0), axis=1)))
    arc_consistent = abs(geom_arc_len - s_close) / max(1.0, s_close) < 0.05
    ok = bool(1.0 < geom_arc_len < max_s and arc_consistent and closure_err < 1e-7)
    return pts, closure_err, ok, geom_arc_len


def _advect_poynting_seed(r0: np.ndarray, t_end: float) -> Tuple[np.ndarray, bool, float]:
    """Advect a t=0 Hopfion seed point along exact null Poynting flow dr/dt = S/u, certifying transport."""
    r0_arr = np.asarray(r0, dtype=np.float64)

    def rhs(tv: float, y: np.ndarray) -> np.ndarray:
        F = _ranada_hopfion_field(np.array([y[0]]), np.array([y[1]]), np.array([y[2]]), tv)
        E = np.real(F[:, 0])
        B = np.imag(F[:, 0])
        u = 0.5 * (float(np.dot(E, E)) + float(np.dot(B, B)))
        return np.cross(E, B) / max(1e-30, u)

    sol = spi.solve_ivp(rhs, (0.0, t_end), r0_arr, method="DOP853", rtol=1e-11, atol=1e-13)
    if not sol.success or sol.t.size < 2 or abs(float(sol.t[-1]) - t_end) > 1e-11:
        return r0_arr.copy(), False, 0.0
    r_end = sol.y[:, -1]
    disp = float(np.linalg.norm(r_end - r0_arr))
    ok = bool(disp > 0.25 * abs(t_end))
    return r_end, ok, disp


def _gauss_linking_number(loop1: np.ndarray, loop2: np.ndarray) -> float:
    p1_next = np.roll(loop1, -1, axis=0)
    p2_next = np.roll(loop2, -1, axis=0)
    dr1 = p1_next - loop1
    dr2 = p2_next - loop2
    m1 = 0.5 * (loop1 + p1_next)
    m2 = 0.5 * (loop2 + p2_next)
    diff = m1[:, None, :] - m2[None, :, :]
    dist = np.linalg.norm(diff, axis=2)
    cross = np.cross(dr1[:, None, :], dr2[None, :, :])
    num = np.sum(diff * cross, axis=2)
    return float(np.sum(num / (dist ** 3)) / (4.0 * math.pi))


def _solve_townes_bvp() -> Dict[str, Any]:
    """
    Solve the live 1D radial Townes soliton ground-state ODE:
      u'' + (1/r) u' - u + u^3 = 0,  u'(0) = 0,  u(r) > 0,  u(oo) = 0
    via DOP853 shooting with O(r0^4) regular Taylor start and exact adaptive quad
    integration (matching published 11.7008965/(2 pi) = 1.8622555 to < 1e-6).
    """
    r0 = 1e-4

    def ode(r: float, y: np.ndarray) -> np.ndarray:
        return np.array([y[1], -y[1] / r + y[0] - y[0] ** 3])

    def shoot_state(u0: float, r_max: float) -> Tuple[int, Any]:
        c2 = 0.25 * (u0 - u0 ** 3)
        c4 = (1.0 - 3.0 * u0 * u0) * c2 / 16.0
        u_start = u0 + c2 * (r0 ** 2) + c4 * (r0 ** 4)
        up_start = 2.0 * c2 * r0 + 4.0 * c4 * (r0 ** 3)

        def ev_zero(_r: float, y: np.ndarray) -> float:
            return float(y[0])

        def ev_turn(_r: float, y: np.ndarray) -> float:
            return float(y[1])

        ev_zero.terminal = True
        ev_zero.direction = -1.0
        ev_turn.terminal = True
        ev_turn.direction = 1.0

        sol = spi.solve_ivp(
            ode, (r0, r_max), np.array([u_start, up_start]),
            method="DOP853", events=[ev_zero, ev_turn],
            rtol=1e-12, atol=1e-14, max_step=0.25, dense_output=True,
        )
        if len(sol.t_events[0]) > 0:
            return +1, sol
        if len(sol.t_events[1]) > 0:
            return -1, sol
        return (1 if sol.y[1, -1] < 0.0 else -1), sol

    def find_ground_state(r_max: float) -> Tuple[float, float, float, bool, float, float]:
        lo, hi = 2.15, 2.26
        for _ in range(54):
            mid = 0.5 * (lo + hi)
            sgn, _ = shoot_state(mid, r_max)
            if sgn > 0:
                hi = mid
            else:
                lo = mid
        u0_star = 0.5 * (lo + hi)
        _, sol = shoot_state(u0_star, r_max)
        r_end = float(sol.t[-1])
        u_end = float(sol.y[0, -1])
        ok_sol = bool(sol.success and sol.status in (0, 1) and r_end >= r_max - 0.5 and 0.0 <= u_end < 1e-4)
        # Adaptive Gauss-Kronrod quadrature directly on dense ODE solution
        I_quad, _ = spi.quad(lambda rr: float((sol.sol(rr)[0] ** 2) * rr), r0, r_end, epsabs=1e-12, epsrel=1e-11, limit=200)
        I_val = 0.5 * (u0_star ** 2) * (r0 ** 2) + float(I_quad)
        dt_steps = np.diff(sol.t)
        r_mid = 0.5 * (sol.t[:-1] + sol.t[1:])
        h_fd = np.minimum(1e-5, 0.1 * dt_steps)
        y_mid = sol.sol(r_mid)
        dy_mid = (
            -sol.sol(r_mid + 2.0 * h_fd)
            + 8.0 * sol.sol(r_mid + h_fd)
            - 8.0 * sol.sol(r_mid - h_fd)
            + sol.sol(r_mid - 2.0 * h_fd)
        ) / (12.0 * h_fd)
        rhs_mid = np.vstack([y_mid[1], -y_mid[1] / r_mid + y_mid[0] - y_mid[0] ** 3])
        max_res = float(np.max(np.abs(dy_mid - rhs_mid)))
        return u0_star, I_val, max_res, ok_sol, r_end, u_end

    u0_14, I_14, res_14, ok_14, rend_14, uend_14 = find_ground_state(14.0)
    u0_18, I_18, res_18, ok_18, rend_18, uend_18 = find_ground_state(18.0)
    return {
        "bvp_success": bool(ok_14 and ok_18 and res_18 < 1e-8 and abs(u0_18 - u0_14) < 1e-7),
        "u0_center": float(u0_18),
        "i_townes_rmax14": float(I_14),
        "i_townes_rmax18": float(I_18),
        "r_end_rmax18": float(rend_18),
        "u_end_rmax18": float(uend_18),
        "box_conv_rel": float(abs(I_18 - I_14) / I_18),
        "max_offknot_ode_resid": float(max(res_14, res_18)),
    }


def run_p32b() -> Dict[str, Any]:
    sym = _sympy_p32b_proofs()

    # 1) Live DOP853 closed B-field lines & Gauss linking at t = 0 and Poynting-advected seeds at t = 0.5!
    seed1_t0 = np.array([0.6, 0.2, 0.3])
    seed2_t0 = np.array([-0.5, 0.6, 0.2])
    loop1_t0, err1_t0, ok1_t0, len1_t0 = _trace_closed_bfield_line(seed1_t0, 0.0)
    loop2_t0, err2_t0, ok2_t0, len2_t0 = _trace_closed_bfield_line(seed2_t0, 0.0)
    lk_t0 = _gauss_linking_number(loop1_t0, loop2_t0) if (ok1_t0 and ok2_t0) else 0.0

    seed1_t1, adv_ok1, disp1 = _advect_poynting_seed(seed1_t0, 0.5)
    seed2_t1, adv_ok2, disp2 = _advect_poynting_seed(seed2_t0, 0.5)
    loop1_t1, err1_t1, ok1_t1, len1_t1 = _trace_closed_bfield_line(seed1_t1, 0.5)
    loop2_t1, err2_t1, ok2_t1, len2_t1 = _trace_closed_bfield_line(seed2_t1, 0.5)
    lk_t1 = _gauss_linking_number(loop1_t1, loop2_t1) if (ok1_t1 and ok2_t1) else 0.0
    traces_certified = bool(ok1_t0 and ok2_t0 and ok1_t1 and ok2_t1 and adv_ok1 and adv_ok2 and min(len1_t0, len2_t0, len1_t1, len2_t1) > 1.0 and min(disp1, disp2) > 0.2)

    ang = np.linspace(0.0, 2.0 * np.pi, 200, endpoint=False)
    ctrl_loop = np.stack([10.0 + np.cos(ang), np.sin(ang), np.zeros_like(ang)], axis=1)
    lk_unlinked = _gauss_linking_number(loop1_t0, ctrl_loop)

    # 2) Live 3D periodic FFT evolution of Ranada Hopfion:
    # Separate fixed-box spacing refinement (L=16: 48^3 -> 64^3) from fixed-spacing box enlargement (L=20: 80^3)
    def _run_hopfion_grid(n_g: int, l_g: float, t_ev: float) -> Tuple[Dict[str, float], Dict[str, float], float, np.ndarray]:
        dv = (l_g / n_g) ** 3
        x1 = (np.arange(n_g) - n_g // 2) * (l_g / n_g)
        X, Y, Z = np.meshgrid(x1, x1, x1, indexing="ij")
        KX, KY, KZ, KMAG = _make_3d_kgrid(n_g, n_g, n_g, l_g, l_g, l_g)
        F0_raw = _ranada_hopfion_field(X, Y, Z, 0.0)
        Fk0 = np.stack([np.fft.fftn(F0_raw[c]) for c in range(3)], axis=0)
        F0_proj = _evolve_maxwell_fft(Fk0, KX, KY, KZ, KMAG, 0.0)
        Ft_fft = _evolve_maxwell_fft(Fk0, KX, KY, KZ, KMAG, t_ev)
        Ft_exact = _ranada_hopfion_field(X, Y, Z, t_ev)
        core = (X * X + Y * Y + Z * Z) < (4.0 ** 2)
        core_l2_err = float(
            np.sqrt(np.sum(np.abs(Ft_fft[:, core] - Ft_exact[:, core]) ** 2))
            / max(1e-30, np.sqrt(np.sum(np.abs(Ft_exact[:, core]) ** 2)))
        )
        o0 = _field_observables_3d(F0_proj, X, Y, Z, KX, KY, KZ, KMAG, dv)
        oT = _field_observables_3d(Ft_fft, X, Y, Z, KX, KY, KZ, KMAG, dv)
        return o0, oT, core_l2_err, Ft_fft

    t_hop = 0.5
    _, _, err48_l16, _ = _run_hopfion_grid(48, 16.0, t_hop)
    _, _, err64_l16, _ = _run_hopfion_grid(64, 16.0, t_hop)
    o80_0, o80_T, err80_l20, F80_T = _run_hopfion_grid(80, 20.0, t_hop)

    u_analytic = 2.0 * math.pi * math.pi
    r_rms_cent_pred = math.sqrt(1.0 + 0.75 * t_hop * t_hop)
    r_rms_cent_ratio = o80_T["r_rms_centroid"] / o80_0["r_rms_centroid"]

    # 3) Classical 50/50 Beam-Splitter & Unequal-Arm (10 m vs 48 m) Multi-Trial Ensemble
    dv80 = (20.0 / 80.0) ** 3
    KX80, KY80, KZ80, KM80 = _make_3d_kgrid(80, 80, 80, 20.0, 20.0, 20.0)
    x80 = (np.arange(80) - 40) * (20.0 / 80.0)
    X80, Y80, Z80 = np.meshgrid(x80, x80, x80, indexing="ij")
    F_norm = F80_T / math.sqrt(o80_T["energy"])
    o_in = _field_observables_3d(F_norm, X80, Y80, Z80, KX80, KY80, KZ80, KM80, dv80)

    inv_s2 = 1.0 / math.sqrt(2.0)
    FA_1 = inv_s2 * F_norm
    FB_1 = 1j * inv_s2 * F_norm
    oA_1 = _field_observables_3d(FA_1, X80, Y80, Z80, KX80, KY80, KZ80, KM80, dv80)
    oB_1 = _field_observables_3d(FB_1, X80, Y80, Z80, KX80, KY80, KZ80, KM80, dv80)

    F_det2_recomb = inv_s2 * (FA_1 + 1j * FB_1)
    F_det1_recomb = inv_s2 * (1j * FA_1 + FB_1)
    u_det1_recomb = float(0.5 * np.sum(np.abs(F_det1_recomb) ** 2) * dv80)
    u_det2_recomb = float(0.5 * np.sum(np.abs(F_det2_recomb) ** 2) * dv80)

    u_blocked = float(0.5 * np.sum(np.abs(FB_1) ** 2) * dv80)
    u_det1_blk = float(0.5 * np.sum(np.abs(1j * inv_s2 * FA_1) ** 2) * dv80)
    u_det2_blk = float(0.5 * np.sum(np.abs(inv_s2 * FA_1) ** 2) * dv80)

    # Probe 32's own time-gated unequal-arm classical preparation (L_A = 10 m -> t_A = 33.36 ns,
    # L_B = 48 m -> t_B = 160.11 ns, delay offset Delta_t = t_B - t_A = 126.75 ns, 5 ns gate;
    # compared against Jacques et al. Science 315, 966, 2007 which used a 48 m interferometer
    # and 40 ns detection window to measure alpha = 0.12 +- 0.01):
    # Classical pulse arrival intensities I_A(t) = U_A g(t - t_A), I_B(t) = U_B g(t - t_B);
    # without delay alignment (t_win near t_A), arm B has zero gated arrival (< 1e-30);
    # with delay alignment (Delta_t = 126.75 ns), BOTH pulses fall inside their 5 ns gates,
    # giving gated detections N_1, N_2 and coincidence alpha_cl = <N_1 N_2>/(<N_1><N_2>) >= 1.0!
    t_arr_a_ns = (10.0 / C_LIGHT) * 1.0e9
    t_arr_b_ns = (48.0 / C_LIGHT) * 1.0e9
    dt_offset_ns = t_arr_b_ns - t_arr_a_ns
    sig_pulse_ns = 0.5
    t_win = np.linspace(t_arr_a_ns - 5.0 * sig_pulse_ns, t_arr_a_ns + 5.0 * sig_pulse_ns, 401)
    dt_w = float(t_win[1] - t_win[0])
    prof_a = np.exp(-0.5 * ((t_win - t_arr_a_ns) / sig_pulse_ns) ** 2) / (math.sqrt(2.0 * math.pi) * sig_pulse_ns)
    prof_b_aligned = np.exp(-0.5 * (((t_win + dt_offset_ns) - t_arr_b_ns) / sig_pulse_ns) ** 2) / (math.sqrt(2.0 * math.pi) * sig_pulse_ns)
    prof_b_unaligned = np.exp(-0.5 * ((t_win - t_arr_b_ns) / sig_pulse_ns) ** 2) / (math.sqrt(2.0 * math.pi) * sig_pulse_ns)
    gate_capture_a = float(np.sum(0.5 * (prof_a[:-1] + prof_a[1:]) * dt_w))
    gate_capture_b = float(np.sum(0.5 * (prof_b_aligned[:-1] + prof_b_aligned[1:]) * dt_w))
    unaligned_overlap = float(np.sum(0.5 * (prof_b_unaligned[:-1] + prof_b_unaligned[1:]) * dt_w))
    phis = np.linspace(0.0, 2.0 * np.pi, 36, endpoint=False)
    ia_fixed = np.full_like(phis, oA_1["energy"] * gate_capture_a)
    ib_fixed = np.full_like(phis, oB_1["energy"] * gate_capture_b)
    g2_cl_min = float(np.mean(ia_fixed * ib_fixed) / (np.mean(ia_fixed) * np.mean(ib_fixed)))
    amp_mod = 1.0 + 0.10 * np.cos(phis)
    ia_fluct = oA_1["energy"] * gate_capture_a * (amp_mod ** 2)
    ib_fluct = oB_1["energy"] * gate_capture_b * (amp_mod ** 2)
    g2_cl_fluct = float(np.mean(ia_fluct * ib_fluct) / (np.mean(ia_fluct) * np.mean(ib_fluct)))

    helicity_frac_armA = float(oA_1["helicity_em"] / o_in["helicity_em"])
    helicity_frac_armB = float(oB_1["helicity_em"] / o_in["helicity_em"])

    # Probe 31 compact U(1) plaquette flux phase for a 2 eV optical photon in a (1 um)^3 wavepacket
    e_ph_j = 2.0 * EV_J
    vol_pack = (1.0e-6) ** 3
    e_field_si = math.sqrt(e_ph_j / (EPS0_SI * vol_pack))
    a_grain_m = (HBAR_C_MEV_FM * 1.0e-15) / (LAM_GRAIN_GEV * 1.0e3)
    g_ratio_bare = math.sqrt((1.0 / ALPHA_EM) / INV_ALPHA_BARE_P31_N6)
    theta_plaq_2ev = g_ratio_bare * (EV_J * e_field_si * a_grain_m * a_grain_m) / (HBAR_SI * C_LIGHT)
    compact_cos_dev = (theta_plaq_2ev ** 2) / 12.0

    # 4) Vacuum Light-Bullet Nonlinearity vs Head-On QED EH, Head-On Planck Born-Infeld, & PVLAS Birefringence
    townes = _solve_townes_bvp()
    lam_opt = HBAR_SI * 2.0 * math.pi * C_LIGHT / e_ph_j
    tau_10cyc = 10.0 * lam_opt / C_LIGHT
    p_single_photon_w = e_ph_j / tau_10cyc
    n2_req_bullet = townes["i_townes_rmax18"] * (lam_opt ** 2) / (4.0 * math.pi * p_single_photon_w)

    # Exact head-on QED Euler-Heisenberg (derived in SymPy above)
    n2_qed_eh_ort = (56.0 * (ALPHA_EM ** 2) * (HBAR_SI ** 3)) / (45.0 * (M_E_KG ** 4) * (C_LIGHT ** 6))
    n2_qed_eh_par = n2_qed_eh_ort * (4.0 / 7.0)

    # Exact head-on Planck Born-Infeld (derived in SymPy above: n2_BI = 2 / (eps0 c b^2) for BOTH polarizations!)
    lam_grain_j = LAM_GRAIN_GEV * 1.0e9 * EV_J
    e_max_grain_si = (lam_grain_j ** 2) / (EV_J * HBAR_SI * C_LIGHT * g_ratio_bare)
    n2_planck_bi_headon = 2.0 / (EPS0_SI * C_LIGHT * (e_max_grain_si ** 2))

    # PVLAS (Ejlli et al., Phys. Rep. 871, 2020, Eq. 214): Delta n = (12 +- 17)e-23 at 2.5 T
    # -> k_CM = (1.92 +- 2.72)e-23 T^-2 (95% CL upper scale 7.2512e-23 T^-2).
    # Converted to equivalent anisotropic index scale n2_aniso = k_CM_95CL / (eps0 c^3)
    # (explicitly noting isotropic Born-Infeld has zero magnetic birefringence!).
    n2_pvlas_mag_biref_95cl_equiv = PVLAS_KCM_95CL_T2 / (EPS0_SI * (C_LIGHT ** 3))

    ok_q, log_sf_qed = _safe_log10_ratio(n2_req_bullet, n2_qed_eh_ort)
    ok_bi, log_sf_bi = _safe_log10_ratio(n2_req_bullet, n2_planck_bi_headon)
    ok_pv, log_sf_pvlas_aniso = _safe_log10_ratio(n2_req_bullet, n2_pvlas_mag_biref_95cl_equiv)

    passed = bool(
        all(sym.values())
        and ok_q and ok_bi and ok_pv
        and traces_certified
        and err1_t0 < 1e-7 and err2_t0 < 1e-7 and err1_t1 < 1e-7 and err2_t1 < 1e-7
        and abs(abs(lk_t0) - 1.0) < 1e-3
        and abs(abs(lk_t1) - 1.0) < 1e-3
        and abs(lk_t0 - lk_t1) < 1e-3
        and abs(lk_unlinked) < 1e-6
        and err64_l16 < err48_l16
        and err80_l20 < err64_l16
        and err80_l20 < 1e-3
        and abs(o80_T["energy"] - o80_0["energy"]) / o80_0["energy"] < 1e-11
        and abs(o80_T["helicity_em"] - o80_0["helicity_em"]) / abs(o80_0["helicity_em"]) < 1e-11
        and o80_T["max_poynting_speed"] <= 1.0 + 1e-10
        and abs(r_rms_cent_ratio - r_rms_cent_pred) < 2e-3
        and abs(u_det1_recomb - 1.0) < 1e-12
        and u_det2_recomb < 1e-12
        and abs(u_blocked - 0.5) < 1e-12
        and abs(u_det1_blk - 0.25) < 1e-12
        and abs(u_det2_blk - 0.25) < 1e-12
        and abs(g2_cl_min - 1.0) < 1e-12
        and g2_cl_fluct > 1.01
        and 0.999 < gate_capture_a <= 1.0 + 1e-12
        and 0.999 < gate_capture_b <= 1.0 + 1e-12
        and 0.0 <= unaligned_overlap < 1e-30
        and abs(helicity_frac_armA - 0.5) < 1e-12
        and abs(helicity_frac_armB - 0.5) < 1e-12
        and theta_plaq_2ev < 1e-50
        and townes["bvp_success"]
        and abs(townes["i_townes_rmax18"] - 1.8622555) < 5e-5
        and townes["box_conv_rel"] < 1e-5
        and townes["max_offknot_ode_resid"] < 1e-8
        and log_sf_qed > 25.0
        and log_sf_bi > 110.0
        and log_sf_pvlas_aniso > 20.0
    )

    return {
        "passed": passed,
        "sympy_p32b": sym,
        "hopfion_live_knot": {
            "traces_certified": bool(traces_certified),
            "gauss_link_t0": float(lk_t0),
            "gauss_link_t0p5_advected": float(lk_t1),
            "gauss_link_unlinked_ctrl": float(lk_unlinked),
            "max_loop_closure_err": float(max(err1_t0, err2_t0, err1_t1, err2_t1)),
            "min_loop_arc_length": float(min(len1_t0, len2_t0, len1_t1, len2_t1)),
            "min_seed_advection_disp": float(min(disp1, disp2)),
            "energy_analytic_t0": float(u_analytic),
            "energy_80cube_t0": float(o80_0["energy"]),
            "energy_80cube_rel_err": float(abs(o80_T["energy"] - o80_0["energy"]) / o80_0["energy"]),
            "helicity_80cube_t0": float(o80_0["helicity_em"]),
            "helicity_80cube_rel_err": float(abs(o80_T["helicity_em"] - o80_0["helicity_em"]) / abs(o80_0["helicity_em"])),
            "core_l2_err_48cube_l16": float(err48_l16),
            "core_l2_err_64cube_l16_fixed_box": float(err64_l16),
            "core_l2_err_80cube_l20_fixed_dx": float(err80_l20),
            "max_poynting_speed_t0p5": float(o80_T["max_poynting_speed"]),
            "r_rms_centroid_t0_80cube": float(o80_0["r_rms_centroid"]),
            "r_rms_centroid_t0p5_80cube": float(o80_T["r_rms_centroid"]),
            "r_rms_centroid_spread_ratio": float(r_rms_cent_ratio),
            "r_rms_centroid_analytic_pred": float(r_rms_cent_pred),
        },
        "beam_splitter_lab_confrontation": {
            "bs1_plus_bs2_recomb_pass": {
                "u_det1": float(u_det1_recomb),
                "u_det2": float(u_det2_recomb),
            },
            "bs1_plus_bs2_armb_blocked_pass": {
                "u_blocked": float(u_blocked),
                "u_det1": float(u_det1_blk),
                "u_det2": float(u_det2_blk),
            },
            "bs1_only_10m_vs_48m_classical_mustfail": {
                "t_arrive_10m_ns": float(t_arr_a_ns),
                "t_arrive_48m_ns": float(t_arr_b_ns),
                "gate_capture_frac_arm_a": float(gate_capture_a),
                "gate_capture_frac_arm_b": float(gate_capture_b),
                "unaligned_zero_delay_overlap": float(unaligned_overlap),
                "u_arm_a": float(oA_1["energy"]),
                "u_arm_b": float(oB_1["energy"]),
                "helicity_frac_arm_a": float(helicity_frac_armA),
                "helicity_frac_arm_b": float(helicity_frac_armB),
                "g2_classical_min": float(g2_cl_min),
                "g2_classical_10pct_ripple": float(g2_cl_fluct),
                "jacques_2007_48m_alpha_exp": float(JACQUES_2007_ALPHA),
                "jacques_2007_48m_alpha_err": float(JACQUES_2007_ERR),
                "classical_matches_antibunching": False,
                "helicity_stays_integer": False,
            },
            "compact_u1_plaquette_phase_2ev_photon": {
                "lambda_m": float(lam_opt),
                "e_field_v_per_m": float(e_field_si),
                "theta_plaquette_rad": float(theta_plaq_2ev),
                "wilson_cos_nonlinearity_rel": float(compact_cos_dev),
            },
        },
        "light_bullet_kill_wall": {
            "townes_bvp": townes,
            "single_photon_power_10cyc_w": float(p_single_photon_w),
            "n2_required_townes_m2_w": float(n2_req_bullet),
            "n2_qed_eh_headon_ort_m2_w": float(n2_qed_eh_ort),
            "n2_qed_eh_headon_par_m2_w": float(n2_qed_eh_par),
            "n2_planck_bi_headon_m2_w": float(n2_planck_bi_headon),
            "pvlas_kcm_meas_t2": float(PVLAS_KCM_MEAS_T2),
            "pvlas_kcm_err_t2": float(PVLAS_KCM_ERR_T2),
            "pvlas_kcm_95cl_t2": float(PVLAS_KCM_95CL_T2),
            "n2_pvlas_mag_biref_95cl_equiv_m2_w": float(n2_pvlas_mag_biref_95cl_equiv),
            "log10_shortfall_vs_qed_headon": float(log_sf_qed),
            "log10_shortfall_vs_planck_bi_headon": float(log_sf_bi),
            "log10_shortfall_vs_pvlas_95cl_aniso_equiv": float(log_sf_pvlas_aniso),
        },
    }


# =============================================================================
# MODULE P32C: 5D CALLAN-HARVEY TOPOLOGICAL TWIST, LIVE UNITARY SPECTRAL FLOW,
#              EXPOSED INTERIOR A_w BIREFRINGENCE, & KT-4 ANOMALY BRIDGE
# =============================================================================

def _sympy_p32c_proofs() -> Dict[str, Any]:
    perms_5 = []
    for p in itertools.permutations(range(5)):
        inv = sum(1 for i in range(5) for j in range(i + 1, 5) if p[i] > p[j])
        perms_5.append((p, -1 if (inv % 2) else 1))

    t, x, y, z, w = sp.symbols("t x y z w", real=True)
    coords = (t, x, y, z, w)
    kap = sp.symbols("kap", real=True)

    # Full general 5D gauge potential A5(t,x,y,z,w) & Chern-Simons Lagrangian L_CS5
    A5 = [sp.Function(f"B{i}")(t, x, y, z, w) for i in range(5)]
    F5 = [[sp.diff(A5[N], coords[M]) - sp.diff(A5[M], coords[N]) for N in range(5)] for M in range(5)]
    L_cs5 = sp.expand(sum(s * kap * A5[p[0]] * F5[p[1]][p[2]] * F5[p[3]][p[4]] for p, s in perms_5))
    EB5 = F5[0][1] * (-F5[2][3]) + F5[0][2] * (-F5[3][1]) + F5[0][3] * (-F5[1][2])

    # Raw 5D Euler-Lagrange variational derivative dL/dA_K - d_R(dL/d(d_R A_K)) (ZERO hardcoded multiplier!)
    def _raw_el_5d(expr: sp.Expr, field: sp.Expr) -> sp.Expr:
        res = sp.diff(expr, field)
        for c in coords:
            res -= sp.diff(sp.diff(expr, sp.diff(field, c)), c)
        return sp.expand(res)

    el_5d_all = [_raw_el_5d(L_cs5, A5[M]) for M in range(5)]
    inflow_factor_sym = sp.simplify(el_5d_all[4] / (kap * EB5))

    # 1) Empty-space vanishing of L_CS5 and 4D raw EL equations when A_w = 0, d_w A_mu = 0,
    #    while raw dS_CS5/dA_w = -24 kap E.B still sources A_w whenever E.B != 0!
    A0, Ax, Ay, Az = [sp.Function(nm)(t, x, y, z) for nm in ("A0", "Ax", "Ay", "Az")]
    subs_flat = {A5[0]: A0, A5[1]: Ax, A5[2]: Ay, A5[3]: Az, A5[4]: sp.Integer(0)}
    L_cs_flat = sp.expand(L_cs5.subs(subs_flat).doit())
    eom_mu_flat = [sp.expand(el_5d_all[mu].subs(subs_flat).doit()) for mu in range(4)]
    eom_w_flat = sp.expand(el_5d_all[4].subs(subs_flat).doit())
    EB_flat = EB5.subs(subs_flat).doit()
    inflow_ratio_flat = sp.simplify(eom_w_flat / (kap * EB_flat))
    proof_flat_zero = bool(L_cs_flat == 0 and all(e == 0 for e in eom_mu_flat) and inflow_ratio_flat == -24)

    # 2) Exact A_w <-> E.B exposure + raw 5D Euler-Lagrange comparison of Preparation A vs Preparation B:
    #    - Prep A (non-pure-gauge interior A_w = phi(t) cos(pi w / H0), A_0 = 0): obeys F_{w0}|_{+-H0/2} == 0,
    #      gives Wilson line Phi_w = (2 H0 / pi) phi(t), carries neutral interior dipole Gauss-law charge
    #      rho_slab = -(pi/H0) phidot sin(pi w/H0) (int rho_slab dw == 0), AND via full 5D Euler-Lagrange
    #      directly produces the bulk CS transverse driving current int EL_i dw = -24 kap dPhi_w/dt B_i!
    #    - Prep B (pure-gauge partner A_bg = d Lambda, A_0 = (H0/pi) phidot sin(pi w / H0)): has F_{w0} == 0,
    #      rho_slab == 0, Delta A_0 == d_t Phi_w, AND ZERO bulk linear CS current (EL_x == EL_y == 0 identically;
    #      any coupling in Prep B would require a separate 4D boundary chiral-anomaly derivation).
    Aw_fn = sp.Function("Aw")(t, x, y, z)
    A_aw = [A0, Ax, Ay, Az, Aw_fn]
    F_aw = [[sp.diff(A_aw[N], coords[M]) - sp.diff(A_aw[M], coords[N]) for N in range(5)] for M in range(5)]
    L_cs_aw = sp.expand(sum(s * kap * A_aw[p[0]] * F_aw[p[1]][p[2]] * F_aw[p[3]][p[4]] for p, s in perms_5))
    E_dot_B = F_aw[0][1] * (-F_aw[2][3]) + F_aw[0][2] * (-F_aw[3][1]) + F_aw[0][3] * (-F_aw[1][2])
    K_4d = [
        sp.expand(sum(s * (-4 * kap) * Aw_fn * A_aw[p[2]] * F_aw[p[3]][p[4]] for p, s in perms_5 if p[0] == 4 and p[1] == mu))
        for mu in range(4)
    ]
    div_K = sp.expand(sum(sp.diff(K_4d[mu], coords[mu]) for mu in range(4)))
    aw_eb_resid = sp.expand(L_cs_aw - (-24 * kap * Aw_fn * E_dot_B) - div_K)

    H0_s = sp.symbols("H0_s", positive=True)
    phi_t = sp.Function("phi_t")(t)
    Aw_int = phi_t * sp.cos(sp.pi * w / H0_s)
    Fw0_a0zero = sp.diff(sp.Integer(0), w) - sp.diff(Aw_int, t)
    fw0_pos = sp.simplify(Fw0_a0zero.subs(w, H0_s / 2))
    fw0_neg = sp.simplify(Fw0_a0zero.subs(w, -H0_s / 2))
    wilson_int = sp.simplify(sp.integrate(Aw_int, (w, -H0_s / 2, H0_s / 2)))
    fw0_flat_viol = sp.simplify(-sp.diff(phi_t, t))
    rho_slab_a0zero = sp.simplify(sp.diff(-Fw0_a0zero, w))
    rho_slab_expected = -(sp.pi / H0_s) * sp.diff(phi_t, t) * sp.sin(sp.pi * w / H0_s)
    q_tot_slab = sp.simplify(sp.integrate(rho_slab_a0zero, (w, -H0_s / 2, H0_s / 2)))
    A0_pg = (H0_s / sp.pi) * sp.diff(phi_t, t) * sp.sin(sp.pi * w / H0_s)
    Fw0_pg = sp.simplify(sp.diff(A0_pg, w) - sp.diff(Aw_int, t))
    dA0_faces = sp.simplify(A0_pg.subs(w, H0_s / 2) - A0_pg.subs(w, -H0_s / 2))

    # Full 5D Euler-Lagrange transverse CS drive for Prep A vs Prep B (evaluating d_w A_probe -> 0 AFTER 5D EL!)
    Ax5 = sp.Function("Ax5")(t, z, w)
    Ay5 = sp.Function("Ay5")(t, z, w)
    Ax0 = sp.Function("Ax0")(t, z)
    Ay0 = sp.Function("Ay0")(t, z)

    def _full_5d_el_xy(A_bg_0: sp.Expr, A_bg_w: sp.Expr) -> Tuple[sp.Expr, sp.Expr]:
        A_tot = [A_bg_0, Ax5, Ay5, sp.Integer(0), A_bg_w]
        F_tot = [[sp.diff(A_tot[N], coords[M]) - sp.diff(A_tot[M], coords[N]) for N in range(5)] for M in range(5)]
        L_cs_loc = sp.expand(sum(s * kap * A_tot[p[0]] * F_tot[p[1]][p[2]] * F_tot[p[3]][p[4]] for p, s in perms_5))
        res_xy = []
        for fld in (Ax5, Ay5):
            el_f = sp.diff(L_cs_loc, fld)
            for c_v in (t, z, w):
                el_f -= sp.diff(sp.diff(L_cs_loc, sp.diff(fld, c_v)), c_v)
            res_xy.append(sp.expand(el_f.subs({Ax5: Ax0, Ay5: Ay0}).doit()))
        return res_xy[0], res_xy[1]

    elA_x, elA_y = _full_5d_el_xy(sp.Integer(0), Aw_int)
    intA_x = sp.simplify(sp.integrate(elA_x, (w, -H0_s / 2, H0_s / 2)))
    intA_y = sp.simplify(sp.integrate(elA_y, (w, -H0_s / 2, H0_s / 2)))
    Bx_p, By_p = -sp.diff(Ay0, z), sp.diff(Ax0, z)
    elB_x, elB_y = _full_5d_el_xy(A0_pg, Aw_int)

    proof_aw_eb = bool(
        aw_eb_resid == 0 and fw0_pos == 0 and fw0_neg == 0
        and sp.simplify(wilson_int - 2 * H0_s * phi_t / sp.pi) == 0
        and fw0_flat_viol != 0
        and sp.simplify(rho_slab_a0zero - rho_slab_expected) == 0
        and q_tot_slab == 0
        and Fw0_pg == 0
        and sp.simplify(dA0_faces - sp.diff(wilson_int, t)) == 0
        and sp.simplify(intA_x / (kap * sp.diff(wilson_int, t) * Bx_p)) == -24
        and sp.simplify(intA_y / (kap * sp.diff(wilson_int, t) * By_p)) == -24
        and elB_x == 0
        and elB_y == 0
    )

    # 3) Raw Callan-Harvey gauge variation A_M -> A_M + eps d_M Lambda vs raw 5D EL inflow
    #    Derives consistent boundary (-8), covariant inflow (-24), and Bardeen-Zumino ratio (3) with ZERO inserted 3!
    #    Sign convention matched to our 6-layer slab's measured chiral faces (Left w<3: chi_L = +1, Right w>=3: chi_R = -1):
    #    kap_CS = +q^3/(96 pi^2) => J^w_cov = -24 kap_CS E.B = -q^3/(4 pi^2) E.B, so under Landau ramp
    #    (B_z > 0, E_z = -d_t A_z < 0 => int E.B d^4x = -4 pi^2 n_q), predicted Delta Q_R = int J^w_cov d^4x = +n_q!
    Lam = sp.Function("Lam")(t, x, y, z, w)
    eps_g = sp.symbols("eps_g", real=True)
    A5_g = [A5[M] + eps_g * sp.diff(Lam, coords[M]) for M in range(5)]
    F5_g = [[sp.expand(sp.diff(A5_g[N], coords[M]) - sp.diff(A5_g[M], coords[N])) for N in range(5)] for M in range(5)]
    gauge_inv_F = all(F5_g[M][N] == F5[M][N] for M in range(5) for N in range(5))
    dL_gauge = sp.expand(sum(s * kap * sp.diff(Lam, coords[p[0]]) * F5[p[1]][p[2]] * F5[p[3]][p[4]] for p, s in perms_5))
    J_bdy = [sp.expand(sp.diff(dL_gauge, sp.diff(Lam, coords[M]))) for M in range(5)]
    div_Jbdy = sp.expand(sum(sp.diff(J_bdy[M], coords[M]) for M in range(5)))
    tot_div_resid = sp.expand(dL_gauge - sum(sp.diff(Lam * J_bdy[M], coords[M]) for M in range(5)))
    bdy_factor_sym = sp.simplify(J_bdy[4] / (kap * EB5))
    bz_ratio_sym = sp.simplify(inflow_factor_sym / bdy_factor_sym)
    q_sym, nq_sym = sp.symbols("q_sym nq_sym", real=True)
    kap_match = +q_sym**3 / (96 * sp.pi**2)
    j_cov_w_coeff = sp.simplify(inflow_factor_sym * kap_match)
    dq_R_pred_unit_q = sp.simplify(j_cov_w_coeff.subs(q_sym, 1) * (-4 * sp.pi**2 * nq_sym))
    proof_callan_harvey = bool(
        gauge_inv_F
        and div_Jbdy == 0
        and tot_div_resid == 0
        and bdy_factor_sym == -8
        and inflow_factor_sym == -24
        and bz_ratio_sym == 3
        and sp.simplify(j_cov_w_coeff + q_sym**3 / (4 * sp.pi**2)) == 0
        and sp.simplify(dq_R_pred_unit_q - nq_sym) == 0
    )

    # 4) Exact Maxwell admissibility of the Landau-gauge ramped background A = (0, 0, B0*x, Az(t))
    B0_s = sp.symbols("B0_s", positive=True)
    Az_t = sp.Function("Az_t")(t)
    A_bg = [sp.Integer(0), B0_s * x, Az_t]
    B_bg = [
        sp.diff(A_bg[2], y) - sp.diff(A_bg[1], z),
        sp.diff(A_bg[0], z) - sp.diff(A_bg[2], x),
        sp.diff(A_bg[1], x) - sp.diff(A_bg[0], y),
    ]
    E_bg = [-sp.diff(A_bg[i], t) for i in range(3)]
    div_B_bg = sp.simplify(sp.diff(B_bg[0], x) + sp.diff(B_bg[1], y) + sp.diff(B_bg[2], z))
    div_E_bg = sp.simplify(sp.diff(E_bg[0], x) + sp.diff(E_bg[1], y) + sp.diff(E_bg[2], z))
    curl_E_bg = [
        sp.diff(E_bg[2], y) - sp.diff(E_bg[1], z),
        sp.diff(E_bg[0], z) - sp.diff(E_bg[2], x),
        sp.diff(E_bg[1], x) - sp.diff(E_bg[0], y),
    ]
    faraday_bg = [sp.simplify(curl_E_bg[i] + sp.diff(B_bg[i], t)) for i in range(3)]
    eb_bg = sp.simplify(sum(E_bg[i] * B_bg[i] for i in range(3)))
    proof_maxwell_bg = bool(
        div_B_bg == 0 and div_E_bg == 0 and all(f == 0 for f in faraday_bg)
        and sp.simplify(eb_bg + B0_s * sp.diff(Az_t, t)) == 0
    )

    # 5) Exact signed exposed-Phi_w circular birefringence dispersion + 3rd-order WKB expansion:
    #    -(1/2)(om_+ - om_-) = -(1/2) g_ag phidot - (g_ag phidot)^3 / (16 k^2) + O(phidot^5 / k^4)
    om_s, g_ag, phidot = sp.symbols("om_s g_ag phidot", real=True)
    k_s = sp.symbols("k_s", positive=True)
    M_bir = sp.Matrix([
        [-sp.I * om_s, 0, g_ag * phidot, sp.I * k_s],
        [0, -sp.I * om_s, -sp.I * k_s, g_ag * phidot],
        [0, -sp.I * k_s, -sp.I * om_s, 0],
        [sp.I * k_s, 0, 0, -sp.I * om_s],
    ])
    det_bir = sp.factor(M_bir.det())
    det_expected = (om_s**2 - k_s**2 - g_ag * phidot * k_s) * (om_s**2 - k_s**2 + g_ag * phidot * k_s)
    M_red = sp.Matrix([
        [om_s**2 - k_s**2, -sp.I * g_ag * phidot * k_s],
        [sp.I * g_ag * phidot * k_s, om_s**2 - k_s**2],
    ])
    e_plus_res = sp.simplify((M_red * sp.Matrix([1, -sp.I])).subs(om_s**2, k_s**2 + g_ag * phidot * k_s))
    e_minus_res = sp.simplify((M_red * sp.Matrix([1, sp.I])).subs(om_s**2, k_s**2 - g_ag * phidot * k_s))
    om_p3 = sp.series(sp.sqrt(k_s**2 + g_ag * phidot * k_s), phidot, 0, 4).removeO()
    om_m3 = sp.series(sp.sqrt(k_s**2 - g_ag * phidot * k_s), phidot, 0, 4).removeO()
    dtheta_dt_3rd = sp.expand(-sp.Rational(1, 2) * (om_p3 - om_m3))
    dtheta_expected_3rd = -sp.Rational(1, 2) * g_ag * phidot - (g_ag**3 * phidot**3) / (16 * k_s**2)
    proof_biref = bool(
        sp.expand(det_bir - det_expected) == 0
        and e_plus_res == sp.Matrix([0, 0])
        and e_minus_res == sp.Matrix([0, 0])
        and sp.expand(dtheta_dt_3rd - dtheta_expected_3rd) == 0
    )

    # 6) Exact pi^0 -> gamma gamma chiral anomaly width + Bar-Wiese (2001) anomaly-shifted charge identity!
    m_pi, f_pi, al, Nc = sp.symbols("m_pi f_pi al Nc", positive=True)
    k1_v = [m_pi / 2, 0, 0, m_pi / 2]
    k2_v = [m_pi / 2, 0, 0, -m_pi / 2]
    pols = [[0, 1, 0, 0], [0, 0, 1, 0]]
    perms_4 = []
    for p in itertools.permutations(range(4)):
        inv = sum(1 for i in range(4) for j in range(i + 1, 4) if p[i] > p[j])
        perms_4.append((p, -1 if (inv % 2) else 1))
    msq_unit = 0
    for e1 in pols:
        for e2 in pols:
            amp = sum(s * e1[p[0]] * k1_v[p[1]] * e2[p[2]] * k2_v[p[3]] for p, s in perms_4)
            msq_unit += sp.expand(amp**2)

    Qu, Qd = sp.symbols("Qu Qd", real=True)
    g_pigg_gen = Nc * (Qu**2 - Qd**2) * al / (2 * sp.pi * f_pi)
    gamma_gen = sp.simplify((4 * g_pigg_gen**2 * msq_unit) / (32 * sp.pi * m_pi))
    gamma_fixed_q = sp.simplify(gamma_gen.subs({Qu: sp.Rational(2, 3), Qd: -sp.Rational(1, 3)}))
    gamma_bar_wiese = sp.simplify(gamma_gen.subs({Qu: (1 + 1 / Nc) / 2, Qd: (-1 + 1 / Nc) / 2}))
    gamma_sm = al**2 * m_pi**3 / (64 * sp.pi**3 * f_pi**2)
    proof_pi0 = bool(
        msq_unit == m_pi**4 / 2
        and sp.simplify(gamma_fixed_q - gamma_sm * (Nc / 3) ** 2) == 0
        and sp.simplify(gamma_bar_wiese - gamma_sm) == 0
    )

    return {
        "cs5_vanishes_flat_zero_mode": proof_flat_zero,
        "cs5_aw_exposure_and_wall_vanishing_mode_exact": proof_aw_eb,
        "cs5_callan_harvey_inflow_exact": proof_callan_harvey,
        "maxwell_background_admissible_exact": proof_maxwell_bg,
        "exposed_aw_signed_birefringence_3rd_order_exact": proof_biref,
        "pi0_anomaly_and_bar_wiese_exact": proof_pi0,
        "consistent_bdy_coeff_factor": int(bdy_factor_sym),
        "covariant_inflow_coeff_factor": int(inflow_factor_sym),
        "bardeen_zumino_ratio": int(bz_ratio_sym),
    }


def _run_live_5d_domain_wall_spectral_flow(maxwell_sym_ok: bool) -> Dict[str, Any]:
    """
    Live unitary 4-component 5D Kaplan / Geometry-3 Wilson-Dirac domain-wall spectral
    flow on our ACTUAL N_w = 6 layers (matching Probe 31's 6-layer slab) with an EXPLICIT
    2D transverse Peierls magnetic operator H_perp(B_z) in Landau gauge A_y(x) =
    (2 pi n_q / N_x) x and ramped uniform electric field E_z(t) = -d_t A_z(t).

    Full 4-component 5D Wilson-Dirac slab Hamiltonian (mutually anticommuting Hermitian
    alpha_x, alpha_y, alpha_z, alpha_w, beta; chirality gamma_5 = -i beta alpha_w):
      H = alpha_x sin(p_x) + alpha_y sin(p_y - A_y(x)) + alpha_z sin(p_z - A_z(t))
          + alpha_w (-i d_w) + beta [M_0 - 4 + cos(p_x) + cos(p_y - A_y(x)) + cos(p_z - A_z) + cos(p_w)].
    For 0 < M_0 < 2 (here M_0 = 1.35 on N_w = 6), open walls at w = 0 (Left, w < 3) and
    w = 5 (Right, w >= 3) host opposite-chirality 4D Weyl zero modes whose transverse
    magnetic Landau degeneracy equals n_q per face (directly measured for n_q = 1, 2, 3).
    Ramping A_z by 1 flux quantum unitarily pumps +n_q charge quanta from low-w Left
    (w < 3) into high-w Right (w >= 3, i.e., in the increasing +w direction) through the
    interior slab cut, verified by BOTH half-slab charges (Delta Q_L, Delta Q_R) AND the
    exact time-integrated interior midpoint bond current int J^w(+w) dt (J^w_{+w} = i[H, P_R]).
    """
    I2 = np.eye(2, dtype=np.complex128)
    s1 = np.array([[0.0, 1.0], [1.0, 0.0]], dtype=np.complex128)
    s2 = np.array([[0.0, -1j], [1j, 0.0]], dtype=np.complex128)
    s3 = np.array([[1.0, 0.0], [0.0, -1.0]], dtype=np.complex128)
    ax = np.kron(s3, s1)
    ay = np.kron(s3, s2)
    az = np.kron(s3, s3)
    aw = np.kron(s2, I2)
    beta = np.kron(s1, I2)
    g5 = -1j * beta @ aw
    Tx = 0.5 * (beta + 1j * ax)
    Tw = 0.5 * (beta + 1j * aw)

    def build_H_5d(Nx: int, Nw: int, n_q: int, ky: float, pz: float, M_val: float) -> np.ndarray:
        dim = 4 * Nx * Nw
        H = np.zeros((dim, dim), dtype=np.complex128)
        m_z = M_val - 4.0 + math.cos(pz)
        for x_i in range(Nx):
            Ay = (2.0 * math.pi * n_q / float(Nx)) * x_i
            py_eff = ky - Ay
            onsite = math.sin(pz) * az + math.sin(py_eff) * ay + (m_z + math.cos(py_eff)) * beta
            xp = (x_i + 1) % Nx
            for w_i in range(Nw):
                idx = 4 * (w_i * Nx + x_i)
                H[idx:idx + 4, idx:idx + 4] = onsite
                idx_xp = 4 * (w_i * Nx + xp)
                H[idx_xp:idx_xp + 4, idx:idx + 4] += Tx
                H[idx:idx + 4, idx_xp:idx_xp + 4] += Tx.conj().T
                if w_i + 1 < Nw:
                    idx_wp = 4 * ((w_i + 1) * Nx + x_i)
                    H[idx_wp:idx_wp + 4, idx:idx + 4] += Tw
                    H[idx:idx + 4, idx_wp:idx_wp + 4] += Tw.conj().T
        return H

    def measure_plaquette_flux_quanta(Nx: int, n_q: int) -> float:
        # Directly sum Peierls link plaquette phases U_y(x+1) U_y^dag(x) around x in 0..Nx-1
        Ay = np.array([(2.0 * math.pi * n_q / float(Nx)) * x_i for x_i in range(Nx)], dtype=np.float64)
        Uy = np.exp(1j * Ay)
        plaq = np.roll(Uy, -1) * Uy.conj()
        return float(np.sum(np.angle(plaq)) / (2.0 * math.pi))

    # 1) Direct face- and chirality-projected measurement of transverse magnetic Landau degeneracy
    #    on Nx=12, Nw=6, M0=1.35: diagonalize P_R inside the |E| < 0.05 subspace and evaluate <gamma_5>
    #    on EVERY state (no floor-division // 2!), verifying n_q right-handed (chi=+1) modes on Left
    #    (w < 3) and n_q left-handed (chi=-1) modes on Right (w >= 3) for n_q = 1, 2, 3!
    lll_total: List[int] = []
    lll_left_pos: List[int] = []
    lll_right_neg: List[int] = []
    lll_min_abs_chi: List[float] = []
    lll_next_gaps: List[float] = []
    lll_plaq_flux: List[float] = []
    dim12 = 4 * 12 * 6
    P_R_12 = np.zeros(dim12, dtype=np.float64)
    P_R_12[4 * 3 * 12:] = 1.0
    g5_12 = np.kron(np.eye(12 * 6, dtype=np.complex128), g5)
    for n_q_test in (1, 2, 3):
        ev_s, vc_s = np.linalg.eigh(build_H_5d(12, 6, n_q_test, 0.0, 0.0, 1.35))
        ae_ord = np.sort(np.abs(ev_s))
        z_mask = np.abs(ev_s) < 0.05
        n_zero = int(np.sum(z_mask))
        U_sub = vc_s[:, z_mask]
        PR_sub = U_sub.conj().T @ (P_R_12[:, None] * U_sub)
        p_vals, p_vecs = np.linalg.eigh(PR_sub)
        U_face = U_sub @ p_vecs
        n_l_pos = 0
        n_r_neg = 0
        abs_chis: List[float] = []
        for col_i in range(n_zero):
            v_f = U_face[:, col_i]
            chi_i = float(np.real(np.vdot(v_f, g5_12 @ v_f)))
            abs_chis.append(abs(chi_i))
            if float(p_vals[col_i]) < 0.10 and chi_i > 0.75:
                n_l_pos += 1
            elif float(p_vals[col_i]) > 0.90 and chi_i < -0.75:
                n_r_neg += 1
        lll_total.append(n_zero)
        lll_left_pos.append(n_l_pos)
        lll_right_neg.append(n_r_neg)
        lll_min_abs_chi.append(float(min(abs_chis)) if abs_chis else 0.0)
        lll_next_gaps.append(float(ae_ord[n_zero]))
        lll_plaq_flux.append(measure_plaquette_flux_quanta(12, n_q_test))

    def evolve_5d_slab(
        Nx: int, Nw: int, n_q: int, M_val: float, n_flux_z: float,
        Nz: int = 16, n_steps: int = 50, T_tot: float = 25.0,
    ) -> Dict[str, Any]:
        dim = 4 * Nx * Nw
        w_cut = Nw // 2
        P_L = np.zeros(dim, dtype=np.float64)
        P_R = np.zeros(dim, dtype=np.float64)
        P_L[:4 * w_cut * Nx] = 1.0
        P_R[4 * w_cut * Nx:] = 1.0

        # Exact Heisenberg discrete continuity current J^w_{+w} = i [H, P_R] flowing
        # from low-w Left (w < w_cut) INTO high-w Right (w >= w_cut, increasing +w):
        #   (R, L) block: -i Tw ;  (L, R) block: +i Tw^dagger.
        sL = slice(4 * (w_cut - 1) * Nx, 4 * w_cut * Nx)
        sR = slice(4 * w_cut * Nx, 4 * (w_cut + 1) * Nx)
        Jw_RL = np.kron(np.eye(Nx, dtype=np.complex128), -1j * Tw)
        Jw_LR = np.kron(np.eye(Nx, dtype=np.complex128), +1j * Tw.conj().T)

        ks = 2.0 * np.pi * (np.arange(Nz) + 0.5) / float(Nz)
        dAz = n_flux_z * (2.0 * np.pi / float(Nz))
        dt = T_tot / float(n_steps)
        qL0 = qR0 = qLf = qRf = jw_int = 0.0
        for k in ks:
            ev0, vc0 = np.linalg.eigh(build_H_5d(Nx, Nw, n_q, 0.0, float(k), M_val))
            psi = vc0[:, ev0 < 0.0].copy()
            qL0 += float(np.sum(P_L[:, None] * (np.abs(psi) ** 2)))
            qR0 += float(np.sum(P_R[:, None] * (np.abs(psi) ** 2)))
            for step in range(n_steps):
                s_mid = (step + 0.5) / float(n_steps)
                Az_mid = dAz * (0.5 - 0.5 * math.cos(math.pi * s_mid))
                ev_m, V_m = np.linalg.eigh(build_H_5d(Nx, Nw, n_q, 0.0, float(k) - Az_mid, M_val))
                c0 = V_m.conj().T @ psi
                Jw_V = V_m[sR, :].conj().T @ (Jw_RL @ V_m[sL, :]) + V_m[sL, :].conj().T @ (Jw_LR @ V_m[sR, :])
                dE = ev_m[:, None] - ev_m[None, :]
                half = 0.5 * dE * dt
                small = np.abs(half) < 1e-12
                denom = np.where(small, 1.0, half)
                K = np.where(small, dt * (1.0 + 1j * half), dt * np.exp(1j * half) * np.sin(half) / denom)
                rho_V = c0 @ c0.conj().T
                jw_int += float(np.real(np.sum(rho_V.T * (Jw_V * K))))
                psi = V_m @ (np.exp(-1j * dt * ev_m)[:, None] * c0)
            qLf += float(np.sum(P_L[:, None] * (np.abs(psi) ** 2)))
            qRf += float(np.sum(P_R[:, None] * (np.abs(psi) ** 2)))

        # Measure chiral separation |<2 P_R - 1> * <gamma_5>| on the lowest 2 * n_q modes at pz = 0.25
        evk, vck = np.linalg.eigh(build_H_5d(Nx, Nw, n_q, 0.0, 0.25, M_val))
        ix = np.argsort(np.abs(evk))[:2 * n_q]
        g5_full = np.kron(np.eye(Nx * Nw, dtype=np.complex128), g5)
        face_chiral_sep = 0.0
        for j in ix:
            v = vck[:, j]
            pr = float(np.real(np.sum(P_R * (np.abs(v) ** 2))))
            ch = float(np.real(np.vdot(v, g5_full @ v)))
            face_chiral_sep += abs((2.0 * pr - 1.0) * ch)
        face_chiral_sep /= float(len(ix))

        dq_L = float(qLf - qL0)
        dq_R = float(qRf - qR0)
        return {
            "n_x": int(Nx),
            "n_w_layers": int(Nw),
            "n_mag_flux_quanta": int(n_q),
            "plaquette_flux_measured": float(measure_plaquette_flux_quanta(Nx, n_q)),
            "delta_q_L": dq_L,
            "delta_q_R": dq_R,
            "bulk_jw_posw_integral": float(jw_int),
            "continuity_jw_vs_dqR_err": float(abs(jw_int - dq_R)),
            "total_5d_charge_cons_err": float(abs(dq_L + dq_R)),
            "face_chiral_separation": float(face_chiral_sep),
        }

    # 2) Live 4-component 5D unitary spectral flow on our ACTUAL 6-layer slab (Nw = 6):
    topo_B1_T25 = evolve_5d_slab(Nx=6, Nw=6, n_q=1, M_val=1.35, n_flux_z=1.0, Nz=16, n_steps=50, T_tot=25.0)
    topo_B1_T50 = evolve_5d_slab(Nx=6, Nw=6, n_q=1, M_val=1.35, n_flux_z=1.0, Nz=16, n_steps=100, T_tot=50.0)
    topo_B2_T25 = evolve_5d_slab(Nx=12, Nw=6, n_q=2, M_val=1.35, n_flux_z=1.0, Nz=16, n_steps=32, T_tot=25.0)
    null_ctrl = evolve_5d_slab(Nx=6, Nw=6, n_q=1, M_val=1.35, n_flux_z=0.0, Nz=16, n_steps=16, T_tot=12.0)
    trivial_mustfail = evolve_5d_slab(Nx=6, Nw=6, n_q=1, M_val=-0.6, n_flux_z=1.0, Nz=16, n_steps=50, T_tot=25.0)

    return {
        "n_layers_slab": 6,
        "maxwell_admissible_fields": {
            "sympy_landau_ramped_maxwell_verified": bool(maxwell_sym_ok),
            "flux_quanta_z_ramped": 1.0,
        },
        "landau_degeneracy_check_nx12_nw6": {
            "flux_quanta_tested": [1, 2, 3],
            "plaquette_flux_measured": lll_plaq_flux,
            "n_zero_total": lll_total,
            "n_left_face_chi_pos": lll_left_pos,
            "n_right_face_chi_neg": lll_right_neg,
            "min_abs_face_chirality": lll_min_abs_chi,
            "next_landau_level_gaps": lll_next_gaps,
        },
        "topological_geo3_1flux_B1_T25_pass": topo_B1_T25,
        "topological_geo3_1flux_B1_adiabatic_T50": topo_B1_T50,
        "topological_geo3_1flux_B2_pass": topo_B2_T25,
        "null_ez0_control": null_ctrl,
        "trivial_bulk_no_chiral_faces_mustfail": trivial_mustfail,
    }


def _run_exposed_aw_live_birefringence() -> Dict[str, Any]:
    """
    Live 1+1D spectral Maxwell + effective 4D coupling g_ag Phi_w(t) E.B derived in
    _sympy_p32c_proofs for Preparation A (non-pure-gauge wall-vanishing interior mode
    A_w(t,w) = phi(t) cos(pi w / H0), A_0 = 0, carrying neutral dipole Gauss-law charge
    rho_slab; pure-gauge Prep B has zero bulk linear CS current):
      d_t Ex = -d_z By - g_ag * phidot(t) * Bx
      d_t Ey = +d_z Bx - g_ag * phidot(t) * By
      d_t Bx = +d_z Ey
      d_t By = -d_z Ex
    Certifies DOP853 completion + endpoint, independent RK4 cross-check, exact energy
    work-balance check, AND compares against BOTH leading-order (-g_ag Delta_Phi/2) AND
    exact 3rd-order WKB (-g_ag Delta_Phi/2 - g_ag^3 int phidot^3/(16 k0^2)).
    """
    n_z = 256
    l_z = 20.0
    dz = l_z / float(n_z)
    z = (np.arange(n_z) - n_z // 2) * dz
    kz = 2.0 * np.pi * np.fft.fftfreq(n_z, d=dz)
    ikz = 1j * kz
    t_end = 6.0
    g_ag = 1.0

    def simulate_wave(k_mode: int, delta_phi: float, n_rk4: int = 800) -> Dict[str, float]:
        k0 = k_mode * (2.0 * np.pi / l_z)
        env = np.exp(-0.5 * ((z + 4.0) / 1.5) ** 2) * np.cos(k0 * z)
        Ex0 = env.copy()
        Ey0 = np.zeros_like(env)
        Bx0 = np.zeros_like(env)
        By0 = env.copy()

        s_r = 0.6
        norm_ramp = 1.0 / (math.sqrt(math.pi) * s_r * math.erf(3.0 / s_r))

        def phidot(tv: float) -> float:
            return float(delta_phi * norm_ramp * math.exp(-((tv - 3.0) ** 2) / (s_r * s_r)))

        def rhs_aug(tv: float, y_aug: np.ndarray) -> np.ndarray:
            Ex = y_aug[0:n_z]
            Ey = y_aug[n_z:2 * n_z]
            Bx = y_aug[2 * n_z:3 * n_z]
            By = y_aug[3 * n_z:4 * n_z]
            pd = g_ag * phidot(tv)
            dEx = -np.real(np.fft.ifft(ikz * np.fft.fft(By))) - pd * Bx
            dEy = np.real(np.fft.ifft(ikz * np.fft.fft(Bx))) - pd * By
            dBx = np.real(np.fft.ifft(ikz * np.fft.fft(Ey)))
            dBy = -np.real(np.fft.ifft(ikz * np.fft.fft(Ex)))
            dW = pd * float(np.sum(Ex * Bx + Ey * By) * dz)
            return np.concatenate([dEx, dEy, dBx, dBy, np.array([dW])])

        y0 = np.concatenate([Ex0, Ey0, Bx0, By0, np.array([0.0])])
        sol = spi.solve_ivp(rhs_aug, (0.0, t_end), y0, method="DOP853", rtol=1e-11, atol=1e-13)
        dop853_ok = bool(sol.success and len(sol.t) > 0 and abs(float(sol.t[-1]) - t_end) < 1e-9)
        yf = sol.y[:, -1]
        Exf, Eyf, Bxf, Byf = yf[0:n_z], yf[n_z:2 * n_z], yf[2 * n_z:3 * n_z], yf[3 * n_z:4 * n_z]
        work_done = float(yf[4 * n_z])

        yr = y0.copy()
        dt = t_end / float(n_rk4)
        for step in range(n_rk4):
            tv = step * dt
            k1 = rhs_aug(tv, yr)
            k2 = rhs_aug(tv + 0.5 * dt, yr + 0.5 * dt * k1)
            k3 = rhs_aug(tv + 0.5 * dt, yr + 0.5 * dt * k2)
            k4 = rhs_aug(tv + dt, yr + dt * k3)
            yr = yr + (dt / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4)
        rk4_err = float(np.linalg.norm(yr[:4 * n_z] - yf[:4 * n_z]) / max(1e-30, np.linalg.norm(yf[:4 * n_z])))

        sxx = float(np.sum(Exf * Exf))
        syy = float(np.sum(Eyf * Eyf))
        sxy = float(np.sum(Exf * Eyf))
        theta_sim = 0.5 * math.atan2(2.0 * sxy, sxx - syy)
        theta_pred_leading = -0.5 * g_ag * delta_phi
        int_pd3, _ = spi.quad(lambda tv: (g_ag * phidot(tv)) ** 3, 0.0, t_end, epsabs=1e-13, epsrel=1e-12)
        theta_pred_wkb3 = theta_pred_leading - float(int_pd3) / (16.0 * k0 * k0)

        u0 = float(0.5 * np.sum(Ex0 * Ex0 + By0 * By0) * dz)
        uf = float(0.5 * np.sum(Exf * Exf + Eyf * Eyf + Bxf * Bxf + Byf * Byf) * dz)
        work_balance_rel_err = float(abs((uf - u0) + work_done) / u0)
        return {
            "dop853_success": bool(dop853_ok),
            "k0": float(k0),
            "delta_phi": float(delta_phi),
            "theta_sim_rad": float(theta_sim),
            "theta_pred_leading_rad": float(theta_pred_leading),
            "theta_pred_wkb3_rad": float(theta_pred_wkb3),
            "theta_abs_err_vs_leading": float(abs(theta_sim - theta_pred_leading)),
            "theta_abs_err_vs_wkb3": float(abs(theta_sim - theta_pred_wkb3)),
            "energy_rel_change": float(abs(uf - u0) / u0),
            "work_balance_rel_err": float(work_balance_rel_err),
            "dop853_vs_rk4_rel_err": float(rk4_err),
        }

    ctrl_zero = simulate_wave(k_mode=14, delta_phi=0.0, n_rk4=800)
    run_k1 = simulate_wave(k_mode=14, delta_phi=0.6, n_rk4=800)
    run_k2 = simulate_wave(k_mode=22, delta_phi=0.6, n_rk4=1200)

    cmb_meas_rad = math.radians(PLANCK_BIREF_MEAS_DEG)
    cmb_2sig_ref_rad = math.radians(PLANCK_BIREF_MEAS_DEG + 2.0 * PLANCK_BIREF_ERR_DEG)

    return {
        "zero_ramp_control": ctrl_zero,
        "exposed_ramp_k1": run_k1,
        "exposed_ramp_k2": run_k2,
        "freq_independence_diff_rad": float(abs(run_k1["theta_sim_rad"] - run_k2["theta_sim_rad"])),
        "planck_2020_biref_meas_deg": float(PLANCK_BIREF_MEAS_DEG),
        "planck_2020_biref_err_deg": float(PLANCK_BIREF_ERR_DEG),
        "planck_2020_biref_meas_rad": float(cmb_meas_rad),
        "planck_2020_2sig_ref_g_delta_phi": float(2.0 * cmb_2sig_ref_rad),
    }


def _run_kt4_pi0_anomaly_bridge() -> Dict[str, Any]:
    def width_ev(nc: int, qu: float, qd: float) -> float:
        factor = float(nc) * (qu * qu - qd * qd)
        w_mev = (ALPHA_EM ** 2 * (M_PI0_MEV ** 3) / (64.0 * (math.pi ** 3) * (F_PI_MEV ** 2))) * (factor ** 2)
        return float(w_mev * 1.0e6)

    qu_obs, qd_obs = 2.0 / 3.0, -1.0 / 3.0
    w3 = width_ev(3, qu_obs, qd_obs)
    w1_fixed = width_ev(1, qu_obs, qd_obs)
    w2_fixed = width_ev(2, qu_obs, qd_obs)
    # Bar-Wiese (2001) anomaly-shifted charges Q_u = (1 + 1/Nc)/2, Q_d = (-1 + 1/Nc)/2
    w1_bw = width_ev(1, 1.0, 0.0)
    w5_bw = width_ev(5, 0.6, -0.4)
    return {
        "exp_gamma_ev": float(GAMMA_PI0_EXP_EV),
        "exp_err_ev": float(GAMMA_PI0_EXP_ERR_EV),
        "nc_3_pass": {
            "gamma_ev": float(w3),
            "rel_err_vs_exp": float(abs(w3 - GAMMA_PI0_EXP_EV) / GAMMA_PI0_EXP_EV),
            "z_score_vs_exp": float((w3 - GAMMA_PI0_EXP_EV) / GAMMA_PI0_EXP_ERR_EV),
        },
        "nc_1_fixed_charges_mustfail": {
            "gamma_ev": float(w1_fixed),
            "factor_below_exp": float(GAMMA_PI0_EXP_EV / w1_fixed),
            "z_score_vs_exp": float((w1_fixed - GAMMA_PI0_EXP_EV) / GAMMA_PI0_EXP_ERR_EV),
        },
        "nc_2_fixed_charges_mustfail": {
            "gamma_ev": float(w2_fixed),
            "factor_below_exp": float(GAMMA_PI0_EXP_EV / w2_fixed),
            "z_score_vs_exp": float((w2_fixed - GAMMA_PI0_EXP_EV) / GAMMA_PI0_EXP_ERR_EV),
        },
        "bar_wiese_anomaly_shifted_control": {
            "gamma_nc1_shifted_ev": float(w1_bw),
            "gamma_nc5_shifted_ev": float(w5_bw),
            "max_diff_vs_nc3_ev": float(max(abs(w1_bw - w3), abs(w5_bw - w3))),
        },
    }


def run_p32c() -> Dict[str, Any]:
    sym = _sympy_p32c_proofs()
    flow = _run_live_5d_domain_wall_spectral_flow(sym["maxwell_background_admissible_exact"])
    biref = _run_exposed_aw_live_birefringence()
    pi0 = _run_kt4_pi0_anomaly_bridge()

    sym_bools = [
        sym["cs5_vanishes_flat_zero_mode"],
        sym["cs5_aw_exposure_and_wall_vanishing_mode_exact"],
        sym["cs5_callan_harvey_inflow_exact"],
        sym["maxwell_background_admissible_exact"],
        sym["exposed_aw_signed_birefringence_3rd_order_exact"],
        sym["pi0_anomaly_and_bar_wiese_exact"],
    ]
    lll = flow["landau_degeneracy_check_nx12_nw6"]
    t1 = flow["topological_geo3_1flux_B1_T25_pass"]
    t1s = flow["topological_geo3_1flux_B1_adiabatic_T50"]
    t2 = flow["topological_geo3_1flux_B2_pass"]
    nu = flow["null_ez0_control"]
    tr = flow["trivial_bulk_no_chiral_faces_mustfail"]

    passed = bool(
        all(sym_bools)
        and sym["consistent_bdy_coeff_factor"] == -8
        and sym["covariant_inflow_coeff_factor"] == -24
        and sym["bardeen_zumino_ratio"] == 3
        and lll["n_zero_total"] == [2, 4, 6]
        and lll["n_left_face_chi_pos"] == [1, 2, 3]
        and lll["n_right_face_chi_neg"] == [1, 2, 3]
        and all(c > 0.75 for c in lll["min_abs_face_chirality"])
        and all(abs(p - q) < 1e-12 for p, q in zip(lll["plaquette_flux_measured"], [1, 2, 3]))
        and all(g > 0.20 for g in lll["next_landau_level_gaps"])
        and abs(t1["delta_q_R"] - 1.0) < 1e-2
        and abs(t1["delta_q_L"] + 1.0) < 1e-2
        and abs(t1["bulk_jw_posw_integral"] - 1.0) < 1e-2
        and t1["continuity_jw_vs_dqR_err"] < 1e-9
        and t1["total_5d_charge_cons_err"] < 1e-10
        and t1["face_chiral_separation"] > 0.98
        and abs(t1s["delta_q_R"] - 1.0) < 2.5e-3
        and abs(t1s["delta_q_R"] - 1.0) < 0.5 * abs(t1["delta_q_R"] - 1.0)
        and t1s["continuity_jw_vs_dqR_err"] < 1e-9
        and t1s["total_5d_charge_cons_err"] < 1e-10
        and t1s["face_chiral_separation"] > 0.98
        and abs(t2["delta_q_R"] - 2.0) < 1e-2
        and abs(t2["delta_q_L"] + 2.0) < 1e-2
        and abs(t2["bulk_jw_posw_integral"] - 2.0) < 1e-2
        and t2["continuity_jw_vs_dqR_err"] < 1e-9
        and t2["total_5d_charge_cons_err"] < 1e-10
        and t2["face_chiral_separation"] > 0.90
        and abs(nu["delta_q_R"]) < 1e-10
        and abs(nu["delta_q_L"]) < 1e-10
        and abs(nu["bulk_jw_posw_integral"]) < 1e-10
        and nu["continuity_jw_vs_dqR_err"] < 1e-10
        and nu["total_5d_charge_cons_err"] < 1e-10
        and nu["face_chiral_separation"] > 0.98
        and abs(tr["delta_q_R"]) < 1e-2
        and abs(tr["bulk_jw_posw_integral"]) < 1e-2
        and tr["continuity_jw_vs_dqR_err"] < 1e-9
        and tr["total_5d_charge_cons_err"] < 1e-10
        and tr["face_chiral_separation"] < 0.05
        and biref["zero_ramp_control"]["dop853_success"]
        and abs(biref["zero_ramp_control"]["theta_sim_rad"]) < 1e-12
        and biref["zero_ramp_control"]["energy_rel_change"] < 1e-11
        and biref["zero_ramp_control"]["work_balance_rel_err"] < 1e-11
        and biref["zero_ramp_control"]["dop853_vs_rk4_rel_err"] < 1e-6
        and biref["exposed_ramp_k1"]["dop853_success"]
        and biref["exposed_ramp_k1"]["theta_abs_err_vs_leading"] < 2e-3
        and biref["exposed_ramp_k1"]["theta_abs_err_vs_wkb3"] < 2e-4
        and biref["exposed_ramp_k1"]["energy_rel_change"] < 1e-3
        and biref["exposed_ramp_k1"]["work_balance_rel_err"] < 1e-10
        and biref["exposed_ramp_k1"]["dop853_vs_rk4_rel_err"] < 1e-6
        and biref["exposed_ramp_k2"]["dop853_success"]
        and biref["exposed_ramp_k2"]["theta_abs_err_vs_leading"] < 1e-3
        and biref["exposed_ramp_k2"]["theta_abs_err_vs_wkb3"] < 1e-4
        and biref["exposed_ramp_k2"]["energy_rel_change"] < 1e-3
        and biref["exposed_ramp_k2"]["work_balance_rel_err"] < 1e-10
        and biref["exposed_ramp_k2"]["dop853_vs_rk4_rel_err"] < 1e-6
        and biref["exposed_ramp_k1"]["theta_sim_rad"] < biref["exposed_ramp_k2"]["theta_sim_rad"] < biref["exposed_ramp_k1"]["theta_pred_leading_rad"]
        and biref["freq_independence_diff_rad"] < 2e-3
        and pi0["nc_3_pass"]["rel_err_vs_exp"] < 0.02
        and abs(pi0["nc_3_pass"]["z_score_vs_exp"]) < 2.0
        and pi0["nc_1_fixed_charges_mustfail"]["factor_below_exp"] > 8.5
        and abs(pi0["nc_1_fixed_charges_mustfail"]["z_score_vs_exp"]) > 50.0
        and pi0["nc_2_fixed_charges_mustfail"]["factor_below_exp"] > 2.2
        and pi0["bar_wiese_anomaly_shifted_control"]["max_diff_vs_nc3_ev"] < 1e-12
    )

    return {
        "passed": passed,
        "sympy_p32c": sym,
        "callan_harvey_live_5d_spectral_flow": flow,
        "exposed_aw_live_birefringence": biref,
        "kt4_pi0_anomaly_bridge": pi0,
    }


# =============================================================================
# HARDENED OFFLINE VALIDATOR & RECORD EVALUATION (ZERO UNCAUGHT EXCEPTIONS)
# =============================================================================

def _check_p32a(p32a: Any) -> bool:
    if not _exact_keys(p32a, {"passed", "sympy_p32a", "slab_4d_to_3d_crossover", "structured_photon_race"}):
        return False
    if not _is_bool(p32a["passed"], True):
        return False
    sym = p32a["sympy_p32a"]
    exp_sym = {
        "slab_5d_maxwell_zero_mode_bc_consistent",
        "slab_4d_to_3d_midpoint_coth_identity_exact",
        "structured_bessel_maxwell_exact",
        "bessel_rim_spiral_causal_exact",
    }
    if not _exact_keys(sym, exp_sym) or not all(_is_bool(sym[k], True) for k in exp_sym):
        return False

    x = p32a["slab_4d_to_3d_crossover"]
    exp_x = {
        "h0_layers", "n_layers", "image_sum_vs_coth_max_rel_err", "kk_sum_vs_coth_max_rel_err",
        "continuum_3c_neumann_midpoint_pass", "discrete_n6_slab_pass",
        "unconfined_4d_bulk_mustfail", "broken_dirichlet_higgs_midpoint_mustfail",
    }
    if not _exact_keys(x, exp_x):
        return False
    ok_h, h0_v = _to_finite_float(x["h0_layers"])
    ok_im, im_v = _to_finite_float(x["image_sum_vs_coth_max_rel_err"])
    ok_kk, kk_v = _to_finite_float(x["kk_sum_vs_coth_max_rel_err"])
    if not (ok_h and abs(h0_v - 6.0) < 1e-12 and type(x["n_layers"]) is int and x["n_layers"] == 6):
        return False
    if not (ok_im and 0.0 <= im_v < 1e-10 and ok_kk and 0.0 <= kk_v < 1e-10):
        return False

    cn = x["continuum_3c_neumann_midpoint_pass"]
    if not _exact_keys(cn, {"slope_short_4d_regime", "slope_crossover_regime", "slope_long_3d_regime", "ratio_to_3d_coulomb_at_5h0"}):
        return False
    if not all(_is_finite_real(cn[k]) for k in cn):
        return False
    if not (abs(float(cn["slope_short_4d_regime"]) + 2.0) < 0.01 and -2.0 < float(cn["slope_crossover_regime"]) < -1.0):
        return False
    if not (abs(float(cn["slope_long_3d_regime"]) + 1.0) < 1e-6 and abs(float(cn["ratio_to_3d_coulomb_at_5h0"]) - 1.0) < 1e-10):
        return False

    dn = x["discrete_n6_slab_pass"]
    exp_dn = {
        "kk_masses_lattice", "g22_uv_completeness_slope_r1e4", "g22_kk_decay_slope_r0p35_to_0p70",
        "g22_slope_long_3d_regime", "g22_ratio_to_3d_coulomb_at_5h0",
        "g05_crossface_ratio_at_r1", "g05_crossface_slope_long_3d", "g05_crossface_ratio_to_3d_at_5h0",
    }
    if not _exact_keys(dn, exp_dn):
        return False
    km = dn["kk_masses_lattice"]
    if not (isinstance(km, list) and len(km) == 6 and all(_is_finite_real(v) for v in km)):
        return False
    for n, mv in enumerate(km):
        if abs(float(mv) - 2.0 * math.sin(math.pi * n / 12.0)) > 1e-12:
            return False
    if not all(_is_finite_real(dn[k]) for k in exp_dn - {"kk_masses_lattice"}):
        return False
    if not (
        abs(float(dn["g22_uv_completeness_slope_r1e4"]) + 1.0) < 1e-3
        and -2.0 < float(dn["g22_kk_decay_slope_r0p35_to_0p70"]) < -1.35
        and abs(float(dn["g22_slope_long_3d_regime"]) + 1.0) < 1e-5
        and abs(float(dn["g22_ratio_to_3d_coulomb_at_5h0"]) - 1.0) < 1e-5
        and 0.0 < float(dn["g05_crossface_ratio_at_r1"]) < 0.35
        and abs(float(dn["g05_crossface_slope_long_3d"]) + 1.0) < 1e-5
        and abs(float(dn["g05_crossface_ratio_to_3d_at_5h0"]) - 1.0) < 1e-5
    ):
        return False

    uc = x["unconfined_4d_bulk_mustfail"]
    dh = x["broken_dirichlet_higgs_midpoint_mustfail"]
    if not (_exact_keys(uc, {"slope_short", "slope_long", "ratio_to_3d_coulomb_at_5h0"}) and _exact_keys(dh, {"slope_short", "slope_long", "ratio_to_3d_coulomb_at_5h0"})):
        return False
    if not (all(_is_finite_real(uc[k]) for k in uc) and all(_is_finite_real(dh[k]) for k in dh)):
        return False
    if not (abs(float(uc["slope_short"]) + 2.0) < 1e-12 and abs(float(uc["slope_long"]) + 2.0) < 1e-12 and abs(float(uc["ratio_to_3d_coulomb_at_5h0"]) - 1.0 / (5.0 * math.pi)) < 1e-12):
        return False
    dh_long_exact = math.log((1.0 / (10.0 * math.sinh(10.0 * math.pi))) / (1.0 / (5.0 * math.sinh(5.0 * math.pi)))) / math.log(2.0)
    if not (abs(float(dh["slope_short"]) + 2.0) < 0.01 and abs(float(dh["slope_long"]) - dh_long_exact) < 1e-9 and 0.0 < float(dh["ratio_to_3d_coulomb_at_5h0"]) < 1e-5):
        return False

    rc = p32a["structured_photon_race"]
    if not _exact_keys(rc, {"exact_bessel_m1_sigma1_j1zero4", "giovannini_2015_benchmark", "live_3d_maxwell_race"}):
        return False
    bs = rc["exact_bessel_m1_sigma1_j1zero4"]
    exp_bs = {
        "k_perp_over_omega", "aperture_kperp_R", "vg_analytic_kz_over_omega", "vz_beam_avg_num",
        "max_poynting_speed_num", "max_abs_interior_vphi_num", "jz_over_u_at_j1zero4_num", "jz_over_u_at_j1zero4_exact",
    }
    if not _exact_keys(bs, exp_bs) or not all(_is_finite_real(bs[k]) for k in exp_bs):
        return False
    kp_r = float(bs["k_perp_over_omega"])
    if not (0.0 < kp_r < 1.0 and abs(float(bs["aperture_kperp_R"]) - float(sps.jn_zeros(1, 4)[-1])) < 1e-9):
        return False
    vg_ex = math.sqrt(1.0 - kp_r * kp_r)
    if not (
        abs(float(bs["vg_analytic_kz_over_omega"]) - vg_ex) < 1e-12
        and abs(float(bs["vz_beam_avg_num"]) - vg_ex) < 1e-9
        and 0.0 < float(bs["max_poynting_speed_num"]) <= 1.0 + 1e-12
        and 0.20 < float(bs["max_abs_interior_vphi_num"]) <= float(bs["max_poynting_speed_num"]) + 1e-12
        and abs(float(bs["jz_over_u_at_j1zero4_exact"]) - (1.0 - vg_ex)) < 1e-12
        and abs(float(bs["jz_over_u_at_j1zero4_num"]) - (1.0 - vg_ex)) < 1e-9
    ):
        return False

    gv = rc["giovannini_2015_benchmark"]
    exp_gv = {
        "published_kp_over_k", "published_L_m", "published_fixed_det_delay_um",
        "published_exp_delay_um", "published_exp_err_um",
        "cone_4mrad_1m_fixed_det_delay_um", "cone_4mrad_1m_fixed_det_delay_fs", "cone_4mrad_1m_equal_time_lag_um",
    }
    if not _exact_keys(gv, exp_gv) or not all(_is_finite_real(gv[k]) for k in exp_gv):
        return False
    kp_p = float(gv["published_kp_over_k"])
    L_p = float(gv["published_L_m"])
    if not (abs(kp_p - 0.00450) < 1e-12 and abs(L_p - 0.80) < 1e-12):
        return False
    if not (abs(float(gv["published_fixed_det_delay_um"]) - L_p * (1.0 / math.sqrt(1.0 - kp_p * kp_p) - 1.0) * 1e6) < 1e-9):
        return False
    if not (abs(float(gv["published_exp_delay_um"]) - 7.7) < 1e-12 and abs(float(gv["published_exp_err_um"]) - 0.8) < 1e-12):
        return False
    th4 = 4.0e-3
    if not (
        abs(float(gv["cone_4mrad_1m_fixed_det_delay_um"]) - (1.0 / math.cos(th4) - 1.0) * 1e6) < 1e-9
        and abs(float(gv["cone_4mrad_1m_fixed_det_delay_fs"]) - (1.0 / math.cos(th4) - 1.0) / C_LIGHT * 1e15) < 1e-9
        and abs(float(gv["cone_4mrad_1m_equal_time_lag_um"]) - (1.0 - math.cos(th4)) * 1e6) < 1e-9
    ):
        return False

    lr = rc["live_3d_maxwell_race"]
    exp_lr = {
        "grid_shape", "t_race", "k0", "w0_focus",
        "ref_v_live", "ref_energy_rel_err", "ref_div_rel_err",
        "focused_v_live", "focused_spectral_vg_pred", "focused_v_vs_pred_err",
        "focused_lag_behind_ref", "focused_max_poynting_speed_t0", "focused_max_poynting_speed_tT",
        "focused_max_abs_rim_vphi_tT", "focused_jz_over_u_t0", "focused_jz_over_u_tT",
        "focused_inv_omega_mean", "focused_classical_jz_over_u_inv_omega_ratio_tT",
        "focused_helicity_rel_err", "focused_energy_rel_err", "focused_div_rel_err",
        "focused_w_rms_t0", "focused_w_rms_tT", "focused_diffraction_growth_ratio",
        "rk4_same_headline_packet_t0p6_l2_rel_err",
    }
    if not _exact_keys(lr, exp_lr):
        return False
    gs = lr["grid_shape"]
    if not (isinstance(gs, list) and len(gs) == 3 and all(type(v) is int and 32 <= v <= 1024 for v in gs)):
        return False
    if not all(_is_finite_real(lr[k]) for k in exp_lr - {"grid_shape"}):
        return False
    t_r = float(lr["t_race"])
    if not (0.0 < t_r < 100.0 and 0.5 < float(lr["k0"]) < 20.0 and 0.5 < float(lr["w0_focus"]) < 20.0):
        return False
    if not (abs(float(lr["ref_v_live"]) - 1.0) < 1e-6 and 0.0 <= float(lr["ref_energy_rel_err"]) < 1e-11 and 0.0 <= float(lr["ref_div_rel_err"]) < 1e-12):
        return False
    if not (0.5 < float(lr["focused_v_live"]) < 0.99 and abs(float(lr["focused_v_vs_pred_err"]) - abs(float(lr["focused_v_live"]) - float(lr["focused_spectral_vg_pred"]))) < 1e-12):
        return False
    if not (float(lr["focused_v_vs_pred_err"]) < 1e-4 and abs(float(lr["focused_lag_behind_ref"]) - (float(lr["focused_v_live"]) - float(lr["ref_v_live"])) * t_r) < 1e-4 and float(lr["focused_lag_behind_ref"]) < -0.05):
        return False
    vmax0 = float(lr["focused_max_poynting_speed_t0"])
    vmaxT = float(lr["focused_max_poynting_speed_tT"])
    vphiT = float(lr["focused_max_abs_rim_vphi_tT"])
    if not (0.0 < vmax0 <= 1.0 + 1e-10 and 0.0 < vmaxT <= 1.0 + 1e-10 and 0.05 < vphiT <= vmaxT + 1e-10):
        return False
    if not (float(lr["focused_inv_omega_mean"]) > 0.0 and abs(float(lr["focused_jz_over_u_tT"]) - float(lr["focused_jz_over_u_t0"])) < 1e-7):
        return False
    if not (abs(float(lr["focused_classical_jz_over_u_inv_omega_ratio_tT"]) - float(lr["focused_jz_over_u_tT"]) / float(lr["focused_inv_omega_mean"])) < 1e-12 and abs(float(lr["focused_classical_jz_over_u_inv_omega_ratio_tT"]) - 1.0) < 0.02):
        return False
    if not (0.0 <= float(lr["focused_helicity_rel_err"]) < 1e-11 and 0.0 <= float(lr["focused_energy_rel_err"]) < 1e-11 and 0.0 <= float(lr["focused_div_rel_err"]) < 1e-12):
        return False
    if not (float(lr["focused_w_rms_t0"]) > 0.0 and abs(float(lr["focused_diffraction_growth_ratio"]) - float(lr["focused_w_rms_tT"]) / float(lr["focused_w_rms_t0"])) < 1e-12 and float(lr["focused_diffraction_growth_ratio"]) > 1.05):
        return False
    if not (0.0 <= float(lr["rk4_same_headline_packet_t0p6_l2_rel_err"]) < 1e-6):
        return False
    return True


def _check_p32b(p32b: Any) -> bool:
    if not _exact_keys(p32b, {"passed", "sympy_p32b", "hopfion_live_knot", "beam_splitter_lab_confrontation", "light_bullet_kill_wall"}):
        return False
    if not _is_bool(p32b["passed"], True):
        return False
    sym = p32b["sympy_p32b"]
    exp_sym = {"ranada_hopfion_maxwell_and_null_exact", "ranada_hopfion_energy_momentum_and_rms_exact", "townes_eh_and_born_infeld_kerr_exact"}
    if not _exact_keys(sym, exp_sym) or not all(_is_bool(sym[k], True) for k in exp_sym):
        return False

    hk = p32b["hopfion_live_knot"]
    exp_hk = {
        "traces_certified", "gauss_link_t0", "gauss_link_t0p5_advected", "gauss_link_unlinked_ctrl",
        "max_loop_closure_err", "min_loop_arc_length", "min_seed_advection_disp",
        "energy_analytic_t0", "energy_80cube_t0", "energy_80cube_rel_err",
        "helicity_80cube_t0", "helicity_80cube_rel_err",
        "core_l2_err_48cube_l16", "core_l2_err_64cube_l16_fixed_box", "core_l2_err_80cube_l20_fixed_dx",
        "max_poynting_speed_t0p5", "r_rms_centroid_t0_80cube", "r_rms_centroid_t0p5_80cube",
        "r_rms_centroid_spread_ratio", "r_rms_centroid_analytic_pred",
    }
    if not _exact_keys(hk, exp_hk) or not _is_bool(hk["traces_certified"], True):
        return False
    if not all(_is_finite_real(hk[k]) for k in exp_hk - {"traces_certified"}):
        return False
    if not (
        abs(abs(float(hk["gauss_link_t0"])) - 1.0) < 1e-3
        and abs(abs(float(hk["gauss_link_t0p5_advected"])) - 1.0) < 1e-3
        and abs(float(hk["gauss_link_t0"]) - float(hk["gauss_link_t0p5_advected"])) < 1e-3
        and abs(float(hk["gauss_link_unlinked_ctrl"])) < 1e-6
        and 0.0 <= float(hk["max_loop_closure_err"]) < 1e-7
        and 1.0 < float(hk["min_loop_arc_length"]) < 25.0
        and 0.2 < float(hk["min_seed_advection_disp"]) <= 0.5 + 1e-6
    ):
        return False
    if not (abs(float(hk["energy_analytic_t0"]) - 2.0 * math.pi * math.pi) < 1e-12 and abs(float(hk["energy_80cube_t0"]) - 2.0 * math.pi * math.pi) < 0.05):
        return False
    if not (0.0 <= float(hk["energy_80cube_rel_err"]) < 1e-11 and abs(float(hk["helicity_80cube_t0"]) + math.pi * math.pi) < 0.05 and 0.0 <= float(hk["helicity_80cube_rel_err"]) < 1e-11):
        return False
    if not (0.0 <= float(hk["core_l2_err_80cube_l20_fixed_dx"]) < float(hk["core_l2_err_64cube_l16_fixed_box"]) < float(hk["core_l2_err_48cube_l16"]) < 0.05 and float(hk["core_l2_err_80cube_l20_fixed_dx"]) < 1e-3):
        return False
    if not (0.99 < float(hk["max_poynting_speed_t0p5"]) <= 1.0 + 1e-10 and float(hk["r_rms_centroid_t0_80cube"]) > 0.0):
        return False
    pred_spread = math.sqrt(1.0 + 0.75 * 0.25)
    if not (
        abs(float(hk["r_rms_centroid_analytic_pred"]) - pred_spread) < 1e-12
        and abs(float(hk["r_rms_centroid_spread_ratio"]) - float(hk["r_rms_centroid_t0p5_80cube"]) / float(hk["r_rms_centroid_t0_80cube"])) < 1e-12
        and abs(float(hk["r_rms_centroid_spread_ratio"]) - pred_spread) < 2e-3
    ):
        return False

    bs = p32b["beam_splitter_lab_confrontation"]
    exp_bs = {
        "bs1_plus_bs2_recomb_pass", "bs1_plus_bs2_armb_blocked_pass",
        "bs1_only_10m_vs_48m_classical_mustfail", "compact_u1_plaquette_phase_2ev_photon",
    }
    if not _exact_keys(bs, exp_bs):
        return False
    rc = bs["bs1_plus_bs2_recomb_pass"]
    if not _exact_keys(rc, {"u_det1", "u_det2"}) or not all(_is_finite_real(rc[k]) for k in rc):
        return False
    if not (abs(float(rc["u_det1"]) - 1.0) < 1e-12 and 0.0 <= float(rc["u_det2"]) < 1e-12):
        return False
    bk = bs["bs1_plus_bs2_armb_blocked_pass"]
    if not _exact_keys(bk, {"u_blocked", "u_det1", "u_det2"}) or not all(_is_finite_real(bk[k]) for k in bk):
        return False
    if not (abs(float(bk["u_blocked"]) - 0.5) < 1e-12 and abs(float(bk["u_det1"]) - 0.25) < 1e-12 and abs(float(bk["u_det2"]) - 0.25) < 1e-12):
        return False
    mf = bs["bs1_only_10m_vs_48m_classical_mustfail"]
    exp_mf = {
        "t_arrive_10m_ns", "t_arrive_48m_ns", "gate_capture_frac_arm_a", "gate_capture_frac_arm_b",
        "unaligned_zero_delay_overlap",
        "u_arm_a", "u_arm_b",
        "helicity_frac_arm_a", "helicity_frac_arm_b", "g2_classical_min", "g2_classical_10pct_ripple",
        "jacques_2007_48m_alpha_exp", "jacques_2007_48m_alpha_err",
        "classical_matches_antibunching", "helicity_stays_integer",
    }
    if not _exact_keys(mf, exp_mf):
        return False
    if not (_is_bool(mf["classical_matches_antibunching"], False) and _is_bool(mf["helicity_stays_integer"], False)):
        return False
    if not all(_is_finite_real(mf[k]) for k in exp_mf - {"classical_matches_antibunching", "helicity_stays_integer"}):
        return False
    if not (
        abs(float(mf["t_arrive_10m_ns"]) - 10.0 / C_LIGHT * 1e9) < 1e-9
        and abs(float(mf["t_arrive_48m_ns"]) - 48.0 / C_LIGHT * 1e9) < 1e-9
        and 0.999 < float(mf["gate_capture_frac_arm_a"]) <= 1.0 + 1e-12
        and 0.999 < float(mf["gate_capture_frac_arm_b"]) <= 1.0 + 1e-12
        and 0.0 <= float(mf["unaligned_zero_delay_overlap"]) < 1e-30
        and abs(float(mf["u_arm_a"]) - 0.5) < 1e-12 and abs(float(mf["u_arm_b"]) - 0.5) < 1e-12
        and abs(float(mf["helicity_frac_arm_a"]) - 0.5) < 1e-12 and abs(float(mf["helicity_frac_arm_b"]) - 0.5) < 1e-12
        and abs(float(mf["g2_classical_min"]) - 1.0) < 1e-12 and 1.01 < float(mf["g2_classical_10pct_ripple"]) < 1.05
        and abs(float(mf["jacques_2007_48m_alpha_exp"]) - JACQUES_2007_ALPHA) < 1e-12
        and abs(float(mf["jacques_2007_48m_alpha_err"]) - JACQUES_2007_ERR) < 1e-12
    ):
        return False

    cu = bs["compact_u1_plaquette_phase_2ev_photon"]
    if not _exact_keys(cu, {"lambda_m", "e_field_v_per_m", "theta_plaquette_rad", "wilson_cos_nonlinearity_rel"}):
        return False
    if not all(_is_finite_real(cu[k]) for k in cu):
        return False
    lam_exp = HBAR_SI * 2.0 * math.pi * C_LIGHT / (2.0 * EV_J)
    ef_exp = math.sqrt((2.0 * EV_J) / (EPS0_SI * (1.0e-6) ** 3))
    a_exp = (HBAR_C_MEV_FM * 1.0e-15) / (LAM_GRAIN_GEV * 1.0e3)
    gr_exp = math.sqrt((1.0 / ALPHA_EM) / INV_ALPHA_BARE_P31_N6)
    th_exp = gr_exp * (EV_J * ef_exp * a_exp * a_exp) / (HBAR_SI * C_LIGHT)
    if not (
        abs(float(cu["lambda_m"]) - lam_exp) / lam_exp < 1e-10
        and abs(float(cu["e_field_v_per_m"]) - ef_exp) / ef_exp < 1e-10
        and abs(float(cu["theta_plaquette_rad"]) - th_exp) / th_exp < 1e-10
        and abs(float(cu["wilson_cos_nonlinearity_rel"]) - (th_exp ** 2) / 12.0) / ((th_exp ** 2) / 12.0) < 1e-9
    ):
        return False

    lb = p32b["light_bullet_kill_wall"]
    exp_lb = {
        "townes_bvp", "single_photon_power_10cyc_w", "n2_required_townes_m2_w",
        "n2_qed_eh_headon_ort_m2_w", "n2_qed_eh_headon_par_m2_w", "n2_planck_bi_headon_m2_w",
        "pvlas_kcm_meas_t2", "pvlas_kcm_err_t2", "pvlas_kcm_95cl_t2",
        "n2_pvlas_mag_biref_95cl_equiv_m2_w",
        "log10_shortfall_vs_qed_headon", "log10_shortfall_vs_planck_bi_headon",
        "log10_shortfall_vs_pvlas_95cl_aniso_equiv",
    }
    if not _exact_keys(lb, exp_lb):
        return False
    tw = lb["townes_bvp"]
    exp_tw = {"bvp_success", "u0_center", "i_townes_rmax14", "i_townes_rmax18", "r_end_rmax18", "u_end_rmax18", "box_conv_rel", "max_offknot_ode_resid"}
    if not _exact_keys(tw, exp_tw) or not _is_bool(tw["bvp_success"], True):
        return False
    if not all(_is_finite_real(tw[k]) for k in exp_tw - {"bvp_success"}):
        return False
    i14, i18 = float(tw["i_townes_rmax14"]), float(tw["i_townes_rmax18"])
    if not (
        abs(float(tw["u0_center"]) - 2.20620086) < 1e-5
        and i14 > 0.0 and i18 > 0.0
        and abs(i18 - 1.8622555) < 5e-5
        and abs(float(tw["box_conv_rel"]) - abs(i18 - i14) / i18) < 1e-12
        and 0.0 <= float(tw["box_conv_rel"]) < 1e-5
        and 17.5 <= float(tw["r_end_rmax18"]) <= 18.0 + 1e-12
        and 0.0 <= float(tw["u_end_rmax18"]) < 1e-4
        and 0.0 <= float(tw["max_offknot_ode_resid"]) < 1e-8
    ):
        return False
    if not all(_is_finite_real(lb[k]) for k in exp_lb - {"townes_bvp"}):
        return False

    p_exp = (2.0 * EV_J) / (10.0 * lam_exp / C_LIGHT)
    n2_req_exp = i18 * (lam_exp ** 2) / (4.0 * math.pi * p_exp)
    n2_qed_ort_exp = (56.0 * (ALPHA_EM ** 2) * (HBAR_SI ** 3)) / (45.0 * (M_E_KG ** 4) * (C_LIGHT ** 6))
    n2_qed_par_exp = n2_qed_ort_exp * (4.0 / 7.0)
    lam_gj = LAM_GRAIN_GEV * 1.0e9 * EV_J
    emax_exp = (lam_gj ** 2) / (EV_J * HBAR_SI * C_LIGHT * gr_exp)
    n2_bi_exp = 2.0 / (EPS0_SI * C_LIGHT * (emax_exp ** 2))
    n2_pv_exp = PVLAS_KCM_95CL_T2 / (EPS0_SI * (C_LIGHT ** 3))

    p_val = float(lb["single_photon_power_10cyc_w"])
    n2_req = float(lb["n2_required_townes_m2_w"])
    n2_qe = float(lb["n2_qed_eh_headon_ort_m2_w"])
    n2_qp = float(lb["n2_qed_eh_headon_par_m2_w"])
    n2_bi = float(lb["n2_planck_bi_headon_m2_w"])
    kcm_m = float(lb["pvlas_kcm_meas_t2"])
    kcm_e = float(lb["pvlas_kcm_err_t2"])
    kcm_95 = float(lb["pvlas_kcm_95cl_t2"])
    n2_pv = float(lb["n2_pvlas_mag_biref_95cl_equiv_m2_w"])
    if not (
        p_val > 0.0 and abs(p_val - p_exp) / p_exp < 1e-10
        and n2_req > 0.0 and abs(n2_req - n2_req_exp) / n2_req_exp < 1e-9
        and n2_qe > 0.0 and abs(n2_qe - n2_qed_ort_exp) / n2_qed_ort_exp < 1e-10
        and n2_qp > 0.0 and abs(n2_qp - n2_qed_par_exp) / n2_qed_par_exp < 1e-10
        and n2_bi > 0.0 and abs(n2_bi - n2_bi_exp) / n2_bi_exp < 1e-10
        and abs(kcm_m - PVLAS_KCM_MEAS_T2) / PVLAS_KCM_MEAS_T2 < 1e-12
        and abs(kcm_e - PVLAS_KCM_ERR_T2) / PVLAS_KCM_ERR_T2 < 1e-12
        and abs(kcm_95 - PVLAS_KCM_95CL_T2) / PVLAS_KCM_95CL_T2 < 1e-12
        and n2_pv > 0.0 and abs(n2_pv - n2_pv_exp) / n2_pv_exp < 1e-10
    ):
        return False
    ok_q, lq = _safe_log10_ratio(n2_req, n2_qe)
    ok_b, lb_v = _safe_log10_ratio(n2_req, n2_bi)
    ok_p, lp = _safe_log10_ratio(n2_req, n2_pv)
    if not (
        ok_q and ok_b and ok_p
        and abs(float(lb["log10_shortfall_vs_qed_headon"]) - lq) < 1e-9 and lq > 25.0
        and abs(float(lb["log10_shortfall_vs_planck_bi_headon"]) - lb_v) < 1e-9 and lb_v > 110.0
        and abs(float(lb["log10_shortfall_vs_pvlas_95cl_aniso_equiv"]) - lp) < 1e-9 and lp > 20.0
    ):
        return False
    return True


def _check_p32c(p32c: Any) -> bool:
    if not _exact_keys(p32c, {"passed", "sympy_p32c", "callan_harvey_live_5d_spectral_flow", "exposed_aw_live_birefringence", "kt4_pi0_anomaly_bridge"}):
        return False
    if not _is_bool(p32c["passed"], True):
        return False
    sym = p32c["sympy_p32c"]
    exp_sym = {
        "cs5_vanishes_flat_zero_mode", "cs5_aw_exposure_and_wall_vanishing_mode_exact",
        "cs5_callan_harvey_inflow_exact", "maxwell_background_admissible_exact",
        "exposed_aw_signed_birefringence_3rd_order_exact",
        "pi0_anomaly_and_bar_wiese_exact",
        "consistent_bdy_coeff_factor", "covariant_inflow_coeff_factor", "bardeen_zumino_ratio",
    }
    if not _exact_keys(sym, exp_sym):
        return False
    for k in (
        "cs5_vanishes_flat_zero_mode", "cs5_aw_exposure_and_wall_vanishing_mode_exact",
        "cs5_callan_harvey_inflow_exact", "maxwell_background_admissible_exact",
        "exposed_aw_signed_birefringence_3rd_order_exact",
        "pi0_anomaly_and_bar_wiese_exact",
    ):
        if not _is_bool(sym[k], True):
            return False
    if not (
        type(sym["consistent_bdy_coeff_factor"]) is int and sym["consistent_bdy_coeff_factor"] == -8
        and type(sym["covariant_inflow_coeff_factor"]) is int and sym["covariant_inflow_coeff_factor"] == -24
        and type(sym["bardeen_zumino_ratio"]) is int and sym["bardeen_zumino_ratio"] == 3
    ):
        return False

    fl = p32c["callan_harvey_live_5d_spectral_flow"]
    exp_fl = {
        "n_layers_slab", "maxwell_admissible_fields", "landau_degeneracy_check_nx12_nw6",
        "topological_geo3_1flux_B1_T25_pass", "topological_geo3_1flux_B1_adiabatic_T50",
        "topological_geo3_1flux_B2_pass", "null_ez0_control",
        "trivial_bulk_no_chiral_faces_mustfail",
    }
    if not _exact_keys(fl, exp_fl):
        return False
    if not (type(fl["n_layers_slab"]) is int and fl["n_layers_slab"] == 6):
        return False
    mf = fl["maxwell_admissible_fields"]
    if not _exact_keys(mf, {"sympy_landau_ramped_maxwell_verified", "flux_quanta_z_ramped"}):
        return False
    if not (_is_bool(mf["sympy_landau_ramped_maxwell_verified"], True) and _is_finite_real(mf["flux_quanta_z_ramped"]) and abs(float(mf["flux_quanta_z_ramped"]) - 1.0) < 1e-12):
        return False

    lll = fl["landau_degeneracy_check_nx12_nw6"]
    exp_lll = {
        "flux_quanta_tested", "plaquette_flux_measured", "n_zero_total",
        "n_left_face_chi_pos", "n_right_face_chi_neg", "min_abs_face_chirality",
        "next_landau_level_gaps",
    }
    if not _exact_keys(lll, exp_lll):
        return False
    fqt = lll["flux_quanta_tested"]
    pfm = lll["plaquette_flux_measured"]
    nzt = lll["n_zero_total"]
    nlc = lll["n_left_face_chi_pos"]
    nrc = lll["n_right_face_chi_neg"]
    mch = lll["min_abs_face_chirality"]
    nlg = lll["next_landau_level_gaps"]
    if not (
        isinstance(fqt, list) and len(fqt) == 3 and all(type(v) is int for v in fqt) and fqt == [1, 2, 3]
        and isinstance(nzt, list) and len(nzt) == 3 and all(type(v) is int for v in nzt) and nzt == [2, 4, 6]
        and isinstance(nlc, list) and len(nlc) == 3 and all(type(v) is int for v in nlc) and nlc == [1, 2, 3]
        and isinstance(nrc, list) and len(nrc) == 3 and all(type(v) is int for v in nrc) and nrc == [1, 2, 3]
        and isinstance(pfm, list) and len(pfm) == 3 and all(_is_finite_real(v) for v in pfm)
        and all(abs(float(p) - float(q)) < 1e-12 for p, q in zip(pfm, [1, 2, 3]))
        and isinstance(mch, list) and len(mch) == 3 and all(_is_finite_real(v) and 0.75 < float(v) <= 1.0 + 1e-12 for v in mch)
        and isinstance(nlg, list) and len(nlg) == 3 and all(_is_finite_real(v) and 0.20 < float(v) < 5.0 for v in nlg)
    ):
        return False

    exp_run = {
        "n_x", "n_w_layers", "n_mag_flux_quanta", "plaquette_flux_measured",
        "delta_q_L", "delta_q_R", "bulk_jw_posw_integral",
        "continuity_jw_vs_dqR_err", "total_5d_charge_cons_err", "face_chiral_separation",
    }
    int_keys = {"n_x", "n_w_layers", "n_mag_flux_quanta"}
    for key in (
        "topological_geo3_1flux_B1_T25_pass", "topological_geo3_1flux_B1_adiabatic_T50",
        "topological_geo3_1flux_B2_pass", "null_ez0_control", "trivial_bulk_no_chiral_faces_mustfail",
    ):
        r = fl[key]
        if not _exact_keys(r, exp_run):
            return False
        if not all(type(r[k]) is int for k in int_keys):
            return False
        if not all(_is_finite_real(r[k]) for k in exp_run - int_keys):
            return False
        if not (r["n_x"] in (6, 12) and r["n_w_layers"] == 6 and r["n_mag_flux_quanta"] in (1, 2)):
            return False
        if abs(float(r["plaquette_flux_measured"]) - float(r["n_mag_flux_quanta"])) >= 1e-12:
            return False
        if abs(float(r["continuity_jw_vs_dqR_err"]) - abs(float(r["bulk_jw_posw_integral"]) - float(r["delta_q_R"]))) > 1e-12:
            return False
        if abs(float(r["total_5d_charge_cons_err"]) - abs(float(r["delta_q_L"]) + float(r["delta_q_R"]))) > 1e-12:
            return False
        if not (0.0 <= float(r["continuity_jw_vs_dqR_err"]) < 1e-9 and 0.0 <= float(r["total_5d_charge_cons_err"]) < 1e-10 and 0.0 <= float(r["face_chiral_separation"]) <= 1.0 + 1e-12):
            return False

    t1 = fl["topological_geo3_1flux_B1_T25_pass"]
    t1s = fl["topological_geo3_1flux_B1_adiabatic_T50"]
    t2 = fl["topological_geo3_1flux_B2_pass"]
    nu = fl["null_ez0_control"]
    tr = fl["trivial_bulk_no_chiral_faces_mustfail"]
    if not (
        t1["n_x"] == 6 and t1["n_mag_flux_quanta"] == 1
        and abs(float(t1["delta_q_R"]) - 1.0) < 1e-2 and abs(float(t1["delta_q_L"]) + 1.0) < 1e-2
        and abs(float(t1["bulk_jw_posw_integral"]) - 1.0) < 1e-2 and float(t1["face_chiral_separation"]) > 0.98
        and t1s["n_x"] == 6 and t1s["n_mag_flux_quanta"] == 1
        and abs(float(t1s["delta_q_R"]) - 1.0) < 2.5e-3 and abs(float(t1s["delta_q_L"]) + 1.0) < 2.5e-3
        and abs(float(t1s["bulk_jw_posw_integral"]) - 1.0) < 2.5e-3
        and abs(float(t1s["delta_q_R"]) - 1.0) < 0.5 * abs(float(t1["delta_q_R"]) - 1.0)
        and float(t1s["face_chiral_separation"]) > 0.98
        and t2["n_x"] == 12 and t2["n_mag_flux_quanta"] == 2
        and abs(float(t2["delta_q_R"]) - 2.0) < 1e-2 and abs(float(t2["delta_q_L"]) + 2.0) < 1e-2
        and abs(float(t2["bulk_jw_posw_integral"]) - 2.0) < 1e-2 and float(t2["face_chiral_separation"]) > 0.90
        and nu["n_x"] == 6 and nu["n_mag_flux_quanta"] == 1
        and abs(float(nu["delta_q_R"])) < 1e-10 and abs(float(nu["delta_q_L"])) < 1e-10
        and abs(float(nu["bulk_jw_posw_integral"])) < 1e-10 and float(nu["continuity_jw_vs_dqR_err"]) < 1e-10
        and float(nu["face_chiral_separation"]) > 0.98
        and tr["n_x"] == 6 and tr["n_mag_flux_quanta"] == 1
        and abs(float(tr["delta_q_R"])) < 1e-2 and abs(float(tr["delta_q_L"])) < 1e-2
        and abs(float(tr["bulk_jw_posw_integral"])) < 1e-2 and float(tr["face_chiral_separation"]) < 0.05
    ):
        return False

    br = p32c["exposed_aw_live_birefringence"]
    exp_br = {
        "zero_ramp_control", "exposed_ramp_k1", "exposed_ramp_k2",
        "freq_independence_diff_rad", "planck_2020_biref_meas_deg",
        "planck_2020_biref_err_deg", "planck_2020_biref_meas_rad",
        "planck_2020_2sig_ref_g_delta_phi",
    }
    if not _exact_keys(br, exp_br):
        return False
    exp_sim = {
        "dop853_success", "k0", "delta_phi", "theta_sim_rad", "theta_pred_leading_rad", "theta_pred_wkb3_rad",
        "theta_abs_err_vs_leading", "theta_abs_err_vs_wkb3",
        "energy_rel_change", "work_balance_rel_err", "dop853_vs_rk4_rel_err",
    }
    s_r = 0.6
    norm_r = 1.0 / (math.sqrt(math.pi) * s_r * math.erf(3.0 / s_r))
    int_unit_pd3 = (norm_r ** 3) * math.sqrt(math.pi / 3.0) * s_r * math.erf(3.0 * math.sqrt(3.0) / s_r)
    for key in ("zero_ramp_control", "exposed_ramp_k1", "exposed_ramp_k2"):
        s = br[key]
        if not _exact_keys(s, exp_sim) or not _is_bool(s["dop853_success"], True):
            return False
        if not all(_is_finite_real(s[k]) for k in exp_sim - {"dop853_success"}):
            return False
        k0_v, dp_v = float(s["k0"]), float(s["delta_phi"])
        if not (0.5 < k0_v < 50.0 and abs(dp_v) <= 10.0 and 0.0 <= float(s["work_balance_rel_err"]) < 1e-10 and 0.0 <= float(s["dop853_vs_rk4_rel_err"]) < 1e-6):
            return False
        lead_exp = -0.5 * dp_v
        wkb3_exp = lead_exp - (dp_v ** 3) * int_unit_pd3 / (16.0 * k0_v * k0_v)
        if abs(float(s["theta_pred_leading_rad"]) - lead_exp) > 1e-12:
            return False
        if abs(float(s["theta_pred_wkb3_rad"]) - wkb3_exp) > 1e-11:
            return False
        if abs(float(s["theta_abs_err_vs_leading"]) - abs(float(s["theta_sim_rad"]) - float(s["theta_pred_leading_rad"]))) > 1e-12:
            return False
        if abs(float(s["theta_abs_err_vs_wkb3"]) - abs(float(s["theta_sim_rad"]) - float(s["theta_pred_wkb3_rad"]))) > 1e-12:
            return False
    s0, s1, s2 = br["zero_ramp_control"], br["exposed_ramp_k1"], br["exposed_ramp_k2"]
    if not (
        abs(float(s0["delta_phi"])) < 1e-15 and abs(float(s0["theta_sim_rad"])) < 1e-12
        and 0.0 <= float(s0["energy_rel_change"]) < 1e-11 and float(s0["work_balance_rel_err"]) < 1e-11
        and abs(float(s1["delta_phi"]) - 0.6) < 1e-12 and abs(float(s2["delta_phi"]) - 0.6) < 1e-12
        and 0.0 <= float(s1["energy_rel_change"]) < 1e-3 and 0.0 <= float(s2["energy_rel_change"]) < 1e-3
        and float(s2["k0"]) > float(s1["k0"]) * 1.2
        and float(s1["theta_abs_err_vs_leading"]) < 2e-3 and float(s1["theta_abs_err_vs_wkb3"]) < 2e-4
        and float(s2["theta_abs_err_vs_leading"]) < 1e-3 and float(s2["theta_abs_err_vs_wkb3"]) < 1e-4
        and float(s1["theta_sim_rad"]) < float(s2["theta_sim_rad"]) < float(s1["theta_pred_leading_rad"])
        and _is_finite_real(br["freq_independence_diff_rad"])
        and abs(float(br["freq_independence_diff_rad"]) - abs(float(s1["theta_sim_rad"]) - float(s2["theta_sim_rad"]))) < 1e-12
        and float(br["freq_independence_diff_rad"]) < 2e-3
        and _is_finite_real(br["planck_2020_biref_meas_deg"]) and abs(float(br["planck_2020_biref_meas_deg"]) - PLANCK_BIREF_MEAS_DEG) < 1e-12
        and _is_finite_real(br["planck_2020_biref_err_deg"]) and abs(float(br["planck_2020_biref_err_deg"]) - PLANCK_BIREF_ERR_DEG) < 1e-12
        and _is_finite_real(br["planck_2020_biref_meas_rad"]) and abs(float(br["planck_2020_biref_meas_rad"]) - math.radians(PLANCK_BIREF_MEAS_DEG)) < 1e-12
        and _is_finite_real(br["planck_2020_2sig_ref_g_delta_phi"]) and abs(float(br["planck_2020_2sig_ref_g_delta_phi"]) - 2.0 * math.radians(PLANCK_BIREF_MEAS_DEG + 2.0 * PLANCK_BIREF_ERR_DEG)) < 1e-12
    ):
        return False

    pi0 = p32c["kt4_pi0_anomaly_bridge"]
    if not _exact_keys(pi0, {"exp_gamma_ev", "exp_err_ev", "nc_3_pass", "nc_1_fixed_charges_mustfail", "nc_2_fixed_charges_mustfail", "bar_wiese_anomaly_shifted_control"}):
        return False
    if not (_is_finite_real(pi0["exp_gamma_ev"]) and abs(float(pi0["exp_gamma_ev"]) - GAMMA_PI0_EXP_EV) < 1e-12 and _is_finite_real(pi0["exp_err_ev"]) and abs(float(pi0["exp_err_ev"]) - GAMMA_PI0_EXP_ERR_EV) < 1e-12):
        return False
    n3, n1, n2, bw = pi0["nc_3_pass"], pi0["nc_1_fixed_charges_mustfail"], pi0["nc_2_fixed_charges_mustfail"], pi0["bar_wiese_anomaly_shifted_control"]
    if not (_exact_keys(n3, {"gamma_ev", "rel_err_vs_exp", "z_score_vs_exp"}) and all(_is_finite_real(n3[k]) for k in n3)):
        return False
    if not (_exact_keys(n1, {"gamma_ev", "factor_below_exp", "z_score_vs_exp"}) and all(_is_finite_real(n1[k]) for k in n1)):
        return False
    if not (_exact_keys(n2, {"gamma_ev", "factor_below_exp", "z_score_vs_exp"}) and all(_is_finite_real(n2[k]) for k in n2)):
        return False
    if not (_exact_keys(bw, {"gamma_nc1_shifted_ev", "gamma_nc5_shifted_ev", "max_diff_vs_nc3_ev"}) and all(_is_finite_real(bw[k]) for k in bw)):
        return False
    w3_exp = (ALPHA_EM ** 2 * (M_PI0_MEV ** 3) / (64.0 * (math.pi ** 3) * (F_PI_MEV ** 2))) * 1.0e6
    w3, w1, w2 = float(n3["gamma_ev"]), float(n1["gamma_ev"]), float(n2["gamma_ev"])
    if not (
        abs(w3 - w3_exp) / w3_exp < 1e-10
        and abs(w1 - w3_exp / 9.0) / (w3_exp / 9.0) < 1e-10
        and abs(w2 - 4.0 * w3_exp / 9.0) / (4.0 * w3_exp / 9.0) < 1e-10
        and abs(float(n3["rel_err_vs_exp"]) - abs(w3 - GAMMA_PI0_EXP_EV) / GAMMA_PI0_EXP_EV) < 1e-12
        and abs(float(n3["z_score_vs_exp"]) - (w3 - GAMMA_PI0_EXP_EV) / GAMMA_PI0_EXP_ERR_EV) < 1e-12
        and abs(float(n1["factor_below_exp"]) - GAMMA_PI0_EXP_EV / w1) < 1e-10
        and abs(float(n1["z_score_vs_exp"]) - (w1 - GAMMA_PI0_EXP_EV) / GAMMA_PI0_EXP_ERR_EV) < 1e-10
        and abs(float(n2["factor_below_exp"]) - GAMMA_PI0_EXP_EV / w2) < 1e-10
        and abs(float(n2["z_score_vs_exp"]) - (w2 - GAMMA_PI0_EXP_EV) / GAMMA_PI0_EXP_ERR_EV) < 1e-10
        and abs(float(bw["gamma_nc1_shifted_ev"]) - w3) < 1e-12
        and abs(float(bw["gamma_nc5_shifted_ev"]) - w3) < 1e-12
        and abs(float(bw["max_diff_vs_nc3_ev"]) - max(abs(float(bw["gamma_nc1_shifted_ev"]) - w3), abs(float(bw["gamma_nc5_shifted_ev"]) - w3))) < 1e-12
    ):
        return False
    return True


def validate_results(p32a: Any, p32b: Any, p32c: Any) -> bool:
    if not _check_p32a(p32a):
        return False
    if not _check_p32b(p32b):
        return False
    if not _check_p32c(p32c):
        return False
    return True


def evaluate_record_valid(record: Any) -> bool:
    exp_rec = {
        "probe_version", "script_sha256", "elapsed_seconds", "warnings_count",
        "all_modules_executed_ok", "n_passed", "n_total", "run_valid", "modules",
    }
    if not _exact_keys(record, exp_rec):
        return False
    if record.get("probe_version") != PROBE_VERSION:
        return False
    sha = record.get("script_sha256")
    if not (isinstance(sha, str) and re.fullmatch(r"[0-9a-f]{64}", sha) is not None and sha == compute_script_sha256()):
        return False
    ok_el, el_v = _to_finite_float(record["elapsed_seconds"])
    if not (ok_el and el_v >= 0.0):
        return False
    if not (type(record["warnings_count"]) is int and record["warnings_count"] == 0):
        return False
    if not _is_bool(record["all_modules_executed_ok"], True):
        return False
    if not (type(record["n_passed"]) is int and record["n_passed"] == 3):
        return False
    if not (type(record["n_total"]) is int and record["n_total"] == 3):
        return False
    if not _is_bool(record["run_valid"], True):
        return False
    mods = record["modules"]
    if not _exact_keys(mods, {"P32A", "P32B", "P32C"}):
        return False
    return validate_results(mods["P32A"], mods["P32B"], mods["P32C"])


def format_stdout_summary(record: Dict[str, Any]) -> str:
    a, b, c = record["modules"]["P32A"], record["modules"]["P32B"], record["modules"]["P32C"]
    x = a["slab_4d_to_3d_crossover"]
    rc = a["structured_photon_race"]
    bs, gv, lr = rc["exact_bessel_m1_sigma1_j1zero4"], rc["giovannini_2015_benchmark"], rc["live_3d_maxwell_race"]
    hk = b["hopfion_live_knot"]
    sp_b = b["beam_splitter_lab_confrontation"]
    lb = b["light_bullet_kill_wall"]
    fl = c["callan_harvey_live_5d_spectral_flow"]
    br = c["exposed_aw_live_birefringence"]
    pi0 = c["kt4_pi0_anomaly_bridge"]

    lines: List[str] = [
        "=== PROBE 32 (STAGE 3 — 5D BRANE-PHOTON PROPAGATION & CALLAN-HARVEY BRIDGE TO KT-4, v4) ===",
        f"version={record['probe_version']} | sha256={record['script_sha256'][:16]} | warnings={record['warnings_count']} | "
        f"passed={record['n_passed']}/{record['n_total']} | all_exec_ok={record['all_modules_executed_ok']} | run_valid={record['run_valid']}",
        "Scope: first-principles 5D N=6 crystal-slab Maxwell + Callan-Harvey CS + live 4-comp 5D magnetic domain-wall spectral flow on N_w=6 + Born-Infeld/QED nonlinearity tests. Open: single-click indivisibility & 18 km Bell entanglement (Open Pillar Q), non-Abelian 5D SU(2)/SU(3) MC & pion/f_pi origin (KT-4), dynamical Volovik q (KT-5), & link origin/G/0PN free fall (KT-6).",
        "",
        f"[P32A] PASS={a['passed']} | 5D Slab 1/r^2->1/r Crossover (SymPy 4/4={all(a['sympy_p32a'].values())}, img_err={x['image_sum_vs_coth_max_rel_err']:.1e}, kk_err={x['kk_sum_vs_coth_max_rel_err']:.1e}): 3C Neumann midpoint slope short={x['continuum_3c_neumann_midpoint_pass']['slope_short_4d_regime']:+.4f} -> cross={x['continuum_3c_neumann_midpoint_pass']['slope_crossover_regime']:+.4f} -> long={x['continuum_3c_neumann_midpoint_pass']['slope_long_3d_regime']:+.6f} (disc N=6 G22 uv={x['discrete_n6_slab_pass']['g22_uv_completeness_slope_r1e4']:+.3f}, kk={x['discrete_n6_slab_pass']['g22_kk_decay_slope_r0p35_to_0p70']:+.3f}, long={x['discrete_n6_slab_pass']['g22_slope_long_3d_regime']:+.6f}; G05 long={x['discrete_n6_slab_pass']['g05_crossface_slope_long_3d']:+.6f}) vs MUST-FAIL Unconfined 4D ({x['unconfined_4d_bulk_mustfail']['slope_long']:+.4f}) & Broken Dirichlet Higgs (ratio@5H0={x['broken_dirichlet_higgs_midpoint_mustfail']['ratio_to_3d_coulomb_at_5h0']:.2e})",
        f"  Structured Corkscrew Photon: Bessel(kp/w={bs['k_perp_over_omega']:.2f}, j14={bs['aperture_kperp_R']:.3f}) vz_avg={bs['vz_beam_avg_num']:.6f} (exact {bs['vg_analytic_kz_over_omega']:.6f}), max|v_E|={bs['max_poynting_speed_num']:.6f}<=1, max_int|v_phi|={bs['max_abs_interior_vphi_num']:.4f}, Jz/U={bs['jz_over_u_at_j1zero4_num']:.6f} (exact {bs['jz_over_u_at_j1zero4_exact']:.6f}); Giovannini Fig.3 (kp/k=4.5e-3, 0.8m) fixed-det={gv['published_fixed_det_delay_um']:.2f} um (exp {gv['published_exp_delay_um']:.1f}+-{gv['published_exp_err_um']:.1f} um; 4mrad/1m={gv['cone_4mrad_1m_fixed_det_delay_um']:.5f} um) | Live 3D FFT Race (t=3.2): ref_v={lr['ref_v_live']:.6f} vs focused_v={lr['focused_v_live']:.6f} (pred {lr['focused_spectral_vg_pred']:.6f}, lag={lr['focused_lag_behind_ref']:+.4f}, max|v_E|={lr['focused_max_poynting_speed_tT']:.6f}, rim_vphi={lr['focused_max_abs_rim_vphi_tT']:.4f}, Jz/(U<1/w>)={lr['focused_classical_jz_over_u_inv_omega_ratio_tT']:.4f}, spread={lr['focused_diffraction_growth_ratio']:.3f}x, same-packet RK4@t=0.6 err={lr['rk4_same_headline_packet_t0p6_l2_rel_err']:.2e})",
        "",
        f"[P32B] PASS={b['passed']} | Live Ranada Hopfion (SymPy 3/3={all(b['sympy_p32b'].values())}, cert={hk['traces_certified']}): Gauss Lk(t=0)={hk['gauss_link_t0']:+.5f}, Lk(t=0.5 advected)={hk['gauss_link_t0p5_advected']:+.5f} (unlinked={hk['gauss_link_unlinked_ctrl']:+.2e}, close={hk['max_loop_closure_err']:.1e}) | FFT core_err L16 48^3={hk['core_l2_err_48cube_l16']:.2e} -> L16 64^3={hk['core_l2_err_64cube_l16_fixed_box']:.2e} -> L20 80^3={hk['core_l2_err_80cube_l20_fixed_dx']:.2e}, dU/U={hk['energy_80cube_rel_err']:.1e}, dH/H={hk['helicity_80cube_rel_err']:.1e}, max|v_E|={hk['max_poynting_speed_t0p5']:.6f}, R_rms_cent spread={hk['r_rms_centroid_spread_ratio']:.4f}x (exact {hk['r_rms_centroid_analytic_pred']:.4f}x)",
        f"  Lab Confrontation: BS1+BS2 PASS ({sp_b['bs1_plus_bs2_recomb_pass']['u_det1']:.4f}/{sp_b['bs1_plus_bs2_recomb_pass']['u_det2']:.4f}; blocked {sp_b['bs1_plus_bs2_armb_blocked_pass']['u_blocked']:.2f}->{sp_b['bs1_plus_bs2_armb_blocked_pass']['u_det1']:.2f}/{sp_b['bs1_plus_bs2_armb_blocked_pass']['u_det2']:.2f}) | BS1-ONLY 10m({sp_b['bs1_only_10m_vs_48m_classical_mustfail']['t_arrive_10m_ns']:.1f}ns) vs 48m({sp_b['bs1_only_10m_vs_48m_classical_mustfail']['t_arrive_48m_ns']:.1f}ns, gateA/B={sp_b['bs1_only_10m_vs_48m_classical_mustfail']['gate_capture_frac_arm_a']:.6f}/{sp_b['bs1_only_10m_vs_48m_classical_mustfail']['gate_capture_frac_arm_b']:.6f}) CLASSICAL MUST-FAIL: U=(0.50,0.50), H_frac=(0.50,0.50), g2_cl_min={sp_b['bs1_only_10m_vs_48m_classical_mustfail']['g2_classical_min']:.2f} (10%-ripple {sp_b['bs1_only_10m_vs_48m_classical_mustfail']['g2_classical_10pct_ripple']:.3f}) vs Jacques 2007 {sp_b['bs1_only_10m_vs_48m_classical_mustfail']['jacques_2007_48m_alpha_exp']:.2f}+-{sp_b['bs1_only_10m_vs_48m_classical_mustfail']['jacques_2007_48m_alpha_err']:.2f} (2eV plaq_theta={sp_b['compact_u1_plaquette_phase_2ev_photon']['theta_plaquette_rad']:.2e}) | Light-Bullet Kill (Townes I={lb['townes_bvp']['i_townes_rmax18']:.6f}, res={lb['townes_bvp']['max_offknot_ode_resid']:.1e}): n2_req={lb['n2_required_townes_m2_w']:.2e} shortfall = 10^{lb['log10_shortfall_vs_qed_headon']:.1f} (QED EH head-on), 10^{lb['log10_shortfall_vs_planck_bi_headon']:.1f} (Planck BI head-on), 10^{lb['log10_shortfall_vs_pvlas_95cl_aniso_equiv']:.1f} (PVLAS 95%CL aniso equiv)",
        "",
        f"[P32C] PASS={c['passed']} | 5D Callan-Harvey Twist (SymPy 6/6={all(c['sympy_p32c'][k] for k in ('cs5_vanishes_flat_zero_mode','cs5_aw_exposure_and_wall_vanishing_mode_exact','cs5_callan_harvey_inflow_exact','maxwell_background_admissible_exact','exposed_aw_signed_birefringence_3rd_order_exact','pi0_anomaly_and_bar_wiese_exact'))}, bdy={c['sympy_p32c']['consistent_bdy_coeff_factor']}/inflow={c['sympy_p32c']['covariant_inflow_coeff_factor']}/BZ={c['sympy_p32c']['bardeen_zumino_ratio']}x): Live 4-Comp 5D Magnetic Slab (N_w={fl['n_layers_slab']}, L/R chiral LLL={fl['landau_degeneracy_check_nx12_nw6']['n_left_face_chi_pos']}/{fl['landau_degeneracy_check_nx12_nw6']['n_right_face_chi_neg']}): B1(T25) dQ_R={fl['topological_geo3_1flux_B1_T25_pass']['delta_q_R']:+.5f}, Jw(+w)={fl['topological_geo3_1flux_B1_T25_pass']['bulk_jw_posw_integral']:+.5f} (cont={fl['topological_geo3_1flux_B1_T25_pass']['continuity_jw_vs_dqR_err']:.1e}, T50={fl['topological_geo3_1flux_B1_adiabatic_T50']['delta_q_R']:+.5f}), B2(NPhi=2) dQ_R={fl['topological_geo3_1flux_B2_pass']['delta_q_R']:+.5f} vs Null E_z=0 ({fl['null_ez0_control']['delta_q_R']:+.1e}) & Trivial Bulk MUST-FAIL ({fl['trivial_bulk_no_chiral_faces_mustfail']['delta_q_R']:+.4f}, sep={fl['trivial_bulk_no_chiral_faces_mustfail']['face_chiral_separation']:.3f})",
        f"  Exposed Prep-A A_w Birefringence (all DOP853/RK4/work-bal, 3rd-order WKB): zero={br['zero_ramp_control']['theta_sim_rad']:+.1e} (dU/U={br['zero_ramp_control']['energy_rel_change']:.1e}, RK4={br['zero_ramp_control']['dop853_vs_rk4_rel_err']:.1e}) | ramp(dPhi=0.6) k1={br['exposed_ramp_k1']['theta_sim_rad']:+.5f} (wkb3={br['exposed_ramp_k1']['theta_pred_wkb3_rad']:+.5f}, Wbal={br['exposed_ramp_k1']['work_balance_rel_err']:.1e}, RK4={br['exposed_ramp_k1']['dop853_vs_rk4_rel_err']:.1e}) / k2={br['exposed_ramp_k2']['theta_sim_rad']:+.5f} (wkb3={br['exposed_ramp_k2']['theta_pred_wkb3_rad']:+.5f}, Wbal={br['exposed_ramp_k2']['work_balance_rel_err']:.1e}, RK4={br['exposed_ramp_k2']['dop853_vs_rk4_rel_err']:.1e}) vs leading {br['exposed_ramp_k1']['theta_pred_leading_rad']:+.5f} (Planck 2020 {br['planck_2020_biref_meas_deg']:.2f}+-{br['planck_2020_biref_err_deg']:.2f} deg) | KT-4 pi0->gg Bridge (exp {pi0['exp_gamma_ev']:.2f}+-{pi0['exp_err_ev']:.2f} eV): Nc=3 PASS {pi0['nc_3_pass']['gamma_ev']:.3f} eV ({pi0['nc_3_pass']['rel_err_vs_exp']*100:.2f}%) vs fixed-Q MUST-FAIL Nc=1 ({pi0['nc_1_fixed_charges_mustfail']['gamma_ev']:.3f} eV, {pi0['nc_1_fixed_charges_mustfail']['factor_below_exp']:.1f}x low) & Bar-Wiese shifted-Q ctrl ({pi0['bar_wiese_anomaly_shifted_control']['gamma_nc1_shifted_ev']:.3f} eV, diff={pi0['bar_wiese_anomaly_shifted_control']['max_diff_vs_nc3_ev']:.1e})",
    ]
    return "\n".join(lines) + "\n"


def main() -> int:
    t0 = time.perf_counter()
    with warnings.catch_warnings(record=True) as caught_warnings:
        warnings.simplefilter("always")
        p32a = run_p32a()
        p32b = run_p32b()
        p32c = run_p32c()
        valid_modules = bool(validate_results(p32a, p32b, p32c))
        elapsed = time.perf_counter() - t0
        n_passed = sum(1 for m in (p32a, p32b, p32c) if m.get("passed") is True)
        record: Dict[str, Any] = {
            "probe_version": PROBE_VERSION,
            "script_sha256": compute_script_sha256(),
            "elapsed_seconds": float(elapsed),
            "warnings_count": int(len(caught_warnings)),
            "all_modules_executed_ok": True,
            "n_passed": int(n_passed),
            "n_total": 3,
            "run_valid": False,
            "modules": {
                "P32A": p32a,
                "P32B": p32b,
                "P32C": p32c,
            },
        }
        record["run_valid"] = bool(valid_modules and len(caught_warnings) == 0)
        if not evaluate_record_valid(record):
            record["run_valid"] = False
        if len(caught_warnings) != record["warnings_count"]:
            record["warnings_count"] = int(len(caught_warnings))
            record["run_valid"] = False

    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    RESULTS_JSON.write_text(json.dumps(record, indent=2) + "\n", encoding="utf-8")
    summary = format_stdout_summary(record)
    STDOUT_TXT.write_text(summary, encoding="utf-8")
    print(summary, end="")
    return 0 if record["run_valid"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
