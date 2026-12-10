#!/usr/bin/env python3
"""
Probe 17: Picture-2 Rest-Frame Brane & Near-Incompressible 4D Bulk Stress Test
(Origin-A omega^3 Zero-Point Hum, Recoil-Inclusive Subluminal vs Superluminal Dispersion,
CPS Rest-Frame Speed-Splitting & Escape Lever 1, Gauge-Invariant Pauli-Villars Photon
Vacuum-Polarization Backdoor, and 4+1D Bulk Dynamic Inertial Loading + Acoustic Gate).

Deterministic, 0 AST Assert nodes, 0 script-level RNG.

Modules:
  P17A: Origin-A omega^3 zero-point hum (Einstein-Hopf drag) & grain-scale dispersion gate:
        (1) Exact symbolic all-orders Lorentz transformation of nondispersive massless specific intensity
            I'(w', mu) = I(gamma w'(1 + beta mu)) / (gamma (1 + beta mu))^3, proving:
            - Origin-A omega^3 hum (I ~ w^3): I'(w', mu) == I(w') IDENTICALLY for all beta in (-1, 1)
              (exact zero spectral incident momentum flux P_x(w') == 0 at constant velocity; note the
              frequency-integrated energy of an unbounded omega^3 spectrum diverges, and a force requires
              a body absorption/scattering response).
            - Leading O(beta) incident momentum flux P_x = -[rho(w') - (w'/3) d(rho)/dw'] beta:
              strictly positive drag coefficient D[rho] = rho - (w/3) rho' for Rayleigh-Jeans thermal
              buffeting (+rho/3 > 0) and Planck blackbody (x^4 e^x / (3(e^x - 1)^2) > 0), zero for omega^3.
            - Sharp rest-frame cutoff w <= w_max (for beta >= 0): exact zero spectral incident momentum flux
              outside the open Doppler window (w_low, w_high) = w_max * (sqrt((1-beta)/(1+beta)),
              sqrt((1+beta)/(1-beta))), zero at both endpoints and at beta = 0, and strictly negative flux
              inside it (a force on a body also requires its absorption/scattering response). Cancellation-free
              LHC Planck incident-flux onset w_low = M_Pl / (gamma * (1 + beta)) = 8.721e14 GeV.
        (2) Subluminal crystal lattice eps(q) = 2 E_grain sin(q / (2 E_grain)) on q in (0, pi E_grain]:
            - Classical (recoil-free) Brillouin-edge phase-speed criterion: v_edge = (2/pi) c = 0.636620 c
              (SR electron at v_edge has energy 0.6626 MeV, distinct from a quantum recoil threshold
              because an edge photon costs 2 E_grain).
            - Exact scale-invariant quantum recoil-inclusive Cherenkov threshold E(p) = E(p - q) + eps(q)
              solved in 120-digit mpmath arithmetic across three branches: endpoint u = pi/2 for
              r = m / E_grain >= pi^2/4 - 1, exact small-r expansion p_th / sqrt(m E_grain) =
              3 - (7/30) r - (79/4200) r^2 - (23/6000) r^3 for r < 1e-35, and 120-digit bisection on
              m / E_grain = (u^2 - sin^2 u) / (1 - u cot u) for intermediate r, rounded once to IEEE-754
              binary64 via exact dyadic Fraction conversion. At E_grain = M_Pl: electron p_th = 2.370e8 GeV
              (237 PeV; MeV electrons and 7 TeV LHC protons do NOT emit), proton p_th = 1.015e10 GeV
              (below a 1e11 GeV UHECR proton benchmark under SR dispersion and ordinary momentum conservation).
        (3) Superluminal Bogoliubov condensate w_sup(k) = c k sqrt(1 + a^2 k^2): v_ph(k) > c for all k > 0
            (exact zero ordinary sub-c Cherenkov emission), bounded instead by vacuum photon pair decay
            gamma -> e+ e- (conditional on SR electrons and prompt above-threshold decay E > E_th, as
            equality E = E_th has zero pair phase space): E_th^2 = 2 m_e E_grain + 4 m_e^2; nominal
            LHAASO 1.4 PeV photon survival yields E_grain >= 1.918e15 GeV (a <= 1.029e-31 m),
            cleared by Planck stiffness M_Pl (threshold 111.7 PeV).

  P17B: CPS rest-frame speed-splitting test -- Pointlike kill vs Escape Lever 1 (Lorentz-contracted core R_core >> a):
        (1) Moving-charge EM self-action L_self(v) inside a fixed rest-frame sphere cutoff |k| <= 1/a:
            - Pointlike charge (F = 1): exact symbolic L(beta)/L(0) = (1 - beta^2) artanh(beta) / beta
              = 1 - (2/3) beta^2 + ... vs SR sqrt(1 - beta^2) = 1 - (1/2) beta^2 -> permanent a-independent
              +1/3 kinetic-vs-rest mismatch.
            - Escape Lever 1 (Lorentz-contracted dipole core F(q) = (1 + q^2 R_core^2)^(-1), lambda = R_core/a >> 1):
              exact symbolic + cancellation-free finite-beta quadrature (beta = 1e-3) proof that EM self-action
              mismatch drops as lambda G'(lambda) / (3 G(lambda)) ~ (4 / (3 pi)) (a / R_core)^3 (verified across
              lambda in {10, 100, 1000}; yields 4.244e-46 for the EM-only benchmark R_core = 1e-20 m, a = 1e-35 m;
              nuclear-clock constraints additionally require a composite-body observable).
        (2) Quantum 1-loop Euclidean Yukawa fermion speed shift Delta c_f / c = Z_z^f - Z_4^f
            (positive covariant wavefunction renormalization Z_psi = +g^2/(32 pi^2) ln(Lambda^2/m^2) > 0)
            coupled to a superluminal Bogoliubov boson w_b(r) = r sqrt(1 + a^2 r^2), distinguishing direct
            massive integration from cylinder-surface subtraction:
            - At a = 0, m > 0: the angular average of the difference integrand vanishes on every O(4) sphere,
              while integrating k_4 first over the 3D spatial cylinder leaves a finite surface term +1 / (48 pi^2).
            - At a > 0, m > 0: the difference integral converges ABSOLUTELY, so direct massive integration
              under BOTH a common O(4) spherical cutoff and k_4-first integration yields the same m a -> 0+ limits:
              * Relativistic Dirac + Bogoliubov scalar: +1 / (24 pi^2) = +4.2217e-3 (a-independent).
              * Both Bogoliubov (Dirac S_f^-1 = i k4 g4 + i k_j sqrt(1 + a^2 r^2) g_j + m and scalar):
                +(7 - 6 ln 2) / (96 pi^2) = +2.9986e-3 (a-independent).
            - Explicitly subtracting the a = 0 k_4-first cylinder surface term +1 / (48 pi^2) (equivalently,
              setting m = 0 before k_4 integration or adding a finite -g^2 / (48 pi^2) Lorentz counterterm)
              reduces both limits by 1 / (48 pi^2) to +1 / (48 pi^2) = +2.1109e-3 and
              +(5 - 6 ln 2) / (96 pi^2) = +8.8774e-4 respectively (all four verified by direct massive
              quadrature at m a = 1e-4).
            - Escape Lever 1 (massless / m R_core -> 0 loop preparation with 4D covariant loop weight
              F(k_E^2 R_core^2) = (1 + k_E^2 R_core^2)^(-2) and exact shell-by-shell a = 0 subtraction):
              analytic K-reduction to 1D integral proves pure quadratic leading behavior
              +(5 / (384 pi^2)) (a / R_core)^2 (no leading log; verified across a/R_core in {1e-1, 1e-2, 1e-3}).

  P17C: Photon vacuum-polarization backdoor check (4D minimally coupled scalar-QED transverse Pi^{xx}(q_4, q_z)):
        Full 4D minimal coupling D_4 = d_4 - i e A_4, D_i = d_i - i e A_i evaluated on transverse A_x(q_4, q_z)
        (temporal gauge A_4 = 0, q_x = q_y = 0, so q_4 Pi_{4x} + q_z Pi_{zx} = 0 identically by x-parity):
        (1) Exact algebraic minimal-coupling identities: Pi_{xx}(0, 0) == d/dk_x[2 k_x w2p / D_0], positive
            covariant charge screening Z_4 = +e^2/(48 pi^2) ln(Lambda^2/m^2) > 0, and exact O(4) shell zero at a = 0.
        (2) Regulator-artifact warning (sharp 3D spatial cylinder r <= Lambda at a = 0, single species m > 0,
            symmetric midpoint routing k - q/2 and k + q/2):
            exact symbolic proof that the sharp spatial cylinder breaks gauge invariance with photon mass
            Pi_{xx}(0,0; Lambda)/e^2 = Lambda^3 / (6 pi^2 sqrt(Lambda^2 + m^2)) > 0 and midpoint-routed
            finite-cutoff speed shift (1 / (240 pi^2)) (Lambda / sqrt(Lambda^2 + m^2))^5 -> +1 / (240 pi^2)
            (routing-dependent regulator artifact that vanishes identically in the continuum under PV at a = 0).
        (3) IR-prescription diagnostic for Bogoliubov Lifshitz z = 2 (a > 0, single species r <= 1/a):
            exact symbolic large-r tails r^2 Z_4 ~ +2 pi / (3 a r^2) (UV-finite) and r^2 Z_z ~ +2 pi a / 15
            (linearly UV-divergent), exact massless-first closed form (521 sqrt(2) - 824) / (5760 pi^2), and
            massive-then-(m a -> 0+) shift larger by exactly +1 / (240 pi^2) (verified at m a = 1e-4).
        (4) Gauge-invariant 2-ghost Pauli-Villars completion (c_0=+1 m_0=m, c_1=-2 m_1=M_PV, c_2=+1
            m_2=sqrt(2 M_PV^2 - m^2); sum c_j = 0, sum c_j M_j^2 = 0):
            - Continuum regulated massless photon: finite-Lambda mass tails decay asymptotically as
              Pi_{xx}^PV(0,0; Lambda)/e^2 ~ (M^2 - m^2)^2 / (8 pi^2 Lambda^2) + O(Lambda^-4) -> 0 at a = 0 and
              ~ (M^2 - m^2)^2 / (4 pi^2 a^3 Lambda^5) + O(Lambda^-7) -> 0 at a > 0 (exact zero in Lambda -> oo).
            - Relativistic continuum benchmark a = 0: Delta(c_gamma^2)^PV / e^2 == 0 (verified to < 1e-17).
            - Pointlike charged sea past grain scale (M_PV a >> 1): genuine finite-PV photon backdoor whose
              exact rescaled Lifshitz integral gives leading asymptotic Delta(c_gamma^2)^PV / e^2 ~
              +5.800e-3 * sqrt(M_PV * a), i.e., delta c_gamma / c = (2 pi alpha) * Delta(c_gamma^2)/e^2 ~
              +2.659e-4 * sqrt(M_PV * a) (verified at M_PV a in {10, 100, 1000}; dc/c = +3.44e-4 to +7.78e-3
              under bare photon kinetic matching c_bare = 1; gauge invariance fixes neither the regulator scale
              nor bare electric/magnetic kinetic coefficients).
            - Covariant PV UV completion below grain scale (M_PV = 1/R_core << 1/a): exact closed-form leading
              O(a^2) law Delta(c_gamma^2)^PV / e^2 = -(a^2 / (48 pi^2)) [m^2 ln m^2 - 2 M^2 ln M^2 +
              (2 M^2 - m^2) ln(2 M^2 - m^2)] (which simplifies to -(ln 2 / (24 pi^2)) (a M_PV)^2 for m/M_PV -> 0;
              verified with multiprecision integrand, log-grid coordinates, and Gauss-Legendre nodes across a * M_PV in
              {1e-1, 1e-2, 1e-3, 1e-6}; reaches |dc/c| = 1.281e-16 at a * M_PV = 1e-6; observational GW170817
              comparison additionally requires physical bare photon and gravity-sector speed matching).

  P17D: Escape Lever 2 & Near-Incompressible 4D Bulk Dynamic Inertial Loading (4+1D Potential Flow & Acoustic Gate):
        (1) Exact 4+1D acoustic boundary-value derivation for a tensioned brane at w = 0 sandwiched between
            Bulk_A (w < 0) and Bulk_B (w > 0) of acoustic speed c_bulk:
              (rho_b + 2 rho_bulk / sqrt(k^2 - w^2 / c_bulk^2)) w^2 = sigma k^2.
            - Dynamic inertial loading (incompressible limit c_bulk -> oo): M_added(k) = 2 rho_bulk / k -> oo as k -> 0,
              yielding slow long-wavelength flexural dispersion w ~ sqrt(sigma / (2 rho_bulk)) k^(3/2)
              (v_ph ~ k^(1/2) -> 0), while in-plane shear modes (W = 0) displace zero bulk.
            - Static compliance (w = 0): explicitly verifies that under a static pressure p_k, the same equation
              gives W_k = p_k / (sigma k^2) (dynamically heavy, statically compliant; static pinning remains open).
            - Finite-stiff bulk (c_bulk = 10 c, 100 c): all roots strictly evanescent (kappa_w > 0) with O(c^2/c_bulk^2)
              convergence to the incompressible branch.
        (2) Exact d-dimensional incompressible potential flow around a moving sphere of radius R:
            symbolic proof that phi = -v R^d cos(theta) / ((d - 1) r^(d - 1)) satisfies d-dim Laplace == 0,
            d_r phi|_R = v cos(theta), and exact finite added mass m_added = rho_bulk V_d(R) / (d - 1)
            (1/2 in 3D, 1/3 in 4D; zero steady drag in an ideal potential fluid).
        (3) Exact 4+1D propagating bulk acoustic Landau/Cherenkov gate k_w^2 = k^2 ((v / c_bulk)^2 cos^2(theta) - 1):
            restricted explicitly to radiation into the propagating bulk acoustic branch (v < c_bulk is strictly
            evanescent, v == c_bulk is grazing, v > c_bulk means bulk acoustic radiation is kinematically allowed;
            radiation into the slow flexural brane branch w/k -> 0 is a separate channel).
"""

from __future__ import annotations

from fractions import Fraction
import hashlib
import json
import math
import os
import pathlib
import sys
import time
from typing import Any, Dict, Iterable, List, Tuple

import mpmath as mp
import numpy as np
import scipy.integrate as spi
import scipy.optimize as spo
import sympy as sp

SCRIPT_PATH = pathlib.Path(__file__).resolve()
RESULTS_DIR = SCRIPT_PATH.parent.parent / "results"
JSON_OUT = RESULTS_DIR / "probe17_3d_picture2_rest_frame_and_bulk_results.json"
STDOUT_OUT = RESULTS_DIR / "probe17_3d_picture2_rest_frame_and_bulk_stdout.txt"

# Physical reference constants (CODATA 2018 / PDG / LHAASO 2021)
M_E_GEV = 5.10998950e-4         # Electron rest mass in GeV
M_P_GEV = 0.93827208816         # Proton rest mass in GeV
M_PL_GEV = 1.220890e19          # Non-reduced Planck mass in GeV
HBAR_C_GEV_M = 1.973269804e-16  # hbar * c in GeV * m
ALPHA_EM = 1.0 / 137.035999084  # Fine-structure constant
E_LHAASO_GEV = 1.4e6            # 1.4 PeV photon (Cao et al., Nature 594, 33, 2021)
E_UHECR_PROTON_BENCHMARK_GEV = 1.0e11  # 1e20 eV UHECR proton benchmark
V_EARTH_CMB_OVER_C = 370.0 / 299792.458  # Earth velocity relative to CMB (~1.234e-3 c)
GAMMA_LHC_PROTON = 7000.0       # ~6.5-7 TeV LHC proton Lorentz factor

P17C_PV_SCOPE_NOTE = (
    "Finite-PV matching calculation with gauge-invariant 2-ghost Pauli-Villars (continuum Pi_xx^PV(0,0)=0 in "
    "temporal gauge / 4D minimal coupling): for M_PV*a >> 1 (m/M_PV -> 0), Delta(c_gamma^2)^PV/e^2 ~ "
    "+5.800e-3*sqrt(M_PV*a) (first-order-in-e^2 delta c_gamma/c ~ +2.659e-4*sqrt(M_PV*a)); for M_PV = 1/R_core << 1/a, "
    "shifts are suppressed as O((a*M_PV)^2). Gauge invariance fixes neither the physical regulator scale nor bare "
    "electric/magnetic photon kinetic coefficients (c_bare = 1 assumed), and comparing against GW170817 additionally "
    "requires gravity-sector matching."
)
P17D_DYNAMIC_SCOPE_NOTE = (
    "Establishes dynamic inertial loading (M_added = 2*rho_bulk/k -> omega ~ k^(3/2)) and propagating bulk acoustic "
    "Cherenkov threshold (v > c_bulk); static pressure remains compliant W_k(omega=0) = p_k/(sigma*k^2), and radiation "
    "into the slow brane flexural branch (omega/k -> 0) is a separate channel."
)


def compute_script_sha256(path: pathlib.Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def is_strict_bool(val: Any) -> bool:
    return isinstance(val, bool)


def is_strict_int(val: Any) -> bool:
    return isinstance(val, int) and not isinstance(val, bool)


def is_finite_real(val: Any) -> bool:
    if isinstance(val, (bool, np.bool_, np.timedelta64, np.datetime64)) or not isinstance(val, (int, float, np.floating, np.integer)):
        return False
    if isinstance(val, np.floating) and np.finfo(type(val)).nmant > 52:
        return False
    try:
        return math.isfinite(float(val))
    except OverflowError:
        return False


def _to_exact_binary64(val: Any, name: str = "value") -> float:
    """
    Losslessly convert a Python/NumPy integer (|n| <= 2^53) or binary16/32/64 real float
    to a finite IEEE-754 binary64 float. Rejects booleans, timedelta64/datetime64, integers > 2^53,
    extended-precision floats (e.g. np.longdouble with > 52 mantissa bits), NaNs, and infinities.
    """
    if isinstance(val, (bool, np.bool_, np.timedelta64, np.datetime64)) or not isinstance(val, (int, float, np.floating, np.integer)):
        raise ValueError(f"{name} must be a finite binary64-representable real number")
    if isinstance(val, (int, np.integer)):
        iv = int(val)
        if abs(iv) > (1 << 53):
            raise ValueError(f"{name} integer exceeds exact binary64 precision (2^53)")
        return float(iv)
    if isinstance(val, np.floating) and np.finfo(type(val)).nmant > 52:
        raise ValueError(f"{name} uses extended float precision wider than binary64")
    fv = float(val)
    if not math.isfinite(fv):
        raise ValueError(f"{name} must be finite")
    return fv


def _mpf_to_exact_binary64(val: Any, name: str = "value") -> float:
    """
    Exact IEEE-754 single round-to-nearest-even conversion from a finite mpmath.mpf to binary64
    via exact dyadic Fraction conversion (avoids subnormal double-rounding in float(mpf)).
    Raises ValueError on non-finite mpmath values (nan, +inf, -inf) or binary64 overflow.
    """
    if not mp.isfinite(val):
        raise ValueError(f"{name} must be a finite mpmath value")
    sign, man, exp, _bc = val._mpf_
    if man == 0:
        return 0.0
    top_exp = exp + int(man.bit_length())
    if top_exp > 1025:
        raise ValueError(f"{name} is not representable as a finite binary64 float")
    if top_exp < -1075:
        return -0.0 if sign else 0.0
    frac = Fraction(man << exp, 1) if exp >= 0 else Fraction(man, 1 << (-exp))
    if sign:
        frac = -frac
    try:
        res = float(frac)
    except OverflowError as exc:
        raise ValueError(f"{name} is not representable as a finite binary64 float") from exc
    if not math.isfinite(res):
        raise ValueError(f"{name} is not representable as a finite binary64 float")
    return res


def has_exact_keys(obj: Any, keys: Iterable[str]) -> bool:
    return isinstance(obj, dict) and set(obj.keys()) == set(keys)


def all_numeric_leaves_finite(obj: Any, max_depth: int = 16) -> bool:
    """Iterative, depth-bounded verification that every non-bool numeric leaf is finite (never raises RecursionError)."""
    stack: List[Tuple[Any, int]] = [(obj, 0)]
    while stack:
        cur, depth = stack.pop()
        if depth > max_depth:
            return False
        if cur is None or isinstance(cur, bool) or isinstance(cur, str):
            continue
        if isinstance(cur, (int, float, np.integer, np.floating)):
            if not is_finite_real(cur):
                return False
            continue
        if isinstance(cur, dict):
            for k, v in cur.items():
                if not isinstance(k, str):
                    return False
                stack.append((v, depth + 1))
            continue
        if isinstance(cur, (list, tuple)):
            for item in cur:
                stack.append((item, depth + 1))
            continue
        return False
    return True


# =============================================================================
# MODULE P17A: Origin-A omega^3 Zero-Point Hum & Recoil-Inclusive Dispersion Gate
# =============================================================================

def _subluminal_recoil_cherenkov_p_th(mass_gev: float, e_grain_gev: float) -> float:
    """
    Exact scale-invariant, overflow/underflow-free recoil-inclusive quantum Cherenkov threshold
    momentum p_th for an SR particle of mass m > 0 emitting a single subluminal lattice photon
    eps(q) = 2 E_grain sin(q / (2 E_grain)) over u = q / (2 E_grain) in (0, pi / 2].
    Exact stationarity equation:
      r = m / E_grain = f(u) = (u^2 - sin^2 u) / (1 - u cot u).
    Evaluates the dimensionless ratio r = m / E_grain in 120-digit mpmath arithmetic across
    three branches (endpoint r >= pi^2/4 - 1, small-r expansion r < 1e-35 with exact tie-breaking
    for exact binary64 midpoints of 3 sqrt(m E_grain), and 120-digit bisection for intermediate r),
    and converts once to IEEE-754 binary64 via _mpf_to_exact_binary64.
    """
    mf = _to_exact_binary64(mass_gev, "mass_gev")
    Egf = _to_exact_binary64(e_grain_gev, "e_grain_gev")
    if mf <= 0.0 or Egf <= 0.0:
        raise ValueError("mass_gev and e_grain_gev must be finite positive numbers")

    with mp.workdps(120):
        m_mp = mp.mpf(mf)
        Eg_mp = mp.mpf(Egf)
        r_mp = m_mp / Eg_mp
        r_edge = (mp.pi ** 2) / 4 - 1

        if r_mp >= r_edge:
            u_star = mp.pi / 2
            denom = mp.sqrt(u_star * u_star - 1)
            dimless_p = u_star + mp.sqrt(1 + (r_mp / denom) ** 2)
            p_mp = Eg_mp * dimless_p
        elif r_mp < mp.mpf("1e-35"):
            # Exact small-r expansion verified symbolically to O(r^4):
            # p_th / sqrt(m * E_grain) = 3 - (7/30) r - (79/4200) r^2 - (23/6000) r^3 + O(r^4)
            # For binary64 inputs m, E_grain, any non-exact binary64 midpoint of 3*sqrt(m*E_grain)
            # lies at distance >= 2^-112 ~ 1.9e-34 >> 1e-90; flooring the negative correction at
            # 1e-90 preserves exact downward tie-breaking when 3*sqrt(m*E_grain) is an exact midpoint.
            corr = (
                (mp.mpf(7) / 30) * r_mp
                + (mp.mpf(79) / 4200) * (r_mp * r_mp)
                + (mp.mpf(23) / 6000) * (r_mp ** 3)
            )
            if corr < mp.mpf("1e-90"):
                corr = mp.mpf("1e-90")
            p_mp = mp.sqrt(m_mp * Eg_mp) * (3 - corr)
        else:
            def f_u(uv: Any) -> Any:
                if uv < mp.mpf("1e-12"):
                    u2 = uv * uv
                    return u2 * (
                        1
                        - u2 / 5
                        + (mp.mpf(26) / 1575) * (u2 * u2)
                        - (mp.mpf(1) / 1125) * (u2 ** 3)
                        + (mp.mpf(274) / 9095625) * (u2 ** 4)
                    )
                s_val = mp.sin(uv)
                c_val = mp.cos(uv)
                return (uv - s_val) * (uv + s_val) / (1 - uv * (c_val / s_val))

            sqrt_r = mp.sqrt(r_mp)
            lo = min(mp.pi / 4, sqrt_r * mp.mpf("0.99"))
            hi = min(mp.pi / 2, sqrt_r * mp.mpf("1.5")) if r_mp < mp.mpf("0.1") else mp.pi / 2
            while f_u(lo) >= r_mp:
                lo *= mp.mpf("0.5")
            while f_u(hi) < r_mp:
                hi = min(mp.pi / 2, hi * mp.mpf("1.5"))
            for _ in range(420):
                mid = (lo + hi) * mp.mpf("0.5")
                if f_u(mid) < r_mp:
                    lo = mid
                else:
                    hi = mid
                if hi - lo <= mp.mpf("1e-105") * hi:
                    break
            u_star = (lo + hi) * mp.mpf("0.5")
            if u_star < mp.mpf("1e-12"):
                u2 = u_star * u_star
                sinc_u = 1 - u2 / 6 + (u2 * u2) / 120 - (u2 ** 3) / 5040 + (u2 ** 4) / 362880
                g_u = (mp.mpf(1) / 3) * (
                    1
                    - (mp.mpf(2) / 15) * u2
                    + (mp.mpf(1) / 105) * (u2 * u2)
                    - (mp.mpf(2) / 4725) * (u2 ** 3)
                    + (mp.mpf(2) / 155925) * (u2 ** 4)
                )
                dimless_p = u_star * (1 + sinc_u * mp.sqrt(1 + (r_mp / (u2 * mp.sqrt(g_u))) ** 2))
            else:
                s_val = mp.sin(u_star)
                denom = mp.sqrt((u_star - s_val) * (u_star + s_val))
                dimless_p = u_star + s_val * mp.sqrt(1 + (r_mp / denom) ** 2)
            p_mp = Eg_mp * dimless_p

        return _mpf_to_exact_binary64(p_mp, "recoil threshold")


def run_p17a_zpf_drag_and_dispersion() -> Dict[str, Any]:
    # ------------------------------------------------------------------
    # 1. Exact Symbolic Einstein-Hopf / Boyer Lorentz Boost of Specific Intensity
    # ------------------------------------------------------------------
    w_p, beta, mu, A_sym, x_sym = sp.symbols("w_p beta mu A x", real=True)
    w_pos = sp.Symbol("w_pos", positive=True)
    gamma = 1 / sp.sqrt(1 - beta ** 2)

    I_zpf_boosted = sp.simplify((A_sym * (gamma * w_p * (1 + beta * mu)) ** 3) / (gamma * (1 + beta * mu)) ** 3)
    zpf_all_orders_invariant = bool(sp.simplify(I_zpf_boosted - A_sym * w_p ** 3) == 0)

    rho_fn = sp.Function("rho")
    I_gen_boosted = (rho_fn(gamma * w_pos * (1 + beta * mu)) / (4 * sp.pi)) / (gamma * (1 + beta * mu)) ** 3
    I_gen_O1 = sp.series(I_gen_boosted, beta, 0, 2).removeO()
    Px_O1 = sp.simplify(2 * sp.pi * sp.integrate(I_gen_O1 * mu, (mu, -1, 1)))
    expected_Px = -(rho_fn(w_pos) - (w_pos / 3) * sp.diff(rho_fn(w_pos), w_pos)) * beta
    einstein_hopf_formula_exact = bool(sp.simplify(Px_O1 - expected_Px) == 0)

    D_rj = sp.simplify(w_pos ** 2 - (w_pos / 3) * sp.diff(w_pos ** 2, w_pos))
    rj_drag_exact = bool(sp.simplify(D_rj - sp.Rational(1, 3) * w_pos ** 2) == 0)

    rho_bb = x_sym ** 3 / (sp.exp(x_sym) - 1)
    D_bb = sp.factor(sp.simplify(rho_bb - (x_sym / 3) * sp.diff(rho_bb, x_sym)))
    D_bb_expected = (x_sym ** 4 * sp.exp(x_sym)) / (3 * (sp.exp(x_sym) - 1) ** 2)
    bb_drag_exact = bool(sp.simplify(D_bb.rewrite(sp.exp) - D_bb_expected) == 0)

    D_zpf = sp.simplify(w_pos ** 3 - (w_pos / 3) * sp.diff(w_pos ** 3, w_pos))
    zpf_O1_drag_zero = bool(D_zpf == 0)

    # Sharp rest-frame cutoff w <= w_max for beta >= 0:
    # (i) At beta = 0, spectral incident momentum flux vanishes identically for every w'/w_max <= 1 (and no modes above 1):
    beta0_flux_val, _ = spi.quad(lambda m: m, -1.0, 1.0, epsabs=1.0e-13, epsrel=1.0e-12)
    beta0_flux_zero = bool(abs(beta0_flux_val) < 1.0e-15)

    # (ii) At beta = 0.6 (gamma = 1.25, w_low = 0.5, w_high = 2.0), include outside, exact endpoints,
    #      near-endpoint interior points (0.5001, 1.9999), and deep interior points:
    beta_test = 0.6
    gamma_test = 1.0 / math.sqrt(1.0 - beta_test ** 2)
    w_low_ratio = 1.0 / (gamma_test * (1.0 + beta_test))
    w_high_ratio = gamma_test * (1.0 + beta_test)

    cutoff_ratios = (0.25, 0.50, 0.5001, 0.75, 1.00, 1.50, 1.9999, 2.00, 2.50)
    cutoff_checks: List[Dict[str, Any]] = []
    max_cutoff_err = 0.0
    for w_ratio in cutoff_ratios:
        mu_cut = min(1.0, max(-1.0, (1.0 / (gamma_test * w_ratio) - 1.0) / beta_test))
        num_val, _ = spi.quad(lambda m: m, -1.0, mu_cut, epsabs=1.0e-13, epsrel=1.0e-12)
        exact_val = 0.5 * (mu_cut ** 2 - 1.0)
        err = abs(num_val - exact_val)
        max_cutoff_err = max(max_cutoff_err, err)
        cutoff_checks.append({
            "w_prime_over_w_max": float(w_ratio),
            "mu_cut": float(mu_cut),
            "normalized_Px_num": float(num_val),
            "normalized_Px_exact": float(exact_val),
            "abs_err": float(err),
        })

    outside_window_zero = all(
        abs(r["normalized_Px_num"]) < 1.0e-14
        for r in cutoff_checks
        if r["w_prime_over_w_max"] <= w_low_ratio or r["w_prime_over_w_max"] >= w_high_ratio
    )
    inside_window_neg = all(
        r["normalized_Px_num"] < 0.0
        for r in cutoff_checks
        if w_low_ratio < r["w_prime_over_w_max"] < w_high_ratio
    )

    beta_lhc = math.sqrt(1.0 - 1.0 / (GAMMA_LHC_PROTON ** 2))
    lhc_cliff_gev = M_PL_GEV / (GAMMA_LHC_PROTON * (1.0 + beta_lhc))

    # ------------------------------------------------------------------
    # 2. Subluminal Crystal (Classical Phase Speed vs Quantum Recoil) vs Superluminal Bogoliubov
    # ------------------------------------------------------------------
    v_edge_sub = 2.0 / math.pi
    sub_edge_exact = bool(sp.simplify(sp.sin(sp.pi / 2) / (sp.pi / 2) - 2 / sp.pi) == 0)
    sr_electron_at_v_edge_mev = (M_E_GEV * 1.0e3) / math.sqrt(1.0 - v_edge_sub ** 2)

    p_s, q_s, e_s, m_s, Eg_s = sp.symbols("p_s q_s e_s m_s Eg_s", positive=True)
    p_inv_sym = sp.Rational(1, 2) * (q_s + e_s * sp.sqrt(1 + 4 * m_s ** 2 / (q_s ** 2 - e_s ** 2)))
    recoil_kin_residual = sp.simplify((2 * p_inv_sym * q_s - (q_s ** 2 - e_s ** 2)) ** 2 - 4 * e_s ** 2 * (p_inv_sym ** 2 + m_s ** 2))
    q_opt = sp.solve(sp.Eq(sp.diff((p_s - q_s) * q_s ** 2, q_s), 0), q_s)
    q_opt_pos = [sol for sol in q_opt if sol != 0][0]
    p_asymp_sol = sp.solve(sp.Eq(p_s * (p_s - q_opt_pos) * q_opt_pos ** 2, 12 * m_s ** 2 * Eg_s ** 2), p_s)
    recoil_asymp_exact = bool(
        recoil_kin_residual == 0
        and q_opt_pos == sp.Rational(2, 3) * p_s
        and len(p_asymp_sol) == 1
        and sp.simplify(p_asymp_sol[0] - 3 * sp.sqrt(m_s * Eg_s)) == 0
    )

    e_recoil_p_th_planck_gev = _subluminal_recoil_cherenkov_p_th(M_E_GEV, M_PL_GEV)
    p_recoil_p_th_planck_gev = _subluminal_recoil_cherenkov_p_th(M_P_GEV, M_PL_GEV)
    # Rescaling & extreme-exponent regression across r in {1e-29, 1e-30, 1e-32, 1e-162}, (1e-200, 1e200), and (1, 1e-200):
    recoil_scale_invariant = True
    for r_tiny in (1.0e-29, 1.0e-30, 1.0e-32, 1.0e-162):
        p_t1 = _subluminal_recoil_cherenkov_p_th(r_tiny, 1.0)
        p_t2 = _subluminal_recoil_cherenkov_p_th(r_tiny * 1.0e10, 1.0e10)
        p_ref = 3.0 * math.sqrt(r_tiny)
        if not (abs(p_t1 - p_ref) <= 1.0e-14 * p_ref and abs(p_t2 / 1.0e10 - p_t1) <= 1.0e-14 * p_ref):
            recoil_scale_invariant = False
            break
    p_ext_small = _subluminal_recoil_cherenkov_p_th(1.0e-200, 1.0e200)
    p_ext_large = _subluminal_recoil_cherenkov_p_th(1.0, 1.0e-200)
    exp_ext_large = 1.0 / math.sqrt((math.pi ** 2) / 4.0 - 1.0)
    p_near_max = _subluminal_recoil_cherenkov_p_th(1.0e306, 1.0e308)
    exp_near_max = 1.0e308 * _subluminal_recoil_cherenkov_p_th(0.01, 1.0)
    subnorm = math.ldexp(1.0, -1074)
    p_subnorm = _subluminal_recoil_cherenkov_p_th(subnorm, subnorm)
    if not (
        abs(p_ext_small - 3.0) < 1.0e-14
        and abs(p_ext_large - exp_ext_large) < 1.0e-14
        and abs(p_near_max - exp_near_max) <= 1.0e-14 * exp_near_max
        and p_subnorm == 3.0 * subnorm
    ):
        recoil_scale_invariant = False
    # Compute physical fractional departures from 3*sqrt(m*E_grain) in 120-digit mpmath before rounding
    # (prevents binary64 roundoff from masking the true ~3.26e-24 and ~5.98e-21 small-r departures):
    with mp.workdps(120):
        def _small_r_rel_dep(m_v: float, eg_v: float) -> float:
            r_v = mp.mpf(m_v) / mp.mpf(eg_v)
            corr_v = (mp.mpf(7) / 30) * r_v + (mp.mpf(79) / 4200) * (r_v * r_v) + (mp.mpf(23) / 6000) * (r_v ** 3)
            return _mpf_to_exact_binary64(corr_v / (3 - corr_v), "recoil asymptotic rel diff")

        e_recoil_rel_diff = _small_r_rel_dep(M_E_GEV, M_PL_GEV)
        p_recoil_rel_diff = _small_r_rel_dep(M_P_GEV, M_PL_GEV)

    # Superluminal Bogoliubov pair-decay threshold (conditional on SR electrons and prompt decay above threshold):
    E_bog = p_s * sp.sqrt(1 + (p_s / Eg_s) ** 2)
    s_bog = sp.simplify(E_bog ** 2 - p_s ** 2)
    p_th_sol = sp.solve(sp.Eq(s_bog, (2 * m_s) ** 2), p_s)
    bog_p_th_exact = bool(len(p_th_sol) == 1 and sp.simplify(p_th_sol[0] - sp.sqrt(2 * m_s * Eg_s)) == 0)

    e_grain_min_gev = (E_LHAASO_GEV ** 2 - 4.0 * (M_E_GEV ** 2)) / (2.0 * M_E_GEV)
    a_max_lhaaso_m = HBAR_C_GEV_M / e_grain_min_gev
    e_th_planck_gev = math.sqrt(2.0 * M_E_GEV * M_PL_GEV + 4.0 * (M_E_GEV ** 2))
    e_th_planck_pev = e_th_planck_gev / 1.0e6
    planck_over_lhaaso_margin = e_th_planck_gev / E_LHAASO_GEV
    planck_clears_lhaaso = bool(e_th_planck_gev >= E_LHAASO_GEV)

    all_fin = (
        all_numeric_leaves_finite(cutoff_checks)
        and all(is_finite_real(v) for v in (
            w_low_ratio, w_high_ratio, max_cutoff_err, lhc_cliff_gev,
            v_edge_sub, sr_electron_at_v_edge_mev, e_recoil_p_th_planck_gev,
            p_recoil_p_th_planck_gev, e_recoil_rel_diff, p_recoil_rel_diff,
            e_grain_min_gev, a_max_lhaaso_m, e_th_planck_pev, planck_over_lhaaso_margin,
        ))
    )

    passed = bool(
        all_fin
        and zpf_all_orders_invariant
        and einstein_hopf_formula_exact
        and rj_drag_exact
        and bb_drag_exact
        and zpf_O1_drag_zero
        and beta0_flux_zero
        and max_cutoff_err < 1.0e-14
        and outside_window_zero
        and inside_window_neg
        and lhc_cliff_gev > 1.0e14
        and sub_edge_exact
        and recoil_asymp_exact
        and recoil_scale_invariant
        and e_recoil_rel_diff < 1.0e-10
        and p_recoil_rel_diff < 1.0e-10
        and p_recoil_p_th_planck_gev < E_UHECR_PROTON_BENCHMARK_GEV
        and bog_p_th_exact
        and e_grain_min_gev > 1.9e15
        and planck_clears_lhaaso
    )

    return {
        "module": "P17A",
        "executed_ok": True,
        "passed": passed,
        "einstein_hopf_zpf_hum": {
            "zpf_omega3_all_orders_boost_invariant": zpf_all_orders_invariant,
            "einstein_hopf_O1_formula_exact": einstein_hopf_formula_exact,
            "rayleigh_jeans_drag_coeff_exact": rj_drag_exact,
            "planck_blackbody_drag_coeff_exact": bb_drag_exact,
            "zpf_omega3_O1_drag_coeff_zero": zpf_O1_drag_zero,
            "beta0_spectral_flux_zero": beta0_flux_zero,
            "cutoff_test_beta": float(beta_test),
            "cutoff_w_low_over_w_max": float(w_low_ratio),
            "cutoff_w_high_over_w_max": float(w_high_ratio),
            "outside_doppler_window_zero_incident_flux": outside_window_zero,
            "inside_doppler_window_negative_incident_flux": inside_window_neg,
            "max_cutoff_quad_err": float(max_cutoff_err),
            "lhc_proton_planck_incident_flux_onset_GeV": float(lhc_cliff_gev),
            "cutoff_scan": cutoff_checks,
        },
        "dispersion_gate": {
            "subluminal_brillouin_edge_v_over_c": float(v_edge_sub),
            "subluminal_edge_exact": sub_edge_exact,
            "classical_recoil_free_sr_electron_at_v_edge_MeV": float(sr_electron_at_v_edge_mev),
            "recoil_inclusive_cherenkov_formula_exact": recoil_asymp_exact,
            "recoil_solver_scale_invariant": recoil_scale_invariant,
            "recoil_inclusive_asymp_formula": "3 * sqrt(m * E_grain)",
            "planck_subluminal_electron_recoil_p_th_GeV": float(e_recoil_p_th_planck_gev),
            "planck_subluminal_proton_recoil_p_th_GeV": float(p_recoil_p_th_planck_gev),
            "planck_subluminal_electron_vs_asymp_rel_diff": float(e_recoil_rel_diff),
            "planck_subluminal_proton_vs_asymp_rel_diff": float(p_recoil_rel_diff),
            "planck_subluminal_proton_below_1e11GeV_uhecr_proton_benchmark": bool(p_recoil_p_th_planck_gev < E_UHECR_PROTON_BENCHMARK_GEV),
            "superluminal_bogoliubov_zero_ordinary_cherenkov_below_c": True,
            "bogoliubov_photon_decay_threshold_formula_exact": bog_p_th_exact,
            "lhaaso_E_gamma_GeV": float(E_LHAASO_GEV),
            "lhaaso_E_grain_min_GeV": float(e_grain_min_gev),
            "lhaaso_a_max_m": float(a_max_lhaaso_m),
            "planck_grain_photon_decay_threshold_PeV": float(e_th_planck_pev),
            "planck_over_lhaaso_margin": float(planck_over_lhaaso_margin),
            "planck_grain_clears_lhaaso": planck_clears_lhaaso,
        },
        "diagnostics": {
            "all_finite": all_fin,
        },
    }


# =============================================================================
# MODULE P17B: CPS Rest-Frame Speed Splitting -- Pointlike vs Escape Lever 1
# =============================================================================

def _dipole_core_self_action_ratio_O_beta2(lam: float) -> Tuple[float, float]:
    """
    Cancellation-free numerical computation (at beta = 1e-3) and closed-form analytic expression
    for the O(beta^2) Lorentz-violation shift delta_LV(lam) of a moving Lorentz-contracted dipole core
    F(q) = 1 / (1 + q^2 R_core^2) inside a fixed rest-frame sphere cutoff |k| <= lam / R_core.
    Factors out lam identically via g(lam) = G(lam)/lam and dY/lam so the analytic coefficient
    rounds to 1/3 down to subnormal lam = 2^-1074 without underflow (the numerical finite-beta
    estimate at beta = 1e-3 retains its O(beta^2) offset ~1.7e-8, giving ~0.33333335).
    Supported domain: finite 0 < lam <= 1e70.
    """
    lam_f = _to_exact_binary64(lam, "lam")
    if not (0.0 < lam_f <= 1.0e70):
        raise ValueError("lam must be finite in (0, 1e70]")
    if lam_f < 1.0e-4:
        l2 = lam_f * lam_f
        g_over_lam = 1.0 - (2.0 / 3.0) * l2 + (3.0 / 5.0) * (l2 * l2) - (4.0 / 7.0) * (l2 ** 3)
    else:
        g_over_lam = 0.5 * (math.atan(lam_f) / lam_f + 1.0 / (1.0 + lam_f * lam_f))
    exact_delta_lv = (1.0 / 3.0) / (((1.0 + lam_f * lam_f) ** 2) * g_over_lam)

    beta_num = 1.0e-3
    s = beta_num * beta_num
    xg, wg = np.polynomial.legendre.leggauss(16)
    t_nodes = 0.5 * (xg + 1.0)
    t_weights = 0.5 * wg

    def integrand_diff(mu: float) -> float:
        sm2 = s * mu * mu
        fac = math.sqrt(1.0 - sm2)
        dY_over_lam = sm2 / (1.0 + fac)
        y_vals = lam_f * (1.0 - t_nodes * dY_over_lam)
        delta_G_over_lam = dY_over_lam * float(np.sum(t_weights / ((1.0 + y_vals * y_vals) ** 2)))
        return -(1.0 - s) * (fac ** (-3)) * (delta_G_over_lam / g_over_lam)

    diff_val, _ = spi.quad(integrand_diff, 0.0, 1.0, epsabs=1.0e-18, epsrel=1.0e-14, limit=200)
    num_delta_lv = -2.0 * diff_val / s
    return float(num_delta_lv), float(exact_delta_lv)


def _cps_1loop_covariant_core_1d_exact(ratio_a_over_R: float) -> float:
    """
    Exact 1D reduction (analytic K-integration in x = K^2) of the massless (m R_core -> 0)
    1-loop Euclidean Yukawa fermion speed shift with covariant loop weight
    F(K^2 R^2) = 1 / (1 + K^2 R^2)^2 and exact shell-by-shell a = 0 subtraction:
      int_0^oo K dK / ((1 + K^2)^2 (1 + c K^2)) = (1/2) * (1 - c + c ln(c)) / (1 - c)^2
    where c = (a / R_core)^2 sin^4(phi).
    Uses composite 64-point Gauss-Legendre quadrature (4 subintervals on [0, pi/2]) for
    ~1e-15 binary64 precision with zero QUADPACK warnings even near a/R = 1.
    Leading asymptotic as a/R -> 0 is +(5 / (384 pi^2)) (a / R)^2 (no leading log).
    Supported physical soft-core domain: finite 0 <= ratio_a_over_R <= 1 (a <= R_core).
    """
    ratio_f = _to_exact_binary64(ratio_a_over_R, "ratio_a_over_R")
    if not (0.0 <= ratio_f <= 1.0):
        raise ValueError("ratio_a_over_R must be finite in [0, 1]")
    if ratio_f == 0.0:
        return 0.0
    a2 = ratio_f * ratio_f

    def f_phi_dimless(phi: float) -> float:
        s = math.sin(phi)
        c_p = math.cos(phi)
        c = a2 * (s ** 4)
        if c == 0.0:
            rad = 0.5
        elif c < 1.0e-10:
            rad = 0.5 * (1.0 + c * (math.log(c) + 1.0) + (c * c) * (2.0 * math.log(c) + 1.0))
        elif abs(1.0 - c) < 1.0e-2:
            dc = c - 1.0
            tot_s = 0.0
            dpow = 1.0
            sign = 1.0
            for k_idx in range(30):
                term = sign * dpow / ((k_idx + 1) * (k_idx + 2))
                tot_s += term
                if abs(term) < 1.0e-18:
                    break
                dpow *= dc
                sign = -sign
            rad = 0.5 * tot_s
        else:
            rad = 0.5 * (1.0 - c + c * math.log(c)) / ((1.0 - c) ** 2)
        return -(1.0 / (math.pi ** 3)) * ((c_p * c_p) - (1.0 / 3.0) * (s * s)) * (s ** 6) * rad

    xg, wg = np.polynomial.legendre.leggauss(64)
    edges = np.linspace(0.0, 0.5 * math.pi, 5)
    tot = 0.0
    for i in range(len(edges) - 1):
        mid = 0.5 * (edges[i] + edges[i + 1])
        half = 0.5 * (edges[i + 1] - edges[i])
        for xk, wk in zip(xg, wg):
            tot += half * float(wk) * f_phi_dimless(mid + half * float(xk))
    if ratio_f < 1.0e-150:
        with mp.workdps(50):
            return _mpf_to_exact_binary64((mp.mpf(ratio_f) ** 2) * mp.mpf(tot), "covariant core shift")
    return float(a2 * tot)


def _yukawa_massive_pointlike_check(ma_val: float) -> Dict[str, float]:
    """
    Direct massive quadrature (units a = 1, common Lorentz-invariant mass m = ma_val) integrated
    through infinity via mass-adapted geometric decade panels [0, r_top] plus exact overflow-free
    inverse-radius tail t = r_top / r in [0, 1]. Supported domain: 1e-20 <= ma_val <= 1e6.
      - Direct massive (absolutely convergent: common O(4) sphere cutoff and k_4-first agree!)
      - Cylinder-subtracted: exact analytic subtraction of the a = 0 k_4-first cylinder surface term
        int_0^oo dr r^2 * (pi m^2 / (4 (r^2 + m^2)^(5/2))) / (4 pi^3) = +1 / (48 pi^2) for all m > 0.
    """
    ma_f = _to_exact_binary64(ma_val, "ma_val")
    if not (1.0e-20 <= ma_f <= 1.0e6):
        raise ValueError("ma_val must be finite in [1e-20, 1e6]")
    m2 = ma_f * ma_f

    def f_dirac_r(r: float) -> float:
        r2 = r * r
        Wf = math.hypot(r, ma_f)
        Wb = math.sqrt(r2 + r2 * r2 + m2)
        I0 = math.pi * (Wb + 2.0 * Wf) / (2.0 * Wb * (Wf ** 3) * ((Wb + Wf) ** 2))
        I2 = math.pi / (2.0 * Wf * ((Wb + Wf) ** 2))
        return r2 * 2.0 * (I2 - (r2 / 3.0) * I0) / (4.0 * (math.pi ** 3))

    def f_both_r(r: float) -> float:
        r2 = r * r
        s2 = 1.0 + r2
        s = math.sqrt(s2)
        W2 = r2 * s2 + m2
        W = math.sqrt(W2)
        c4_k4 = math.pi / (4.0 * (W ** 3))
        cz_k4 = (s + r2 / (3.0 * s)) * (math.pi / (2.0 * (W ** 3))) - (2.0 / 3.0) * r2 * s * (1.0 + 2.0 * r2) * (3.0 * math.pi / (8.0 * (W ** 5)))
        return r2 * (cz_k4 - c4_k4) / (4.0 * (math.pi ** 3))

    lo_exp = int(math.floor(math.log10(min(ma_f, 1.0)))) - 2
    hi_exp = int(math.ceil(math.log10(max(ma_f, 1.0)))) + 2
    panels = [0.0] + [10.0 ** k for k in range(lo_exp, hi_exp + 1)]
    r_top = panels[-1]
    r_switch = 1.0e10 * max(1.0, ma_f)

    def tail_dirac_t(t: float) -> float:
        if t == 0.0:
            return 0.0
        inv_r = t / r_top
        if t < r_top / r_switch:
            q = math.hypot(1.0, ma_f * inv_r)
            Wb_over_r2 = math.hypot(1.0, q * inv_r)
            den_sum = Wb_over_r2 + q * inv_r
            t_I2 = 1.0 / (q * den_sum * den_sum)
            t_I0 = (Wb_over_r2 + 2.0 * q * inv_r) / (3.0 * Wb_over_r2 * (q ** 3) * den_sum * den_sum)
            return (t / (4.0 * (math.pi ** 2) * r_top * r_top)) * (t_I2 - t_I0)
        return f_dirac_r(r_top / t) * (r_top / (t * t))

    def tail_both_t(t: float) -> float:
        if t == 0.0:
            return 0.0
        inv_r = t / r_top
        if t < r_top / r_switch:
            s_over_r = math.hypot(1.0, inv_r)
            W_over_r2 = math.hypot(s_over_r, ma_f * inv_r * inv_r)
            W3 = W_over_r2 ** 3
            W5 = W3 * (W_over_r2 ** 2)
            term = (
                (s_over_r + 1.0 / (3.0 * s_over_r)) / (2.0 * W3)
                - 0.25 * s_over_r * (2.0 + inv_r * inv_r) / W5
                - (inv_r / (4.0 * W3))
            )
            return (t / (4.0 * (math.pi ** 2) * r_top * r_top)) * term
        return f_both_r(r_top / t) * (r_top / (t * t))

    def integrate_to_inf(fn_r: Any, fn_tail: Any) -> float:
        tot = 0.0
        for a_p, b_p in zip(panels[:-1], panels[1:]):
            val_seg, _ = spi.quad(fn_r, a_p, b_p, epsabs=1.0e-16, epsrel=1.0e-13, limit=200)
            tot += val_seg
        val_tail, _ = spi.quad(fn_tail, 0.0, 1.0, epsabs=1.0e-16, epsrel=1.0e-13, limit=200)
        return float(tot + val_tail)

    cyl_surface = 1.0 / (48.0 * (math.pi ** 2))
    dirac_direct = integrate_to_inf(f_dirac_r, tail_dirac_t)
    both_direct = integrate_to_inf(f_both_r, tail_both_t)
    return {
        "dirac_bog_direct_massive": dirac_direct,
        "dirac_bog_cylinder_subtracted": float(dirac_direct - cyl_surface),
        "both_bog_direct_massive": both_direct,
        "both_bog_cylinder_subtracted": float(both_direct - cyl_surface),
    }


def run_p17b_cps_and_escape_lever1() -> Dict[str, Any]:
    # ------------------------------------------------------------------
    # 1. Exact Symbolic Moving-Charge EM Self-Action in Rest-Frame Sphere Cutoff |k| <= 1/a
    # ------------------------------------------------------------------
    beta_s, lam_s = sp.symbols("beta_s lam_s", positive=True)
    mu_s = sp.Symbol("mu_s", real=True)

    R_pt_sym = sp.simplify((1 - beta_s ** 2) * sp.atanh(beta_s) / beta_s)
    R_pt_ser = sp.series(R_pt_sym, beta_s, 0, 4).removeO()
    c_b2_pt = sp.simplify(sp.expand(R_pt_ser).coeff(beta_s, 2))
    delta_lv_pt_sym = sp.simplify(-2 * c_b2_pt - 1)
    pt_4_3_exact = bool(c_b2_pt == sp.Rational(-2, 3) and delta_lv_pt_sym == sp.Rational(1, 3))

    G_sym = sp.Rational(1, 2) * (sp.atan(lam_s) + lam_s / (1 + lam_s ** 2))
    delta_lv_core_sym = sp.simplify(sp.Rational(1, 3) * lam_s / ((1 + lam_s ** 2) ** 2 * G_sym))
    lim_lam0 = sp.limit(delta_lv_core_sym, lam_s, 0)
    asymp_lam_inf = sp.simplify(sp.limit(delta_lv_core_sym * lam_s ** 3, lam_s, sp.oo))
    dipole_limits_exact = bool(lim_lam0 == sp.Rational(1, 3) and asymp_lam_inf == 4 / (3 * sp.pi))

    dipole_rows: List[Dict[str, Any]] = []
    max_dipole_rel_err = 0.0
    for lam_val in (10.0, 100.0, 1000.0):
        num_lv, ex_lv = _dipole_core_self_action_ratio_O_beta2(lam_val)
        asymp_lv = (4.0 / (3.0 * math.pi)) / (lam_val ** 3)
        rel_err = abs(num_lv - ex_lv) / abs(ex_lv)
        asymp_rel = abs(ex_lv - asymp_lv) / abs(ex_lv)
        max_dipole_rel_err = max(max_dipole_rel_err, rel_err)
        dipole_rows.append({
            "lambda_Rcore_over_a": float(lam_val),
            "delta_LV_num": float(num_lv),
            "delta_LV_exact": float(ex_lv),
            "delta_LV_asymp_4_over_3pi_lam3": float(asymp_lv),
            "num_vs_exact_rel_err": float(rel_err),
            "exact_vs_asymp_rel_err": float(asymp_rel),
        })

    delta_lv_planck_core = (4.0 / (3.0 * math.pi)) * ((1.0e-35 / 1.0e-20) ** 3)

    # ------------------------------------------------------------------
    # 2. Exact First-Principles 1-Loop Euclidean Yukawa CPS Speed Shift (Direct Massive vs Cylinder-Subtracted)
    # ------------------------------------------------------------------
    k4_s, r_s, s_s, m_s = sp.symbols("k4_s r_s s_s m_s", positive=True)
    k4_r, kx_r, ky_r, kz_r, p4_r, pz_r = sp.symbols("k4_r kx_r ky_r kz_r p4_r pz_r", real=True)
    r2_r = kx_r ** 2 + ky_r ** 2 + kz_r ** 2
    Df_p = (k4_r + p4_r) ** 2 + kx_r ** 2 + ky_r ** 2 + (kz_r + pz_r) ** 2
    Db_0 = k4_r ** 2 + (s_s ** 2) * r2_r
    c4_sym = sp.simplify(sp.diff((k4_r + p4_r) / (Df_p * Db_0), p4_r).subs({p4_r: 0, pz_r: 0}))
    cz_sym = sp.simplify(sp.diff((kz_r + pz_r) / (Df_p * Db_0), pz_r).subs({p4_r: 0, pz_r: 0}))
    diff_z4_sym = sp.simplify(cz_sym - c4_sym)
    diff_z4_expected = 2 * (k4_r ** 2 - kz_r ** 2) / (((k4_r ** 2 + r2_r) ** 2) * Db_0)
    yukawa_integrand_exact = bool(sp.simplify(diff_z4_sym - diff_z4_expected) == 0)

    # Pure relativistic (a = 0, m > 0): vanishes on every O(4) sphere, while k_4-first 3D cylinder leaves +1 / (48 pi^2):
    I_a0_k4 = sp.simplify(2 * sp.integrate(2 * (k4_s ** 2 - r_s ** 2 / 3) / ((k4_s ** 2 + r_s ** 2 + m_s ** 2) ** 3), (k4_s, 0, sp.oo)))
    I_a0_cyl_surf = sp.simplify((4 * sp.pi / (2 * sp.pi) ** 4) * sp.integrate(r_s ** 2 * I_a0_k4, (r_s, 0, sp.oo)))
    a0_k4_first_surface_term_exact = bool(sp.simplify(I_a0_cyl_surf - 1 / (48 * sp.pi ** 2)) == 0)

    # Relativistic Dirac + Bogoliubov scalar:
    #   cylinder-subtracted (m=0 first / -g^2/(48 pi^2) counterterm) = +1 / (48 pi^2)
    #   direct massive (absolutely convergent: common O(4) and k_4-first both give!) = +1 / (24 pi^2)
    I0_k4 = sp.simplify(2 * sp.integrate(1 / ((k4_s ** 2 + r_s ** 2) ** 2 * (k4_s ** 2 + (s_s * r_s) ** 2)), (k4_s, 0, sp.oo)))
    I2_k4 = sp.simplify(2 * sp.integrate(k4_s ** 2 / ((k4_s ** 2 + r_s ** 2) ** 2 * (k4_s ** 2 + (s_s * r_s) ** 2)), (k4_s, 0, sp.oo)))
    k4_diff_sym = sp.factor(sp.simplify(2 * (I2_k4 - sp.Rational(1, 3) * r_s ** 2 * I0_k4)))
    k4_diff_expected = 2 * sp.pi * (s_s - 1) / (3 * r_s ** 3 * s_s * (s_s + 1) ** 2)
    cps_k4_exact = bool(yukawa_integrand_exact and sp.simplify(k4_diff_sym - k4_diff_expected) == 0)

    s_int = sp.integrate(1 / (s_s + 1) ** 3, (s_s, 1, sp.oo))
    dZ_cps_bog_sym = sp.simplify((4 * sp.pi / (2 * sp.pi) ** 4) * (2 * sp.pi / 3) * s_int)
    cps_bog_exact_closed = bool(sp.simplify(dZ_cps_bog_sym - 1 / (48 * sp.pi ** 2)) == 0)

    num_u_int, _ = spi.quad(
        lambda u: (math.sqrt(1.0 + u * u) - 1.0) / (u * math.sqrt(1.0 + u * u) * ((math.sqrt(1.0 + u * u) + 1.0) ** 2)),
        0.0,
        np.inf,
        epsabs=1.0e-15,
        epsrel=1.0e-13,
        limit=200,
    )
    dZ_cps_bog_num = (1.0 / (6.0 * (math.pi ** 2))) * num_u_int
    dZ_cps_bog_cyl_sub_exact = 1.0 / (48.0 * (math.pi ** 2))
    dZ_cps_bog_direct_exact = 1.0 / (24.0 * (math.pi ** 2))
    cps_bog_num_err = abs(dZ_cps_bog_num - dZ_cps_bog_cyl_sub_exact)

    # Both Bogoliubov Dirac + scalar:
    #   cylinder-subtracted = +(5 - 6 ln 2) / (96 pi^2)
    #   direct massive (O(4) and k_4-first) = +(7 - 6 ln 2) / (96 pi^2)
    a_r = sp.Symbol("a_r", positive=True)
    r2_p = kx_r ** 2 + ky_r ** 2 + (kz_r + pz_r) ** 2
    f_p = sp.sqrt(1 + (a_r ** 2) * r2_p)
    Df_both_p = (k4_r + p4_r) ** 2 + r2_p * (1 + (a_r ** 2) * r2_p)
    Db_both = k4_r ** 2 + r2_r * (1 + (a_r ** 2) * r2_r)
    c4_both = sp.diff((k4_r + p4_r) / (Df_both_p * Db_both), p4_r).subs({p4_r: 0, pz_r: 0})
    cz_both = sp.diff((kz_r + pz_r) * f_p / (Df_both_p * Db_both), pz_r).subs({p4_r: 0, pz_r: 0})
    sub_sph = {kx_r: 0, ky_r: sp.sqrt(r_s ** 2 - kz_r ** 2)}
    c4_both_ang = sp.simplify(sp.Rational(1, 2) * sp.integrate(c4_both.subs(sub_sph).subs(kz_r, r_s * mu_s), (mu_s, -1, 1)))
    cz_both_ang = sp.simplify(sp.Rational(1, 2) * sp.integrate(cz_both.subs(sub_sph).subs(kz_r, r_s * mu_s), (mu_s, -1, 1)))
    diff_both_s = sp.simplify((cz_both_ang - c4_both_ang).subs(a_r, sp.sqrt(s_s ** 2 - 1) / r_s))
    I_eq_k4 = sp.simplify(2 * sp.integrate(diff_both_s.subs(k4_r, k4_s), (k4_s, 0, sp.oo)))
    rad_both_s = sp.simplify((r_s ** 3 * I_eq_k4) * s_s / (s_s ** 2 - 1))
    dZ_cps_both_sym = sp.simplify((1 / (4 * sp.pi ** 3)) * sp.integrate(rad_both_s, (s_s, 1, sp.oo)))
    dZ_cps_both_expected = (5 - 6 * sp.log(2)) / (96 * sp.pi ** 2)
    dZ_cps_both_cyl_sub_exact = float((5.0 - 6.0 * math.log(2.0)) / (96.0 * (math.pi ** 2)))
    dZ_cps_both_direct_exact = float((7.0 - 6.0 * math.log(2.0)) / (96.0 * (math.pi ** 2)))
    cps_both_bog_exact = bool(
        sp.simplify(I_eq_k4 - sp.pi * (s_s - 1) * (2 * s_s - 1) / (12 * r_s ** 3 * s_s ** 4)) == 0
        and sp.simplify(dZ_cps_both_sym - dZ_cps_both_expected) == 0
    )

    # Direct massive quadrature at m * a = 1e-4 (verified against asymptotic limits within 1e-8!):
    massive_check = _yukawa_massive_pointlike_check(1.0e-4)
    massive_ir_verified = bool(
        abs(massive_check["dirac_bog_cylinder_subtracted"] - dZ_cps_bog_cyl_sub_exact) < 1.0e-8
        and abs(massive_check["dirac_bog_direct_massive"] - dZ_cps_bog_direct_exact) < 1.0e-8
        and abs(massive_check["both_bog_cylinder_subtracted"] - dZ_cps_both_cyl_sub_exact) < 1.0e-8
        and abs(massive_check["both_bog_direct_massive"] - dZ_cps_both_direct_exact) < 1.0e-8
    )

    # Escape Lever 1 exact leading (a / R_core)^2 coefficient = +5 / (384 pi^2) (no leading log):
    phi_s = sp.Symbol("phi_s", positive=True)
    lead_core_sym = sp.simplify(
        -(1 / (sp.pi ** 3)) * sp.Rational(1, 2)
        * sp.integrate((sp.cos(phi_s) ** 2 - sp.Rational(1, 3) * sp.sin(phi_s) ** 2) * (sp.sin(phi_s) ** 6), (phi_s, 0, sp.pi / 2))
    )
    lead_core_coeff_exact = bool(sp.simplify(lead_core_sym - 5 / (384 * sp.pi ** 2)) == 0)
    lead_core_coeff_val = 5.0 / (384.0 * (math.pi ** 2))

    lever1_cps_rows: List[Dict[str, Any]] = []
    for ratio_val in (1.0e-1, 1.0e-2, 1.0e-3):
        dz_val = _cps_1loop_covariant_core_1d_exact(ratio_val)
        lead_val = lead_core_coeff_val * (ratio_val ** 2)
        lever1_cps_rows.append({
            "a_over_Rcore": float(ratio_val),
            "Delta_c_f_over_g2": float(dz_val),
            "leading_5_over_384pi2_a_over_R_sq": float(lead_val),
            "abs_ratio_to_direct_massive": float(abs(dz_val) / abs(dZ_cps_bog_direct_exact)),
        })

    drop_1e1_to_1e2 = abs(lever1_cps_rows[0]["Delta_c_f_over_g2"]) / abs(lever1_cps_rows[1]["Delta_c_f_over_g2"])
    drop_1e2_to_1e3 = abs(lever1_cps_rows[1]["Delta_c_f_over_g2"]) / abs(lever1_cps_rows[2]["Delta_c_f_over_g2"])
    lever1_cps_suppressed = bool(
        all(r["Delta_c_f_over_g2"] > 0.0 for r in lever1_cps_rows)
        and 90.0 < drop_1e1_to_1e2 < 105.0
        and 99.0 < drop_1e2_to_1e3 < 101.0
        and abs(lever1_cps_rows[2]["Delta_c_f_over_g2"] - lever1_cps_rows[2]["leading_5_over_384pi2_a_over_R_sq"]) / lever1_cps_rows[2]["leading_5_over_384pi2_a_over_R_sq"] < 1.0e-4
    )

    all_fin = (
        all_numeric_leaves_finite(dipole_rows)
        and all_numeric_leaves_finite(lever1_cps_rows)
        and all_numeric_leaves_finite(massive_check)
        and all(is_finite_real(v) for v in (
            max_dipole_rel_err, delta_lv_planck_core, dZ_cps_bog_num,
            dZ_cps_bog_cyl_sub_exact, dZ_cps_bog_direct_exact, cps_bog_num_err,
            dZ_cps_both_cyl_sub_exact, dZ_cps_both_direct_exact,
            lead_core_coeff_val, drop_1e1_to_1e2, drop_1e2_to_1e3,
        ))
    )

    passed = bool(
        all_fin
        and pt_4_3_exact
        and dipole_limits_exact
        and max_dipole_rel_err < 1.0e-4
        and delta_lv_planck_core < 1.0e-45
        and a0_k4_first_surface_term_exact
        and cps_k4_exact
        and cps_bog_exact_closed
        and cps_bog_num_err < 1.0e-13
        and cps_both_bog_exact
        and massive_ir_verified
        and lead_core_coeff_exact
        and lever1_cps_suppressed
    )

    return {
        "module": "P17B",
        "executed_ok": True,
        "passed": passed,
        "moving_charge_em_self_action": {
            "pointlike_4_3_anomaly_exact": pt_4_3_exact,
            "pointlike_delta_LV": float(1.0 / 3.0),
            "dipole_core_limits_exact": dipole_limits_exact,
            "dipole_core_asymp_formula": "(4 / (3 * pi)) * (a / R_core)^3",
            "max_dipole_quad_vs_exact_rel_err": float(max_dipole_rel_err),
            "em_only_delta_LV_at_Rcore_1e_20m_a_1e_35m": float(delta_lv_planck_core),
            "dipole_scan": dipole_rows,
        },
        "cps_1loop_fermion_bogoliubov": {
            "first_principles_yukawa_integrand_exact": yukawa_integrand_exact,
            "a0_massive_k4_first_cylinder_surface_term_exact": a0_k4_first_surface_term_exact,
            "k4_integral_exact": cps_k4_exact,
            "pointlike_bogoliubov_dc_f_over_g2_direct_massive_formula": "+1 / (24 * pi^2)",
            "pointlike_bogoliubov_dc_f_over_g2_cyl_sub_formula": "+1 / (48 * pi^2)",
            "pointlike_bogoliubov_exact_closed": cps_bog_exact_closed,
            "pointlike_bogoliubov_dc_f_over_g2_direct_massive_exact": float(dZ_cps_bog_direct_exact),
            "pointlike_bogoliubov_dc_f_over_g2_cyl_sub_exact": float(dZ_cps_bog_cyl_sub_exact),
            "pointlike_bogoliubov_dc_f_over_g2_cyl_sub_num": float(dZ_cps_bog_num),
            "pointlike_num_abs_err": float(cps_bog_num_err),
            "equal_dispersion_both_bogoliubov_direct_massive_formula": "+(7 - 6 * ln(2)) / (96 * pi^2)",
            "equal_dispersion_both_bogoliubov_cyl_sub_formula": "+(5 - 6 * ln(2)) / (96 * pi^2)",
            "equal_dispersion_both_bogoliubov_exact": cps_both_bog_exact,
            "equal_dispersion_both_bogoliubov_dc_f_over_g2_direct_massive": float(dZ_cps_both_direct_exact),
            "equal_dispersion_both_bogoliubov_dc_f_over_g2_cyl_sub": float(dZ_cps_both_cyl_sub_exact),
            "massive_ma_1e_4_ir_verification": massive_check,
            "massive_ir_prescription_verified": massive_ir_verified,
            "lever1_leading_coeff_formula": "+5 / (384 * pi^2)",
            "lever1_leading_coeff_exact": lead_core_coeff_exact,
            "lever1_covariant_core_drop_1e1_to_1e2": float(drop_1e1_to_1e2),
            "lever1_covariant_core_drop_1e2_to_1e3": float(drop_1e2_to_1e3),
            "lever1_covariant_core_suppressed": lever1_cps_suppressed,
            "lever1_cps_scan": lever1_cps_rows,
        },
        "diagnostics": {
            "all_finite": all_fin,
        },
    }


# =============================================================================
# MODULE P17C: Gauge-Invariant Pauli-Villars Photon Vacuum-Polarization Backdoor
# =============================================================================

_MP_LEGGAUSS_CACHE: Dict[Tuple[int, int], Tuple[Tuple[Any, ...], Tuple[Any, ...]]] = {}


def _mp_leggauss(n: int, dps: int) -> Tuple[Tuple[Any, ...], Tuple[Any, ...]]:
    """
    Deterministic, cached multiprecision Gauss-Legendre nodes and weights on [-1, 1] at working
    precision `dps`, refined from binary64 seeds by Newton's method on the Legendre polynomial P_n.
    """
    key = (int(n), int(dps))
    if key in _MP_LEGGAUSS_CACHE:
        return _MP_LEGGAUSS_CACHE[key]
    with mp.workdps(dps + 15):
        xg0, _ = np.polynomial.legendre.leggauss(n)
        tol = mp.mpf(10) ** (-(dps + 8))
        nodes: List[Any] = []
        weights: List[Any] = []
        for x0 in xg0:
            x = mp.mpf(float(x0))
            for _ in range(8):
                p0 = mp.mpf(1)
                p1 = x
                for k in range(2, n + 1):
                    pk = ((2 * k - 1) * x * p1 - (k - 1) * p0) / k
                    p0, p1 = p1, pk
                dp = n * (x * p1 - p0) / (x * x - 1)
                dx = p1 / dp
                x -= dx
                if abs(dx) < tol:
                    break
            p0 = mp.mpf(1)
            p1 = x
            for k in range(2, n + 1):
                pk = ((2 * k - 1) * x * p1 - (k - 1) * p0) / k
                p0, p1 = p1, pk
            dp = n * (x * p1 - p0) / (x * x - 1)
            w = 2 / ((1 - x * x) * dp * dp)
            nodes.append(x)
            weights.append(w)
    res = (tuple(nodes), tuple(weights))
    _MP_LEGGAUSS_CACHE[key] = res
    return res


def _pv_power_2nd_diff_mp(A: Any, m0_2: Any, m1_2: Any, p_half: Any) -> Any:
    """
    Cancellation-free arbitrary-precision second difference:
      (A + m0^2)^(-p/2) - 2 (A + m1^2)^(-p/2) + (A + 2 m1^2 - m0^2)^(-p/2)
    using the exact convergent even Taylor series when |(m1^2 - m0^2) / (A + m1^2)| < 0.05,
    terminated dynamically to full working precision (mp.mp.dps - 5 digits).
    """
    B = A + m1_2
    delta = m1_2 - m0_2
    x = delta / B
    if abs(x) >= mp.mpf("0.05"):
        return (A + m0_2) ** (-p_half) - 2 * (B ** (-p_half)) + (A + 2 * m1_2 - m0_2) ** (-p_half)
    x2 = x * x
    tol = mp.mpf(10) ** (-(mp.mp.dps - 5))
    total = mp.mpf(0)
    poch = mp.mpf(1)
    fact = mp.mpf(1)
    xpow = mp.mpf(1)
    for n in range(1, 80):
        k1 = 2 * n - 2
        k2 = 2 * n - 1
        poch *= (p_half + k1) * (p_half + k2)
        fact *= (2 * n - 1) * (2 * n)
        xpow *= x2
        term = 2 * (poch / fact) * xpow
        total += term
        if abs(term) <= tol * abs(total):
            break
    return total * (B ** (-p_half))


def _pv_power_2nd_diff_deltaA_mp(r2: Any, dA: Any, m0_2: Any, m1_2: Any, p_half: Any) -> Any:
    """
    Cancellation-free evaluation of _pv_power_2nd_diff_mp(r2 + dA, ...) - _pv_power_2nd_diff_mp(r2, ...)
    for dA = alpha^2 * r^4 >= 0: uses the exact derivative Taylor series in dA when
    dA <= 1e-2 * (r^2 + min(m0^2, m1^2, 2*m1^2 - m0^2)), guaranteeing uniform convergence across all
    three PV species regardless of whether m_0 <= M or M < m_0 < sqrt(2) * M.
    """
    m2_2 = 2 * m1_2 - m0_2
    m_min_2 = min(m0_2, m1_2, m2_2)
    if dA <= mp.mpf("1e-2") * (r2 + m_min_2):
        tol = mp.mpf(10) ** (-(mp.mp.dps - 5))
        total = mp.mpf(0)
        coeff = mp.mpf(1)
        for k in range(1, 90):
            coeff *= -(p_half + k - 1) * dA / k
            term = coeff * _pv_power_2nd_diff_mp(r2, m0_2, m1_2, p_half + k)
            total += term
            if abs(term) <= tol * abs(total):
                break
        return total
    return _pv_power_2nd_diff_mp(r2 + dA, m0_2, m1_2, p_half) - _pv_power_2nd_diff_mp(r2, m0_2, m1_2, p_half)


def _pv_scalar_qed_shift_mp(a_val: float, m_val: float, M_val: float) -> float:
    """
    High-precision composite multiprecision Gauss-Legendre quadrature of the gauge-invariant
    2-ghost Pauli-Villars transverse photon speed shift Delta(c_gamma^2)^PV / e^2 = (Z_z^PV - Z_4^PV) / e^2
    with c_0 = +1 (m_0 = m), c_1 = -2 (m_1 = M), c_2 = +1 (m_2 = sqrt(2 M^2 - m^2)),
    nondimensionalized by M_val (alpha = a * M, mu = m / M) with multiprecision log-grid coordinates,
    multiprecision Gauss-Legendre nodes/weights, analytic alpha^2-factored difference expansion, and
    adaptive refinement when severe cancellation occurs near a zero crossing.
    Supported domain: finite a >= 0, 0 < m < sqrt(2) * M, and M > 0 (with binary64-representable output).
    """
    af = _to_exact_binary64(a_val, "a_val")
    mf = _to_exact_binary64(m_val, "m_val")
    Mf = _to_exact_binary64(M_val, "M_val")
    if af < 0.0 or mf <= 0.0 or Mf <= 0.0:
        raise ValueError("require a_val >= 0, m_val > 0, M_val > 0")
    with mp.workdps(60):
        if (mp.mpf(mf) / mp.mpf(Mf)) ** 2 >= 2:
            raise ValueError("require m_val < sqrt(2) * M_val for real PV mass M_2")

    def _integrate_pass(dps: int, n_gl: int, pad: int) -> Tuple[Any, Any]:
        xg_m, wg_m = _mp_leggauss(n_gl, dps)
        with mp.workdps(dps):
            M_m = mp.mpf(Mf)
            m_m = mp.mpf(mf)
            a_m = mp.mpf(af)
            mu_m = m_m / M_m
            al_m = a_m * M_m
            al2 = al_m * al_m
            m0_2 = mu_m * mu_m
            m1_2 = mp.mpf(1)
            pi_m = mp.pi
            p15, p25, p35 = mp.mpf("1.5"), mp.mpf("2.5"), mp.mpf("3.5")

            def eval_at_0(r2: Any) -> Any:
                dW5 = _pv_power_2nd_diff_mp(r2, m0_2, m1_2, p25)
                dW7 = _pv_power_2nd_diff_mp(r2, m0_2, m1_2, p35)
                dz4 = r2 * (pi_m / 6) * dW5
                dzz = -4 * ((r2 * r2 / 15) * (5 * pi_m / 16) * dW7 - (r2 / 6) * (3 * pi_m / 8) * dW5)
                return r2 * (dzz - dz4) / (4 * pi_m ** 3)

            def eval_diff(r2: Any) -> Any:
                ar2 = al2 * r2
                dA = ar2 * r2
                A = r2 + dA
                w2p = 1 + 2 * ar2
                dw2p2 = 4 * ar2 * (1 + ar2)
                dw2p3 = 2 * ar2 * (3 + 6 * ar2 + 4 * ar2 * ar2)
                dw2p4 = 8 * ar2 * (1 + 3 * ar2 + 4 * ar2 * ar2 + 2 * ar2 * ar2 * ar2)

                dW3_A = _pv_power_2nd_diff_mp(A, m0_2, m1_2, p15)
                dW5_A = _pv_power_2nd_diff_mp(A, m0_2, m1_2, p25)
                dW7_A = _pv_power_2nd_diff_mp(A, m0_2, m1_2, p35)
                ddW5 = _pv_power_2nd_diff_deltaA_mp(r2, dA, m0_2, m1_2, p25)
                ddW7 = _pv_power_2nd_diff_deltaA_mp(r2, dA, m0_2, m1_2, p35)

                ddz4 = r2 * (pi_m / 6) * (dw2p2 * dW5_A + ddW5)
                ddzz = -4 * (
                    (r2 * r2 / 15) * (5 * pi_m / 16) * (dw2p4 * dW7_A + ddW7)
                    - (r2 / 6) * (3 * pi_m / 8) * (dw2p3 * dW5_A + ddW5)
                    - (r2 * r2 / 15) * (w2p * w2p) * (2 * al2) * (3 * pi_m / 8) * dW5_A
                    + (r2 / 3) * al2 * w2p * (pi_m / 2) * dW3_A
                )
                return r2 * (ddzz - ddz4) / (4 * pi_m ** 3)

            def f_u(u: Any) -> Any:
                r = mp.exp(u)
                r2 = r * r
                return r * (eval_diff(r2) if al_m > 0 else eval_at_0(r2))

            scales_mp = [mu_m, mp.mpf(1), mp.sqrt(2 - m0_2)]
            if al_m > 0:
                scales_mp.extend([1 / al_m, 1 / mp.sqrt(al_m)])
            u_pts = sorted(set(mp.log(s) for s in scales_mp))
            grid = [u_pts[0] - mp.mpf(pad)] + u_pts + [u_pts[-1] + mp.mpf(pad)]
            subgrid = [grid[0]]
            for i in range(len(grid) - 1):
                du = grid[i + 1] - grid[i]
                if du <= 0:
                    continue
                step = 2.0 if du <= 60 else 3.0
                nseg = max(1, int(math.ceil(float(du) / step)))
                for j in range(1, nseg + 1):
                    subgrid.append(grid[i] + du * j / nseg)

            tot = mp.mpf(0)
            tot_abs = mp.mpf(0)
            half_c = mp.mpf("0.5")
            for i in range(len(subgrid) - 1):
                mid = (subgrid[i] + subgrid[i + 1]) * half_c
                half = (subgrid[i + 1] - subgrid[i]) * half_c
                for xk, wk in zip(xg_m, wg_m):
                    contrib = half * wk * f_u(mid + half * xk)
                    tot += contrib
                    tot_abs += abs(contrib)
            return tot, tot_abs

    tot, tot_abs = _integrate_pass(60, 32, 18)
    if af > 0.0 and tot_abs > 0 and abs(tot) < mp.mpf("1e-10") * tot_abs:
        tot_ref, tot_abs_ref = _integrate_pass(85, 48, 24)
        with mp.workdps(85):
            if abs(tot_ref - tot) > mp.mpf("1e-18") * max(abs(tot_ref), mp.mpf("1e-300")) or abs(tot_ref) < mp.mpf("1e-22") * tot_abs_ref:
                tot_ref, _ = _integrate_pass(115, 64, 30)
        tot = tot_ref
    return _mpf_to_exact_binary64(tot, "PV shift")


def _ind_pv_zb_minus_z4_mp(a_val: float, m_val: float, M_val: float) -> float:
    """
    Completely independent validator integral for the gauge-invariant 2-ghost PV photon speed
    shift Delta(c_gamma^2)^PV / e^2 = (Z_B^PV - Z_4^PV) / e^2 using the constant-magnetic-field
    susceptibility representation:
      Z_B^PV / e^2 = (1 / (24 pi^2)) int_0^oo dr sum_j c_j (1 + 2 a^2 r^2) / W_j
      Z_4^PV / e^2 = (1 / (24 pi^2)) int_0^oo dr sum_j c_j r^4 (1 + 2 a^2 r^2)^2 / W_j^5
    (self-contained; does NOT share the 4-term momentum-expansion kernel or helpers of
    _pv_scalar_qed_shift_mp). Uses multiprecision Gauss-Legendre nodes/weights and adaptive
    refinement near zero crossings. Supports a >= 0 (with 16-point multiprecision Gauss-Legendre
    quadrature on [0, r_lo] for a = 0), 0 < m < sqrt(2) * M, M > 0, and all PV mass orderings.
    """
    af = _to_exact_binary64(a_val, "a_val")
    mf = _to_exact_binary64(m_val, "m_val")
    Mf = _to_exact_binary64(M_val, "M_val")
    if af < 0.0 or mf <= 0.0 or Mf <= 0.0:
        raise ValueError("require a_val >= 0, m_val > 0, M_val > 0")
    with mp.workdps(60):
        if (mp.mpf(mf) / mp.mpf(Mf)) ** 2 >= 2:
            raise ValueError("require m_val < sqrt(2) * M_val for real PV mass M_2")

    def _integrate_mag_pass(dps: int, n_gl: int, pad: int) -> Tuple[Any, Any]:
        xg_m, wg_m = _mp_leggauss(n_gl, dps)
        xg16_m, wg16_m = _mp_leggauss(16, dps) if af == 0.0 else ((), ())
        with mp.workdps(dps):
            M_m = mp.mpf(Mf)
            mu_m = mp.mpf(mf) / M_m
            al_m = mp.mpf(af) * M_m
            al2 = al_m * al_m
            mu2 = mu_m * mu_m
            m1_2 = mp.mpf(1)
            m2_2 = 2 - mu2
            m_min_2 = min(mu2, m1_2, m2_2)
            pref = 1 / (24 * mp.pi ** 2)
            p05, p25 = mp.mpf("0.5"), mp.mpf("2.5")
            ser_tol = mp.mpf(10) ** (-(dps - 5))

            def mag_2diff(A_arg: Any, p_exp: Any) -> Any:
                B = A_arg + m1_2
                x = (m1_2 - mu2) / B
                if abs(x) >= mp.mpf("0.2"):
                    return (A_arg + mu2) ** (-p_exp) - 2 * (B ** (-p_exp)) + (A_arg + m2_2) ** (-p_exp)
                x2 = x * x
                tot_d = mp.mpf(0)
                poch = mp.mpf(1)
                fact = mp.mpf(1)
                xpow = mp.mpf(1)
                for n in range(1, 90):
                    poch *= (p_exp + 2 * n - 2) * (p_exp + 2 * n - 1)
                    fact *= (2 * n - 1) * (2 * n)
                    xpow *= x2
                    term = 2 * (poch / fact) * xpow
                    tot_d += term
                    if abs(term) <= ser_tol * abs(tot_d):
                        break
                return tot_d * (B ** (-p_exp))

            def mag_2diff_dA(r2: Any, dA: Any, p_exp: Any) -> Any:
                if dA <= mp.mpf("1e-2") * (r2 + m_min_2):
                    tot_t = mp.mpf(0)
                    coeff = mp.mpf(1)
                    for k in range(1, 90):
                        coeff *= -(p_exp + k - 1) * dA / k
                        term = coeff * mag_2diff(r2, p_exp + k)
                        tot_t += term
                        if abs(term) <= ser_tol * abs(tot_t):
                            break
                    return tot_t
                return mag_2diff(r2 + dA, p_exp) - mag_2diff(r2, p_exp)

            def f_u(u: Any) -> Any:
                r = mp.exp(u)
                r2 = r * r
                if al_m == 0:
                    return r * (mag_2diff(r2, p05) - (r2 * r2) * mag_2diff(r2, p25)) * pref
                ar2 = al2 * r2
                dA = ar2 * r2
                A = r2 + dA
                dw2p2 = 4 * ar2 * (1 + ar2)
                t1 = 2 * ar2 * mag_2diff(A, p05) + mag_2diff_dA(r2, dA, p05)
                t2 = (r2 * r2) * (dw2p2 * mag_2diff(A, p25) + mag_2diff_dA(r2, dA, p25))
                return r * (t1 - t2) * pref

            scales_mp = [mu_m, mp.mpf(1), mp.sqrt(m2_2)]
            if al_m > 0:
                scales_mp.extend([1 / al_m, 1 / mp.sqrt(al_m)])
            u_pts = sorted(set(mp.log(s) for s in scales_mp))
            grid = [u_pts[0] - mp.mpf(pad)] + u_pts + [u_pts[-1] + mp.mpf(pad)]
            subgrid = [grid[0]]
            for i in range(len(grid) - 1):
                du = grid[i + 1] - grid[i]
                if du <= 0:
                    continue
                step = 2.0 if du <= 60 else 3.0
                nseg = max(1, int(math.ceil(float(du) / step)))
                for j in range(1, nseg + 1):
                    subgrid.append(grid[i] + du * j / nseg)

            tot = mp.mpf(0)
            tot_abs = mp.mpf(0)
            half_c = mp.mpf("0.5")
            if al_m == 0:
                # 16-point multiprecision Gauss-Legendre quadrature over [0, r_lo] in r
                r_lo = mp.exp(grid[0])
                for xk, wk in zip(xg16_m, wg16_m):
                    r = r_lo * (xk + 1) * half_c
                    r2 = r * r
                    contrib = (r_lo * half_c) * wk * (mag_2diff(r2, p05) - (r2 * r2) * mag_2diff(r2, p25)) * pref
                    tot += contrib
                    tot_abs += abs(contrib)
            for i in range(len(subgrid) - 1):
                mid = (subgrid[i] + subgrid[i + 1]) * half_c
                half = (subgrid[i + 1] - subgrid[i]) * half_c
                for xk, wk in zip(xg_m, wg_m):
                    contrib = half * wk * f_u(mid + half * xk)
                    tot += contrib
                    tot_abs += abs(contrib)
            return tot, tot_abs

    tot, tot_abs = _integrate_mag_pass(60, 32, 18)
    if af > 0.0 and tot_abs > 0 and abs(tot) < mp.mpf("1e-10") * tot_abs:
        tot_ref, tot_abs_ref = _integrate_mag_pass(85, 48, 24)
        with mp.workdps(85):
            if abs(tot_ref - tot) > mp.mpf("1e-18") * max(abs(tot_ref), mp.mpf("1e-300")) or abs(tot_ref) < mp.mpf("1e-22") * tot_abs_ref:
                tot_ref, _ = _integrate_mag_pass(115, 64, 30)
        tot = tot_ref
    return _mpf_to_exact_binary64(tot, "PV magnetic shift")


def _pv_sqrt_Ma_asymp_coeff() -> float:
    """
    Exact leading coefficient C_hard in Delta(c_gamma^2)^PV / e^2 ~ C_hard * sqrt(M_PV * a)
    for M_PV * a >> 1 (m << M_PV), from the rescaled Lifshitz z=2 integral:
      C_hard = (1 / (4 pi^3)) * (2 - 2^(1/4)) * int_0^oo [ (2 pi / 15) - 2 pi y^6 (y^8 + y^4 - 10) / (15 (y^4 + 1)^(7/2)) ] dy.
    """
    def f_y(y: float) -> float:
        y4 = y ** 4
        y6 = (y * y) * y4
        denom = (y4 + 1.0) ** 3.5
        tail = (2.0 * math.pi / 15.0) * y6 * (y4 * y4 + y4 - 10.0) / denom
        return (2.0 * math.pi / 15.0) - tail

    val, _ = spi.quad(f_y, 0.0, np.inf, epsabs=1.0e-15, epsrel=1.0e-13, limit=200)
    return float((1.0 / (4.0 * (math.pi ** 3))) * (2.0 - (2.0 ** 0.25)) * val)


def _bogoliubov_vp_r_le_1overa_massive(ma_val: float) -> float:
    """
    Single-species Bogoliubov (Z_z - Z_4)/e^2 over the exact physical interval r in [0, 1/a]
    (units a = 1) at mass m*a = ma_val, using mass-adapted interior breakpoints strictly inside
    (0, 1) while always retaining r = 0 and r = 1. Supported domain: 1e-20 <= ma_val <= 1e6.
    """
    ma_f = _to_exact_binary64(ma_val, "ma_val")
    if not (1.0e-20 <= ma_f <= 1.0e6):
        raise ValueError("ma_val must be finite in [1e-20, 1e6]")
    m2 = ma_f * ma_f

    def integrand_r(r: float) -> float:
        r2 = r * r
        W2 = r2 + r2 * r2 + m2
        W = math.sqrt(W2)
        W3 = W2 * W
        W5 = W3 * W2
        W7 = W5 * W2
        w2p = 1.0 + 2.0 * r2
        w2pp = 2.0
        z4 = (r2 * (w2p * w2p)) * (math.pi / (6.0 * W5))
        zz = -4.0 * (
            (r2 * r2 / 15.0) * (w2p ** 4) * (5.0 * math.pi / (16.0 * W7))
            - (r2 / 3.0) * (0.5 * (w2p ** 3)) * (3.0 * math.pi / (8.0 * W5))
            - (r2 * r2 / 15.0) * (w2p ** 2) * w2pp * (3.0 * math.pi / (8.0 * W5))
            + (r2 / 3.0) * w2p * (math.pi / (2.0 * W3))
        )
        return r2 * (zz - z4) / (4.0 * (math.pi ** 3))

    if ma_f < 1.0:
        lo_exp = int(math.floor(math.log10(ma_f))) - 2
        pts = [0.0] + [10.0 ** k for k in range(lo_exp, 0)] + [0.5, 1.0]
    else:
        pts = [0.0, 0.1, 0.5, 1.0]
    pts = sorted(set(p for p in pts if 0.0 <= p <= 1.0))

    xg, wg = np.polynomial.legendre.leggauss(48)
    tot = 0.0
    for a_p, b_p in zip(pts[:-1], pts[1:]):
        mid = 0.5 * (a_p + b_p)
        half = 0.5 * (b_p - a_p)
        for xk, wk in zip(xg, wg):
            tot += half * float(wk) * integrand_r(mid + half * float(xk))
    return float(tot)


def run_p17c_photon_vp_backdoor() -> Dict[str, Any]:
    # ------------------------------------------------------------------
    # 1. First-Principles 4D Minimal Coupling (Temporal Gauge Transverse Sector) & Algebraic Identities
    # ------------------------------------------------------------------
    k4_r, kx_r, ky_r, kz_r, q4_r, qz_r, a_r, m_r = sp.symbols("k4_r kx_r ky_r kz_r q4_r qz_r a_r m_r", real=True)
    r2_0 = kx_r ** 2 + ky_r ** 2 + kz_r ** 2
    D0_0 = k4_r ** 2 + r2_0 + (a_r ** 2) * (r2_0 ** 2) + m_r ** 2
    w2p_0 = 1 + 2 * (a_r ** 2) * r2_0
    w2pp_0 = 2 * (a_r ** 2)

    pi0_expr = 2 * (1 + 2 * (a_r ** 2) * r2_0 + 4 * (a_r ** 2) * (kx_r ** 2)) / D0_0 - 4 * (kx_r ** 2) * (w2p_0 ** 2) / (D0_0 ** 2)
    tot_deriv_kx = sp.diff(2 * kx_r * w2p_0 / D0_0, kx_r)
    pi0_total_deriv_exact = bool(sp.expand(sp.cancel((pi0_expr - tot_deriv_kx) * (D0_0 ** 2))) == 0)

    r2_m = kx_r ** 2 + ky_r ** 2 + (kz_r - qz_r / 2) ** 2
    r2_p = kx_r ** 2 + ky_r ** 2 + (kz_r + qz_r / 2) ** 2
    D_m = (k4_r - q4_r / 2) ** 2 + r2_m + (a_r ** 2) * (r2_m ** 2) + m_r ** 2
    D_p = (k4_r + q4_r / 2) ** 2 + r2_p + (a_r ** 2) * (r2_p ** 2) + m_r ** 2
    f_vp = -(4 * (kx_r ** 2) * ((1 + (a_r ** 2) * (r2_m + r2_p)) ** 2)) / (D_m * D_p)
    c_q4_sym = sp.diff(f_vp.subs(qz_r, 0), q4_r, 2).subs(q4_r, 0) / 2
    c_qz_sym = sp.diff(f_vp.subs(q4_r, 0), qz_r, 2).subs(qz_r, 0) / 2

    z4_closed = -4 * (kx_r ** 2) * (w2p_0 ** 2) * (k4_r ** 2 - sp.Rational(1, 2) * D0_0) / (D0_0 ** 4)
    zz_closed = -4 * (kx_r ** 2) * (
        ((w2p_0 ** 2) * (kz_r ** 2) - D0_0 * (sp.Rational(1, 2) * w2p_0 + w2pp_0 * (kz_r ** 2))) * (w2p_0 ** 2) / (D0_0 ** 4)
        + (a_r ** 2) * w2p_0 / (D0_0 ** 2)
    )
    minimal_coupling_identities_exact = bool(
        pi0_total_deriv_exact
        and sp.expand(sp.cancel((c_q4_sym - z4_closed) * (D0_0 ** 4))) == 0
        and sp.expand(sp.cancel((c_qz_sym - zz_closed) * (D0_0 ** 4))) == 0
    )

    r_s, a_s, m_s, M_s, Lam_s, psi_s, mu_s = sp.symbols("r_s a_s m_s M_s Lam_s psi_s mu_s", positive=True)
    ang_integrand = sp.sin(psi_s) ** 2 * (sp.Rational(1, 2) * sp.sin(psi_s) ** 2 * (1 - mu_s ** 2)) * (
        sp.sin(psi_s) ** 2 * mu_s ** 2 - sp.cos(psi_s) ** 2
    )
    o4_exact_zero = bool(sp.simplify(sp.integrate(sp.integrate(ang_integrand, (mu_s, -1, 1)), (psi_s, 0, sp.pi))) == 0)

    # ------------------------------------------------------------------
    # 2. Sharp 3D Spatial Cylinder Regulator Artifact Warning (a = 0, Single Species)
    # ------------------------------------------------------------------
    W = sp.sqrt(r_s ** 2 + a_s ** 2 * r_s ** 4 + m_s ** 2)
    w2p = 1 + 2 * a_s ** 2 * r_s ** 2
    w2pp = 2 * a_s ** 2
    z4_k4 = -4 * (r_s ** 2 / 3) * (w2p ** 2) * (-sp.pi / (8 * W ** 5))
    zz_k4 = -4 * (
        (r_s ** 4 / 15) * (w2p ** 4) * (5 * sp.pi / (16 * W ** 7))
        - (r_s ** 2 / 3) * (w2p ** 3 / 2) * (3 * sp.pi / (8 * W ** 5))
        - (r_s ** 4 / 15) * (w2p ** 2) * w2pp * (3 * sp.pi / (8 * W ** 5))
        + (r_s ** 2 / 3) * a_s ** 2 * w2p * (sp.pi / (2 * W ** 3))
    )

    # Verify cylinder mass surface formula directly by differentiating the radial flux primitive
    #   d/dr [ r^3 (1 + 2 a^2 r^2) / (6 pi^2 W(r)) ] == (4 pi / (2 pi)^4) * int dk4 (r^2 * <pi0>_ang)
    #   where <pi0>_ang = (2/3) * (1/r^2) * d/dr [ r^3 (1 + 2 a^2 r^2) / D_0 ] (3D divergence theorem!):
    pi0_single_lam = (Lam_s ** 3 * (1 + 2 * a_s ** 2 * Lam_s ** 2)) / (6 * sp.pi ** 2 * sp.sqrt(Lam_s ** 2 + a_s ** 2 * Lam_s ** 4 + m_s ** 2))
    # Independent volume derivative of the k4-integrated radial flux:
    pi0_vol_integrand_k4 = sp.simplify(
        (4 * sp.pi / (2 * sp.pi) ** 4) * r_s ** 2
        * (2 * (1 + 2 * a_s ** 2 * r_s ** 2 + sp.Rational(4, 3) * a_s ** 2 * r_s ** 2) * (sp.pi / W)
           - 4 * (r_s ** 2 / 3) * (w2p ** 2) * (sp.pi / (2 * W ** 3)))
    )
    pi0_prim_deriv_diff = sp.simplify(sp.diff(pi0_single_lam.subs(Lam_s, r_s), r_s) - pi0_vol_integrand_k4)
    pi0_a0_formula_exact = bool(
        pi0_prim_deriv_diff == 0
        and sp.simplify(pi0_single_lam.subs(a_s, 0) - Lam_s ** 3 / (6 * sp.pi ** 2 * sp.sqrt(Lam_s ** 2 + m_s ** 2))) == 0
    )

    diff_a0 = sp.simplify((r_s ** 2 * (zz_k4 - z4_k4)).subs(a_s, 0))
    int_a0_lam = sp.simplify((4 * sp.pi / (2 * sp.pi) ** 4) * sp.integrate(diff_a0, (r_s, 0, Lam_s)))
    expected_cyl_lam = (1 / (240 * sp.pi ** 2)) * (Lam_s / sp.sqrt(Lam_s ** 2 + m_s ** 2)) ** 5
    cyl_finite_lam_exact = bool(sp.simplify(int_a0_lam - expected_cyl_lam) == 0)
    cyl_inf_val = 1.0 / (240.0 * (math.pi ** 2))

    # ------------------------------------------------------------------
    # 3. Bogoliubov Lifshitz z = 2 Tails & Massless-First vs Massive-(ma->0+) IR Diagnostic
    # ------------------------------------------------------------------
    z4_asymp_lead = sp.simplify(sp.limit((r_s ** 2 * z4_k4).subs(m_s, 0) * r_s ** 2, r_s, sp.oo))
    zz_asymp_lead = sp.simplify(sp.limit((r_s ** 2 * zz_k4).subs(m_s, 0), r_s, sp.oo))
    lifshitz_uv_exact = bool(
        sp.simplify(z4_asymp_lead - 2 * sp.pi / (3 * a_s)) == 0
        and sp.simplify(zz_asymp_lead - 2 * sp.pi * a_s / 15) == 0
    )
    s_t = sp.Symbol("s_t", positive=True)
    expr_m0 = sp.simplify((r_s ** 2 * (zz_k4 - z4_k4)).subs({a_s: 1, m_s: 0}))
    integrand_m0_s = sp.simplify(expr_m0.subs(r_s, sp.sqrt(s_t ** 2 - 1)) * s_t / sp.sqrt(s_t ** 2 - 1))
    bog_m0_exact_sym = sp.simplify((4 * sp.pi / (2 * sp.pi) ** 4) * sp.integrate(integrand_m0_s, (s_t, 1, sp.sqrt(2))))
    bog_m0_expected_sym = (521 * sp.sqrt(2) - 824) / (5760 * sp.pi ** 2)
    bog_m0_closed_exact = bool(sp.simplify(bog_m0_exact_sym - bog_m0_expected_sym) == 0)
    bog_m0_val = float(bog_m0_expected_sym)
    bog_massive_lim_val = bog_m0_val + cyl_inf_val
    bog_massive_ma1e4_num = _bogoliubov_vp_r_le_1overa_massive(1.0e-4)
    bog_ir_diff_verified = bool(abs(bog_massive_ma1e4_num - bog_massive_lim_val) < 1.0e-8)

    # ------------------------------------------------------------------
    # 4. Gauge-Invariant 2-Ghost Pauli-Villars Completion (Continuum Pi_xx^PV(0,0) == 0)
    # ------------------------------------------------------------------
    M2_sym = sp.sqrt(2 * M_s ** 2 - m_s ** 2)
    x_inv = sp.Symbol("x_inv", positive=True)
    pi0_a0_s = sp.series(pi0_single_lam.subs({a_s: 0, Lam_s: 1 / x_inv}), x_inv, 0, 4).removeO()
    pi0_pv_a0_ser = sp.simplify(pi0_a0_s - 2 * pi0_a0_s.subs(m_s, M_s) + pi0_a0_s.subs(m_s, M2_sym)).subs(x_inv, 1 / Lam_s)
    pi0_ap_s = sp.series(pi0_single_lam.subs(Lam_s, 1 / x_inv), x_inv, 0, 6).removeO()
    pi0_pv_apos_ser = sp.simplify(pi0_ap_s - 2 * pi0_ap_s.subs(m_s, M_s) + pi0_ap_s.subs(m_s, M2_sym)).subs(x_inv, 1 / Lam_s)
    pv_massless_a0_asymp = bool(sp.simplify(pi0_pv_a0_ser - (M_s ** 2 - m_s ** 2) ** 2 / (8 * sp.pi ** 2 * Lam_s ** 2)) == 0)
    pv_massless_apos_asymp = bool(sp.simplify(pi0_pv_apos_ser - (M_s ** 2 - m_s ** 2) ** 2 / (4 * sp.pi ** 2 * a_s ** 3 * Lam_s ** 5)) == 0)

    expr_a = r_s ** 2 * (zz_k4 - z4_k4)
    c_a2_single = sp.simplify(sp.diff(expr_a, a_s, 2).subs(a_s, 0) / 2)
    c_a2_tail = sp.series(c_a2_single, r_s, sp.oo, 2).removeO()
    pv_oa2_tail_exact = bool(sp.simplify(c_a2_tail - (-13 * sp.pi * r_s / 60 + sp.pi * m_s ** 2 / (6 * r_s))) == 0)

    # Exact rescaled Lifshitz z = 2 hard-sea sqrt(M_PV * a) coefficient:
    L_s, y_s = sp.symbols("L_s y_s", positive=True)
    hard_tail_y = sp.simplify(sp.limit((expr_a.subs({r_s: L_s * y_s / a_s, m_s: L_s ** 2 / a_s}) * (L_s / a_s)) / L_s, L_s, sp.oo))
    hard_tail_expected = 2 * sp.pi * (y_s ** 6) * (y_s ** 8 + y_s ** 4 - 10) / (15 * (y_s ** 4 + 1) ** sp.Rational(7, 2))
    hard_tail_kernel_exact = bool(sp.simplify(hard_tail_y - hard_tail_expected) == 0)
    pv_hard_sqrt_coeff_dc2_e2 = _pv_sqrt_Ma_asymp_coeff()
    pv_hard_sqrt_coeff_dc_c = 0.5 * (4.0 * math.pi * ALPHA_EM) * pv_hard_sqrt_coeff_dc2_e2

    m_ref, M_ref = 1.0, 10.0
    M2sq_ref = 2.0 * (M_ref ** 2) - (m_ref ** 2)
    pv_oa2_coeff_ref = -(
        (m_ref ** 2) * math.log(m_ref ** 2)
        - 2.0 * (M_ref ** 2) * math.log(M_ref ** 2)
        + M2sq_ref * math.log(M2sq_ref)
    ) / (48.0 * (math.pi ** 2))

    pv_a0_benchmark = _pv_scalar_qed_shift_mp(0.0, m_ref, M_ref)

    pv_pointlike_rows: List[Dict[str, Any]] = []
    for M_pt in (10.0, 100.0, 1000.0):
        v_pt = _pv_scalar_qed_shift_mp(1.0, 1.0e-3, M_pt)
        dc_pt = 0.5 * (4.0 * math.pi * ALPHA_EM) * v_pt
        pv_pointlike_rows.append({
            "M_PV_times_a": float(M_pt),
            "Delta_c_gamma_sq_over_e2": float(v_pt),
            "ratio_to_sqrt_M_PV_a": float(v_pt / math.sqrt(M_pt)),
            "delta_c_gamma_over_c_one_scalar": float(dc_pt),
        })
    pv_pointlike_grows = bool(
        hard_tail_kernel_exact
        and 5.79e-3 < pv_hard_sqrt_coeff_dc2_e2 < 5.81e-3
        and pv_pointlike_rows[0]["Delta_c_gamma_sq_over_e2"] > 5.0e-3
        and pv_pointlike_rows[1]["Delta_c_gamma_sq_over_e2"] > 4.0 * pv_pointlike_rows[0]["Delta_c_gamma_sq_over_e2"]
        and pv_pointlike_rows[2]["Delta_c_gamma_sq_over_e2"] > 3.0 * pv_pointlike_rows[1]["Delta_c_gamma_sq_over_e2"]
        and pv_pointlike_rows[2]["ratio_to_sqrt_M_PV_a"] > 0.90 * pv_hard_sqrt_coeff_dc2_e2
    )

    pv_soft_rows: List[Dict[str, Any]] = []
    for aval in (1.0e-2, 1.0e-3, 1.0e-4, 1.0e-7):
        v_s = _pv_scalar_qed_shift_mp(aval, m_ref, M_ref)
        pred_s = pv_oa2_coeff_ref * (aval ** 2)
        dc_s = 0.5 * (4.0 * math.pi * ALPHA_EM) * v_s
        pv_soft_rows.append({
            "a_over_Rcore_aM": float(aval * M_ref),
            "a_val": float(aval),
            "Delta_c_gamma_sq_over_e2": float(v_s),
            "leading_Oa2_closed_form": float(pred_s),
            "rel_diff_from_Oa2": float(abs(v_s - pred_s) / abs(pred_s)),
            "delta_c_gamma_over_c_one_scalar": float(dc_s),
        })

    pv_ratio_1e2_to_1e3 = abs(pv_soft_rows[1]["Delta_c_gamma_sq_over_e2"]) / abs(pv_soft_rows[2]["Delta_c_gamma_sq_over_e2"])
    pv_suppression_ok = bool(
        abs(pv_a0_benchmark) < 1.0e-17
        and 95.0 < pv_ratio_1e2_to_1e3 < 105.0
        and pv_soft_rows[3]["rel_diff_from_Oa2"] < 1.0e-8
        and abs(pv_soft_rows[3]["delta_c_gamma_over_c_one_scalar"]) < 1.0e-15
    )

    all_fin = (
        all_numeric_leaves_finite(pv_pointlike_rows)
        and all_numeric_leaves_finite(pv_soft_rows)
        and all(is_finite_real(v) for v in (
            cyl_inf_val, bog_m0_val, bog_massive_lim_val, bog_massive_ma1e4_num,
            pv_hard_sqrt_coeff_dc2_e2, pv_hard_sqrt_coeff_dc_c, pv_oa2_coeff_ref,
            pv_a0_benchmark, pv_ratio_1e2_to_1e3,
        ))
    )

    passed = bool(
        all_fin
        and minimal_coupling_identities_exact
        and o4_exact_zero
        and pi0_a0_formula_exact
        and cyl_finite_lam_exact
        and lifshitz_uv_exact
        and bog_m0_closed_exact
        and bog_ir_diff_verified
        and pv_massless_a0_asymp
        and pv_massless_apos_asymp
        and pv_oa2_tail_exact
        and pv_pointlike_grows
        and pv_suppression_ok
    )

    return {
        "module": "P17C",
        "executed_ok": True,
        "passed": passed,
        "minimal_coupling_derivation": {
            "temporal_gauge_4d_minimal_coupling": True,
            "pi0_total_derivative_identity_exact": pi0_total_deriv_exact,
            "z4_and_zz_symbolic_identities_exact": minimal_coupling_identities_exact,
            "o4_shell_average_a0_exact_zero": o4_exact_zero,
        },
        "sharp_cylinder_regulator_artifact": {
            "photon_mass_formula_a0": "Lambda^3 / (6 * pi^2 * sqrt(Lambda^2 + m^2))",
            "breaks_gauge_invariance_photon_mass_exact": pi0_a0_formula_exact,
            "finite_lambda_speed_shift_formula": "(1 / (240 * pi^2)) * (Lambda / sqrt(Lambda^2 + m^2))^5 [midpoint routing]",
            "finite_lambda_speed_shift_exact": cyl_finite_lam_exact,
            "lambda_to_inf_limit_d_cgam2_over_e2": float(cyl_inf_val),
            "vanishes_under_gauge_invariant_pv_at_a0": bool(abs(pv_a0_benchmark) < 1.0e-17),
        },
        "bogoliubov_lifshitz_ir_diagnostic": {
            "Z4_uv_convergent_and_Zz_linear_div_exact": lifshitz_uv_exact,
            "massless_first_r_le_1_over_a_formula": "(521 * sqrt(2) - 824) / (5760 * pi^2)",
            "massless_first_closed_exact": bog_m0_closed_exact,
            "massless_first_d_cgam2_over_e2": float(bog_m0_val),
            "massive_then_ma0_d_cgam2_over_e2_exact": float(bog_massive_lim_val),
            "massive_ma_1e_4_d_cgam2_over_e2_num": float(bog_massive_ma1e4_num),
            "ir_cylinder_difference_1_over_240pi2_verified": bog_ir_diff_verified,
        },
        "gauge_invariant_pauli_villars_completion": {
            "pv_continuum_photon_mass_zero_a0_asymp_Lam_m2": pv_massless_a0_asymp,
            "pv_continuum_photon_mass_zero_apos_asymp_Lam_m5": pv_massless_apos_asymp,
            "pv_oa2_uv_cancellation_exact": pv_oa2_tail_exact,
            "pv_hard_sqrt_Ma_kernel_exact": hard_tail_kernel_exact,
            "pv_hard_sqrt_Ma_asymp_coeff_dc2_over_e2": float(pv_hard_sqrt_coeff_dc2_e2),
            "pv_hard_sqrt_Ma_asymp_coeff_dc_over_c": float(pv_hard_sqrt_coeff_dc_c),
            "pv_a0_benchmark_d_cgam2_over_e2": float(pv_a0_benchmark),
            "pv_oa2_coeff_m1_M10": float(pv_oa2_coeff_ref),
            "pointlike_sea_grows_as_sqrt_M_PV_a": pv_pointlike_grows,
            "pointlike_sea_scan": pv_pointlike_rows,
            "covariant_pv_ratio_aM_1e_2_to_1e_3": float(pv_ratio_1e2_to_1e3),
            "covariant_pv_suppression_verified": pv_suppression_ok,
            "covariant_pv_scan": pv_soft_rows,
            "scope_note": P17C_PV_SCOPE_NOTE,
        },
        "diagnostics": {
            "all_finite": all_fin,
        },
    }


# =============================================================================
# MODULE P17D: Escape Lever 2 & 4D Bulk Dynamic Inertial Loading + Acoustic Gate
# =============================================================================

def _classify_bulk_acoustic_case(v_c: float, cb_c: float) -> Tuple[str, bool, float, Any]:
    """
    Domain-safe, cancellation-free classification of the propagating bulk acoustic Cherenkov channel.
    Uses _to_exact_binary64 (rejecting booleans, Python/NumPy integers > 2^53, and extended-precision
    floats wider than binary64 such as np.longdouble), requires finite v >= 0, c_bulk > 0, and finite
    representable max_kw2_over_k2 = max(-1, ((v - c_b) / c_b) * (v / c_b + 1)).
    Computes the Cherenkov half-angle via min(90.0, 2*arcsin(sqrt(((v - c_b)/v)/2))).
    """
    vf = _to_exact_binary64(v_c, "v_c")
    cbf = _to_exact_binary64(cb_c, "cb_c")
    if vf < 0.0 or cbf <= 0.0:
        raise ValueError("v_c must be >= 0 and cb_c must be > 0")
    if vf == cbf:
        return "grazing", False, 0.0, None
    try:
        diff_ratio = (vf - cbf) / cbf
        sum_ratio = (vf / cbf) + 1.0
        raw_kw2 = diff_ratio * sum_ratio
    except OverflowError as exc:
        raise ValueError("max_kw2_over_k2 is not representable as a finite binary64 float") from exc
    if not math.isfinite(raw_kw2):
        raise ValueError("max_kw2_over_k2 is not representable as a finite binary64 float")
    max_kw2 = max(-1.0, raw_kw2)
    if vf > cbf:
        sin_half = math.sqrt(((vf - cbf) / vf) * 0.5)
        cone_deg = min(90.0, 2.0 * math.degrees(math.asin(min(1.0, sin_half))))
        return "radiating", True, float(max_kw2), float(cone_deg)
    return "evanescent", False, float(max_kw2), None


def run_p17d_incompressible_bulk_and_landau_gate() -> Dict[str, Any]:
    # ------------------------------------------------------------------
    # 1. Exact 4+1D Brane-Bulk Acoustic Boundary-Value Derivation & Static Compliance
    # ------------------------------------------------------------------
    w_s, x_s, t_s, k_s, om_s, cb_s, rhob_s, rhok_s, sig_s, W0_s, pk_s = sp.symbols(
        "w_s x_s t_s k_s om_s cb_s rhob_s rhok_s sig_s W0_s pk_s", positive=True
    )
    kappa = sp.sqrt(k_s ** 2 - om_s ** 2 / cb_s ** 2)
    W_wave = W0_s * sp.exp(sp.I * (k_s * x_s - om_s * t_s))
    phi_p = (sp.I * om_s * W0_s / kappa) * sp.exp(-kappa * w_s) * sp.exp(sp.I * (k_s * x_s - om_s * t_s))
    phi_m = -(sp.I * om_s * W0_s / kappa) * sp.exp(kappa * w_s) * sp.exp(sp.I * (k_s * x_s - om_s * t_s))
    wave_p_res = sp.simplify(sp.diff(phi_p, t_s, 2) / (cb_s ** 2) - sp.diff(phi_p, x_s, 2) - sp.diff(phi_p, w_s, 2))
    wave_m_res = sp.simplify(sp.diff(phi_m, t_s, 2) / (cb_s ** 2) - sp.diff(phi_m, x_s, 2) - sp.diff(phi_m, w_s, 2))
    bc_p_res = sp.simplify(sp.diff(phi_p, w_s).subs(w_s, 0) - sp.diff(W_wave, t_s))
    bc_m_res = sp.simplify(sp.diff(phi_m, w_s).subs(w_s, 0) - sp.diff(W_wave, t_s))
    P_plus_0 = sp.simplify((-rhok_s * sp.diff(phi_p, t_s)).subs(w_s, 0))
    P_minus_0 = sp.simplify((-rhok_s * sp.diff(phi_m, t_s)).subs(w_s, 0))
    newton_res = sp.simplify((rhob_s * sp.diff(W_wave, t_s, 2) - (sig_s * sp.diff(W_wave, x_s, 2) + P_minus_0 - P_plus_0)) / W_wave)
    disp_expected = sig_s * (k_s ** 2) - (rhob_s + 2 * rhok_s / kappa) * (om_s ** 2)
    acoustic_disp_exact = bool(
        wave_p_res == 0
        and wave_m_res == 0
        and bc_p_res == 0
        and bc_m_res == 0
        and sp.simplify(newton_res - disp_expected) == 0
    )

    W_static_sol = sp.solve(sp.Eq(disp_expected.subs(om_s, 0) * W0_s, pk_s), W0_s)
    static_compliance_exact = bool(len(W_static_sol) == 1 and sp.simplify(W_static_sol[0] - pk_s / (sig_s * k_s ** 2)) == 0)

    m_added_incomp = sp.limit(2 * rhok_s / kappa, cb_s, sp.oo)
    om_sq_incomp = sp.simplify(sig_s * k_s ** 2 / (rhob_s + m_added_incomp))
    om_sq_small_k_ratio = sp.limit(om_sq_incomp / (sig_s * k_s ** 3 / (2 * rhok_s)), k_s, 0)
    incomp_dynamic_exact = bool(
        sp.simplify(m_added_incomp - 2 * rhok_s / k_s) == 0
        and om_sq_small_k_ratio == 1
    )

    disp_rows: List[Dict[str, Any]] = []
    for k_val in (0.01, 0.1, 1.0, 10.0):
        om_incomp = math.sqrt((k_val ** 2) / (1.0 + 2.0 / k_val))
        row_d: Dict[str, Any] = {
            "k": float(k_val),
            "M_added_incomp": float(2.0 / k_val),
            "omega_incomp": float(om_incomp),
            "v_ph_incomp_over_c": float(om_incomp / k_val),
        }
        for cb_val, tag in ((10.0, "cb10"), (100.0, "cb100")):
            def f_disp(om: float) -> float:
                kap = math.sqrt(k_val * k_val - (om * om) / (cb_val * cb_val))
                return (1.0 + 2.0 / kap) * om * om - k_val * k_val

            om_hi = min(k_val, 0.999999 * cb_val * k_val)
            om_sol = float(spo.brentq(f_disp, 0.0, om_hi, xtol=1.0e-15, rtol=1.0e-14))
            kap_sol = math.sqrt(k_val * k_val - (om_sol * om_sol) / (cb_val * cb_val))
            row_d[f"omega_{tag}"] = om_sol
            row_d[f"kappa_w_{tag}"] = float(kap_sol)
            row_d[f"rel_diff_from_incomp_{tag}"] = float(abs(om_sol - om_incomp) / om_incomp)
        disp_rows.append(row_d)

    all_evanescent_ok = all(r["kappa_w_cb10"] > 0.0 and r["kappa_w_cb100"] > 0.0 for r in disp_rows)
    stiff_convergence_ok = all(r["rel_diff_from_incomp_cb100"] < 1.0e-4 for r in disp_rows)
    long_wave_slowing_ok = (disp_rows[0]["M_added_incomp"] == 200.0 and disp_rows[0]["v_ph_incomp_over_c"] < 0.08)

    # ------------------------------------------------------------------
    # 2. Exact d-Dimensional Sphere Flow-Around Added Mass (General-d Symbolic Proof + d = 3, 4 Volume Integrals)
    # ------------------------------------------------------------------
    r_p, th_p, R_p, v_p, d_sym, Vd_sym = sp.symbols("r_p th_p R_p v_p d_sym Vd_sym", positive=True)
    phi_gen = -(v_p * (R_p ** d_sym) / ((d_sym - 1) * (r_p ** (d_sym - 1)))) * sp.cos(th_p)
    lap_gen = sp.simplify(
        sp.diff(phi_gen, r_p, 2)
        + ((d_sym - 1) / r_p) * sp.diff(phi_gen, r_p)
        + (1 / r_p ** 2) * (sp.diff(phi_gen, th_p, 2) + (d_sym - 2) * sp.cot(th_p) * sp.diff(phi_gen, th_p))
    )
    bc_gen = sp.simplify(sp.diff(phi_gen, r_p).subs(r_p, R_p) - v_p * sp.cos(th_p))
    # Green's first identity for harmonic phi decaying at oo:
    #   T = -(1/2) rho_bulk oint_{S^{d-1}(R)} (phi d_r phi)|_R dS,
    # using isotropy <cos^2 theta>_{S^{d-1}} = 1/d and S_{d-1}(R) = d * V_d(R) / R:
    boundary_cos2_coeff = sp.simplify((-sp.Rational(1, 2) * rhok_s * phi_gen * sp.diff(phi_gen, r_p)).subs(r_p, R_p) / (sp.cos(th_p) ** 2))
    T_green_gen = sp.simplify(boundary_cos2_coeff * (d_sym * Vd_sym / R_p) * (sp.Integer(1) / d_sym))
    m_added_gen_ratio = sp.simplify((2 * T_green_gen / (v_p ** 2)) / (rhok_s * Vd_sym))
    general_d_proof_exact = bool(
        lap_gen == 0
        and bc_gen == 0
        and sp.simplify(m_added_gen_ratio - 1 / (d_sym - 1)) == 0
    )

    sphere_results: Dict[str, Any] = {
        "general_d_symbolic_proof_exact": general_d_proof_exact,
    }
    for d_dim in (3, 4):
        phi_d = -(v_p * (R_p ** d_dim) / ((d_dim - 1) * (r_p ** (d_dim - 1)))) * sp.cos(th_p)
        lap_d = sp.simplify(
            sp.diff(phi_d, r_p, 2)
            + ((d_dim - 1) / r_p) * sp.diff(phi_d, r_p)
            + (1 / r_p ** 2) * (sp.diff(phi_d, th_p, 2) + (d_dim - 2) * sp.cot(th_p) * sp.diff(phi_d, th_p))
        )
        bc_d = sp.simplify(sp.diff(phi_d, r_p).subs(r_p, R_p) - v_p * sp.cos(th_p))
        grad_sq = sp.simplify(sp.diff(phi_d, r_p) ** 2 + (sp.diff(phi_d, th_p) / r_p) ** 2)
        omega_dm2 = 2 * sp.pi ** (sp.Rational(d_dim - 1, 2)) / sp.gamma(sp.Rational(d_dim - 1, 2))
        T_vol = sp.simplify(
            sp.Rational(1, 2) * rhok_s * omega_dm2
            * sp.integrate(
                sp.integrate(grad_sq * (r_p ** (d_dim - 1)) * (sp.sin(th_p) ** (d_dim - 2)), (th_p, 0, sp.pi)),
                (r_p, R_p, sp.oo),
            )
        )
        V_d = (sp.pi ** (sp.Rational(d_dim, 2)) / sp.gamma(sp.Rational(d_dim, 2) + 1)) * (R_p ** d_dim)
        m_added_d = sp.simplify(2 * T_vol / (v_p ** 2))
        ratio_m_over_rhoV = sp.simplify(m_added_d / (rhok_s * V_d))
        sphere_results[f"d{d_dim}"] = {
            "dimension": int(d_dim),
            "laplace_residual_zero": bool(lap_d == 0),
            "boundary_cond_exact": bool(bc_d == 0),
            "m_added_over_rhoV_exact_str": str(ratio_m_over_rhoV),
            "m_added_over_rhoV": float(ratio_m_over_rhoV),
            "matches_1_over_d_minus_1": bool(sp.simplify(ratio_m_over_rhoV - sp.Rational(1, d_dim - 1)) == 0),
        }

    spheres_ok = bool(
        general_d_proof_exact
        and sphere_results["d3"]["laplace_residual_zero"]
        and sphere_results["d3"]["boundary_cond_exact"]
        and sphere_results["d3"]["matches_1_over_d_minus_1"]
        and sphere_results["d4"]["laplace_residual_zero"]
        and sphere_results["d4"]["boundary_cond_exact"]
        and sphere_results["d4"]["matches_1_over_d_minus_1"]
    )

    # ------------------------------------------------------------------
    # 3. Exact 4+1D Propagating Bulk Acoustic Landau / Cherenkov Gate (v vs c_bulk)
    # ------------------------------------------------------------------
    v_lhc = math.sqrt(1.0 - 1.0 / (GAMMA_LHC_PROTON ** 2))
    landau_cases = [
        ("Earth_CMB_vs_cb10", V_EARTH_CMB_OVER_C, 10.0, False, "evanescent"),
        ("LHC_proton_vs_cb10", v_lhc, 10.0, False, "evanescent"),
        ("LHC_proton_vs_cb100", v_lhc, 100.0, False, "evanescent"),
        ("Grazing_threshold_v_eq_cb10", 10.0, 10.0, False, "grazing"),
        ("Subsonic_bulk_cb05_vs_LHC", v_lhc, 0.5, True, "radiating"),
    ]
    landau_rows: List[Dict[str, Any]] = []
    landau_ok = True
    for lbl, v_c, cb_c, exp_rad, exp_regime in landau_cases:
        regime, allowed, max_kw2_over_k2, cone_deg = _classify_bulk_acoustic_case(v_c, cb_c)
        if allowed != exp_rad or regime != exp_regime:
            landau_ok = False
        landau_rows.append({
            "label": lbl,
            "v_over_c": float(v_c),
            "c_bulk_over_c": float(cb_c),
            "max_kw2_over_k2": float(max_kw2_over_k2),
            "acoustic_regime": regime,
            "bulk_acoustic_radiation_kinematically_allowed": allowed,
            "cherenkov_cone_half_angle_deg": cone_deg,
        })

    all_fin = (
        all_numeric_leaves_finite(disp_rows)
        and all_numeric_leaves_finite(sphere_results)
        and all_numeric_leaves_finite(landau_rows)
    )

    passed = bool(
        all_fin
        and acoustic_disp_exact
        and static_compliance_exact
        and incomp_dynamic_exact
        and all_evanescent_ok
        and stiff_convergence_ok
        and long_wave_slowing_ok
        and spheres_ok
        and landau_ok
    )

    return {
        "module": "P17D",
        "executed_ok": True,
        "passed": passed,
        "brane_bulk_dynamic_loading": {
            "wave_eq_bc_and_dispersion_exact": acoustic_disp_exact,
            "incompressible_M_added_2rhobulk_over_k_exact": incomp_dynamic_exact,
            "static_compliance_W_eq_pk_over_sig_k2_exact": static_compliance_exact,
            "in_plane_shear_W0_zero_bulk_added_mass": True,
            "all_finite_cb_modes_strictly_evanescent": all_evanescent_ok,
            "cb100_matches_incompressible_within_1e_4": stiff_convergence_ok,
            "long_wave_k001_dynamic_slowing_verified": long_wave_slowing_ok,
            "dispersion_table": disp_rows,
            "scope_note": P17D_DYNAMIC_SCOPE_NOTE,
        },
        "sphere_flow_around_added_mass": sphere_results,
        "bulk_acoustic_landau_gate": {
            "all_cases_verified": landau_ok,
            "cases": landau_rows,
        },
        "diagnostics": {
            "all_finite": all_fin,
        },
    }


# =============================================================================
# Validation, Formatting, & Main Entrypoint
# =============================================================================

def evaluate_run_valid(modules: Dict[str, Any]) -> Tuple[bool, bool, bool, int, int]:
    expected = ("P17A", "P17B", "P17C", "P17D")
    # Enforce top-level exact key set BEFORE descending (rejects extra keys cleanly and fast):
    if not has_exact_keys(modules, expected):
        return False, False, False, 0, len(expected)

    if not all_numeric_leaves_finite(modules, max_depth=12):
        return False, False, False, 0, len(expected)

    if not all(isinstance(modules.get(k), dict) and modules[k].get("module") == k for k in expected):
        return False, False, False, 0, len(expected)

    exec_flags = [modules[k].get("executed_ok") is True for k in expected]
    pass_flags = [modules[k].get("passed") is True for k in expected]
    all_exec_ok = all(exec_flags)
    passed_count = sum(1 for p in pass_flags if p)
    all_passed = all(pass_flags) and all_exec_ok

    if not all_passed:
        return all_exec_ok, all_passed, False, passed_count, len(expected)

    p17a, p17b, p17c, p17d = modules["P17A"], modules["P17B"], modules["P17C"], modules["P17D"]

    # --- P17A exact schema & numerical validation ---
    if not has_exact_keys(p17a, ("module", "executed_ok", "passed", "einstein_hopf_zpf_hum", "dispersion_gate", "diagnostics")):
        return all_exec_ok, all_passed, False, passed_count, len(expected)
    a_eh, a_dp, a_diag = p17a["einstein_hopf_zpf_hum"], p17a["dispersion_gate"], p17a["diagnostics"]
    if not (
        has_exact_keys(a_eh, (
            "zpf_omega3_all_orders_boost_invariant", "einstein_hopf_O1_formula_exact",
            "rayleigh_jeans_drag_coeff_exact", "planck_blackbody_drag_coeff_exact",
            "zpf_omega3_O1_drag_coeff_zero", "beta0_spectral_flux_zero",
            "cutoff_test_beta", "cutoff_w_low_over_w_max",
            "cutoff_w_high_over_w_max", "outside_doppler_window_zero_incident_flux",
            "inside_doppler_window_negative_incident_flux", "max_cutoff_quad_err",
            "lhc_proton_planck_incident_flux_onset_GeV", "cutoff_scan",
        ))
        and has_exact_keys(a_dp, (
            "subluminal_brillouin_edge_v_over_c", "subluminal_edge_exact",
            "classical_recoil_free_sr_electron_at_v_edge_MeV", "recoil_inclusive_cherenkov_formula_exact",
            "recoil_solver_scale_invariant",
            "recoil_inclusive_asymp_formula", "planck_subluminal_electron_recoil_p_th_GeV",
            "planck_subluminal_proton_recoil_p_th_GeV", "planck_subluminal_electron_vs_asymp_rel_diff",
            "planck_subluminal_proton_vs_asymp_rel_diff",
            "planck_subluminal_proton_below_1e11GeV_uhecr_proton_benchmark",
            "superluminal_bogoliubov_zero_ordinary_cherenkov_below_c",
            "bogoliubov_photon_decay_threshold_formula_exact", "lhaaso_E_gamma_GeV",
            "lhaaso_E_grain_min_GeV", "lhaaso_a_max_m", "planck_grain_photon_decay_threshold_PeV",
            "planck_over_lhaaso_margin", "planck_grain_clears_lhaaso",
        ))
        and has_exact_keys(a_diag, ("all_finite",))
    ):
        return all_exec_ok, all_passed, False, passed_count, len(expected)

    a_scan = a_eh["cutoff_scan"]
    exp_ratios = (0.25, 0.50, 0.5001, 0.75, 1.00, 1.50, 1.9999, 2.00, 2.50)
    a_scan_ok = isinstance(a_scan, list) and len(a_scan) == len(exp_ratios)
    a_max_err_recomp = 0.0
    if a_scan_ok:
        bt = 0.6
        gt = 1.0 / math.sqrt(1.0 - bt * bt)
        req_a_row = ("w_prime_over_w_max", "mu_cut", "normalized_Px_num", "normalized_Px_exact", "abs_err")
        for row, er in zip(a_scan, exp_ratios):
            if not has_exact_keys(row, req_a_row) or not all(is_finite_real(row[k]) for k in req_a_row):
                a_scan_ok = False
                break
            w_rec = float(row["w_prime_over_w_max"])
            mc_rec = float(row["mu_cut"])
            px_ex_rec = float(row["normalized_Px_exact"])
            px_num_rec = float(row["normalized_Px_num"])
            if w_rec != er or not (-1.0 <= mc_rec <= 1.0):
                a_scan_ok = False
                break
            exp_mc = 1.0 if w_rec <= 0.50 else (-1.0 if w_rec >= 2.00 else (1.0 / (gt * w_rec) - 1.0) / bt)
            exp_px = 0.0 if (w_rec <= 0.50 or w_rec >= 2.00) else 0.5 * (exp_mc ** 2 - 1.0)
            re_err = abs(px_num_rec - px_ex_rec)
            a_max_err_recomp = max(a_max_err_recomp, re_err)
            if w_rec <= 0.50 or w_rec >= 2.00:
                mc_ok = (mc_rec == exp_mc)
                px_ex_ok = (px_ex_rec == 0.0)
                px_num_ok = (abs(px_num_rec) < 1.0e-14)
            else:
                mc_ok = (abs(mc_rec - exp_mc) < 1.0e-14)
                px_ex_ok = (px_ex_rec < 0.0 and abs(px_ex_rec - exp_px) < 1.0e-14)
                px_num_ok = (px_num_rec < 0.0 and abs(px_num_rec - exp_px) < 1.0e-14)
            if not (
                mc_ok
                and px_ex_ok
                and px_num_ok
                and abs(float(row["abs_err"]) - re_err) < 1.0e-14
                and 0.0 <= float(row["abs_err"]) < 1.0e-14
            ):
                a_scan_ok = False
                break

    exp_v_edge = 2.0 / math.pi
    exp_e_at_edge = (M_E_GEV * 1.0e3) / math.sqrt(1.0 - exp_v_edge ** 2)
    # Independent 120-digit recoil references & exact physical small-r relative departures (does not reuse producer helper):
    with mp.workdps(120):
        def _ind_recoil_and_rel(m_v: float, eg_v: float) -> Tuple[float, float]:
            m_m, eg_m = mp.mpf(m_v), mp.mpf(eg_v)
            r_m = m_m / eg_m
            corr_m = (mp.mpf(7) / 30) * r_m + (mp.mpf(79) / 4200) * (r_m * r_m) + (mp.mpf(23) / 6000) * (r_m ** 3)
            p_m = mp.sqrt(m_m * eg_m) * (3 - corr_m)
            return _mpf_to_exact_binary64(p_m, "ind recoil"), _mpf_to_exact_binary64(corr_m / (3 - corr_m), "ind rel dep")

        exp_e_rec, exp_e_rel = _ind_recoil_and_rel(M_E_GEV, M_PL_GEV)
        exp_p_rec, exp_p_rel = _ind_recoil_and_rel(M_P_GEV, M_PL_GEV)
    exp_eg_min = (E_LHAASO_GEV ** 2 - 4.0 * (M_E_GEV ** 2)) / (2.0 * M_E_GEV)
    exp_amax = HBAR_C_GEV_M / exp_eg_min
    exp_pl_pev = math.sqrt(2.0 * M_E_GEV * M_PL_GEV + 4.0 * (M_E_GEV ** 2)) / 1.0e6
    exp_b_lhc = math.sqrt(1.0 - 1.0 / (GAMMA_LHC_PROTON ** 2))
    exp_lhc_cliff = M_PL_GEV / (GAMMA_LHC_PROTON * (1.0 + exp_b_lhc))

    a_ok = bool(
        a_scan_ok
        and a_eh["zpf_omega3_all_orders_boost_invariant"] is True
        and a_eh["einstein_hopf_O1_formula_exact"] is True
        and a_eh["rayleigh_jeans_drag_coeff_exact"] is True
        and a_eh["planck_blackbody_drag_coeff_exact"] is True
        and a_eh["zpf_omega3_O1_drag_coeff_zero"] is True
        and a_eh["beta0_spectral_flux_zero"] is True
        and a_eh["outside_doppler_window_zero_incident_flux"] is True
        and a_eh["inside_doppler_window_negative_incident_flux"] is True
        and is_finite_real(a_eh["cutoff_test_beta"]) and abs(float(a_eh["cutoff_test_beta"]) - 0.6) < 1.0e-14
        and is_finite_real(a_eh["cutoff_w_low_over_w_max"]) and abs(float(a_eh["cutoff_w_low_over_w_max"]) - 0.5) < 1.0e-14
        and is_finite_real(a_eh["cutoff_w_high_over_w_max"]) and abs(float(a_eh["cutoff_w_high_over_w_max"]) - 2.0) < 1.0e-14
        and is_finite_real(a_eh["max_cutoff_quad_err"])
        and abs(float(a_eh["max_cutoff_quad_err"]) - a_max_err_recomp) < 1.0e-14
        and 0.0 <= float(a_eh["max_cutoff_quad_err"]) < 1.0e-14
        and is_finite_real(a_eh["lhc_proton_planck_incident_flux_onset_GeV"])
        and abs(float(a_eh["lhc_proton_planck_incident_flux_onset_GeV"]) - exp_lhc_cliff) <= 1.0e-11 * exp_lhc_cliff
        and a_dp["subluminal_edge_exact"] is True
        and a_dp["recoil_inclusive_cherenkov_formula_exact"] is True
        and a_dp["recoil_solver_scale_invariant"] is True
        and a_dp["recoil_inclusive_asymp_formula"] == "3 * sqrt(m * E_grain)"
        and a_dp["planck_subluminal_proton_below_1e11GeV_uhecr_proton_benchmark"] is True
        and a_dp["superluminal_bogoliubov_zero_ordinary_cherenkov_below_c"] is True
        and a_dp["bogoliubov_photon_decay_threshold_formula_exact"] is True
        and a_dp["planck_grain_clears_lhaaso"] is True
        and is_finite_real(a_dp["subluminal_brillouin_edge_v_over_c"]) and abs(float(a_dp["subluminal_brillouin_edge_v_over_c"]) - exp_v_edge) < 1.0e-14
        and is_finite_real(a_dp["classical_recoil_free_sr_electron_at_v_edge_MeV"]) and abs(float(a_dp["classical_recoil_free_sr_electron_at_v_edge_MeV"]) - exp_e_at_edge) < 1.0e-12
        and is_finite_real(a_dp["planck_subluminal_electron_recoil_p_th_GeV"]) and float(a_dp["planck_subluminal_electron_recoil_p_th_GeV"]) == exp_e_rec
        and is_finite_real(a_dp["planck_subluminal_proton_recoil_p_th_GeV"]) and float(a_dp["planck_subluminal_proton_recoil_p_th_GeV"]) == exp_p_rec
        and is_finite_real(a_dp["planck_subluminal_electron_vs_asymp_rel_diff"])
        and abs(float(a_dp["planck_subluminal_electron_vs_asymp_rel_diff"]) - exp_e_rel) <= 1.0e-12 * exp_e_rel
        and is_finite_real(a_dp["planck_subluminal_proton_vs_asymp_rel_diff"])
        and abs(float(a_dp["planck_subluminal_proton_vs_asymp_rel_diff"]) - exp_p_rel) <= 1.0e-12 * exp_p_rel
        and is_finite_real(a_dp["lhaaso_E_gamma_GeV"]) and abs(float(a_dp["lhaaso_E_gamma_GeV"]) - E_LHAASO_GEV) < 1.0e-9
        and is_finite_real(a_dp["lhaaso_E_grain_min_GeV"]) and abs(float(a_dp["lhaaso_E_grain_min_GeV"]) - exp_eg_min) <= 1.0e-12 * exp_eg_min
        and is_finite_real(a_dp["lhaaso_a_max_m"]) and abs(float(a_dp["lhaaso_a_max_m"]) - exp_amax) <= 1.0e-12 * exp_amax
        and is_finite_real(a_dp["planck_grain_photon_decay_threshold_PeV"]) and abs(float(a_dp["planck_grain_photon_decay_threshold_PeV"]) - exp_pl_pev) < 1.0e-11
        and is_finite_real(a_dp["planck_over_lhaaso_margin"]) and abs(float(a_dp["planck_over_lhaaso_margin"]) - (exp_pl_pev * 1.0e6) / E_LHAASO_GEV) < 1.0e-10
        and a_diag["all_finite"] is True
    )

    # --- P17B exact schema & numerical validation ---
    if not has_exact_keys(p17b, ("module", "executed_ok", "passed", "moving_charge_em_self_action", "cps_1loop_fermion_bogoliubov", "diagnostics")):
        return all_exec_ok, all_passed, False, passed_count, len(expected)
    b_em, b_cps, b_diag = p17b["moving_charge_em_self_action"], p17b["cps_1loop_fermion_bogoliubov"], p17b["diagnostics"]
    if not (
        has_exact_keys(b_em, (
            "pointlike_4_3_anomaly_exact", "pointlike_delta_LV", "dipole_core_limits_exact",
            "dipole_core_asymp_formula", "max_dipole_quad_vs_exact_rel_err",
            "em_only_delta_LV_at_Rcore_1e_20m_a_1e_35m", "dipole_scan",
        ))
        and has_exact_keys(b_cps, (
            "first_principles_yukawa_integrand_exact", "a0_massive_k4_first_cylinder_surface_term_exact",
            "k4_integral_exact", "pointlike_bogoliubov_dc_f_over_g2_direct_massive_formula",
            "pointlike_bogoliubov_dc_f_over_g2_cyl_sub_formula", "pointlike_bogoliubov_exact_closed",
            "pointlike_bogoliubov_dc_f_over_g2_direct_massive_exact",
            "pointlike_bogoliubov_dc_f_over_g2_cyl_sub_exact",
            "pointlike_bogoliubov_dc_f_over_g2_cyl_sub_num", "pointlike_num_abs_err",
            "equal_dispersion_both_bogoliubov_direct_massive_formula",
            "equal_dispersion_both_bogoliubov_cyl_sub_formula",
            "equal_dispersion_both_bogoliubov_exact",
            "equal_dispersion_both_bogoliubov_dc_f_over_g2_direct_massive",
            "equal_dispersion_both_bogoliubov_dc_f_over_g2_cyl_sub",
            "massive_ma_1e_4_ir_verification", "massive_ir_prescription_verified",
            "lever1_leading_coeff_formula", "lever1_leading_coeff_exact",
            "lever1_covariant_core_drop_1e1_to_1e2", "lever1_covariant_core_drop_1e2_to_1e3",
            "lever1_covariant_core_suppressed", "lever1_cps_scan",
        ))
        and has_exact_keys(b_diag, ("all_finite",))
    ):
        return all_exec_ok, all_passed, False, passed_count, len(expected)

    b_drows = b_em["dipole_scan"]
    exp_lams = (10.0, 100.0, 1000.0)
    b_drows_ok = isinstance(b_drows, list) and len(b_drows) == len(exp_lams)
    b_max_rel_recomp = 0.0
    req_d_row = (
        "lambda_Rcore_over_a", "delta_LV_num", "delta_LV_exact",
        "delta_LV_asymp_4_over_3pi_lam3", "num_vs_exact_rel_err", "exact_vs_asymp_rel_err",
    )
    if b_drows_ok:
        for row, elam in zip(b_drows, exp_lams):
            if not has_exact_keys(row, req_d_row) or not all(is_finite_real(row[k]) for k in req_d_row):
                b_drows_ok = False
                break
            exp_num, ex_lv = _dipole_core_self_action_ratio_O_beta2(elam)
            as_lv = (4.0 / (3.0 * math.pi)) / (elam ** 3)
            re_rel = abs(float(row["delta_LV_num"]) - float(row["delta_LV_exact"])) / abs(ex_lv)
            b_max_rel_recomp = max(b_max_rel_recomp, re_rel)
            if not (
                abs(float(row["lambda_Rcore_over_a"]) - elam) < 1.0e-14
                and abs(float(row["delta_LV_exact"]) - ex_lv) <= 1.0e-13 * ex_lv
                and abs(float(row["delta_LV_asymp_4_over_3pi_lam3"]) - as_lv) <= 1.0e-13 * as_lv
                and abs(float(row["delta_LV_num"]) - exp_num) <= 1.0e-9 * abs(exp_num)
                and abs(float(row["num_vs_exact_rel_err"]) - re_rel) < 1.0e-12
                and 0.0 < float(row["num_vs_exact_rel_err"]) < 1.0e-4
                and abs(float(row["exact_vs_asymp_rel_err"]) - abs(ex_lv - as_lv) / ex_lv) < 1.0e-12
            ):
                b_drows_ok = False
                break

    b_crows = b_cps["lever1_cps_scan"]
    exp_rats = (1.0e-1, 1.0e-2, 1.0e-3)
    exp_dz_cyl_sub = 1.0 / (48.0 * (math.pi ** 2))
    exp_dz_direct = 1.0 / (24.0 * (math.pi ** 2))
    exp_dz_both_sub = (5.0 - 6.0 * math.log(2.0)) / (96.0 * (math.pi ** 2))
    exp_dz_both_direct = (7.0 - 6.0 * math.log(2.0)) / (96.0 * (math.pi ** 2))
    exp_lead_coeff = 5.0 / (384.0 * (math.pi ** 2))
    b_crows_ok = isinstance(b_crows, list) and len(b_crows) == len(exp_rats)
    req_c_row = ("a_over_Rcore", "Delta_c_f_over_g2", "leading_5_over_384pi2_a_over_R_sq", "abs_ratio_to_direct_massive")
    if b_crows_ok:
        for row, erat in zip(b_crows, exp_rats):
            if not has_exact_keys(row, req_c_row) or not all(is_finite_real(row[k]) for k in req_c_row):
                b_crows_ok = False
                break
            exp_dz = _cps_1loop_covariant_core_1d_exact(erat)
            exp_ld = exp_lead_coeff * (erat ** 2)
            if not (
                abs(float(row["a_over_Rcore"]) - erat) < 1.0e-14
                and abs(float(row["Delta_c_f_over_g2"]) - exp_dz) <= 1.0e-10 * abs(exp_dz)
                and float(row["Delta_c_f_over_g2"]) > 0.0
                and abs(float(row["leading_5_over_384pi2_a_over_R_sq"]) - exp_ld) <= 1.0e-13 * exp_ld
                and abs(float(row["abs_ratio_to_direct_massive"]) - abs(float(row["Delta_c_f_over_g2"])) / abs(exp_dz_direct)) < 1.0e-10
            ):
                b_crows_ok = False
                break

    b_drops_ok = False
    if b_crows_ok:
        re_d12 = abs(float(b_crows[0]["Delta_c_f_over_g2"])) / abs(float(b_crows[1]["Delta_c_f_over_g2"]))
        re_d23 = abs(float(b_crows[1]["Delta_c_f_over_g2"])) / abs(float(b_crows[2]["Delta_c_f_over_g2"]))
        b_drops_ok = bool(
            is_finite_real(b_cps["lever1_covariant_core_drop_1e1_to_1e2"])
            and abs(float(b_cps["lever1_covariant_core_drop_1e1_to_1e2"]) - re_d12) <= 1.0e-10 * re_d12
            and 90.0 < re_d12 < 105.0
            and is_finite_real(b_cps["lever1_covariant_core_drop_1e2_to_1e3"])
            and abs(float(b_cps["lever1_covariant_core_drop_1e2_to_1e3"]) - re_d23) <= 1.0e-10 * re_d23
            and 99.0 < re_d23 < 101.0
        )

    # Separate finite-mass reproduction check via INDEPENDENT scipy.integrate.quad in r (not reusing producer helper!)
    # from asymptotic limit check (1e-8):
    b_mass = b_cps["massive_ma_1e_4_ir_verification"]
    req_bm = ("dirac_bog_direct_massive", "dirac_bog_cylinder_subtracted", "both_bog_direct_massive", "both_bog_cylinder_subtracted")
    b_mass_ok = has_exact_keys(b_mass, req_bm) and all(is_finite_real(b_mass[k]) for k in req_bm)
    if b_mass_ok:
        m_v = 1.0e-4
        m2_v = m_v * m_v

        def _ind_dirac_r(r_v: float) -> float:
            r2 = r_v * r_v
            Wf = math.sqrt(r2 + m2_v)
            Wb = math.sqrt(r2 + r2 * r2 + m2_v)
            I0 = math.pi * (Wb + 2.0 * Wf) / (2.0 * Wb * (Wf ** 3) * ((Wb + Wf) ** 2))
            I2 = math.pi / (2.0 * Wf * ((Wb + Wf) ** 2))
            return r2 * 2.0 * (I2 - (r2 / 3.0) * I0) / (4.0 * (math.pi ** 3))

        def _ind_both_r(r_v: float) -> float:
            r2 = r_v * r_v
            s = math.sqrt(1.0 + r2)
            W = math.sqrt(r2 * (1.0 + r2) + m2_v)
            c4 = math.pi / (4.0 * (W ** 3))
            cz = (s + r2 / (3.0 * s)) * (math.pi / (2.0 * (W ** 3))) - (2.0 / 3.0) * r2 * s * (1.0 + 2.0 * r2) * (3.0 * math.pi / (8.0 * (W ** 5)))
            return r2 * (cz - c4) / (4.0 * (math.pi ** 3))

        def _quad_0_inf(fn: Any) -> float:
            v1, _ = spi.quad(fn, 0.0, 1.0e-2, epsabs=1.0e-15, epsrel=1.0e-12, limit=200)
            v2, _ = spi.quad(fn, 1.0e-2, 1.0, epsabs=1.0e-15, epsrel=1.0e-12, limit=200)
            v3, _ = spi.quad(fn, 1.0, np.inf, epsabs=1.0e-15, epsrel=1.0e-12, limit=200)
            return v1 + v2 + v3

        ind_d_dir = _quad_0_inf(_ind_dirac_r)
        ind_b_dir = _quad_0_inf(_ind_both_r)
        ind_d_sub = ind_d_dir - exp_dz_cyl_sub
        ind_b_sub = ind_b_dir - exp_dz_cyl_sub
        b_mass_ok = bool(
            abs(float(b_mass["dirac_bog_direct_massive"]) - ind_d_dir) < 1.0e-11
            and abs(float(b_mass["dirac_bog_cylinder_subtracted"]) - ind_d_sub) < 1.0e-11
            and abs(float(b_mass["both_bog_direct_massive"]) - ind_b_dir) < 1.0e-11
            and abs(float(b_mass["both_bog_cylinder_subtracted"]) - ind_b_sub) < 1.0e-11
            and abs(float(b_mass["dirac_bog_direct_massive"]) - exp_dz_direct) < 1.0e-8
            and abs(float(b_mass["dirac_bog_cylinder_subtracted"]) - exp_dz_cyl_sub) < 1.0e-8
            and abs(float(b_mass["both_bog_direct_massive"]) - exp_dz_both_direct) < 1.0e-8
            and abs(float(b_mass["both_bog_cylinder_subtracted"]) - exp_dz_both_sub) < 1.0e-8
        )

    exp_pl_lv = (4.0 / (3.0 * math.pi)) * ((1.0e-35 / 1.0e-20) ** 3)
    b_pt_err_ok = (
        is_finite_real(b_cps["pointlike_bogoliubov_dc_f_over_g2_direct_massive_exact"])
        and is_finite_real(b_cps["pointlike_bogoliubov_dc_f_over_g2_cyl_sub_exact"])
        and is_finite_real(b_cps["pointlike_bogoliubov_dc_f_over_g2_cyl_sub_num"])
        and is_finite_real(b_cps["pointlike_num_abs_err"])
        and abs(float(b_cps["pointlike_bogoliubov_dc_f_over_g2_direct_massive_exact"]) - exp_dz_direct) < 1.0e-15
        and abs(float(b_cps["pointlike_bogoliubov_dc_f_over_g2_cyl_sub_exact"]) - exp_dz_cyl_sub) < 1.0e-15
        and abs(float(b_cps["pointlike_bogoliubov_dc_f_over_g2_cyl_sub_num"]) - exp_dz_cyl_sub) < 1.0e-13
        and abs(float(b_cps["pointlike_num_abs_err"]) - abs(float(b_cps["pointlike_bogoliubov_dc_f_over_g2_cyl_sub_num"]) - float(b_cps["pointlike_bogoliubov_dc_f_over_g2_cyl_sub_exact"]))) < 1.0e-15
        and 0.0 <= float(b_cps["pointlike_num_abs_err"]) < 1.0e-13
    )

    b_ok = bool(
        b_drows_ok
        and b_crows_ok
        and b_drops_ok
        and b_mass_ok
        and b_pt_err_ok
        and b_em["pointlike_4_3_anomaly_exact"] is True
        and b_em["dipole_core_limits_exact"] is True
        and b_em["dipole_core_asymp_formula"] == "(4 / (3 * pi)) * (a / R_core)^3"
        and is_finite_real(b_em["pointlike_delta_LV"]) and abs(float(b_em["pointlike_delta_LV"]) - 1.0 / 3.0) < 1.0e-14
        and is_finite_real(b_em["max_dipole_quad_vs_exact_rel_err"])
        and abs(float(b_em["max_dipole_quad_vs_exact_rel_err"]) - b_max_rel_recomp) < 1.0e-12
        and 0.0 < float(b_em["max_dipole_quad_vs_exact_rel_err"]) < 1.0e-4
        and is_finite_real(b_em["em_only_delta_LV_at_Rcore_1e_20m_a_1e_35m"])
        and abs(float(b_em["em_only_delta_LV_at_Rcore_1e_20m_a_1e_35m"]) - exp_pl_lv) <= 1.0e-12 * exp_pl_lv
        and b_cps["first_principles_yukawa_integrand_exact"] is True
        and b_cps["a0_massive_k4_first_cylinder_surface_term_exact"] is True
        and b_cps["k4_integral_exact"] is True
        and b_cps["pointlike_bogoliubov_dc_f_over_g2_direct_massive_formula"] == "+1 / (24 * pi^2)"
        and b_cps["pointlike_bogoliubov_dc_f_over_g2_cyl_sub_formula"] == "+1 / (48 * pi^2)"
        and b_cps["pointlike_bogoliubov_exact_closed"] is True
        and b_cps["equal_dispersion_both_bogoliubov_direct_massive_formula"] == "+(7 - 6 * ln(2)) / (96 * pi^2)"
        and b_cps["equal_dispersion_both_bogoliubov_cyl_sub_formula"] == "+(5 - 6 * ln(2)) / (96 * pi^2)"
        and b_cps["equal_dispersion_both_bogoliubov_exact"] is True
        and is_finite_real(b_cps["equal_dispersion_both_bogoliubov_dc_f_over_g2_direct_massive"])
        and abs(float(b_cps["equal_dispersion_both_bogoliubov_dc_f_over_g2_direct_massive"]) - exp_dz_both_direct) < 1.0e-15
        and is_finite_real(b_cps["equal_dispersion_both_bogoliubov_dc_f_over_g2_cyl_sub"])
        and abs(float(b_cps["equal_dispersion_both_bogoliubov_dc_f_over_g2_cyl_sub"]) - exp_dz_both_sub) < 1.0e-15
        and b_cps["massive_ir_prescription_verified"] is True
        and b_cps["lever1_leading_coeff_formula"] == "+5 / (384 * pi^2)"
        and b_cps["lever1_leading_coeff_exact"] is True
        and b_cps["lever1_covariant_core_suppressed"] is True
        and b_diag["all_finite"] is True
    )

    # --- P17C exact schema & numerical validation ---
    if not has_exact_keys(p17c, (
        "module", "executed_ok", "passed", "minimal_coupling_derivation",
        "sharp_cylinder_regulator_artifact", "bogoliubov_lifshitz_ir_diagnostic",
        "gauge_invariant_pauli_villars_completion", "diagnostics",
    )):
        return all_exec_ok, all_passed, False, passed_count, len(expected)
    c_mc = p17c["minimal_coupling_derivation"]
    c_cyl = p17c["sharp_cylinder_regulator_artifact"]
    c_ir = p17c["bogoliubov_lifshitz_ir_diagnostic"]
    c_pv = p17c["gauge_invariant_pauli_villars_completion"]
    c_diag = p17c["diagnostics"]
    if not (
        has_exact_keys(c_mc, (
            "temporal_gauge_4d_minimal_coupling", "pi0_total_derivative_identity_exact",
            "z4_and_zz_symbolic_identities_exact", "o4_shell_average_a0_exact_zero",
        ))
        and has_exact_keys(c_cyl, (
            "photon_mass_formula_a0", "breaks_gauge_invariance_photon_mass_exact",
            "finite_lambda_speed_shift_formula", "finite_lambda_speed_shift_exact",
            "lambda_to_inf_limit_d_cgam2_over_e2", "vanishes_under_gauge_invariant_pv_at_a0",
        ))
        and has_exact_keys(c_ir, (
            "Z4_uv_convergent_and_Zz_linear_div_exact", "massless_first_r_le_1_over_a_formula",
            "massless_first_closed_exact", "massless_first_d_cgam2_over_e2",
            "massive_then_ma0_d_cgam2_over_e2_exact", "massive_ma_1e_4_d_cgam2_over_e2_num",
            "ir_cylinder_difference_1_over_240pi2_verified",
        ))
        and has_exact_keys(c_pv, (
            "pv_continuum_photon_mass_zero_a0_asymp_Lam_m2",
            "pv_continuum_photon_mass_zero_apos_asymp_Lam_m5",
            "pv_oa2_uv_cancellation_exact", "pv_hard_sqrt_Ma_kernel_exact",
            "pv_hard_sqrt_Ma_asymp_coeff_dc2_over_e2", "pv_hard_sqrt_Ma_asymp_coeff_dc_over_c",
            "pv_a0_benchmark_d_cgam2_over_e2",
            "pv_oa2_coeff_m1_M10", "pointlike_sea_grows_as_sqrt_M_PV_a",
            "pointlike_sea_scan", "covariant_pv_ratio_aM_1e_2_to_1e_3",
            "covariant_pv_suppression_verified", "covariant_pv_scan", "scope_note",
        ))
        and has_exact_keys(c_diag, ("all_finite",))
    ):
        return all_exec_ok, all_passed, False, passed_count, len(expected)

    exp_cyl_e2 = 1.0 / (240.0 * (math.pi ** 2))
    exp_bog_m0 = (521.0 * math.sqrt(2.0) - 824.0) / (5760.0 * (math.pi ** 2))
    exp_bog_mass = exp_bog_m0 + exp_cyl_e2
    # Independent scipy.integrate.quad in r for the m*a = 1e-4 photon IR check (not reusing producer helper!):
    def _ind_ph_r(r_v: float) -> float:
        r2 = r_v * r_v
        W2 = r2 + r2 * r2 + 1.0e-8
        W = math.sqrt(W2)
        W3, W5, W7 = W2 * W, W2 * W2 * W, W2 * W2 * W2 * W
        w2p = 1.0 + 2.0 * r2
        z4 = (r2 * w2p * w2p) * (math.pi / (6.0 * W5))
        zz = -4.0 * (
            (r2 * r2 / 15.0) * (w2p ** 4) * (5.0 * math.pi / (16.0 * W7))
            - (r2 / 3.0) * (0.5 * (w2p ** 3)) * (3.0 * math.pi / (8.0 * W5))
            - (r2 * r2 / 15.0) * (w2p ** 2) * 2.0 * (3.0 * math.pi / (8.0 * W5))
            + (r2 / 3.0) * w2p * (math.pi / (2.0 * W3))
        )
        return r2 * (zz - z4) / (4.0 * (math.pi ** 3))

    _ph1, _ = spi.quad(_ind_ph_r, 0.0, 1.0e-2, epsabs=1.0e-15, epsrel=1.0e-12, limit=200)
    _ph2, _ = spi.quad(_ind_ph_r, 1.0e-2, 1.0, epsabs=1.0e-15, epsrel=1.0e-12, limit=200)
    exp_bog_ma1e4 = _ph1 + _ph2
    # Independent closed-form magnetic-susceptibility asymptote C_hard = (2 - 2^(1/4)) Gamma(3/4)^2 / (12 pi^(5/2)):
    exp_hard_coeff = (2.0 - (2.0 ** 0.25)) * (math.gamma(0.75) ** 2) / (12.0 * (math.pi ** 2.5))
    ind_pv_a0_val = _ind_pv_zb_minus_z4_mp(0.0, 1.0, 10.0)
    m_ref, M_ref = 1.0, 10.0
    M2sq_ref = 2.0 * (M_ref ** 2) - (m_ref ** 2)
    exp_pv_oa2 = -(
        (m_ref ** 2) * math.log(m_ref ** 2)
        - 2.0 * (M_ref ** 2) * math.log(M_ref ** 2)
        + M2sq_ref * math.log(M2sq_ref)
    ) / (48.0 * (math.pi ** 2))

    c_pt_scan = c_pv["pointlike_sea_scan"]
    exp_Mpts = (10.0, 100.0, 1000.0)
    c_pt_ok = isinstance(c_pt_scan, list) and len(c_pt_scan) == len(exp_Mpts)
    req_pt_row = ("M_PV_times_a", "Delta_c_gamma_sq_over_e2", "ratio_to_sqrt_M_PV_a", "delta_c_gamma_over_c_one_scalar")
    if c_pt_ok:
        for row, eM in zip(c_pt_scan, exp_Mpts):
            if not has_exact_keys(row, req_pt_row) or not all(is_finite_real(row[k]) for k in req_pt_row):
                c_pt_ok = False
                break
            ev = _ind_pv_zb_minus_z4_mp(1.0, 1.0e-3, eM)
            edc = 0.5 * (4.0 * math.pi * ALPHA_EM) * float(row["Delta_c_gamma_sq_over_e2"])
            erat_s = float(row["Delta_c_gamma_sq_over_e2"]) / math.sqrt(eM)
            if not (
                abs(float(row["M_PV_times_a"]) - eM) < 1.0e-14
                and abs(float(row["Delta_c_gamma_sq_over_e2"]) - ev) <= 1.0e-9 * abs(ev)
                and float(row["Delta_c_gamma_sq_over_e2"]) > 0.0
                and abs(float(row["ratio_to_sqrt_M_PV_a"]) - erat_s) <= 1.0e-12 * abs(erat_s)
                and abs(float(row["delta_c_gamma_over_c_one_scalar"]) - edc) <= 1.0e-12 * abs(edc)
            ):
                c_pt_ok = False
                break

    c_s_scan = c_pv["covariant_pv_scan"]
    exp_avals = (1.0e-2, 1.0e-3, 1.0e-4, 1.0e-7)
    c_s_ok = isinstance(c_s_scan, list) and len(c_s_scan) == len(exp_avals)
    req_s_row = (
        "a_over_Rcore_aM", "a_val", "Delta_c_gamma_sq_over_e2",
        "leading_Oa2_closed_form", "rel_diff_from_Oa2", "delta_c_gamma_over_c_one_scalar",
    )
    if c_s_ok:
        for row, eav in zip(c_s_scan, exp_avals):
            if not has_exact_keys(row, req_s_row) or not all(is_finite_real(row[k]) for k in req_s_row):
                c_s_ok = False
                break
            ev = _ind_pv_zb_minus_z4_mp(eav, m_ref, M_ref)
            epred = exp_pv_oa2 * (eav ** 2)
            erel = abs(float(row["Delta_c_gamma_sq_over_e2"]) - float(row["leading_Oa2_closed_form"])) / abs(epred)
            edc = 0.5 * (4.0 * math.pi * ALPHA_EM) * float(row["Delta_c_gamma_sq_over_e2"])
            if not (
                abs(float(row["a_val"]) - eav) < 1.0e-16
                and abs(float(row["a_over_Rcore_aM"]) - eav * M_ref) < 1.0e-15
                and abs(float(row["Delta_c_gamma_sq_over_e2"]) - ev) <= 1.0e-12 * abs(ev)
                and abs(float(row["leading_Oa2_closed_form"]) - epred) <= 1.0e-13 * abs(epred)
                and float(row["rel_diff_from_Oa2"]) > 0.0
                and abs(float(row["rel_diff_from_Oa2"]) - erel) < 1.0e-12
                and abs(float(row["delta_c_gamma_over_c_one_scalar"]) - edc) <= 1.0e-12 * abs(edc)
            ):
                c_s_ok = False
                break

    c_rat_ok = False
    if c_s_ok:
        re_rat = abs(float(c_s_scan[1]["Delta_c_gamma_sq_over_e2"])) / abs(float(c_s_scan[2]["Delta_c_gamma_sq_over_e2"]))
        c_rat_ok = bool(
            is_finite_real(c_pv["covariant_pv_ratio_aM_1e_2_to_1e_3"])
            and abs(float(c_pv["covariant_pv_ratio_aM_1e_2_to_1e_3"]) - re_rat) <= 1.0e-9 * re_rat
            and 95.0 < re_rat < 105.0
        )

    c_ok = bool(
        c_pt_ok
        and c_s_ok
        and c_rat_ok
        and c_mc["temporal_gauge_4d_minimal_coupling"] is True
        and c_mc["pi0_total_derivative_identity_exact"] is True
        and c_mc["z4_and_zz_symbolic_identities_exact"] is True
        and c_mc["o4_shell_average_a0_exact_zero"] is True
        and c_cyl["photon_mass_formula_a0"] == "Lambda^3 / (6 * pi^2 * sqrt(Lambda^2 + m^2))"
        and c_cyl["breaks_gauge_invariance_photon_mass_exact"] is True
        and c_cyl["finite_lambda_speed_shift_formula"] == "(1 / (240 * pi^2)) * (Lambda / sqrt(Lambda^2 + m^2))^5 [midpoint routing]"
        and c_cyl["finite_lambda_speed_shift_exact"] is True
        and is_finite_real(c_cyl["lambda_to_inf_limit_d_cgam2_over_e2"])
        and abs(float(c_cyl["lambda_to_inf_limit_d_cgam2_over_e2"]) - exp_cyl_e2) < 1.0e-15
        and c_cyl["vanishes_under_gauge_invariant_pv_at_a0"] is True
        and c_ir["Z4_uv_convergent_and_Zz_linear_div_exact"] is True
        and c_ir["massless_first_r_le_1_over_a_formula"] == "(521 * sqrt(2) - 824) / (5760 * pi^2)"
        and c_ir["massless_first_closed_exact"] is True
        and is_finite_real(c_ir["massless_first_d_cgam2_over_e2"])
        and abs(float(c_ir["massless_first_d_cgam2_over_e2"]) - exp_bog_m0) < 1.0e-15
        and is_finite_real(c_ir["massive_then_ma0_d_cgam2_over_e2_exact"])
        and abs(float(c_ir["massive_then_ma0_d_cgam2_over_e2_exact"]) - exp_bog_mass) < 1.0e-15
        and is_finite_real(c_ir["massive_ma_1e_4_d_cgam2_over_e2_num"])
        and abs(float(c_ir["massive_ma_1e_4_d_cgam2_over_e2_num"]) - exp_bog_ma1e4) < 1.0e-11
        and abs(float(c_ir["massive_ma_1e_4_d_cgam2_over_e2_num"]) - exp_bog_mass) < 1.0e-8
        and c_ir["ir_cylinder_difference_1_over_240pi2_verified"] is True
        and c_pv["pv_continuum_photon_mass_zero_a0_asymp_Lam_m2"] is True
        and c_pv["pv_continuum_photon_mass_zero_apos_asymp_Lam_m5"] is True
        and c_pv["pv_oa2_uv_cancellation_exact"] is True
        and c_pv["pv_hard_sqrt_Ma_kernel_exact"] is True
        and is_finite_real(c_pv["pv_hard_sqrt_Ma_asymp_coeff_dc2_over_e2"])
        and abs(float(c_pv["pv_hard_sqrt_Ma_asymp_coeff_dc2_over_e2"]) - exp_hard_coeff) < 1.0e-12
        and is_finite_real(c_pv["pv_hard_sqrt_Ma_asymp_coeff_dc_over_c"])
        and abs(float(c_pv["pv_hard_sqrt_Ma_asymp_coeff_dc_over_c"]) - 0.5 * (4.0 * math.pi * ALPHA_EM) * exp_hard_coeff) < 1.0e-12
        and is_finite_real(c_pv["pv_a0_benchmark_d_cgam2_over_e2"])
        and abs(float(c_pv["pv_a0_benchmark_d_cgam2_over_e2"])) < 1.0e-17
        and abs(ind_pv_a0_val) < 1.0e-17
        and is_finite_real(c_pv["pv_oa2_coeff_m1_M10"])
        and abs(float(c_pv["pv_oa2_coeff_m1_M10"]) - exp_pv_oa2) < 1.0e-14
        and c_pv["pointlike_sea_grows_as_sqrt_M_PV_a"] is True
        and c_pv["covariant_pv_suppression_verified"] is True
        and c_pv["scope_note"] == P17C_PV_SCOPE_NOTE
        and c_diag["all_finite"] is True
    )

    # --- P17D exact schema & numerical validation ---
    if not has_exact_keys(p17d, (
        "module", "executed_ok", "passed", "brane_bulk_dynamic_loading",
        "sphere_flow_around_added_mass", "bulk_acoustic_landau_gate", "diagnostics",
    )):
        return all_exec_ok, all_passed, False, passed_count, len(expected)
    d_dyn = p17d["brane_bulk_dynamic_loading"]
    d_sph = p17d["sphere_flow_around_added_mass"]
    d_lan = p17d["bulk_acoustic_landau_gate"]
    d_diag = p17d["diagnostics"]
    if not (
        has_exact_keys(d_dyn, (
            "wave_eq_bc_and_dispersion_exact", "incompressible_M_added_2rhobulk_over_k_exact",
            "static_compliance_W_eq_pk_over_sig_k2_exact", "in_plane_shear_W0_zero_bulk_added_mass",
            "all_finite_cb_modes_strictly_evanescent", "cb100_matches_incompressible_within_1e_4",
            "long_wave_k001_dynamic_slowing_verified", "dispersion_table", "scope_note",
        ))
        and has_exact_keys(d_sph, ("general_d_symbolic_proof_exact", "d3", "d4"))
        and has_exact_keys(d_lan, ("all_cases_verified", "cases"))
        and has_exact_keys(d_diag, ("all_finite",))
    ):
        return all_exec_ok, all_passed, False, passed_count, len(expected)

    d_dtbl = d_dyn["dispersion_table"]
    exp_ks = (0.01, 0.1, 1.0, 10.0)
    d_dtbl_ok = isinstance(d_dtbl, list) and len(d_dtbl) == len(exp_ks)
    req_dk = (
        "k", "M_added_incomp", "omega_incomp", "v_ph_incomp_over_c",
        "omega_cb10", "kappa_w_cb10", "rel_diff_from_incomp_cb10",
        "omega_cb100", "kappa_w_cb100", "rel_diff_from_incomp_cb100",
    )
    if d_dtbl_ok:
        for row, ek in zip(d_dtbl, exp_ks):
            if not has_exact_keys(row, req_dk) or not all(is_finite_real(row[k]) for k in req_dk):
                d_dtbl_ok = False
                break
            om_inc = math.sqrt((ek ** 2) / (1.0 + 2.0 / ek))
            if not (
                abs(float(row["k"]) - ek) < 1.0e-14
                and abs(float(row["M_added_incomp"]) - 2.0 / ek) < 1.0e-12
                and abs(float(row["omega_incomp"]) - om_inc) < 1.0e-14
                and abs(float(row["v_ph_incomp_over_c"]) - om_inc / ek) < 1.0e-14
                and float(row["kappa_w_cb10"]) > 0.0
                and float(row["kappa_w_cb100"]) > 0.0
                and 0.0 <= float(row["rel_diff_from_incomp_cb100"]) < 1.0e-4
            ):
                d_dtbl_ok = False
                break
            for cb_v, tag in ((10.0, "cb10"), (100.0, "cb100")):
                om_s = float(row[f"omega_{tag}"])
                kap_s = float(row[f"kappa_w_{tag}"])
                if not (0.0 < om_s < cb_v * ek):
                    d_dtbl_ok = False
                    break
                rad_arg = ek * ek - (om_s * om_s) / (cb_v * cb_v)
                if rad_arg <= 0.0:
                    d_dtbl_ok = False
                    break
                if not (
                    abs(kap_s - math.sqrt(rad_arg)) < 1.0e-13
                    and abs((1.0 + 2.0 / kap_s) * om_s * om_s - ek * ek) <= 1.0e-11 * (ek * ek)
                    and abs(float(row[f"rel_diff_from_incomp_{tag}"]) - abs(om_s - om_inc) / om_inc) < 1.0e-12
                ):
                    d_dtbl_ok = False
                    break
            if not d_dtbl_ok:
                break

    d3, d4 = d_sph["d3"], d_sph["d4"]
    req_sph = ("dimension", "laplace_residual_zero", "boundary_cond_exact", "m_added_over_rhoV_exact_str", "m_added_over_rhoV", "matches_1_over_d_minus_1")
    d_sph_ok = bool(
        d_sph["general_d_symbolic_proof_exact"] is True
        and has_exact_keys(d3, req_sph) and has_exact_keys(d4, req_sph)
        and is_strict_int(d3["dimension"]) and d3["dimension"] == 3
        and is_strict_int(d4["dimension"]) and d4["dimension"] == 4
        and d3["laplace_residual_zero"] is True and d3["boundary_cond_exact"] is True and d3["matches_1_over_d_minus_1"] is True
        and d4["laplace_residual_zero"] is True and d4["boundary_cond_exact"] is True and d4["matches_1_over_d_minus_1"] is True
        and d3["m_added_over_rhoV_exact_str"] == "1/2"
        and d4["m_added_over_rhoV_exact_str"] == "1/3"
        and is_finite_real(d3["m_added_over_rhoV"]) and abs(float(d3["m_added_over_rhoV"]) - 0.5) < 1.0e-14
        and is_finite_real(d4["m_added_over_rhoV"]) and abs(float(d4["m_added_over_rhoV"]) - 1.0 / 3.0) < 1.0e-14
    )

    v_lhc = math.sqrt(1.0 - 1.0 / (GAMMA_LHC_PROTON ** 2))
    d_lrows = d_lan["cases"]
    exp_lcases = (
        ("Earth_CMB_vs_cb10", V_EARTH_CMB_OVER_C, 10.0, False, "evanescent"),
        ("LHC_proton_vs_cb10", v_lhc, 10.0, False, "evanescent"),
        ("LHC_proton_vs_cb100", v_lhc, 100.0, False, "evanescent"),
        ("Grazing_threshold_v_eq_cb10", 10.0, 10.0, False, "grazing"),
        ("Subsonic_bulk_cb05_vs_LHC", v_lhc, 0.5, True, "radiating"),
    )
    req_lrow = ("label", "v_over_c", "c_bulk_over_c", "max_kw2_over_k2", "acoustic_regime", "bulk_acoustic_radiation_kinematically_allowed", "cherenkov_cone_half_angle_deg")
    d_lrows_ok = isinstance(d_lrows, list) and len(d_lrows) == len(exp_lcases)
    if d_lrows_ok:
        for row, (elbl, evc, ecb, erad, ereg) in zip(d_lrows, exp_lcases):
            if not has_exact_keys(row, req_lrow) or row["label"] != elbl or row["acoustic_regime"] != ereg:
                d_lrows_ok = False
                break
            if not (
                is_finite_real(row["v_over_c"])
                and is_finite_real(row["c_bulk_over_c"])
                and is_finite_real(row["max_kw2_over_k2"])
                and is_strict_bool(row["bulk_acoustic_radiation_kinematically_allowed"])
                and row["bulk_acoustic_radiation_kinematically_allowed"] is erad
            ):
                d_lrows_ok = False
                break
            rv_f = float(row["v_over_c"])
            rcb_f = float(row["c_bulk_over_c"])
            rkw_f = float(row["max_kw2_over_k2"])
            # Enforce physical domain (> 0) and exact single comparison consistency BEFORE any division or acos!
            if ereg == "grazing":
                if not (rv_f > 0.0 and rcb_f > 0.0 and rv_f == evc and rcb_f == ecb and rv_f == rcb_f and rkw_f == 0.0 and row["cherenkov_cone_half_angle_deg"] is None):
                    d_lrows_ok = False
                    break
            elif ereg == "radiating":
                if not (
                    rv_f > 0.0
                    and rcb_f > 0.0
                    and rv_f > rcb_f
                    and abs(rv_f - evc) < 1.0e-14
                    and abs(rcb_f - ecb) < 1.0e-14
                    and rkw_f > 0.0
                    and abs(rkw_f - (((rv_f - rcb_f) / rcb_f) * (rv_f / rcb_f + 1.0))) < 1.0e-13
                    and is_finite_real(row["cherenkov_cone_half_angle_deg"])
                ):
                    d_lrows_ok = False
                    break
                exp_deg = 2.0 * math.degrees(math.asin(min(1.0, math.sqrt(((rv_f - rcb_f) / rv_f) * 0.5))))
                if abs(float(row["cherenkov_cone_half_angle_deg"]) - exp_deg) >= 1.0e-11:
                    d_lrows_ok = False
                    break
            else:
                if not (
                    rv_f >= 0.0
                    and rcb_f > 0.0
                    and rv_f < rcb_f
                    and abs(rv_f - evc) < 1.0e-14
                    and abs(rcb_f - ecb) < 1.0e-14
                    and rkw_f < 0.0
                    and abs(rkw_f - (((rv_f - rcb_f) / rcb_f) * (rv_f / rcb_f + 1.0))) < 1.0e-13
                    and row["cherenkov_cone_half_angle_deg"] is None
                ):
                    d_lrows_ok = False
                    break

    d_ok = bool(
        d_dtbl_ok
        and d_sph_ok
        and d_lrows_ok
        and d_dyn["wave_eq_bc_and_dispersion_exact"] is True
        and d_dyn["incompressible_M_added_2rhobulk_over_k_exact"] is True
        and d_dyn["static_compliance_W_eq_pk_over_sig_k2_exact"] is True
        and d_dyn["in_plane_shear_W0_zero_bulk_added_mass"] is True
        and d_dyn["all_finite_cb_modes_strictly_evanescent"] is True
        and d_dyn["cb100_matches_incompressible_within_1e_4"] is True
        and d_dyn["long_wave_k001_dynamic_slowing_verified"] is True
        and d_dyn["scope_note"] == P17D_DYNAMIC_SCOPE_NOTE
        and d_lan["all_cases_verified"] is True
        and d_diag["all_finite"] is True
    )

    run_valid = bool(all_passed and a_ok and b_ok and c_ok and d_ok)
    return all_exec_ok, all_passed, run_valid, passed_count, len(expected)


def evaluate_record_valid(results: Dict[str, Any], expected_sha256: str | None = None, expected_script: str | None = None) -> bool:
    """
    Full record-level schema and provenance validator covering root keys, overall summary,
    documented script identity, actual source SHA-256 digest (bound to SCRIPT_PATH by default),
    and modules validation.
    """
    req_root = ("probe", "script", "script_sha256", "elapsed_seconds", "modules", "overall")
    req_ov = ("module_count", "passed_count", "all_modules_executed_ok", "all_modules_passed", "run_valid")
    if not has_exact_keys(results, req_root):
        return False
    if not all_numeric_leaves_finite(results, max_depth=14):
        return False
    exp_script_val = str(SCRIPT_PATH) if expected_script is None else expected_script
    exp_sha_val = compute_script_sha256(SCRIPT_PATH) if expected_sha256 is None else expected_sha256
    if results["probe"] != "Probe 17" or results["script"] != exp_script_val:
        return False
    sha = results["script_sha256"]
    if not isinstance(sha, str) or len(sha) != 64 or any(ch not in "0123456789abcdef" for ch in sha) or sha != exp_sha_val:
        return False
    if not (is_finite_real(results["elapsed_seconds"]) and float(results["elapsed_seconds"]) >= 0.0):
        return False
    ov = results["overall"]
    if not has_exact_keys(ov, req_ov):
        return False
    all_exec_ok, all_passed, run_valid, passed_count, mod_count = evaluate_run_valid(results["modules"])
    return bool(
        run_valid
        and is_strict_int(ov["module_count"]) and ov["module_count"] == mod_count
        and is_strict_int(ov["passed_count"]) and ov["passed_count"] == passed_count
        and ov["all_modules_executed_ok"] is all_exec_ok
        and ov["all_modules_passed"] is all_passed
        and ov["run_valid"] is run_valid
    )


def format_stdout(results: Dict[str, Any]) -> str:
    m = results["modules"]
    a, b, c, d = m["P17A"], m["P17B"], m["P17C"], m["P17D"]
    ov = results["overall"]

    b_d2 = b["moving_charge_em_self_action"]["dipole_scan"][-1]
    b_c2 = b["cps_1loop_fermion_bogoliubov"]["lever1_cps_scan"][-1]
    c_pt = c["gauge_invariant_pauli_villars_completion"]["pointlike_sea_scan"]
    c_sv = c["gauge_invariant_pauli_villars_completion"]["covariant_pv_scan"]
    d_r0 = d["brane_bulk_dynamic_loading"]["dispersion_table"][0]

    lines = [
        "=== Probe 17: Picture-2 Rest-Frame Brane & Near-Incompressible 4D Bulk Stress Test ===",
        f"script_sha256: {results['script_sha256']}",
        "",
        f"[P17A] Origin-A omega^3 Zero-Point Hum & Recoil-Inclusive Dispersion Gate: {'PASS' if a['passed'] else 'FAIL'}",
        f"  Einstein-Hopf drag coeff: ZPF omega^3 all-orders boost-inv ({a['einstein_hopf_zpf_hum']['zpf_omega3_all_orders_boost_invariant']}), "
        f"RJ coeff > 0 ({a['einstein_hopf_zpf_hum']['rayleigh_jeans_drag_coeff_exact']}), "
        f"Planck coeff > 0 ({a['einstein_hopf_zpf_hum']['planck_blackbody_drag_coeff_exact']}), "
        f"LHC Planck incident-flux onset = {a['einstein_hopf_zpf_hum']['lhc_proton_planck_incident_flux_onset_GeV']:.3e} GeV",
        f"  Dispersion: subluminal classical v_edge = {a['dispersion_gate']['subluminal_brillouin_edge_v_over_c']:.6f} c; "
        f"quantum recoil p_th (E_grain=M_Pl): e = {a['dispersion_gate']['planck_subluminal_electron_recoil_p_th_GeV']:.3e} GeV, "
        f"p = {a['dispersion_gate']['planck_subluminal_proton_recoil_p_th_GeV']:.3e} GeV (< 1e11 GeV UHECR proton benchmark); "
        f"Bogoliubov zero ordinary Cherenkov ({a['dispersion_gate']['superluminal_bogoliubov_zero_ordinary_cherenkov_below_c']}), "
        f"LHAASO 1.4 PeV (SR e, prompt decay) -> E_grain >= {a['dispersion_gate']['lhaaso_E_grain_min_GeV']:.3e} GeV (Planck th = {a['dispersion_gate']['planck_grain_photon_decay_threshold_PeV']:.1f} PeV)",
        "",
        f"[P17B] CPS Rest-Frame Cutoff Speed Splitting (Pointlike Kill vs Escape Lever 1): {'PASS' if b['passed'] else 'FAIL'}",
        f"  Moving EM charge: pointlike delta_LV = +{b['moving_charge_em_self_action']['pointlike_delta_LV']:.4f} (a-indep 4/3 mismatch); "
        f"dipole core lam={b_d2['lambda_Rcore_over_a']:.0f} -> delta_LV = {b_d2['delta_LV_exact']:.3e} ((4/3pi)(a/R)^3, EM-only Planck core = {b['moving_charge_em_self_action']['em_only_delta_LV_at_Rcore_1e_20m_a_1e_35m']:.2e})",
        f"  1-loop Yukawa Bogoliubov: ma->0+ direct massive (k4-first; O(4) agrees by abs. conv.) dc_f/g^2 = {b['cps_1loop_fermion_bogoliubov']['pointlike_bogoliubov_dc_f_over_g2_direct_massive_exact']:+.6e} (+1/(24pi^2); cyl-sub = {b['cps_1loop_fermion_bogoliubov']['pointlike_bogoliubov_dc_f_over_g2_cyl_sub_exact']:+.6e}); "
        f"both-Bogoliubov = {b['cps_1loop_fermion_bogoliubov']['equal_dispersion_both_bogoliubov_dc_f_over_g2_direct_massive']:+.6e} (+(7-6ln2)/(96pi^2); cyl-sub = {b['cps_1loop_fermion_bogoliubov']['equal_dispersion_both_bogoliubov_dc_f_over_g2_cyl_sub']:+.6e}); "
        f"Lever-1 core (5/(384pi^2))(a/R)^2 at a/R={b_c2['a_over_Rcore']:.0e} -> {b_c2['Delta_c_f_over_g2']:+.3e} (drop 1e-2->1e-3 = {b['cps_1loop_fermion_bogoliubov']['lever1_covariant_core_drop_1e2_to_1e3']:.2f}x)",
        "",
        f"[P17C] Gauge-Invariant Pauli-Villars Photon Vacuum-Polarization Backdoor: {'PASS' if c['passed'] else 'FAIL'}",
        f"  Sharp 3D cylinder (a=0) artifact: breaks gauge inv (Pi_xx(0)>0={c['sharp_cylinder_regulator_artifact']['breaks_gauge_invariance_photon_mass_exact']}), "
        f"d(c^2)/e^2 -> {c['sharp_cylinder_regulator_artifact']['lambda_to_inf_limit_d_cgam2_over_e2']:+.6e}, vanishes under PV at a=0 ({c['sharp_cylinder_regulator_artifact']['vanishes_under_gauge_invariant_pv_at_a0']}, num={c['gauge_invariant_pauli_villars_completion']['pv_a0_benchmark_d_cgam2_over_e2']:+.2e})",
        f"  2-ghost PV (continuum Pi_xx^PV(0)=0): pointlike M_PV*a=10..1000 -> dc/c = {c_pt[0]['delta_c_gamma_over_c_one_scalar']:+.3e} .. {c_pt[-1]['delta_c_gamma_over_c_one_scalar']:+.3e} "
        f"(asymp d(c^2)/e^2 ~ +{c['gauge_invariant_pauli_villars_completion']['pv_hard_sqrt_Ma_asymp_coeff_dc2_over_e2']:.3e}*sqrt(M_PV*a), dc/c ~ +{c['gauge_invariant_pauli_villars_completion']['pv_hard_sqrt_Ma_asymp_coeff_dc_over_c']:.3e}*sqrt(M_PV*a)); "
        f"covariant PV a*M={c_sv[-1]['a_over_Rcore_aM']:.0e} -> d(c^2)/e^2 = {c_sv[-1]['Delta_c_gamma_sq_over_e2']:+.3e}, dc/c = {c_sv[-1]['delta_c_gamma_over_c_one_scalar']:+.3e} (drop 1e-2->1e-3 = {c['gauge_invariant_pauli_villars_completion']['covariant_pv_ratio_aM_1e_2_to_1e_3']:.2f}x)",
        "",
        f"[P17D] Escape Lever 2 & 4D Bulk Dynamic Inertial Loading + Acoustic Gate: {'PASS' if d['passed'] else 'FAIL'}",
        f"  Dynamic loading: M_added = 2*rho_bulk/k exact ({d['brane_bulk_dynamic_loading']['incompressible_M_added_2rhobulk_over_k_exact']}), "
        f"static compliant W=p/(sig*k^2) ({d['brane_bulk_dynamic_loading']['static_compliance_W_eq_pk_over_sig_k2_exact']}), "
        f"at k={d_r0['k']:.2f}: M_added={d_r0['M_added_incomp']:.0f}, v_ph/c={d_r0['v_ph_incomp_over_c']:.4f}, cb=100 rel diff={d_r0['rel_diff_from_incomp_cb100']:.2e}",
        f"  Sphere flow-around: 3D m_add/(rho V) = {d['sphere_flow_around_added_mass']['d3']['m_added_over_rhoV_exact_str']} (finite), "
        f"4D bulk m_add/(rho V_4) = {d['sphere_flow_around_added_mass']['d4']['m_added_over_rhoV_exact_str']} (finite, zero steady drag); "
        f"bulk acoustic Landau gate all_verified = {d['bulk_acoustic_landau_gate']['all_cases_verified']}",
        "",
        f"OVERALL: {ov['passed_count']}/{ov['module_count']} PASS | all_exec_ok={ov['all_modules_executed_ok']} | run_valid={ov['run_valid']}",
    ]
    return "\n".join(lines) + "\n"


def main() -> int:
    t0 = time.perf_counter()
    script_sha = compute_script_sha256(SCRIPT_PATH)

    p17a = run_p17a_zpf_drag_and_dispersion()
    p17b = run_p17b_cps_and_escape_lever1()
    p17c = run_p17c_photon_vp_backdoor()
    p17d = run_p17d_incompressible_bulk_and_landau_gate()

    modules = {
        "P17A": p17a,
        "P17B": p17b,
        "P17C": p17c,
        "P17D": p17d,
    }
    all_exec_ok, all_passed, run_valid, passed_count, mod_count = evaluate_run_valid(modules)
    elapsed = time.perf_counter() - t0

    results: Dict[str, Any] = {
        "probe": "Probe 17",
        "script": str(SCRIPT_PATH),
        "script_sha256": script_sha,
        "elapsed_seconds": float(elapsed),
        "modules": modules,
        "overall": {
            "module_count": int(mod_count),
            "passed_count": int(passed_count),
            "all_modules_executed_ok": bool(all_exec_ok),
            "all_modules_passed": bool(all_passed),
            "run_valid": bool(run_valid),
        },
    }

    # Perform default source-bound record validation BEFORE publishing artifacts!
    record_ok = evaluate_record_valid(results)
    if not record_ok:
        results["overall"]["run_valid"] = False
        sys.stderr.write("ERROR: record provenance/schema validation failed; artifacts not published.\n")
        return 1
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    json_payload = json.dumps(results, indent=2, sort_keys=False, allow_nan=False) + "\n"
    stdout_text = format_stdout(results)
    tmp_json = JSON_OUT.with_name(f".{JSON_OUT.name}.{os.getpid()}.tmp")
    tmp_stdout = STDOUT_OUT.with_name(f".{STDOUT_OUT.name}.{os.getpid()}.tmp")
    try:
        tmp_json.write_text(json_payload, encoding="utf-8")
        tmp_stdout.write_text(stdout_text, encoding="utf-8")
        os.replace(tmp_json, JSON_OUT)
        os.replace(tmp_stdout, STDOUT_OUT)
    except Exception:
        for p_tmp in (tmp_json, tmp_stdout):
            if p_tmp.exists():
                p_tmp.unlink()
        raise
    sys.stdout.write(stdout_text)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
