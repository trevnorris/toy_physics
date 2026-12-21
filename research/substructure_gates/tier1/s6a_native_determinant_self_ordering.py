#!/usr/bin/env python3
"""
Tier-1 Sprint 6A: Native-Determinant Self-Ordering, Exact MBAR Basin Weights,
4^4 Topological Winding Survival, & Unified 5D Native-Determinant Slab
=============================================================================

Addresses GPT Pro's Sprint 6 (`S6A`) central question:
  Can the microscopic parity-even spin-averaged standard Wilson determinant
  (ZERO additive Wilson plaquette proxy in the target measure!) self-order its
  own deconfined, topologically inverted core (`W = -1`) inside a confined
  exterior, and across what `(a_cut, N)` window?

Gates & Controls:
  Gate 1 — Exact `(a_cut, N)` Energy-vs-Entropy Phase Map & Analytical Floors:
    - Reproduces GPT Pro's `Core_Entropy_Bound` (c(0.60) = 0.0001316857...,
      f_750(0) >= 0.000130873) and `Order_Cost` across `a_cut in {0.60, 0.45,
      0.35, 0.30, 0.25}` using 4 independent `3^5` Haar realizations (box-matched
      against `3^5` flat) AND 4 independent `4^4` Haar realizations separately for
      the 4D entropy thresholds (reporting conditional finite-box means +/- SE).
    - Verifies `zherk` lower-triangle trace equivalence (`< 1e-12`), Wilson
      transfer-matrix positivity (`1 + m + B_sp/2 > 0`), and `S5C` Gate 3
      wetting-law positivity on the sampled Haar points.

  Gate 2 — Exact Normalized Basin Free Energies via Replica-Exchange Harmonic Umbrella
           Sampling (H-REUS) & Unbinned MBAR on `3^4` (`L = 3`, Zero `L = 2` Degeneracy!)
           + `2^4` Volume Check:
    - Uses overlapping harmonic umbrella windows (36 uniform windows on `[-0.08, 0.94]`
      at `kap = 40.0` for standard `3^4` ensembles; 48 uniform windows on `[-0.55, 0.96]`
      at `kap = 40.0` for high-multiplicity `0.60/10000` core; matched `kap*V` on `2^4`)
      coupled by exact adjacent-window H-REUS (4 alternating swap passes/step, zero extra
      eigensolves) PLUS dedicated reversible 1-axis Polyakov holonomy MH moves (resolving
      the `PER4` vs `AP4` finite-box holonomy barrier on `3^4`).
    - Solved by UI-warmstarted convex L-BFGS-B + exact-Hessian Newton polish on the exact
      unbinned MBAR objective (Shirts & Chodera 2008), explicitly verifying and recording
      normalized gradient residual, exact fixed-point residual, Hessian minimum eigenvalue,
      and convergence flags on EVERY full and block-jackknife solve (rejecting unconverged
      solves as `None`), cross-checked against independent Umbrella Integration `F_UI(p)`.
    - Reports adjacent H-REUS swap rates, histogram & Gaussian overlaps, replica walk span,
      Sokal integrated autocorrelation time `tau_int`, multi-block jackknife SE sensitivity
      (`B = 4, 5, 10`), independent cold-vs-Haar H-REUS convergence cross-check at
      `(0.30, 1500)`, explicit finite-volume comparison (`2^4` vs `3^4`), and independent-start
      `bp = 0` vs `bp = 2.5` unbiasedness check with block-jackknife SEs.
    - Maps both core (`phi = 0`) and re-minimized exterior (`phi = v(a)`) across
      `(0.60, 750)` [MUST-FAIL], `(0.60, 10000)` [core & ext], `(0.30, 750)`, and
      `(0.30, 1500)` [core cold-init, core Haar-init, & ext].

  Gate 3 — Direct `4^4` Native-Determinant Topological Winding (`S5B` Quantized-Flux
           Spectral Flow) & Ensemble-Ratio Creutz Confinement Test:
    - Uses gauge-invariant closed Polyakov-loop unwinding (`P_mu = prod_{x_mu} U_mu`,
      verified gauge-invariant to `< 1e-13`), correct ensemble-averaged Creutz ratio
      `chi(2,2) = -ln(W22_bar * W11_bar / W12_bar^2)` (computed only when all three
      ensemble-averaged loops exceed 3x their jackknife SE), and 3-scale mobile
      proposals + independent RNG streams.
    - Evaluates `must_fail_a060_N750_core` from BOTH Haar (confined, `W = 0/4`) AND
      ordered starts (diagnosing finite-run 4D metastability alongside Gate 2's
      exact MBAR basin weight and Gate 4's rapid 5D slab melting), `cand_a030_N1500_core`
      from BOTH Wilson-ordered AND perturbed-cold starts, `cand_a030_N1500_ext` from
      BOTH Haar AND ordered starts, and `cand_a060_N10000_core` from Wilson-ordered start.

  Gate 4 — Unified 5D Imposed Native-Determinant Slab (`2^4 x 8`, `D = 4` Core + `4`
           Exterior, Exact Doubled 8-Spinor Wall Commutator, Valid In-Plane Maxwell Channel):
    - Verifies exact doubled 8-spinor bulk Yukawa algebra (`< 1e-13`), homogeneous
      limit (`< 1e-13`), weighted slab staple delta (`< 1e-12`), and linear Maxwell
      response of the in-plane staggered field strength `F_{mu nu}(k = pi e_mu)`.
    - Evolves ALL 640 links of `2^4 x 8` under ONE unified exact native determinant
      at `(a=0.30, N=1500)` (`uniform_cold`, `split_cold_core_haar_ext`, AND
      `uniform_haar`) vs MUST-FAIL control `(a=0.60, N=750)` (`uniform_cold`).

Scope Boundary:
  Uses the real parity-even SmoothK0 trace (`H^dag H`), which cannot itself supply
  a parity-odd Chern-Simons inflow current without specifying the fermionic phase.
  Gate 2 establishes normalized finite-box basin weights on `2^4` and `3^4`, not an
  infinite-volume thermodynamic first-order proof. Gate 4's in-plane `k_perp = pi`
  fluctuation ratio measures local layer-resolved transverse field-strength stiffness,
  not an infrared massless photon dispersion proof. Zero AST `Assert` nodes, strict
  `python3 -IB -W error` clean. Does not supply an independent dynamical input for
  two-mouth 0PN free fall (`E06-2` PARKED).
"""

from __future__ import annotations

import json
import math
import os
import pathlib
import sys
import time
from typing import Any

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

REPO_ROOT = pathlib.Path(__file__).resolve().parents[3]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

import numpy as np
import scipy.linalg as sla
from scipy.linalg import blas
import scipy.optimize as sopt
import scipy.sparse as sp
from scipy.special import i0e, i1e, k0, k1

from research.substructure_gates.tier1 import s5b_flux_ward_and_rough_chiral_survival as s5b

M_BULK = 0.40
M_CORE = -0.85
Y_B_CANON = 1.36
W_BULK = 0.98
W_CORE = 0.02

_S1 = np.array([[0.0, 1.0], [1.0, 0.0]], dtype=np.complex128)
_S2 = np.array([[0.0, -1.0j], [1.0j, 0.0]], dtype=np.complex128)
_S3 = np.array([[1.0, 0.0], [0.0, -1.0]], dtype=np.complex128)
_I2 = np.eye(2, dtype=np.complex128)
GAM5 = (
    np.kron(_S1, _I2),
    np.kron(_S2, _I2),
    np.kron(_S3, _S1),
    np.kron(_S3, _S2),
    np.kron(_S3, _S3),
)


def scalar_shift(phi: float | np.ndarray) -> float | np.ndarray:
    x = phi * phi
    return 4.0 * x / (1.0 + 4.0 * x) + 1.5 * x


def smooth_k0(z: np.ndarray, a_cut: float) -> np.ndarray:
    arr = np.asarray(z, dtype=np.float64)
    return 4.0 * k0(2.0 * a_cut * np.sqrt(np.maximum(arr, 1e-14)))


def smooth_k0_d2(x: float, a_cut: float) -> float:
    c = 2.0 * a_cut
    sq = math.sqrt(x)
    return float((c * c) * k0(c * sq) / x + (2.0 * c) * k1(c * sq) / (x * sq))


def core_entropy_coeff(a_cut: float) -> float:
    val = 0.0
    for m, w in ((M_BULK, W_BULK), (M_CORE, W_CORE)):
        c_m = (m + 5.0) ** 2 + 5.0
        val += w * smooth_k0_d2(c_m + 8.0 / 3.0, a_cut)
    return float(7.5 * val)


def haar_rate(p: float) -> tuple[float, float]:
    if p <= 0.0:
        return 0.0, 0.0
    t = float(sopt.brentq(lambda u: float(i1e(u) / i0e(u)) - p, 0.0, 1.0 / (1.0 - p) + 10.0))
    return float(t * p - t - math.log(float(i0e(t)))), t


def block_jackknife_mean_se(series: list[float] | np.ndarray, n_blocks: int = 5) -> tuple[float, float]:
    """Autocorrelation-aware block-jackknife mean and standard error."""
    arr = np.asarray(series, dtype=np.float64)
    n = len(arr)
    if n < 2:
        return float(arr[0]) if n == 1 else 0.0, 0.0
    nb = min(n_blocks, n)
    bs = n // nb
    trimmed = arr[: nb * bs].reshape(nb, bs)
    blk_means = np.mean(trimmed, axis=1)
    tot = float(np.sum(blk_means))
    loo = (tot - blk_means) / float(nb - 1)
    mean_v = float(np.mean(arr))
    se_v = float(math.sqrt(((nb - 1.0) / float(nb)) * float(np.sum((loo - np.mean(loo)) ** 2))))
    return mean_v, se_v


def sokal_tau_int(series: list[float] | np.ndarray, c_win: float = 5.0) -> float:
    """Automatic-windowing Sokal integrated autocorrelation time tau_int (>= 0.5)."""
    arr = np.asarray(series, dtype=np.float64)
    n = len(arr)
    if n < 4:
        return 0.5
    x = arr - float(np.mean(arr))
    v = float(np.dot(x, x)) / float(n)
    if v <= 1e-30:
        return 0.5
    tau = 0.5
    max_lag = n // 2
    for t in range(1, max_lag + 1):
        rho = float(np.dot(x[:-t], x[t:])) / float(n * v)
        if rho <= 0.0:
            break
        tau += rho
        if float(t) >= c_win * tau:
            break
    return float(max(0.5, tau))


_USED_RNG_SEEDS: list[int] = []


def _register_rng_seed(seed: int) -> int:
    s = int(seed)
    _USED_RNG_SEEDS.append(s)
    return s


def _make_rng(seed: int) -> np.random.Generator:
    return np.random.Generator(np.random.PCG64(_register_rng_seed(seed)))


# ==============================================================================
# 1. GENERAL d-DIMENSIONAL COMPACT-U(1) PLAQUETTE, WILSON, & UMBRELLA HELPERS
# ==============================================================================


def wilson_action_and_plaq_nd(U: np.ndarray) -> tuple[float, float]:
    d = int(U.shape[0])
    n_planes = d * (d - 1) // 2
    vol = int(np.prod(U.shape[1:]))
    pl_sum = 0.0
    for mu in range(d):
        for nu in range(mu + 1, d):
            p = U[mu] * np.roll(U[nu], -1, axis=mu) * np.roll(U[mu], -1, axis=nu).conj() * U[nu].conj()
            pl_sum += float(np.sum(p.real))
    n_plaq = n_planes * vol
    return float(n_plaq - pl_sum), float(pl_sum / float(n_plaq))


def wilson_loops_4d_raw(U4: np.ndarray) -> tuple[float, float, float]:
    """Return single-config (W11, W12, W22) planar Wilson loop means on 4^4."""
    w11, w12, w22 = 0.0, 0.0, 0.0
    cnt = 0
    for mu in range(4):
        for nu in range(mu + 1, 4):
            cnt += 1
            p11 = U4[mu] * np.roll(U4[nu], -1, axis=mu) * np.roll(U4[mu], -1, axis=nu).conj() * U4[nu].conj()
            w11 += float(np.mean(p11.real))
            u_nu2 = U4[nu] * np.roll(U4[nu], -1, axis=nu)
            u_mu2 = U4[mu] * np.roll(U4[mu], -1, axis=mu)
            p12a = U4[mu] * np.roll(u_nu2, -1, axis=mu) * np.roll(U4[mu], -2, axis=nu).conj() * u_nu2.conj()
            p12b = u_mu2 * np.roll(U4[nu], -2, axis=mu) * np.roll(u_mu2, -1, axis=nu).conj() * U4[nu].conj()
            w12 += 0.5 * (float(np.mean(p12a.real)) + float(np.mean(p12b.real)))
            p22 = u_mu2 * np.roll(u_nu2, -2, axis=mu) * np.roll(u_mu2, -2, axis=nu).conj() * u_nu2.conj()
            w22 += float(np.mean(p22.real))
    return w11 / cnt, w12 / cnt, w22 / cnt


def random_site_wilson_proposals(
    U: np.ndarray,
    beta_p: float,
    n_moves: int,
    step_w: float,
    rng: np.random.Generator,
    *,
    beta_4d_by_w: np.ndarray | None = None,
    beta_w_by_w: np.ndarray | None = None,
    umb_kap: float = 0.0,
    umb_pk: float = 0.0,
) -> np.ndarray:
    """
    Strictly reversible i.i.d. uniform random-site single-link Stage-1 MH kernel
    targeting S_prop(U) = beta_p * S_W(U) + (0.5 * umb_kap * vol * (p(U) - umb_pk)^2)
    (or weighted inhomogeneous slab Wilson action when beta_4d_by_w is supplied).
    """
    Z = U.copy()
    d = int(Z.shape[0])
    dims = Z.shape[1:]
    vol = int(math.prod(dims))
    n_plaq = (d * (d - 1) // 2) * vol
    pl = wilson_action_and_plaq_nd(Z)[1] if umb_kap > 0.0 else 0.0

    for _ in range(n_moves):
        mu = int(rng.integers(d))
        site = [int(rng.integers(L_k)) for L_k in dims]
        if beta_p == 0.0 and beta_4d_by_w is None and umb_kap == 0.0:
            Z[(mu, *site)] *= np.exp(1.0j * float(rng.uniform(-step_w, step_w)))
            continue
        st_weighted = 0.0j
        st_plain = 0.0j
        for nu in range(d):
            if nu == mu:
                continue
            s_pm = site.copy(); s_pm[mu] = (s_pm[mu] + 1) % dims[mu]
            s_pn = site.copy(); s_pn[nu] = (s_pn[nu] + 1) % dims[nu]
            s_mn = site.copy(); s_mn[nu] = (s_mn[nu] - 1) % dims[nu]
            s_pm_mn = s_pm.copy(); s_pm_mn[nu] = (s_pm_mn[nu] - 1) % dims[nu]
            st_fwd = Z[(nu, *s_pm)] * Z[(mu, *s_pn)].conj() * Z[(nu, *site)].conj()
            st_bwd = Z[(nu, *s_pm_mn)].conj() * Z[(mu, *s_mn)].conj() * Z[(nu, *s_mn)]
            if beta_4d_by_w is None:
                st_plain += st_fwd + st_bwd
            else:
                w_idx = site[4]
                if mu < 4 and nu < 4:
                    st_weighted += float(beta_4d_by_w[w_idx]) * (st_fwd + st_bwd)
                elif mu < 4 and nu == 4:
                    st_weighted += float(beta_w_by_w[w_idx]) * st_fwd + float(beta_w_by_w[(w_idx - 1) % dims[4]]) * st_bwd  # type: ignore[index]
                else:
                    st_weighted += float(beta_w_by_w[w_idx]) * (st_fwd + st_bwd)  # type: ignore[index]

        old_u = Z[(mu, *site)]
        new_u = old_u * np.exp(1.0j * float(rng.uniform(-step_w, step_w)))
        if beta_4d_by_w is None:
            dReP = float(((new_u - old_u) * st_plain).real)
            dS_prop = -beta_p * dReP
            if umb_kap > 0.0:
                pl_new = pl + dReP / float(n_plaq)
                dS_prop += 0.5 * umb_kap * float(vol) * ((pl_new - umb_pk) ** 2 - (pl - umb_pk) ** 2)
            else:
                pl_new = pl
        else:
            dS_prop = -float(((new_u - old_u) * st_weighted).real)
            pl_new = pl

        if dS_prop <= 0.0 or rng.random() < math.exp(-dS_prop):
            Z[(mu, *site)] = new_u
            pl = pl_new
    return Z


def slab_weighted_wilson_action(U5: np.ndarray, beta_4d_by_w: np.ndarray, beta_w_by_w: np.ndarray) -> float:
    total = 0.0
    for mu in range(4):
        for nu in range(mu + 1, 4):
            p = U5[mu] * np.roll(U5[nu], -1, axis=mu) * np.roll(U5[mu], -1, axis=nu).conj() * U5[nu].conj()
            total += float(np.sum((1.0 - p.real) * beta_4d_by_w[None, None, None, None, :]))
    for mu in range(4):
        p = U5[mu] * np.roll(U5[4], -1, axis=mu) * np.roll(U5[mu], -1, axis=4).conj() * U5[4].conj()
        total += float(np.sum((1.0 - p.real) * beta_w_by_w[None, None, None, None, :]))
    return float(total)


# ==============================================================================
# 2. FAST zherk EXACT NATIVE PARITY-EVEN DETERMINANT EVALUATORS
# ==============================================================================


def _herk_lower_and_spin_avg(H: np.ndarray, vol: int) -> tuple[np.ndarray, np.ndarray]:
    X_lo = blas.zherk(1.0, H, trans=2, lower=1)
    Q_lo = np.zeros((vol, vol), dtype=np.complex128)
    for s_i in range(4):
        sl = slice(s_i * vol, (s_i + 1) * vol)
        Q_lo += X_lo[sl, sl]
    Q_lo *= 0.25
    eX = sla.eigvalsh(X_lo, lower=True, driver="evd", check_finite=False, overwrite_a=True)
    eQ = sla.eigvalsh(Q_lo, lower=True, driver="evd", check_finite=False, overwrite_a=True)
    return eX, eQ


class NativeHomogeneousEvaluator:
    def __init__(self, shape: tuple[int, ...], a_cut: float, y_b: float = Y_B_CANON):
        self.shape = tuple(int(x) for x in shape)
        self.d = len(self.shape)
        self.vol = int(math.prod(self.shape))
        self.a_cut = float(a_cut)
        self.y_b = float(y_b)
        self.idx = np.arange(self.vol, dtype=np.int64)
        self.grid = self.idx.reshape(self.shape)
        self.I_vol = np.eye(self.vol, dtype=np.complex128)
        self.dst = [np.roll(self.grid, -1, axis=mu).ravel() for mu in range(self.d)]
        self.gam = GAM5[: self.d]

    def build_B_D(self, U: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        B = (2.0 * float(self.d)) * self.I_vol.copy()
        D = np.zeros((4 * self.vol, 4 * self.vol), dtype=np.complex128)
        for mu in range(self.d):
            T = np.zeros((self.vol, self.vol), dtype=np.complex128)
            T[self.idx, self.dst[mu]] = U[mu].ravel()
            B -= T + T.conj().T
            G_mu = 0.5 * (T - T.conj().T)
            gm = self.gam[mu]
            for r_i in range(4):
                for c_i in range(4):
                    gv = gm[r_i, c_i]
                    if gv != 0.0j:
                        D[r_i * self.vol : (r_i + 1) * self.vol, c_i * self.vol : (c_i + 1) * self.vol] += gv * G_mu
        return B, D

    def eval_gU(self, U: np.ndarray, phi: float = 0.0) -> float:
        B, D = self.build_B_D(U)
        s_p = float(scalar_shift(phi))

        def _sec(m: float, d2f: float, d2b: float) -> float:
            H = D.copy()
            W = m * self.I_vol + 0.5 * B
            for s_i in range(4):
                sl = slice(s_i * self.vol, (s_i + 1) * self.vol)
                H[sl, sl] += W
            eX, eQ = _herk_lower_and_spin_avg(H, self.vol)
            return float(np.mean(smooth_k0(eX + d2f, self.a_cut)) - np.mean(smooth_k0(eQ + d2b, self.a_cut)))

        gb = _sec(M_BULK, (self.y_b * phi) ** 2, s_p)
        if phi == 0.0:
            gc = _sec(M_CORE, 0.0, 0.0)
        else:
            Hc = D.copy()
            Wc = (M_CORE + 0.5 * phi * phi) * self.I_vol + 0.5 * B
            Hc0 = D.copy()
            Wc0 = M_CORE * self.I_vol + 0.5 * B
            for s_i in range(4):
                sl = slice(s_i * self.vol, (s_i + 1) * self.vol)
                Hc[sl, sl] += Wc
                Hc0[sl, sl] += Wc0
            Xc_lo = blas.zherk(1.0, Hc, trans=2, lower=1)
            eXc = sla.eigvalsh(Xc_lo, lower=True, driver="evd", check_finite=False, overwrite_a=True)
            _, eQc = _herk_lower_and_spin_avg(Hc0, self.vol)
            gc = float(np.mean(smooth_k0(eXc, self.a_cut)) - np.mean(smooth_k0(eQc + s_p, self.a_cut)))
        return float(W_BULK * gb + W_CORE * gc)

    def lmin_B(self, U: np.ndarray) -> float:
        B = (2.0 * float(self.d)) * self.I_vol.copy()
        for mu in range(self.d):
            T = np.zeros((self.vol, self.vol), dtype=np.complex128)
            T[self.idx, self.dst[mu]] = U[mu].ravel()
            B -= T + T.conj().T
        return float(sla.eigvalsh(B, driver="evd", check_finite=False, overwrite_a=True)[0])


class NativeInhomogeneousSlabEvaluator:
    def __init__(self, shape: tuple[int, ...], phi_field: np.ndarray, a_cut: float, y_b: float = Y_B_CANON):
        self.base = NativeHomogeneousEvaluator(shape, a_cut, y_b)
        self.vol = self.base.vol
        self.a_cut = float(a_cut)
        self.y_b = float(y_b)
        self.phi_vec = np.asarray(phi_field, dtype=np.float64).ravel()
        self.s_vec = np.asarray(scalar_shift(self.phi_vec), dtype=np.float64)
        self.diag_y_phi_4 = np.tile(self.y_b * self.phi_vec, 4)
        self.diag_mc_4 = np.tile(M_CORE + 0.5 * (self.phi_vec ** 2), 4)

    def eval_gU(self, U: np.ndarray) -> float:
        B, D = self.base.build_B_D(U)
        n = self.vol
        I_n = self.base.I_vol
        Wb = M_BULK * I_n + 0.5 * B
        Hp = D.copy()
        for s_i in range(4):
            sl = slice(s_i * n, (s_i + 1) * n)
            Hp[sl, sl] += Wb
        Hb = np.zeros((8 * n, 8 * n), dtype=np.complex128)
        Hb[: 4 * n, : 4 * n] = Hp
        Hb[4 * n :, 4 * n :] = Hp.conj().T
        idx4 = np.arange(4 * n)
        Hb[idx4, 4 * n + idx4] = 1.0j * self.diag_y_phi_4
        Hb[4 * n + idx4, idx4] = 1.0j * self.diag_y_phi_4
        Xb_lo = blas.zherk(1.0, Hb, trans=2, lower=1)
        eXb = sla.eigvalsh(Xb_lo, lower=True, driver="evd", check_finite=False, overwrite_a=True)

        Xp_lo = blas.zherk(1.0, Hp, trans=2, lower=1)
        Qb_lo = np.zeros((n, n), dtype=np.complex128)
        for s_i in range(4):
            sl = slice(s_i * n, (s_i + 1) * n)
            Qb_lo += Xp_lo[sl, sl]
        Qb_lo *= 0.25
        Qb_lo[np.arange(n), np.arange(n)] += self.s_vec
        eQb = sla.eigvalsh(Qb_lo, lower=True, driver="evd", check_finite=False, overwrite_a=True)
        gb = float(np.mean(smooth_k0(eXb, self.a_cut)) - np.mean(smooth_k0(eQb, self.a_cut)))

        Hc = D.copy()
        Hc0 = D.copy()
        halfB = 0.5 * B
        Wc0 = M_CORE * I_n + halfB
        for s_i in range(4):
            sl = slice(s_i * n, (s_i + 1) * n)
            Hc[sl, sl] += halfB
            Hc0[sl, sl] += Wc0
        Hc[idx4, idx4] += self.diag_mc_4
        Xc_lo = blas.zherk(1.0, Hc, trans=2, lower=1)
        eXc = sla.eigvalsh(Xc_lo, lower=True, driver="evd", check_finite=False, overwrite_a=True)
        Xc0_lo = blas.zherk(1.0, Hc0, trans=2, lower=1)
        Qc_lo = np.zeros((n, n), dtype=np.complex128)
        for s_i in range(4):
            sl = slice(s_i * n, (s_i + 1) * n)
            Qc_lo += Xc0_lo[sl, sl]
        Qc_lo *= 0.25
        Qc_lo[np.arange(n), np.arange(n)] += self.s_vec
        eQc = sla.eigvalsh(Qc_lo, lower=True, driver="evd", check_finite=False, overwrite_a=True)
        gc = float(np.mean(smooth_k0(eXc, self.a_cut)) - np.mean(smooth_k0(eQc, self.a_cut)))
        return float(W_BULK * gb + W_CORE * gc)


# ==============================================================================
# 3. GATE 1: MULTI-DRAW BOX-MATCHED 5D (3^5) & 4D (4^4) PHASE MAP
# ==============================================================================


def run_gate1_phase_map() -> dict[str, Any]:
    rng = _make_rng(6100001)

    # Verify zherk lower-triangle evaluator matches full matmul to < 1e-12
    ev2_chk = NativeHomogeneousEvaluator((2,) * 5, 0.30)
    U2_chk = np.exp(1.0j * rng.uniform(-math.pi, math.pi, (5, 2, 2, 2, 2, 2)))
    g_zherk = ev2_chk.eval_gU(U2_chk, 1.7)
    B_c, D_c = ev2_chk.build_B_D(U2_chk)

    def _full_sec(m: float, d2f: float, d2b: float, m_f: float | None = None) -> float:
        mf = m if m_f is None else m_f
        H = D_c + np.kron(np.eye(4), mf * np.eye(32) + 0.5 * B_c)
        H0 = D_c + np.kron(np.eye(4), m * np.eye(32) + 0.5 * B_c)
        X = H.conj().T @ H
        Q = np.trace((H0.conj().T @ H0).reshape(4, 32, 4, 32), axis1=0, axis2=2) * 0.25
        return float(np.mean(smooth_k0(sla.eigvalsh(X) + d2f, 0.30)) - np.mean(smooth_k0(sla.eigvalsh(Q) + d2b, 0.30)))

    sp_chk = float(scalar_shift(1.7))
    g_full = W_BULK * _full_sec(M_BULK, (Y_B_CANON * 1.7) ** 2, sp_chk) + W_CORE * _full_sec(M_CORE, 0.0, sp_chk, M_CORE + 0.5 * 1.7 * 1.7)
    zherk_match_err = abs(g_zherk - g_full)
    if zherk_match_err > 1e-11:
        raise ArithmeticError(f"zherk evaluator mismatch: {zherk_match_err:.2e}")

    def _spec_from_BD(B: np.ndarray, D: np.ndarray, m: float) -> tuple[np.ndarray, np.ndarray]:
        n = B.shape[0]
        H = D.copy()
        W = m * np.eye(n, dtype=np.complex128) + 0.5 * B
        for s_i in range(4):
            sl = slice(s_i * n, (s_i + 1) * n)
            H[sl, sl] += W
        return _herk_lower_and_spin_avg(H, n)

    # 4 independent 3^5 Haar realizations AND 4 independent 4^4 Haar realizations!
    n_draws = 4
    ev3_5d = NativeHomogeneousEvaluator((3,) * 5, 0.60)
    ev4_4d = NativeHomogeneousEvaluator((4,) * 4, 0.60)
    draws_5d = []
    draws_4d = []
    for k in range(n_draws):
        rk5 = _make_rng(6110000 + k)
        U5 = np.exp(1.0j * rk5.uniform(-math.pi, math.pi, (5, 3, 3, 3, 3, 3)))
        B5, D5 = ev3_5d.build_B_D(U5)
        eXb, eQb = _spec_from_BD(B5, D5, M_BULK)
        eXc0, eQc0 = _spec_from_BD(B5, D5, M_CORE)
        draws_5d.append((B5, D5, eXb, eQb, eXc0, eQc0))

        rk4 = _make_rng(6120000 + k)
        U4 = np.exp(1.0j * rk4.uniform(-math.pi, math.pi, (4, 4, 4, 4, 4)))
        B4, D4 = ev4_4d.build_B_D(U4)
        eXb4, eQb4 = _spec_from_BD(B4, D4, M_BULK)
        eXc04, eQc04 = _spec_from_BD(B4, D4, M_CORE)
        draws_4d.append((B4, D4, eXb4, eQb4, eXc04, eQc04))

    # Flat-link momentum grids: 12^5 AP12, 3^5 PER5, and 4^4 PER4
    k6 = np.array([(2.0 * j + 1.0) * math.pi / 12.0 for j in range(6)], dtype=np.float64)
    g5 = np.meshgrid(k6, k6, k6, k6, k6, indexing="ij")
    b5 = sum(2.0 - 2.0 * np.cos(ax) for ax in g5).ravel()
    x5 = sum(np.sin(ax) ** 2 for ax in g5).ravel()

    k3 = np.array([2.0 * math.pi * j / 3.0 for j in range(3)], dtype=np.float64)
    g3 = np.meshgrid(k3, k3, k3, k3, k3, indexing="ij")
    b3 = sum(2.0 - 2.0 * np.cos(ax) for ax in g3).ravel()
    x3 = sum(np.sin(ax) ** 2 for ax in g3).ravel()

    k4 = np.array([2.0 * math.pi * j / 4.0 for j in range(4)], dtype=np.float64)
    g4 = np.meshgrid(k4, k4, k4, k4, indexing="ij")
    b4 = sum(2.0 - 2.0 * np.cos(ax) for ax in g4).ravel()
    x4 = sum(np.sin(ax) ** 2 for ax in g4).ravel()

    I_085, _ = haar_rate(0.85)
    I_08682, _ = haar_rate(0.8682)
    h5_inf, h4_inf = 4.0, 3.0
    ent5 = h5_inf * I_085
    ent4 = h4_inf * I_085

    a_scan = []
    for ac in (0.60, 0.45, 0.35, 0.30, 0.25):
        c_val = core_entropy_coeff(ac)

        def _v_flat_grid(ph: float, bv: np.ndarray, xv: np.ndarray) -> float:
            sp_v = float(scalar_shift(ph))
            qb = xv + (M_BULK + 0.5 * bv) ** 2
            qc = xv + (M_CORE + 0.5 * bv) ** 2
            qcf = xv + (M_CORE + 0.5 * ph * ph + 0.5 * bv) ** 2
            gb = float(np.mean(smooth_k0(qb + (Y_B_CANON * ph) ** 2, ac) - smooth_k0(qb + sp_v, ac)))
            gc = float(np.mean(smooth_k0(qcf, ac) - smooth_k0(qc + sp_v, ac)))
            return float(W_BULK * gb + W_CORE * gc)

        opt = sopt.minimize_scalar(lambda ph: _v_flat_grid(float(ph), b5, x5), bounds=(1.5, 4.5), method="bounded", options={"xatol": 1e-4})
        v_min = float(opt.x)
        u_ext_ap12 = float(opt.fun)
        g_flat_ext_3p5 = _v_flat_grid(v_min, b3, x3)
        g_flat_ext_4p4 = _v_flat_grid(v_min, b4, x4)

        sp_v = float(scalar_shift(v_min))
        g0_5_list, gv_5_list = [], []
        for B5, D5, eXb, eQb, eXc0, eQc0 in draws_5d:
            g0_5_list.append(
                float(
                    W_BULK * (np.mean(smooth_k0(eXb, ac)) - np.mean(smooth_k0(eQb, ac)))
                    + W_CORE * (np.mean(smooth_k0(eXc0, ac)) - np.mean(smooth_k0(eQc0, ac)))
                )
            )
            eXcv, _ = _spec_from_BD(B5, D5, M_CORE + 0.5 * v_min * v_min)
            gv_5_list.append(
                float(
                    W_BULK * (np.mean(smooth_k0(eXb + (Y_B_CANON * v_min) ** 2, ac)) - np.mean(smooth_k0(eQb + sp_v, ac)))
                    + W_CORE * (np.mean(smooth_k0(eXcv, ac)) - np.mean(smooth_k0(eQc0 + sp_v, ac)))
                )
            )

        g0_4_list, gv_4_list = [], []
        for B4, D4, eXb4, eQb4, eXc04, eQc04 in draws_4d:
            g0_4_list.append(
                float(
                    W_BULK * (np.mean(smooth_k0(eXb4, ac)) - np.mean(smooth_k0(eQb4, ac)))
                    + W_CORE * (np.mean(smooth_k0(eXc04, ac)) - np.mean(smooth_k0(eQc04, ac)))
                )
            )
            eXcv4, _ = _spec_from_BD(B4, D4, M_CORE + 0.5 * v_min * v_min)
            gv_4_list.append(
                float(
                    W_BULK * (np.mean(smooth_k0(eXb4 + (Y_B_CANON * v_min) ** 2, ac)) - np.mean(smooth_k0(eQb4 + sp_v, ac)))
                    + W_CORE * (np.mean(smooth_k0(eXcv4, ac)) - np.mean(smooth_k0(eQc04 + sp_v, ac)))
                )
            )

        g0_5_arr = np.asarray(g0_5_list, dtype=np.float64)
        dg_ext_5_arr = np.asarray(gv_5_list, dtype=np.float64) - g_flat_ext_3p5
        chord_5_arr = g0_5_arr / dg_ext_5_arr
        nmin_5_arr = ent5 / g0_5_arr

        g0_5_mean = float(np.mean(g0_5_arr))
        g0_5_se = float(np.std(g0_5_arr, ddof=1) / math.sqrt(n_draws))
        dg_ext_5_mean = float(np.mean(dg_ext_5_arr))
        dg_ext_5_se = float(np.std(dg_ext_5_arr, ddof=1) / math.sqrt(n_draws))
        chord_5_se = float(np.std(chord_5_arr, ddof=1) / math.sqrt(n_draws))
        nmin_5_se = float(np.std(nmin_5_arr, ddof=1) / math.sqrt(n_draws))

        g0_4_arr = np.asarray(g0_4_list, dtype=np.float64)
        dg_ext_4_arr = np.asarray(gv_4_list, dtype=np.float64) - g_flat_ext_4p4
        chord_4_arr = g0_4_arr / dg_ext_4_arr
        nmin_4_arr = ent4 / g0_4_arr

        g0_4_mean = float(np.mean(g0_4_arr))
        g0_4_se = float(np.std(g0_4_arr, ddof=1) / math.sqrt(n_draws))
        dg_ext_4_mean = float(np.mean(dg_ext_4_arr))
        dg_ext_4_se = float(np.std(dg_ext_4_arr, ddof=1) / math.sqrt(n_draws))
        chord_4_se = float(np.std(chord_4_arr, ddof=1) / math.sqrt(n_draws))
        nmin_4_se = float(np.std(nmin_4_arr, ddof=1) / math.sqrt(n_draws))

        f_floor_750 = float(-h5_inf / 750.0 * math.log(float(i0e(750.0 * c_val / h5_inf))))

        def _cost_5d(p_v: float) -> float:
            return c_val * (1.0 - p_v) + (h5_inf / 750.0) * haar_rate(p_v)[0]

        p_max_750 = float(sopt.brentq(lambda pv: _cost_5d(pv) - g0_5_mean, 0.01, 0.999)) if _cost_5d(0.999) > g0_5_mean else 0.999

        a_scan.append(
            {
                "a_cut": ac,
                "c_spin_gap_floor_infV": c_val,
                "f_750_exact_lower_bound_infV": f_floor_750,
                "v_ext_reminimized_ap12": v_min,
                "u_ext_flat_ap12": u_ext_ap12,
                "g_Haar_core_3p5_mean": g0_5_mean,
                "g_Haar_core_3p5_se": g0_5_se,
                "dg_Haar_ext_3p5_box_matched": dg_ext_5_mean,
                "dg_Haar_ext_3p5_se": dg_ext_5_se,
                "global_chord_contrast_3p5": float(g0_5_mean / dg_ext_5_mean) if abs(dg_ext_5_mean) > 1e-15 else None,
                "global_chord_contrast_3p5_se": chord_5_se,
                "conditional_N_min_5D_p085": float(ent5 / g0_5_mean),
                "conditional_N_min_5D_p085_se": nmin_5_se,
                "conditional_N750_order_cost_p5D_ceiling": p_max_750,
                "g_Haar_core_4p4_mean": g0_4_mean,
                "g_Haar_core_4p4_se": g0_4_se,
                "dg_Haar_ext_4p4_box_matched": dg_ext_4_mean,
                "dg_Haar_ext_4p4_se": dg_ext_4_se,
                "global_chord_contrast_4p4": float(g0_4_mean / dg_ext_4_mean) if abs(dg_ext_4_mean) > 1e-15 else None,
                "global_chord_contrast_4p4_se": chord_4_se,
                "conditional_N_min_4D_p085": float(ent4 / g0_4_mean),
                "conditional_N_min_4D_p085_se": nmin_4_se,
                "continuum_5d_M_ind_1_cs1": float(
                    (math.sqrt(math.pi) / (2.0 * ac ** 3)) * (1.0 + 2.0 * ac * M_BULK) * math.exp(-2.0 * ac * M_BULK) / ((4.0 * math.pi) ** 2.5)
                ),
            }
        )

    # S5C wetting-law sampled-point positivity check on first 3^5 Haar draw
    B5_0, D5_0, eXb0, eQb0, _, eQc0_0 = draws_5d[0]

    def _s5c_wetting_g(phi_v: float, ac: float = 0.60) -> float:
        x = phi_v * phi_v
        s_w = x * (16.8 / (1.0 + 6.0 * x) + 0.30 + 0.70 * x)
        eXcv_h, _ = _spec_from_BD(B5_0, D5_0, M_CORE + 0.5 * x)
        gb = float(np.mean(smooth_k0(eXb0 + (1.45 * phi_v) ** 2, ac)) - np.mean(smooth_k0(eQb0 + s_w, ac)))
        gc = float(np.mean(smooth_k0(eXcv_h, ac)) - np.mean(smooth_k0(eQc0_0 + s_w, ac)))
        return float(W_BULK * gb + W_CORE * gc)

    s5c_check = {f"phi_{ph:.1f}": _s5c_wetting_g(ph, 0.60) for ph in (0.5, 1.0, 2.0, 3.0)}
    return {
        "zherk_vs_full_matmul_err": float(zherk_match_err),
        "n_haar_draws_per_box": n_draws,
        "entropy_5d_p085_lower_bound": float(ent5),
        "entropy_4d_p085_lower_bound": float(ent4),
        "entropy_5d_p08682_lower_bound": float(h5_inf * I_08682),
        "wilson_transfer_matrix_min_A_core": float(1.0 + M_CORE),
        "wilson_transfer_matrix_min_A_bulk": float(1.0 + M_BULK),
        "s5c_wetting_law_sampled_3p5_haar_points": s5c_check,
        "by_a_cut": a_scan,
    }


# ==============================================================================
# 4. GATE 2: EXACT UNBINNED MBAR UMBRELLA SAMPLING ON 3^4 (+ 2^4 VOLUME CHECK)
# ==============================================================================


def solve_unbinned_mbar(
    samples_p: list[np.ndarray],
    centers: np.ndarray,
    kap: float,
    vol: int,
    p_split: float = 0.50,
    tol: float = 1e-10,
) -> dict[str, Any]:
    """
    Exact unbinned MBAR (Shirts & Chodera 2008) for harmonic umbrella windows
    u_k(p) = 0.5 * kap * vol * (p - p_k)^2. Solved by UI-warmstarted convex L-BFGS-B
    + exact-Hessian damped Newton polish + fixed-point verification. Never silently
    accepts unconverged iterates: returns df_basin/p_eq = None if residual >= tol.
    """
    K = len(centers)
    n_k = np.array([len(sp) for sp in samples_p], dtype=np.float64)
    all_p = np.concatenate(samples_p)
    u_kn = 0.5 * kap * float(vol) * ((all_p[None, :] - centers[:, None]) ** 2)
    log_nk = np.log(n_k)

    def _obj_grad_hess(f_free: np.ndarray) -> tuple[float, np.ndarray, np.ndarray, np.ndarray]:
        f_k = np.concatenate(([0.0], f_free))
        arg = (log_nk + f_k)[:, None] - u_kn
        m = np.max(arg, axis=0)
        ex = np.exp(arg - m[None, :])
        s = np.sum(ex, axis=0)
        log_denom = m + np.log(s)
        W = ex / s[None, :]
        val = float(np.sum(log_denom) - np.dot(n_k, f_k))
        grad = np.sum(W, axis=1) - n_k
        H = np.diag(np.sum(W, axis=1)) - (W @ W.T)
        return val, grad[1:], H[1:, 1:], log_denom

    p_means = np.array([float(np.mean(sp)) for sp in samples_p], dtype=np.float64)
    # UI warm-start: dA/dc = kap * (c - <p>_c) => f_k = vol * A(c_k)
    f_init = np.zeros(K, dtype=np.float64)
    for k in range(1, K):
        g0 = kap * (centers[k - 1] - p_means[k - 1])
        g1 = kap * (centers[k] - p_means[k])
        f_init[k] = f_init[k - 1] + 0.5 * (g0 + g1) * (centers[k] - centers[k - 1]) * float(vol)

    def _fun_jac(ff: np.ndarray) -> tuple[float, np.ndarray]:
        v, g, _, _ = _obj_grad_hess(ff)
        return v, g

    opt = sopt.minimize(
        _fun_jac,
        f_init[1:],
        method="L-BFGS-B",
        jac=True,
        options={"gtol": 1e-13, "ftol": 0.0, "maxiter": 1500},
    )
    f_free = opt.x.copy()

    # Exact-Hessian damped Newton polish (quadratic convergence to machine precision)
    for _ in range(30):
        val, g, H, _ = _obj_grad_hess(f_free)
        if float(np.max(np.abs(g / n_k[1:]))) < 1e-13:
            break
        ridge = 1e-13
        step = None
        for _ in range(10):
            try:
                cand = np.linalg.solve(H + ridge * np.eye(K - 1), -g)
                if float(np.dot(g, cand)) < 0.0:
                    step = cand
                    break
            except np.linalg.LinAlgError:
                pass
            ridge *= 100.0
        if step is None:
            break
        alpha = 1.0
        slope = float(np.dot(g, step))
        accepted_ls = False
        for _ in range(30):
            v2, _, _, _ = _obj_grad_hess(f_free + alpha * step)
            if v2 <= val + 1e-4 * alpha * slope:
                f_free = f_free + alpha * step
                accepted_ls = True
                break
            alpha *= 0.5
        if not accepted_ls:
            break

    # Final residual & fixed-point polish fallback if still > tol
    def _eval_residuals(ff: np.ndarray) -> tuple[float, float, float, np.ndarray]:
        _, g_v, H_v, ld_v = _obj_grad_hess(ff)
        f_full = np.concatenate(([0.0], ff))
        arg2 = -u_kn - ld_v[None, :]
        m2 = np.max(arg2, axis=1)
        f_new = -(m2 + np.log(np.sum(np.exp(arg2 - m2[:, None]), axis=1)))
        f_new -= f_new[0]
        g_rel = float(np.max(np.abs(g_v / n_k[1:])))
        fp_r = float(np.max(np.abs(f_new - f_full)))
        h_norm = H_v / np.sqrt(np.outer(n_k[1:], n_k[1:]))
        h_eigs = sla.eigvalsh(h_norm, check_finite=False)
        return g_rel, fp_r, float(h_eigs[0]), ld_v

    grad_rel_inf, fp_inf, hess_min_eig, log_denom = _eval_residuals(f_free)
    if grad_rel_inf >= tol or fp_inf >= tol:
        f_k_fp = np.concatenate(([0.0], f_free))
        for _ in range(500):
            arg = (log_nk + f_k_fp)[:, None] - u_kn
            m = np.max(arg, axis=0)
            ld = m + np.log(np.sum(np.exp(arg - m[None, :]), axis=0))
            arg2 = -u_kn - ld[None, :]
            m2 = np.max(arg2, axis=1)
            f_new = -(m2 + np.log(np.sum(np.exp(arg2 - m2[:, None]), axis=1)))
            f_new -= f_new[0]
            if float(np.max(np.abs(f_new - f_k_fp))) < 1e-13:
                f_k_fp = f_new
                break
            f_k_fp = f_new
        f_free = f_k_fp[1:]
        grad_rel_inf, fp_inf, hess_min_eig, log_denom = _eval_residuals(f_free)

    converged = bool(math.isfinite(grad_rel_inf) and math.isfinite(fp_inf) and grad_rel_inf < tol and fp_inf < tol)

    df_basin: float | None = None
    p_eq: float | None = None
    if converged:
        log_w = -log_denom
        log_w -= float(np.max(log_w))
        ord_mask = all_p >= p_split
        dis_mask = ~ord_mask
        if not np.any(ord_mask) or not np.any(dis_mask):
            raise ArithmeticError("MBAR samples failed to cover both sides of basin split p_split")
        lw_o = log_w[ord_mask]
        lw_d = log_w[dis_mask]
        mo = float(np.max(lw_o))
        md = float(np.max(lw_d))
        log_Z_ord = mo + math.log(float(np.sum(np.exp(lw_o - mo))))
        log_Z_dis = md + math.log(float(np.sum(np.exp(lw_d - md))))
        df_basin = float(-(log_Z_ord - log_Z_dis) / float(vol))
        w_norm = np.exp(log_w)
        w_norm /= float(np.sum(w_norm))
        p_eq = float(np.sum(w_norm * all_p))

    # Adjacent window Bhattacharyya overlap: both 35-bin histogram and exact Gaussian overlap
    edges = np.linspace(float(all_p.min()) - 1e-4, float(all_p.max()) + 1e-4, 36)
    hists = np.array([np.histogram(sp, bins=edges)[0] for sp in samples_p], dtype=np.float64)
    pnorm = hists / np.maximum(hists.sum(axis=1, keepdims=True), 1.0)
    overlaps_hist = [float(np.sum(np.sqrt(pnorm[k] * pnorm[k + 1]))) for k in range(K - 1)]
    overlaps_gauss = []
    for k in range(K - 1):
        m1, s1 = float(np.mean(samples_p[k])), max(float(np.std(samples_p[k], ddof=1)), 1e-6)
        m2, s2 = float(np.mean(samples_p[k + 1])), max(float(np.std(samples_p[k + 1], ddof=1)), 1e-6)
        bc = math.sqrt((2.0 * s1 * s2) / (s1 * s1 + s2 * s2)) * math.exp(-((m1 - m2) ** 2) / (4.0 * (s1 * s1 + s2 * s2)))
        overlaps_gauss.append(float(bc))

    # Independent Umbrella Integration cross-check: dF/dp = -kap * (p_bar_k - p_k)
    dF_dp = -kap * (p_means - centers)
    ord_idx = np.argsort(p_means)
    pm_s = p_means[ord_idx]
    df_s = dF_dp[ord_idx]
    F_ui = np.zeros(K, dtype=np.float64)
    for k in range(1, K):
        F_ui[k] = F_ui[k - 1] + 0.5 * (df_s[k - 1] + df_s[k]) * (pm_s[k] - pm_s[k - 1])
    ui_ord_min = float(np.min(F_ui[pm_s >= p_split]))
    ui_dis_min = float(np.min(F_ui[pm_s < p_split]))

    return {
        "mbar_converged": converged,
        "mbar_grad_rel_inf": grad_rel_inf,
        "mbar_fp_inf": fp_inf,
        "mbar_hessian_min_eig": hess_min_eig,
        "df_basin_ord_minus_dis": df_basin,
        "p_eq_unbiased": p_eq,
        "min_adjacent_hist_overlap": float(min(overlaps_hist)),
        "median_adjacent_hist_overlap": float(np.median(overlaps_hist)),
        "min_adjacent_gauss_overlap": float(min(overlaps_gauss)),
        "ui_Fmin_ord_minus_dis": float(ui_ord_min - ui_dis_min),
        "window_means_p": [float(x) for x in p_means],
    }


def run_umbrella_ensemble(
    ev: NativeHomogeneousEvaluator,
    N: int,
    phi: float,
    centers: np.ndarray,
    kap: float,
    seed_base: int,
    *,
    init_mode: str = "haar",
    n_steps: int = 160,
    skip: int = 60,
    n_blocks: int = 5,
    bp_override: float | None = None,
) -> dict[str, Any]:
    """
    Run K overlapping harmonic umbrella windows coupled by exact adjacent-window
    Hamiltonian Replica Exchange (H-REUS, 4 swap passes/step) plus dedicated
    reversible 1-axis Polyakov holonomy MH moves (st % 4 == 0).
    Solves exact unbinned MBAR with verified convergence on full + multi-block
    jackknife replicates (B = 4, 5, 10) and reports Sokal tau_int and walk span.
    """
    vol = ev.vol
    d = ev.d
    shape = ev.shape
    L = shape[0]
    K = len(centers)
    rng_sw = _make_rng(seed_base + 5000)

    Us: list[np.ndarray] = []
    Sws = np.zeros(K, dtype=np.float64)
    pls = np.zeros(K, dtype=np.float64)
    es = np.zeros(K, dtype=np.float64)
    bps = np.zeros(K, dtype=np.float64)
    rngs_mc: list[np.random.Generator] = []
    rep_id = np.arange(K, dtype=np.int64)
    rep_min = rep_id.copy()
    rep_max = rep_id.copy()

    if vol >= 64:
        move_mix = [(0.40, 25, 0.65), (0.60, 65, 0.65)]
    else:
        move_mix = [(0.40, 12, 0.65), (0.60, 28, 0.65)]
    probs_m = np.array([m[0] for m in move_mix], dtype=np.float64)

    for k, pk in enumerate(centers):
        rng_init = _make_rng(seed_base + 1000 + k)
        rngs_mc.append(_make_rng(seed_base + 100 + k))
        if bp_override is not None:
            bp = float(bp_override) * (0.65 + 0.55 * max(0.0, float(pk)))
        elif phi == 0.0:
            slope_scale = 1.30 if ev.a_cut < 0.45 else 0.45
            bp = min(3.0, max(0.20, slope_scale * (float(N) / 1000.0) * (0.55 + 0.65 * max(0.0, float(pk)))))
        else:
            bp = min(0.40, 0.12 * (float(N) / 1000.0))
        bps[k] = bp

        if init_mode == "cold":
            # Pure cold start U=1, gently placed near window center with ZERO Wilson bias
            U = np.ones((d,) + shape, dtype=np.complex128)
            U = random_site_wilson_proposals(U, 0.0, 3000, 0.85, rng_init, umb_kap=kap, umb_pk=float(pk))
        elif init_mode == "haar":
            # Pure Haar start (zero cold links), Stage-1 surrogate+umbrella warm-up to annihilate quenched monopoles
            U = np.exp(1.0j * rng_init.uniform(-math.pi, math.pi, (d,) + shape))
            n_init_mv = 24000 if (vol >= 64 and (pk > 0.30 or bp > 2.5)) else 6000
            U = random_site_wilson_proposals(U, bp, n_init_mv, 0.75, rng_init, umb_kap=kap, umb_pk=float(pk))
        else:
            raise ValueError(f"Unsupported init_mode: {init_mode}")
        Sw, pl = wilson_action_and_plaq_nd(U)
        e = ev.eval_gU(U, phi)
        Us.append(U)
        Sws[k], pls[k], es[k] = Sw, pl, e

    samples_p: list[list[float]] = [[] for _ in range(K)]
    acc_c = np.zeros(K, dtype=np.int64)
    hol_acc = np.zeros(K, dtype=np.int64)
    hol_try = np.zeros(K, dtype=np.int64)
    swap_acc = np.zeros(K - 1, dtype=np.int64)
    swap_try = np.zeros(K - 1, dtype=np.int64)

    for st in range(n_steps):
        # 1. Local reversible multi-scale 2-stage umbrella MH step on every window k
        for k in range(K):
            pk = float(centers[k])
            bp = float(bps[k])
            rm = rngs_mc[k]
            km = int(rm.choice(len(move_mix), p=probs_m))
            _, n_mv, st_w = move_mix[km]
            Z = random_site_wilson_proposals(Us[k], bp, n_mv, st_w, rm, umb_kap=kap, umb_pk=pk)
            Sw_p, pl_p = wilson_action_and_plaq_nd(Z)
            ep = ev.eval_gU(Z, phi)
            dS_eff = float(N * vol) * (ep - es[k]) - bp * (Sw_p - Sws[k])
            if dS_eff <= 0.0 or rm.random() < math.exp(-dS_eff):
                Us[k], Sws[k], pls[k], es[k] = Z, Sw_p, pl_p, ep
                acc_c[k] += 1

        # 2. Dedicated symmetric 1-axis Polyakov holonomy MH move (leaves all plaquettes identical)
        if st % 4 == 0:
            for k in range(K):
                rm = rngs_mc[k]
                mu_h = int(rm.integers(0, d))
                dth = float(rm.uniform(-math.pi, math.pi))
                Z = Us[k].copy()
                Z[mu_h] *= np.exp(1.0j * dth / float(L))
                ep = ev.eval_gU(Z, phi)
                dS_h = float(N * vol) * (ep - es[k])
                hol_try[k] += 1
                if dS_h <= 0.0 or rm.random() < math.exp(-dS_h):
                    Us[k], es[k] = Z, ep
                    hol_acc[k] += 1

        # 3. Exact H-REUS swaps (4 alternating passes/step, zero extra eigensolves)
        for sw_pass in range(4):
            parity = (st + sw_pass) % 2
            for k in range(parity, K - 1, 2):
                swap_try[k] += 1
                dS_sw = -kap * float(vol) * (pls[k] - pls[k + 1]) * float(centers[k + 1] - centers[k])
                if dS_sw <= 0.0 or rng_sw.random() < math.exp(-dS_sw):
                    Us[k], Us[k + 1] = Us[k + 1], Us[k]
                    Sws[k], Sws[k + 1] = Sws[k + 1], Sws[k]
                    pls[k], pls[k + 1] = pls[k + 1], pls[k]
                    es[k], es[k + 1] = es[k + 1], es[k]
                    rep_id[k], rep_id[k + 1] = rep_id[k + 1], rep_id[k]
                    swap_acc[k] += 1
            for k in range(K):
                r = rep_id[k]
                if k < rep_min[r]:
                    rep_min[r] = k
                if k > rep_max[r]:
                    rep_max[r] = k

        if st >= skip:
            for k in range(K):
                samples_p[k].append(float(pls[k]))

    samples_arr = [np.array(sp, dtype=np.float64) for sp in samples_p]
    full = solve_unbinned_mbar(samples_arr, centers, kap, vol, p_split=0.50)

    n_post = len(samples_arr[0])

    def _run_jk(nb: int) -> tuple[float | None, float | None, bool, float, float]:
        bs = n_post // nb
        j_df, j_peq = [], []
        all_ok = True
        max_g, max_fp = 0.0, 0.0
        for b in range(nb):
            sub_samples = [np.concatenate([sp[: b * bs], sp[(b + 1) * bs : nb * bs]]) for sp in samples_arr]
            sub_res = solve_unbinned_mbar(sub_samples, centers, kap, vol, p_split=0.50)
            all_ok = all_ok and bool(sub_res["mbar_converged"])
            max_g = max(max_g, float(sub_res["mbar_grad_rel_inf"]))
            max_fp = max(max_fp, float(sub_res["mbar_fp_inf"]))
            if sub_res["df_basin_ord_minus_dis"] is not None and sub_res["p_eq_unbiased"] is not None:
                j_df.append(float(sub_res["df_basin_ord_minus_dis"]))
                j_peq.append(float(sub_res["p_eq_unbiased"]))
        if not all_ok or len(j_df) != nb:
            return None, None, False, max_g, max_fp
        a_df = np.asarray(j_df, dtype=np.float64)
        a_peq = np.asarray(j_peq, dtype=np.float64)
        se_d = float(math.sqrt(((nb - 1.0) / float(nb)) * float(np.sum((a_df - np.mean(a_df)) ** 2))))
        se_p = float(math.sqrt(((nb - 1.0) / float(nb)) * float(np.sum((a_peq - np.mean(a_peq)) ** 2))))
        return se_d, se_p, True, max_g, max_fp

    se_df, se_peq, jk5_ok, jk5_max_g, jk5_max_fp = _run_jk(n_blocks)
    se_df_b4, _, jk4_ok, jk4_max_g, jk4_max_fp = _run_jk(4)
    se_df_b10, _, jk10_ok, jk10_max_g, jk10_max_fp = _run_jk(10)
    jk_all_converged = bool(jk5_ok and jk4_ok and jk10_ok)
    jk_max_grad_rel_inf = float(max(jk5_max_g, jk4_max_g, jk10_max_g))
    jk_max_fp_inf = float(max(jk5_max_fp, jk4_max_fp, jk10_max_fp))

    swap_rates = swap_acc / np.maximum(swap_try, 1)
    taus = [sokal_tau_int(sp) for sp in samples_arr]
    spans = rep_max - rep_min

    return {
        **full,
        "n_windows": int(K),
        "kap": float(kap),
        "n_steps": int(n_steps),
        "skip": int(skip),
        "n_retained_per_window": int(n_post),
        "df_basin_jk_se": se_df,
        "df_basin_jk_se_B4": se_df_b4,
        "df_basin_jk_se_B10": se_df_b10,
        "p_eq_jk_se": se_peq,
        "jk_all_converged": jk_all_converged,
        "jk_max_grad_rel_inf": jk_max_grad_rel_inf,
        "jk_max_fp_inf": jk_max_fp_inf,
        "min_window_acceptance": float(np.min(acc_c / float(n_steps))),
        "max_window_acceptance": float(np.max(acc_c / float(n_steps))),
        "mean_holonomy_acceptance": float(np.mean(hol_acc / np.maximum(hol_try, 1))),
        "min_adjacent_swap_rate": float(np.min(swap_rates)),
        "median_adjacent_swap_rate": float(np.median(swap_rates)),
        "replica_span_median": float(np.median(spans)),
        "replica_span_max": int(np.max(spans)),
        "tau_int_median": float(np.median(taus)),
        "tau_int_max": float(np.max(taus)),
    }


def run_multiscale_2stage_mc(
    ev: NativeHomogeneousEvaluator,
    N: int,
    phi: float,
    proposals: list[tuple[float, float, int, float]],
    init_U: np.ndarray,
    seed: int,
    *,
    n_steps: int = 120,
    skip: int = 40,
    hol_every: int = 5,
    save_every: int = 0,
    max_saved: int = 4,
    track_4d_loops: bool = False,
) -> dict[str, Any]:
    """Strictly reversible state-independent multi-scale 2-stage MH targeting pure native N*V*g_U."""
    rng = _make_rng(seed)
    d = ev.d
    L = ev.shape[0]
    vol = ev.vol
    probs = np.array([p[0] for p in proposals], dtype=np.float64)
    probs /= probs.sum()

    U = init_U.copy()
    Sw, pl = wilson_action_and_plaq_nd(U)
    e = ev.eval_gU(U, phi)
    S_cur = float(N * vol) * e

    es, pls = [], []
    w11_s, w12_s, w22_s = [], [], []
    saved: list[np.ndarray] = []
    acc_cnt = 0
    for st in range(n_steps):
        k_p = int(rng.choice(len(proposals), p=probs))
        _, bp, n_mv, sw_st = proposals[k_p]
        Z = random_site_wilson_proposals(U, bp, n_mv, sw_st, rng)
        Sw_p, pl_p = wilson_action_and_plaq_nd(Z)
        ep = ev.eval_gU(Z, phi)
        S_new = float(N * vol) * ep
        dS_eff = (S_new - S_cur) - bp * (Sw_p - Sw)
        if dS_eff <= 0.0 or rng.random() < math.exp(-dS_eff):
            U, Sw, pl, e, S_cur = Z, Sw_p, pl_p, ep, S_new
            acc_cnt += 1
        # Dedicated reversible 1-axis Polyakov holonomy MH move (leaves all plaquettes invariant)
        if hol_every > 0 and (st % hol_every == 0):
            mu_h = int(rng.integers(0, d))
            dth = float(rng.uniform(-math.pi, math.pi))
            Zh = U.copy()
            Zh[mu_h] *= np.exp(1.0j * dth / float(L))
            eh = ev.eval_gU(Zh, phi)
            S_h = float(N * vol) * eh
            if (S_h - S_cur) <= 0.0 or rng.random() < math.exp(-(S_h - S_cur)):
                U, e, S_cur = Zh, eh, S_h
        if st >= skip:
            es.append(e)
            pls.append(pl)
            if track_4d_loops:
                l11, l12, l22 = wilson_loops_4d_raw(U)
                w11_s.append(l11)
                w12_s.append(l12)
                w22_s.append(l22)
            if save_every > 0 and ((st - skip) % save_every == 0) and len(saved) < max_saved:
                saved.append(U.copy())

    mg, seg = block_jackknife_mean_se(es, 5)
    mp, sep = block_jackknife_mean_se(pls, 5)
    out: dict[str, Any] = {
        "mean_g": mg,
        "jk_se_g": seg,
        "mean_plaq": mp,
        "jk_se_plaq": sep,
        "tau_int_plaq": sokal_tau_int(pls),
        "final_plaq": float(pls[-1]),
        "acceptance": float(acc_cnt / float(n_steps)),
        "accepted_blocks": int(acc_cnt),
        "n_steps": int(n_steps),
        "saved_configs": saved,
    }
    if track_4d_loops:
        m11, s11 = block_jackknife_mean_se(w11_s, 5)
        m12, s12 = block_jackknife_mean_se(w12_s, 5)
        m22, s22 = block_jackknife_mean_se(w22_s, 5)
        # Correct ensemble-ratio Creutz estimator (computed ONLY when all 3 loops exceed 3x SE!)
        chi_est: float | None = None
        chi_se: float | None = None
        if m11 > max(1e-6, 3.0 * s11) and m12 > max(1e-6, 3.0 * s12) and m22 > max(1e-6, 3.0 * s22):
            chi_est = float(-math.log((m22 * m11) / (m12 * m12)))
            nb = 5
            bs = len(w11_s) // nb
            loo_chi = []
            for b in range(nb):
                a11 = np.concatenate([w11_s[: b * bs], w11_s[(b + 1) * bs : nb * bs]])
                a12 = np.concatenate([w12_s[: b * bs], w12_s[(b + 1) * bs : nb * bs]])
                a22 = np.concatenate([w22_s[: b * bs], w22_s[(b + 1) * bs : nb * bs]])
                b11, b12, b22 = float(np.mean(a11)), float(np.mean(a12)), float(np.mean(a22))
                if b11 > 1e-6 and b12 > 1e-6 and b22 > 1e-6:
                    loo_chi.append(-math.log((b22 * b11) / (b12 * b12)))
            if len(loo_chi) == nb:
                lc = np.asarray(loo_chi)
                chi_se = float(math.sqrt(((nb - 1.0) / float(nb)) * float(np.sum((lc - np.mean(lc)) ** 2))))
        out["wilson_loops_ensemble"] = {
            "W11_mean": m11, "W11_jk_se": s11,
            "W12_mean": m12, "W12_jk_se": s12,
            "W22_mean": m22, "W22_jk_se": s22,
            "chi22_ensemble_ratio": chi_est,
            "chi22_jk_se": chi_se,
        }
    return out


def run_gate2_mbar_umbrella(v_by_a: dict[float, float]) -> dict[str, Any]:
    # 1. Exact incremental umbrella plaquette drift & weighted slab staple verification
    rng_v = _make_rng(6200001)
    U_t = np.exp(1.0j * rng_v.uniform(-math.pi, math.pi, (5, 2, 2, 2, 2, 4)))
    b4_t = np.array([1.2, 0.4, 0.1, 0.9])
    bw_t = np.array([0.7, 0.3, 0.2, 0.8])
    S_before = slab_weighted_wilson_action(U_t, b4_t, bw_t)
    max_staple_err = 0.0
    for mu_t in range(5):
        site_t = [0, 1, 0, 1, 2]
        st_w = 0.0j
        dims_t = U_t.shape[1:]
        for nu_t in range(5):
            if nu_t == mu_t:
                continue
            s_pm = site_t.copy(); s_pm[mu_t] = (s_pm[mu_t] + 1) % dims_t[mu_t]
            s_pn = site_t.copy(); s_pn[nu_t] = (s_pn[nu_t] + 1) % dims_t[nu_t]
            s_mn = site_t.copy(); s_mn[nu_t] = (s_mn[nu_t] - 1) % dims_t[nu_t]
            s_pm_mn = s_pm.copy(); s_pm_mn[nu_t] = (s_pm_mn[nu_t] - 1) % dims_t[nu_t]
            sf = U_t[(nu_t, *s_pm)] * U_t[(mu_t, *s_pn)].conj() * U_t[(nu_t, *site_t)].conj()
            sb = U_t[(nu_t, *s_pm_mn)].conj() * U_t[(mu_t, *s_mn)].conj() * U_t[(nu_t, *s_mn)]
            if mu_t < 4 and nu_t < 4:
                st_w += b4_t[site_t[4]] * (sf + sb)
            elif mu_t < 4 and nu_t == 4:
                st_w += bw_t[site_t[4]] * sf + bw_t[(site_t[4] - 1) % dims_t[4]] * sb
            else:
                st_w += bw_t[site_t[4]] * (sf + sb)
        U_t2 = U_t.copy()
        old_u = U_t2[(mu_t, *site_t)]
        new_u = old_u * np.exp(0.43j)
        U_t2[(mu_t, *site_t)] = new_u
        dS_loc = -float(((new_u - old_u) * st_w).real)
        dS_glob = slab_weighted_wilson_action(U_t2, b4_t, bw_t) - S_before
        max_staple_err = max(max_staple_err, abs(dS_loc - dS_glob))
    if max_staple_err > 1e-11:
        raise ArithmeticError(f"Weighted slab staple identity failed: {max_staple_err:.2e}")

    # 2. Unbiasedness check on 3^4 (a=0.30, N=1500): independent initial configs for pure native bp=0 vs 2-stage bp=2.0
    shape34 = (3,) * 4
    ev34_30 = NativeHomogeneousEvaluator(shape34, 0.30)
    ev34_60 = NativeHomogeneousEvaluator(shape34, 0.60)
    rng_u0 = _make_rng(6201001)
    rng_u1 = _make_rng(6201002)
    U_ub0 = np.exp(1.0j * rng_u0.uniform(-0.32, 0.32, (4,) + shape34)) * np.exp(1.0j * math.pi / 3.0)
    U_ub1 = np.exp(1.0j * rng_u1.uniform(-0.42, 0.42, (4,) + shape34)) * np.exp(1.0j * math.pi / 3.0)
    ub_bp0 = run_multiscale_2stage_mc(
        ev34_30, 1500, 0.0, [(0.45, 0.0, 4, 0.30), (0.55, 0.0, 12, 0.38)], U_ub0, 6201003, n_steps=900, skip=300, hol_every=4
    )
    ub_bp20 = run_multiscale_2stage_mc(
        ev34_30, 1500, 0.0, [(0.40, 2.0, 20, 0.55), (0.60, 2.0, 50, 0.65)], U_ub1, 6201004, n_steps=650, skip=250, hol_every=4
    )
    ub_p_se = math.sqrt(ub_bp0["jk_se_plaq"] ** 2 + ub_bp20["jk_se_plaq"] ** 2)
    ub_g_se = math.sqrt(ub_bp0["jk_se_g"] ** 2 + ub_bp20["jk_se_g"] ** 2)
    ub_p_z = abs(ub_bp0["mean_plaq"] - ub_bp20["mean_plaq"]) / max(ub_p_se, 1e-15)
    ub_g_z = abs(ub_bp0["mean_g"] - ub_bp20["mean_g"]) / max(ub_g_se, 1e-15)
    print(
        f"  [Gate 2 Unbiasedness 3^4] bp=0: p={ub_bp0['mean_plaq']:.4f}+/-{ub_bp0['jk_se_plaq']:.4f} (acc={ub_bp0['acceptance']:.2f}) vs "
        f"bp=2.0: p={ub_bp20['mean_plaq']:.4f}+/-{ub_bp20['jk_se_plaq']:.4f} (acc={ub_bp20['acceptance']:.2f}) | z(p)={ub_p_z:.2f}, z(g)={ub_g_z:.2f}",
        flush=True,
    )

    # 3. Connected H-REUS exact unbinned MBAR umbrella sampling on 3^4 (L = 3, zero L = 2 degeneracy!)
    centers_std = np.linspace(-0.08, 0.94, 36)
    kap_std = 40.0
    centers_10k = np.linspace(-0.55, 0.96, 48)
    kap_10k = 40.0
    specs_34 = [
        ("must_fail_a060_N750_core", ev34_60, 0.60, 750, 0.0, "haar", centers_std, kap_std, 160, 60, None, 6210000),
        ("canon_a060_N10000_core", ev34_60, 0.60, 10000, 0.0, "haar", centers_10k, kap_10k, 150, 50, 5.5, 6220000),
        ("canon_a060_N10000_ext", ev34_60, 0.60, 10000, v_by_a[0.60], "haar", centers_std, kap_std, 160, 60, None, 6230000),
        ("tight_a030_N750_core", ev34_30, 0.30, 750, 0.0, "haar", centers_std, kap_std, 160, 60, None, 6240000),
        ("tight_a030_N1500_core_cold_init", ev34_30, 0.30, 1500, 0.0, "cold", centers_std, kap_std, 160, 60, None, 6250000),
        ("tight_a030_N1500_core_haar_init", ev34_30, 0.30, 1500, 0.0, "haar", centers_std, kap_std, 160, 60, None, 6260000),
        ("tight_a030_N1500_ext", ev34_30, 0.30, 1500, v_by_a[0.30], "haar", centers_std, kap_std, 160, 60, None, 6270000),
    ]
    rows_34 = []
    for tag, ev_u, ac, N, phi, imode, c_arr, kap_v, n_st, sk_st, bp_ov, sbase in specs_34:
        res = run_umbrella_ensemble(
            ev_u, N, phi, c_arr, kap_v, sbase, init_mode=imode, n_steps=n_st, skip=sk_st, bp_override=bp_ov
        )
        rows_34.append({"tag": tag, "shape": [3, 3, 3, 3], "a_cut": ac, "N": N, "phi": phi, "init_mode": imode, **res})
        df_s = f"{res['df_basin_ord_minus_dis']:+.4f}+/-{res['df_basin_jk_se']:.4f}" if res["df_basin_ord_minus_dis"] is not None and res["df_basin_jk_se"] is not None else "UNCONVERGED"
        peq_s = f"{res['p_eq_unbiased']:.3f}" if res["p_eq_unbiased"] is not None else "None"
        print(
            f"  [Gate 2 3^4 H-REUS MBAR] {tag:32s}: df={df_s} (UI={res['ui_Fmin_ord_minus_dis']:+.4f}) | p_eq={peq_s} | "
            f"conv={res['mbar_converged']}/{res['jk_all_converged']} | sw={res['min_adjacent_swap_rate']:.2f}/{res['median_adjacent_swap_rate']:.2f} | "
            f"ov={res['min_adjacent_hist_overlap']:.2f}/{res['min_adjacent_gauss_overlap']:.2f} | tau={res['tau_int_median']:.1f}/{res['tau_int_max']:.1f}",
            flush=True,
        )

    cold_r = next(r for r in rows_34 if r["tag"] == "tight_a030_N1500_core_cold_init")
    haar_r = next(r for r in rows_34 if r["tag"] == "tight_a030_N1500_core_haar_init")
    cold_vs_haar: dict[str, Any] = {"converged_both": bool(cold_r["mbar_converged"] and haar_r["mbar_converged"])}
    if (
        cold_r["df_basin_ord_minus_dis"] is not None
        and haar_r["df_basin_ord_minus_dis"] is not None
        and cold_r["df_basin_jk_se"] is not None
        and haar_r["df_basin_jk_se"] is not None
    ):
        diff_ch = float(cold_r["df_basin_ord_minus_dis"] - haar_r["df_basin_ord_minus_dis"])
        comb_se = math.sqrt(cold_r["df_basin_jk_se"] ** 2 + haar_r["df_basin_jk_se"] ** 2)
        cold_vs_haar["df_diff_cold_minus_haar"] = diff_ch
        cold_vs_haar["combined_jk_se"] = comb_se
        cold_vs_haar["z_score"] = float(abs(diff_ch) / max(comb_se, 1e-15))

    # 4. Explicit finite-volume comparison on 2^4 (same kap*V so identical window width and swap rate!)
    ev24_30 = NativeHomogeneousEvaluator((2,) * 4, 0.30)
    kap_24 = kap_std * (81.0 / 16.0)
    rows_24 = []
    for tag, phi, sbase in [("vol_2p4_a030_N1500_core", 0.0, 6280000), ("vol_2p4_a030_N1500_ext", v_by_a[0.30], 6290000)]:
        res = run_umbrella_ensemble(ev24_30, 1500, phi, centers_std, kap_24, sbase, init_mode="haar", n_steps=160, skip=60)
        rows_24.append({"tag": tag, "shape": [2, 2, 2, 2], "a_cut": 0.30, "N": 1500, "phi": phi, "init_mode": "haar", **res})
        df_s = f"{res['df_basin_ord_minus_dis']:+.4f}+/-{res['df_basin_jk_se']:.4f}" if res["df_basin_ord_minus_dis"] is not None and res["df_basin_jk_se"] is not None else "UNCONVERGED"
        print(
            f"  [Gate 2 2^4 H-REUS MBAR] {tag:32s}: df={df_s} (UI={res['ui_Fmin_ord_minus_dis']:+.4f}) | "
            f"conv={res['mbar_converged']}/{res['jk_all_converged']} | sw={res['min_adjacent_swap_rate']:.2f}/{res['median_adjacent_swap_rate']:.2f}",
            flush=True,
        )

    return {
        "max_weighted_slab_staple_err": float(max_staple_err),
        "n_umbrella_windows_std": int(len(centers_std)),
        "n_umbrella_windows_10k": int(len(centers_10k)),
        "kap_3p4_std": kap_std,
        "kap_3p4_10k": kap_10k,
        "kap_2p4": kap_24,
        "basin_split_plaq": 0.50,
        "cold_vs_haar_convergence_3p4_a030_N1500": cold_vs_haar,
        "unbiasedness_check_3p4_a030_N1500": {
            "pure_native_bp0": {k: v for k, v in ub_bp0.items() if k != "saved_configs"},
            "two_stage_bp2.0": {k: v for k, v in ub_bp20.items() if k != "saved_configs"},
            "plaq_z_score": float(ub_p_z),
            "g_z_score": float(ub_g_z),
        },
        "mbar_3p4_ensembles": rows_34,
        "finite_volume_2p4_comparison": rows_24,
    }


# ==============================================================================
# 5. GATE 3: DIRECT 4^4 NATIVE-DETERMINANT TOPOLOGICAL WINDING & CONFINEMENT
# ==============================================================================


def eval_s5b_winding_on_u4(U4: np.ndarray, m_val: float) -> dict[str, Any]:
    L = int(U4.shape[1])
    vol = L ** 4
    fluxes = [(1, 1), (1, -1), (0, 1), (2, 1)]
    rows = []
    for m_f, n_f in fluxes:
        u_tot = U4 * s5b.quantized_flux_links_4d(L, m_f, n_f)
        d_op, b_op, g5_op, lmin = s5b.build_4d_ops_from_links(u_tot)
        h0 = (g5_op @ (d_op + m_val * sp.eye(4 * vol) + 0.5 * b_op)).toarray()
        e0 = sla.eigvalsh(h0, driver="evd", check_finite=False, overwrite_a=True)
        if m_val + 2.0 + 0.5 * lmin > 0.0:
            n_neg_4 = 2 * vol
        else:
            h4 = (g5_op @ (d_op + (m_val + 2.0) * sp.eye(4 * vol) + 0.5 * b_op)).toarray()
            n_neg_4 = int(np.sum(sla.eigvalsh(h4, driver="evd", check_finite=False, overwrite_a=True) < 0.0))
        wind = int(n_neg_4 - int(np.sum(e0 < 0.0)))
        rows.append({"flux": [m_f, n_f], "winding": wind, "gap_H0": float(np.min(np.abs(e0))), "lmin_B4": float(lmin)})
    return {
        "windings": [r["winding"] for r in rows],
        "min_gap_H0": float(min(r["gap_H0"] for r in rows)),
        "by_flux": rows,
    }


def unwind_polyakov_closed_4d(U4: np.ndarray) -> tuple[np.ndarray, list[float]]:
    """Gauge-invariant closed Polyakov-loop holonomy removal on L^4 (leaves all plaquettes invariant)."""
    L = int(U4.shape[1])
    out = U4.copy()
    phis: list[float] = []
    for mu in range(4):
        P_mu = np.prod(U4[mu], axis=mu)  # closed Polyakov loop along axis mu
        phi_mu = float(np.angle(np.mean(P_mu)))
        phis.append(phi_mu)
        out[mu] = U4[mu] * np.exp(-1.0j * phi_mu / float(L))
    return out, phis


def run_gate3_4d_winding(v_by_a: dict[float, float]) -> dict[str, Any]:
    L = 4
    shape = (L,) * 4

    # Unit check: verify closed Polyakov unwinding is gauge-invariant to < 1e-13!
    rng_g = _make_rng(6300001)
    U_g0 = np.exp(1.0j * rng_g.uniform(-0.4, 0.4, (4,) + shape))
    g_site = np.exp(1.0j * rng_g.uniform(-math.pi, math.pi, shape))
    U_g1 = np.empty_like(U_g0)
    for mu in range(4):
        U_g1[mu] = g_site * U_g0[mu] * np.roll(g_site, -1, axis=mu).conj()
    U_u0, ph0 = unwind_polyakov_closed_4d(U_g0)
    U_u1, ph1 = unwind_polyakov_closed_4d(U_g1)
    ev4_chk = NativeHomogeneousEvaluator(shape, 0.30)
    poly_phase_err = max(abs(a - b) for a, b in zip(ph0, ph1))
    poly_lmin_err = abs(ev4_chk.lmin_B(U_u0) - ev4_chk.lmin_B(U_u1))
    if poly_phase_err > 1e-12 or poly_lmin_err > 1e-11:
        raise ArithmeticError(f"Closed Polyakov unwinding gauge check failed: {poly_phase_err:.2e}, {poly_lmin_err:.2e}")

    # 7 ensembles with strictly disjoint 6310000..6370000 RNG streams, Haar + ordered controls, and 3-scale mobile proposals!
    specs = [
        (
            "must_fail_a060_N750_core_from_haar", 0.60, 750, 0.0, "haar", 6310000, 100, 35,
            [(0.35, 0.12, 32, 0.90), (0.65, 0.12, 96, 1.40)],
        ),
        (
            "must_fail_a060_N750_core_from_ordered", 0.60, 750, 0.0, "wilson_082", 6320000, 130, 50,
            [(0.35, 0.70, 28, 0.50), (0.35, 0.35, 44, 0.80), (0.30, 0.12, 64, 1.30)],
        ),
        (
            "cand_a030_N1500_core_wilson_prep", 0.30, 1500, 0.0, "wilson_082", 6330000, 110, 40,
            [(0.35, 2.80, 16, 0.40), (0.65, 2.80, 48, 0.60)],
        ),
        (
            "cand_a030_N1500_core_cold_pert", 0.30, 1500, 0.0, "cold_pert", 6340000, 110, 40,
            [(0.40, 3.20, 16, 0.32), (0.60, 2.80, 44, 0.55)],
        ),
        (
            "cand_a030_N1500_ext_from_haar", 0.30, 1500, v_by_a[0.30], "haar", 6350000, 100, 35,
            [(0.35, 0.05, 32, 0.90), (0.65, 0.05, 96, 1.40)],
        ),
        (
            "cand_a030_N1500_ext_from_ordered", 0.30, 1500, v_by_a[0.30], "wilson_082", 6360000, 130, 50,
            [(0.35, 0.50, 28, 0.55), (0.35, 0.20, 48, 0.90), (0.30, 0.05, 72, 1.35)],
        ),
        (
            "cand_a060_N10000_core_wilson_prep", 0.60, 10000, 0.0, "wilson_082", 6370000, 100, 35,
            [(0.35, 2.50, 16, 0.40), (0.65, 2.50, 48, 0.60)],
        ),
    ]
    results = []
    for tag, ac, N, phi, init_kind, sd, n_st, sk_st, props in specs:
        ev4 = NativeHomogeneousEvaluator(shape, ac)
        if init_kind == "wilson_082":
            U0, p_init = s5b.thermalize_u1_4d(L, 1.50, 35, _register_rng_seed(sd + 2000))
        elif init_kind == "cold_pert":
            rng_i = _make_rng(sd + 1000)
            U0 = np.exp(1.0j * rng_i.uniform(-0.24, 0.24, (4,) + shape))
            _, p_init = wilson_action_and_plaq_nd(U0)
        else:
            rng_i = _make_rng(sd + 1000)
            U0 = np.exp(1.0j * rng_i.uniform(-math.pi, math.pi, (4,) + shape))
            _, p_init = wilson_action_and_plaq_nd(U0)

        save_stride = max(1, (n_st - sk_st) // 4)
        mc = run_multiscale_2stage_mc(
            ev4, N, phi, props, U0, sd, n_steps=n_st, skip=sk_st, hol_every=5,
            save_every=save_stride, max_saved=4, track_4d_loops=True,
        )
        saved_u4 = mc["saved_configs"]
        m_probe = M_CORE if phi == 0.0 else (M_CORE + 0.5 * phi * phi)
        lmin_raw = [ev4.lmin_B(cfg) for cfg in saved_u4]
        unw_cfgs = [unwind_polyakov_closed_4d(cfg)[0] for cfg in saved_u4]
        lmin_unw = [ev4.lmin_B(uc) for uc in unw_cfgs]
        wind_raw = [eval_s5b_winding_on_u4(cfg, m_probe) for cfg in saved_u4]
        wind_unw = [eval_s5b_winding_on_u4(uc, m_probe) for uc in unw_cfgs]

        entry = {
            "tag": tag,
            "a_cut": ac,
            "N": N,
            "phi": phi,
            "m_probe": m_probe,
            "init_kind": init_kind,
            "init_plaq": float(p_init),
            "n_steps": n_st,
            "skip": sk_st,
            "accepted_blocks": mc["accepted_blocks"],
            "acceptance": mc["acceptance"],
            "mean_plaq": mc["mean_plaq"],
            "jk_se_plaq": mc["jk_se_plaq"],
            "tau_int_plaq": mc["tau_int_plaq"],
            "final_plaq": mc["final_plaq"],
            "mean_g": mc["mean_g"],
            "jk_se_g": mc["jk_se_g"],
            "wilson_loops_ensemble": mc["wilson_loops_ensemble"],
            "lmin_B4_raw_mean": float(np.mean(lmin_raw)),
            "lmin_B4_unwound_closed_polyakov_mean": float(np.mean(lmin_unw)),
            "s5b_winding_raw_configs": [w["windings"] for w in wind_raw],
            "s5b_winding_unwound_configs": [w["windings"] for w in wind_unw],
            "s5b_min_gap_raw": float(min(w["min_gap_H0"] for w in wind_raw)),
            "s5b_min_gap_unwound": float(min(w["min_gap_H0"] for w in wind_unw)),
            "exact_topological_match_raw_count": int(sum(1 for w in wind_raw if w["windings"] == [-1, 1, 0, -2])),
            "exact_topological_match_unwound_count": int(sum(1 for w in wind_unw if w["windings"] == [-1, 1, 0, -2])),
        }
        results.append(entry)
        wl = mc["wilson_loops_ensemble"]
        print(
            f"  [Gate 3 4^4] {tag:37s}: p={entry['init_plaq']:.2f}->{entry['mean_plaq']:.3f} (end={entry['final_plaq']:.3f}, acc={entry['acceptance']:.2f}) | "
            f"W22={wl['W22_mean']:.3f}, chi={wl['chi22_ensemble_ratio']} | W(raw/unw)={entry['exact_topological_match_raw_count']}/4 & {entry['exact_topological_match_unwound_count']}/4",
            flush=True,
        )

    return {
        "L": L,
        "closed_polyakov_phase_gauge_err": float(poly_phase_err),
        "closed_polyakov_lmin_gauge_err": float(poly_lmin_err),
        "exterior_winding_scope_note": (
            "Exterior ensembles carry positive chiral probe mass m_out = -0.85 + 0.5*v^2 > 0, "
            "which forces trivial winding W = 0 independently of gauge confinement; exterior "
            "disorder is diagnosed by <plaq> and W22, whereas must_fail_a060_N750_core "
            "(m_core = -0.85 < 0) tests gauge-disorder destruction of topological winding directly."
        ),
        "ensembles": results,
    }


# ==============================================================================
# 6. GATE 4: UNIFIED 5D IMPOSED NATIVE SLAB (2^4 x 8, IN-PLANE MAXWELL CHANNEL)
# ==============================================================================


def run_gate4_5d_native_slab(v_by_a: dict[float, float]) -> dict[str, Any]:
    shape = (2, 2, 2, 2, 8)
    Lw = 8
    core_mask = np.array([False, False, True, True, True, True, False, False])

    rng_v = _make_rng(6400001)
    sh_chk = (2, 2, 2, 2, 4)
    U_chk = np.exp(1.0j * rng_v.uniform(-math.pi, math.pi, (5,) + sh_chk))
    ev_h = NativeHomogeneousEvaluator(sh_chk, 0.30)
    ev_inh_const = NativeInhomogeneousSlabEvaluator(sh_chk, np.full(sh_chk, 2.5), 0.30)
    homog_match_err = abs(ev_h.eval_gU(U_chk, 2.5) - ev_inh_const.eval_gU(U_chk))
    if homog_match_err > 1e-11:
        raise ArithmeticError(f"Doubled 8-spinor homogeneous-limit mismatch: {homog_match_err:.2e}")

    B_c, D_c = ev_h.build_B_D(U_chk)
    n_c = ev_h.vol
    Wb_c = M_BULK * np.eye(n_c) + 0.5 * B_c
    s3 = np.diag([1.0, -1.0])
    s1 = np.array([[0.0, 1.0], [1.0, 0.0]])
    H0_8 = np.kron(s3, D_c) + np.kron(np.eye(8), Wb_c)
    G6_8 = np.kron(s1, np.eye(4 * n_c))
    phi_rnd = rng_v.normal(size=n_c)
    Phi_8 = np.kron(np.eye(8), np.diag(phi_rnd))
    Hb_8 = H0_8 + 1.0j * Y_B_CANON * (G6_8 @ Phi_8)
    comm_err = float(
        np.max(
            np.abs(
                Hb_8.conj().T @ Hb_8
                - (H0_8.conj().T @ H0_8 + (Y_B_CANON ** 2) * (Phi_8 @ Phi_8) + 1.0j * Y_B_CANON * G6_8 @ (H0_8 @ Phi_8 - Phi_8 @ H0_8))
            )
        )
    )
    if comm_err > 1e-11:
        raise ArithmeticError(f"8-spinor wall commutator identity failed: {comm_err:.2e}")

    # Linear Maxwell response unit check for in-plane staggered momentum k = pi e_mu
    eps_m = 1e-3
    U_mw = np.ones((5,) + shape, dtype=np.complex128)
    coords4 = np.indices((2, 2, 2, 2))
    sgn_ax = [np.where((coords4[ax] & 1) == 0, 1.0, -1.0) for ax in range(4)]
    U_mw[1] = np.exp(1.0j * eps_m * sgn_ax[0][:, :, :, :, None])
    p01_mw = U_mw[0] * np.roll(U_mw[1], -1, axis=0) * np.roll(U_mw[0], -1, axis=1).conj() * U_mw[1].conj()
    maxwell_inplane_resp = float(np.mean(p01_mw.imag * sgn_ax[0][:, :, :, :, None]))
    maxwell_rel_err = abs(maxwell_inplane_resp - (-2.0 * eps_m)) / (2.0 * eps_m)
    if maxwell_rel_err > 1e-4:
        raise ArithmeticError(f"In-plane Maxwell linear response check failed: {maxwell_rel_err:.2e}")

    def _slab_maxwell_metrics(F_steps: np.ndarray) -> tuple[np.ndarray, float, float, float]:
        # F_steps shape: (n_steps_sub, 12, Lw)
        F_mat = F_steps.reshape(-1, Lw)
        F_mat = F_mat - np.mean(F_mat, axis=0, keepdims=True)
        C_ww = (F_mat.T @ F_mat) / float(len(F_mat))
        diag_C = np.diag(C_ww)
        R_ww = C_ww / np.sqrt(np.outer(np.maximum(diag_C, 1e-18), np.maximum(diag_C, 1e-18)))
        core_adj = float(np.mean([R_ww[2, 3], R_ww[3, 4], R_ww[4, 5]]))
        ext_adj = float(np.mean([R_ww[0, 1], R_ww[6, 7], R_ww[7, 0]]))
        ratio = float(np.mean(diag_C[~core_mask]) / np.mean(diag_C[core_mask]))
        return diag_C, ratio, core_adj, ext_adj

    slab_specs = [
        ("cand_a030_N1500_uniform_cold", 0.30, 1500, "uniform_cold", 6410000),
        ("cand_a030_N1500_cold_core_haar_ext", 0.30, 1500, "split", 6420000),
        ("cand_a030_N1500_uniform_haar", 0.30, 1500, "uniform_haar", 6430000),
        ("must_fail_a060_N750_uniform_cold", 0.60, 750, "uniform_cold", 6440000),
    ]
    slab_rows = []
    for tag, ac, N, init_kind, sd in slab_specs:
        v_ext = v_by_a[ac]
        phi_1d = np.where(core_mask, 0.0, v_ext)
        phi_5d = np.broadcast_to(phi_1d.reshape(1, 1, 1, 1, Lw), shape).copy()
        ev_slab = NativeInhomogeneousSlabEvaluator(shape, phi_5d, ac)
        rng_init = _make_rng(sd + 1000)
        rng = _make_rng(sd)

        if ac < 0.45:
            b4_prop = np.where(core_mask, 2.0, 0.05)
            bw_prop = np.array([0.05, 0.15, 1.6, 2.0, 1.6, 0.15, 0.05, 0.05])
            moves_mix = [(0.35, 14, 0.50), (0.65, 44, 0.90)]
        else:
            b4_prop = np.full(Lw, 0.12)
            bw_prop = np.full(Lw, 0.12)
            moves_mix = [(0.35, 16, 0.80), (0.65, 54, 1.30)]
        probs_m = np.array([m[0] for m in moves_mix])

        if init_kind == "uniform_cold":
            U = np.ones((5,) + shape, dtype=np.complex128)
        elif init_kind == "uniform_haar":
            U = np.exp(1.0j * rng_init.uniform(-math.pi, math.pi, (5,) + shape))
        else:
            U = np.exp(1.0j * rng_init.uniform(-math.pi, math.pi, (5,) + shape))
            for w_i in (2, 3, 4, 5):
                U[:4, :, :, :, :, w_i] = 1.0 + 0.0j
            for w_i in (2, 3, 4):
                U[4, :, :, :, :, w_i] = 1.0 + 0.0j

        S_prop_cur = slab_weighted_wilson_action(U, b4_prop, bw_prop)
        e = ev_slab.eval_gU(U)
        S_cur = float(N * ev_slab.vol) * e

        n_steps = 115
        skip = 45
        acc_cnt = 0
        p4_hist, pw_hist, F_step_hist, g_hist = [], [], [], []
        for st in range(n_steps):
            km = int(rng.choice(len(moves_mix), p=probs_m))
            _, n_mv, st_w = moves_mix[km]
            Z = random_site_wilson_proposals(U, 0.0, n_mv, st_w, rng, beta_4d_by_w=b4_prop, beta_w_by_w=bw_prop)
            S_prop_new = slab_weighted_wilson_action(Z, b4_prop, bw_prop)
            ep = ev_slab.eval_gU(Z)
            S_new = float(N * ev_slab.vol) * ep
            dS_eff = (S_new - S_cur) - (S_prop_new - S_prop_cur)
            if dS_eff <= 0.0 or rng.random() < math.exp(-dS_eff):
                U, S_prop_cur, e, S_cur = Z, S_prop_new, ep, S_new
                acc_cnt += 1
            # Dedicated reversible 1-axis Polyakov holonomy move (leaves all plaquettes invariant)
            if st % 5 == 0:
                mu_h = int(rng.integers(0, 5))
                dth = float(rng.uniform(-math.pi, math.pi))
                Zh = U.copy()
                Zh[mu_h] *= np.exp(1.0j * dth / float(shape[mu_h]))
                eh = ev_slab.eval_gU(Zh)
                S_h = float(N * ev_slab.vol) * eh
                if (S_h - S_cur) <= 0.0 or rng.random() < math.exp(-(S_h - S_cur)):
                    U, e, S_cur = Zh, eh, S_h
            if st >= skip:
                g_hist.append(e)
                p4_w = np.zeros(Lw, dtype=np.float64)
                step_F = []
                for mu in range(4):
                    for nu in range(mu + 1, 4):
                        p = U[mu] * np.roll(U[nu], -1, axis=mu) * np.roll(U[mu], -1, axis=nu).conj() * U[nu].conj()
                        p4_w += np.mean(p.real, axis=(0, 1, 2, 3))
                        # Valid in-plane Maxwell transverse field strength: k = pi e_mu AND k = pi e_nu!
                        step_F.append(np.mean(p.imag * sgn_ax[mu][:, :, :, :, None], axis=(0, 1, 2, 3)))
                        step_F.append(np.mean(p.imag * sgn_ax[nu][:, :, :, :, None], axis=(0, 1, 2, 3)))
                p4_hist.append(p4_w / 6.0)
                F_step_hist.append(np.asarray(step_F, dtype=np.float64))
                pw_w = np.zeros(Lw, dtype=np.float64)
                for mu in range(4):
                    p = U[mu] * np.roll(U[4], -1, axis=mu) * np.roll(U[mu], -1, axis=4).conj() * U[4].conj()
                    pw_w += np.mean(p.real, axis=(0, 1, 2, 3))
                pw_hist.append(pw_w / 4.0)

        p4_arr = np.asarray(p4_hist, dtype=np.float64)
        pw_mean = np.mean(pw_hist, axis=0)
        p4_mean = np.mean(p4_arr, axis=0)
        p4_core_series = np.mean(p4_arr[:, core_mask], axis=1)
        p4_ext_series = np.mean(p4_arr[:, ~core_mask], axis=1)
        p4_core_m, p4_core_se = block_jackknife_mean_se(p4_core_series, 5)
        p4_ext_m, p4_ext_se = block_jackknife_mean_se(p4_ext_series, 5)

        F_steps_arr = np.asarray(F_step_hist, dtype=np.float64)
        diag_C, inv_ratio, core_adj_corr, ext_adj_corr = _slab_maxwell_metrics(F_steps_arr)
        nb = 5
        bs = len(F_steps_arr) // nb
        loo_rat, loo_ca, loo_ea = [], [], []
        for b in range(nb):
            sub_F = np.concatenate([F_steps_arr[: b * bs], F_steps_arr[(b + 1) * bs : nb * bs]], axis=0)
            _, r_b, ca_b, ea_b = _slab_maxwell_metrics(sub_F)
            loo_rat.append(r_b)
            loo_ca.append(ca_b)
            loo_ea.append(ea_b)
        se_ratio = float(math.sqrt(((nb - 1.0) / float(nb)) * float(np.sum((np.asarray(loo_rat) - np.mean(loo_rat)) ** 2))))
        se_ca = float(math.sqrt(((nb - 1.0) / float(nb)) * float(np.sum((np.asarray(loo_ca) - np.mean(loo_ca)) ** 2))))
        se_ea = float(math.sqrt(((nb - 1.0) / float(nb)) * float(np.sum((np.asarray(loo_ea) - np.mean(loo_ea)) ** 2))))

        slab_rows.append(
            {
                "tag": tag,
                "a_cut": ac,
                "N": N,
                "v_ext": v_ext,
                "init_kind": init_kind,
                "n_steps": n_steps,
                "acceptance": float(acc_cnt / float(n_steps)),
                "mean_g": float(np.mean(g_hist)),
                "plaq_4d_by_w": [float(x) for x in p4_mean],
                "plaq_w_by_w": [float(x) for x in pw_mean],
                "plaq_4d_core_mean": p4_core_m,
                "plaq_4d_core_jk_se": p4_core_se,
                "plaq_4d_ext_mean": p4_ext_m,
                "plaq_4d_ext_jk_se": p4_ext_se,
                "plaq_w_core_interior_mean": float(np.mean(pw_mean[2:5])),
                "plaq_w_ext_mean": float(np.mean([pw_mean[0], pw_mean[6], pw_mean[7]])),
                "layer_inplane_maxwell_F2_by_w": [float(x) for x in diag_C],
                "inverse_maxwell_F2_ratio_core_over_ext": inv_ratio,
                "inverse_maxwell_F2_ratio_jk_se": se_ratio,
                "adjacent_layer_maxwell_corr_core": core_adj_corr,
                "adjacent_layer_maxwell_corr_core_jk_se": se_ca,
                "adjacent_layer_maxwell_corr_ext": ext_adj_corr,
                "adjacent_layer_maxwell_corr_ext_jk_se": se_ea,
            }
        )
        print(
            f"  [Gate 4 Slab] {tag:34s}: p4(core/ext)={p4_core_m:.3f}+/-{p4_core_se:.3f}/{p4_ext_m:.3f}+/-{p4_ext_se:.3f} "
            f"(acc={acc_cnt/n_steps:.2f}) | inv_F2_ratio={inv_ratio:.2f}+/-{se_ratio:.2f}x | adj_corr(c/e)={core_adj_corr:+.3f}/{ext_adj_corr:+.3f}",
            flush=True,
        )

    return {
        "shape": list(shape),
        "core_layers": [2, 3, 4, 5],
        "ext_layers": [0, 1, 6, 7],
        "doubled_8spinor_homogeneous_match_err": float(homog_match_err),
        "doubled_8spinor_commutator_identity_err": float(comm_err),
        "inplane_maxwell_linear_response_rel_err": float(maxwell_rel_err),
        "channel_scope_note": (
            "Measures layer-resolved variance of the gauge-invariant in-plane transverse "
            "Maxwell field strength F_{mu nu}(k = pi e_mu) on 2^4 x 8 with 5-block jackknife SEs. "
            "This is a local high-momentum (k_perp = pi) stiffness ratio, NOT an infrared massless 4D "
            "photon pole dispersion proof (which requires L >= 6 lateral volume scaling)."
        ),
        "slabs": slab_rows,
    }


def main() -> None:
    _USED_RNG_SEEDS.clear()
    t0 = time.time()
    print("[Gate 1] Running 4-draw box-matched 5D (3^5) & 4D (4^4) phase map...", flush=True)
    g1 = run_gate1_phase_map()
    v_by_a = {r["a_cut"]: r["v_ext_reminimized_ap12"] for r in g1["by_a_cut"]}

    print("[Gate 2] Running connected H-REUS exact unbinned MBAR umbrella sampling on 3^4 (+ 2^4 volume check)...", flush=True)
    g2 = run_gate2_mbar_umbrella(v_by_a)

    print("[Gate 3] Running direct 4^4 native-determinant S5B winding & ensemble-ratio Creutz test...", flush=True)
    g3 = run_gate3_4d_winding(v_by_a)

    print("[Gate 4] Running unified 5D imposed native-determinant slab (2^4 x 8, in-plane Maxwell)...", flush=True)
    g4 = run_gate4_5d_native_slab(v_by_a)

    n_total_seeds = len(_USED_RNG_SEEDS)
    n_unique_seeds = len(set(_USED_RNG_SEEDS))
    if n_total_seeds != n_unique_seeds:
        raise RuntimeError(f"RNG seed collision detected: {n_total_seeds} total vs {n_unique_seeds} unique")

    all_mbar_ok = all(
        r["mbar_converged"] and r["jk_all_converged"] and r["min_adjacent_swap_rate"] > 0.0
        for r in (g2["mbar_3p4_ensembles"] + g2["finite_volume_2p4_comparison"])
    )
    wall_s = time.time() - t0
    out_data = {
        "experiment": "tier1_sprint6a_native_determinant_self_ordering_r3",
        "wall_seconds": float(wall_s),
        "rng_seed_audit": {
            "n_total_rng_seeds": n_total_seeds,
            "n_unique_rng_seeds": n_unique_seeds,
            "all_rng_seeds_unique": bool(n_total_seeds == n_unique_seeds),
        },
        "parameters": {
            "m_bulk": M_BULK,
            "m_core": M_CORE,
            "y_b": Y_B_CANON,
            "w_bulk": W_BULK,
            "w_core": W_CORE,
        },
        "scope_boundary": (
            "Uses the real parity-even SmoothK0 trace (H^dag H) with normalized compact "
            "Haar links and ZERO additive Wilson plaquette action in the target measure. "
            "The real parity-even trace cannot itself supply a parity-odd Chern-Simons "
            "inflow current without specifying the fermionic phase; Gate 3 measures valence "
            "quantized-flux spectral flow on saved native configurations. Gate 2 reports "
            "finite-volume unbinned MBAR basin weights on 2^4 and 3^4 conditioned on verified "
            f"MBAR convergence, positive adjacent swap rates across every pair (all_mbar_connected={all_mbar_ok}), "
            "and cold-vs-Haar comparison at (0.30, 1500) (not an infinite-volume first-order proof). "
            "Gate 4 tests local in-plane Maxwell k_perp = pi stiffness on an imposed 2^4 x 8 slab "
            "(not autonomous wall formation or IR massless photon dispersion). Does not supply an "
            "independent dynamical input for two-mouth 0PN free fall (E06-2 PARKED)."
        ),
        "gate1_phase_map": g1,
        "gate2_mbar_umbrella": g2,
        "gate3_4d_native_winding": g3,
        "gate4_5d_native_slab": g4,
    }

    out_path = REPO_ROOT / "research/substructure_gates/results/s6a_native_determinant_self_ordering.json"
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(out_data, indent=2) + "\n")
    print(f"\nSprint 6A r3 complete in {wall_s:.1f}s (seeds: {n_unique_seeds}/{n_total_seeds} unique) -> {out_path}", flush=True)


if __name__ == "__main__":
    main()
