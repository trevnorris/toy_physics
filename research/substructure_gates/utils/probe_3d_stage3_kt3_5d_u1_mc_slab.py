#!/usr/bin/env python3
"""
Probe 31 (Stage 3, Kill-Test KT-3, v3):
Non-Perturbative 5D Compact U(1) Lattice Monte Carlo of a Finite N_lay = 6..10
Ordered Crystal Slab Embedded in a Dynamical Confining Bulk (Persistent Per-Chain
RNG States, Exact Small-Kappa Rejection + Stable Best-Fisher Heatbath, Exact
Detailed-Balance Topological Flux-Shift Updates, Full 5x5 Excited Neumann-
Complement Susceptibility Matrix, Matched-Budget Sharp vs. Graded Walls, Multi-
Size L4 = 6 -> 8 -> 10 & Correlated Fixed-Volume Multi-Momentum FSS, Pure-Bulk
Control, & Two-Sided 5-Mode Interlayer Decoupling Diagnostics).

Scope note: First-principles non-perturbative 5D Euclidean compact U(1) Wilson
lattice Monte Carlo simulation using distinct per-chain SplitMix64-seeded
persistent xoshiro256** PRNG states (never reseeded per sweep), exact small-kappa
rejection (kappa < 1e-3) + cancellation-free Best-Fisher (1979) von Mises
heatbath + 3x microcanonical overrelaxation + exact detailed-balance topological
flux-shift Metropolis updates (global 5D 2-torus shift, 4D hyperplane wall-slide,
and single-layer shift; in ideal arithmetic each elementary move preserves the
exact 5D Wilson measure, while binary64 u < exp(-dS) underflows for Delta S >=
53 ln 2 ~= 36.74 where ideal acceptance is < 1.1e-16), compiled with gcc -O3
(canonical wrap_pi in [-pi, pi), open-interval U(0,1) on the 52-bit midpoint
grid [2^-53, 1 - 2^-53]), 10-block jackknife error bars with saved block
histories, correlated joint-block jackknife for fixed-volume multi-momentum fits,
and paired cold vs. hot_direct / hot_cooled starts. Imports ONLY Probe 29's
2-loop downward QED RG benchmark (1/alpha_bare targets 60.7673 QED and 103.9802
EW at Hybrid 1C's grain scale Lam_grain = sqrt(6)*pi*M_Pl_red = 1.873805e19 GeV)
and SM fermion thresholds for the external UV-to-IR comparison.

Explicit limitations & open items:
  - Pure compact U(1) gauge theory only (no dynamical fermions, non-Abelian
    sectors, or gravitational metric fluctuations on the lattice). Emergent
    weak/strong sectors (KT-4), dynamical resting-medium weight / Volovik q
    (KT-5), microscopic SO(3,1) link origin, crystal elastic moduli (D_eff, K_H,
    m_H), zero-parameter G and alpha_EM, and 0PN free fall of two draining
    mouths (KT-6) remain OPEN.
  - Lattice sizes L4 in {6, 8, 10} (minimum nonzero lattice momentum p_hat*a >=
    0.618034) with Lw = 16 (and 4D calibration Lw = 1) directly probe a
    conditional lattice-scale Coulomb response and nominal dual-mass-squared
    sensitivity M_d^2 a^2 at the lattice scale a^-1 = Lam_grain (~1.87e19 GeV).
    A finite-lattice mass sensitivity M_d a < O(0.1) corresponds to ~10^27 eV
    at Lam_grain and does NOT by itself establish an infrared (p -> 0) photon
    mass limit (such as Ryutov's 10^-18 eV bound), which remains open without
    an analytic tunnelling-action derivation or exponentially larger volumes.
  - On periodic 4-tori in the Coulomb phase, an instantaneous quench from random
    links can freeze into a metastable m = +-1 Dirac flux sector (equilibrium
    action penalty Delta S ~ 2 pi^2 N_lay beta_in ~ 121). Including the three
    exact detailed-balance topological flux-shift Metropolis updates inside
    every sweep restores ergodicity across winding sectors; ordered slab hot
    starts also use a documented cooling ramp from random links (`hot_cooled`),
    verified via saved winding histories and accepted flux-move counts.
  - On an N=6 slab, the 5 excited Neumann vectors psi_1..psi_5 span the full
    orthogonal complement R^6 (-) span(psi_0). Measuring the full 5x5 real
    symmetric in-plane susceptibility matrix G_rs(p_in) and verifying strict
    positive-definiteness (lambda_min > 0) rules out any second zero-eigenvalue
    mode in the 6-layer slab's equal-time in-plane response at p_hat*a = 0.618;
    diagonal effective masses m_KK,r are single-mode trial projections, and an
    asymptotic interacting infinite-volume S-matrix pole count remains open.
  - At sig = 2.50, the collapse of P_perp, ~200x surge in transverse monopoles,
    and two-sided loss of coherent in-plane response across all 5 excited KK
    modes provide a finite-volume interlayer decoupling diagnostic; pinpointing
    an infinite-volume delamination transition sig_delam^MC vs. mean-field 2.897
    would require a dedicated finite-size transition study in sig.
"""

from __future__ import annotations

import ctypes
import hashlib
import json
import math
import os
import pathlib
import re
import subprocess
import tempfile
import time
import warnings
from typing import Any, Dict, List, Optional, Tuple

import numpy as np
import scipy.integrate as spi
import scipy.special as spsp
import sympy as sp

PROBE_VERSION = "probe31_v3"
REPO_ROOT = pathlib.Path(__file__).resolve().parents[3]
RESULTS_DIR = REPO_ROOT / "research" / "substructure_gates" / "results"
RESULTS_JSON = RESULTS_DIR / "probe31_3d_stage3_kt3_5d_u1_mc_slab_results.json"
STDOUT_TXT = RESULTS_DIR / "probe31_3d_stage3_kt3_5d_u1_mc_slab_stdout.txt"

# =============================================================================
# SHARED PHYSICAL CONSTANTS (PDG 2024 + PROBES 26–30)
# =============================================================================
P31_ALPHA_EM_INV_0 = 137.035999084
P31_MPL_RED_GEV = 2.435e18
P31_LAM_GRAIN_GEV = math.sqrt(6.0) * math.pi * P31_MPL_RED_GEV  # 1.8738053018664833e19 GeV
P31_TARGET_INV_A_QED_LAMG = 60.767341781606866
P31_TARGET_INV_A_EW_LAMG = 103.98016949255847

P31_BETA_BULK = 0.40
P31_BETA_QED = 1.02
P31_BETA_EW = 1.10
P31_LW_SLAB = 16
P31_N_BLOCKS = 10
P31_N_OR = 3

P31_SM_FERMIONS: Tuple[Tuple[str, float, int, float], ...] = (
    ("e", 0.00051099895, 1, 1.0),
    ("u", 0.300, 3, 2.0 / 3.0),
    ("d", 0.300, 3, 1.0 / 3.0),
    ("mu", 0.1056583755, 1, 1.0),
    ("s", 0.500, 3, 1.0 / 3.0),
    ("c", 1.27, 3, 2.0 / 3.0),
    ("tau", 1.77686, 1, 1.0),
    ("b", 4.18, 3, 1.0 / 3.0),
    ("t", 172.76, 3, 2.0 / 3.0),
)

# =============================================================================
# SELF-CONTAINED DETERMINISTIC C 5D COMPACT U(1) MONTE CARLO KERNEL (v2)
# =============================================================================
C_KERNEL_SRC = r"""
#include <math.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

#define PI 3.14159265358979323846
#define TWO_PI 6.28318530717958647692

static inline uint64_t rotl(const uint64_t x, int k) {
    return (x << k) | (x >> (64 - k));
}

typedef struct { uint64_t s[4]; } rng_t;

static inline uint64_t splitmix64(uint64_t *x) {
    uint64_t z = (*x += 0x9e3779b97f4a7c15ULL);
    z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
    z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
    return z ^ (z >> 31);
}

static void rng_seed(rng_t *r, uint64_t seed) {
    uint64_t x = seed;
    for (int i = 0; i < 4; i++) r->s[i] = splitmix64(&x);
}

static inline uint64_t rng_u64(rng_t *r) {
    const uint64_t res = rotl(r->s[1] * 5ULL, 7) * 9ULL;
    const uint64_t t = r->s[1] << 17;
    r->s[2] ^= r->s[0]; r->s[3] ^= r->s[1]; r->s[1] ^= r->s[2]; r->s[0] ^= r->s[3];
    r->s[2] ^= t; r->s[3] = rotl(r->s[3], 45);
    return res;
}

/* Open-interval U(0, 1): 52-bit grid shifted by 0.5 -> strictly in [2^-53, 1 - 2^-53], never 0.0 or 1.0 */
static inline double rng_u01(rng_t *r) {
    return ((double)(rng_u64(r) >> 12) + 0.5) * (1.0 / 4503599627370496.0);
}

/* Canonical principal angle strictly in [-pi, pi) (handles nextafter(-pi, -inf) rounding cleanly) */
static inline double wrap_pi(double a) {
    a = fmod(a + PI, TWO_PI);
    if (a < 0.0) a += TWO_PI;
    a -= PI;
    if (a >= PI) a -= TWO_PI;
    return a;
}

/*
 * Exact von Mises sampler: p(theta) propto exp(kappa * cos(theta)), theta in [-pi, pi).
 *   - For kappa < 1e-3: exact rejection from Uniform[-pi, pi) with acceptance >= exp(-2e-3) > 0.998
 *     (eliminates all small-kappa cancellation AND avoids uniform approximation).
 *   - For kappa >= 1e-3: Best-Fisher (1979) using the algebraically exact cancellation-free form
 *     rho = 2*kappa / (tau + sqrt(2*tau)), where tau = 1 + sqrt(1 + 4*kappa^2).
 */
static inline double sample_von_mises(rng_t *r, double kappa) {
    if (kappa <= 0.0) return TWO_PI * rng_u01(r) - PI;
    if (kappa < 1.0e-3) {
        for (;;) {
            double th = TWO_PI * rng_u01(r) - PI;
            if (rng_u01(r) <= exp(kappa * (cos(th) - 1.0))) return th;
        }
    }
    double tau = 1.0 + sqrt(1.0 + 4.0 * kappa * kappa);
    double rho = (2.0 * kappa) / (tau + sqrt(2.0 * tau));
    double r_bf = (1.0 + rho * rho) / (2.0 * rho);
    for (;;) {
        double u1 = rng_u01(r);
        double z = cos(PI * u1);
        double f = (1.0 + r_bf * z) / (r_bf + z);
        if (f > 1.0) f = 1.0;
        if (f < -1.0) f = -1.0;
        double c = kappa * (r_bf - f);
        double u2 = rng_u01(r);
        if (u2 < c * (2.0 - c) || log(c / u2) + 1.0 - c >= 0.0) {
            double u3 = rng_u01(r);
            return (u3 > 0.5) ? acos(f) : -acos(f);
        }
    }
}

void verify_von_mises(uint64_t seed, double kappa, int n, double *out_mean, double *out_se) {
    rng_t r; rng_seed(&r, seed);
    double s1 = 0.0, s2 = 0.0;
    for (int i = 0; i < n; i++) {
        double c = cos(sample_von_mises(&r, kappa));
        s1 += c; s2 += c * c;
    }
    double m = s1 / (double)n;
    double var = (s2 / (double)n - m * m) / (double)(n - 1);
    *out_mean = m;
    *out_se = (var > 0.0) ? sqrt(var) : 0.0;
}

typedef struct {
    int L4, Lw, V4, V5;
    int *up;
    int *dn;
    int *w_of;
    int *even_sites;
    int *odd_sites;
    int n_even, n_odd;
    rng_t rng; /* Persistent per-chain RNG state: seeded ONCE at lat_create, never reseeded! */
    int acc_flux[3]; /* Accepted Move 1, Move 2, Move 3 topological flux shifts */
} lat5d_t;

static inline int idx5(int t, int x, int y, int z, int w, int L4, int Lw) {
    return ((((t * L4 + x) * L4 + y) * L4 + z) * Lw + w);
}

void *lat_create(int L4, int Lw, uint64_t seed) {
    lat5d_t *L = (lat5d_t *)calloc(1, sizeof(lat5d_t));
    L->L4 = L4; L->Lw = Lw;
    L->V4 = L4 * L4 * L4 * L4;
    L->V5 = L->V4 * Lw;
    L->up = (int *)malloc((size_t)L->V5 * 5 * sizeof(int));
    L->dn = (int *)malloc((size_t)L->V5 * 5 * sizeof(int));
    L->w_of = (int *)malloc((size_t)L->V5 * sizeof(int));
    L->even_sites = (int *)malloc((size_t)L->V5 * sizeof(int));
    L->odd_sites = (int *)malloc((size_t)L->V5 * sizeof(int));
    rng_seed(&L->rng, seed);
    int dims[5] = {L4, L4, L4, L4, Lw};
    L->n_even = 0; L->n_odd = 0;
    for (int t = 0; t < L4; t++)
    for (int x = 0; x < L4; x++)
    for (int y = 0; y < L4; y++)
    for (int z = 0; z < L4; z++)
    for (int w = 0; w < Lw; w++) {
        int s = idx5(t, x, y, z, w, L4, Lw);
        int c[5] = {t, x, y, z, w};
        L->w_of[s] = w;
        if (((t + x + y + z + w) & 1) == 0) L->even_sites[L->n_even++] = s;
        else                                L->odd_sites[L->n_odd++] = s;
        for (int mu = 0; mu < 5; mu++) {
            int cu[5] = {c[0], c[1], c[2], c[3], c[4]};
            int cd[5] = {c[0], c[1], c[2], c[3], c[4]};
            cu[mu] = (c[mu] + 1) % dims[mu];
            cd[mu] = (c[mu] + dims[mu] - 1) % dims[mu];
            L->up[s * 5 + mu] = idx5(cu[0], cu[1], cu[2], cu[3], cu[4], L4, Lw);
            L->dn[s * 5 + mu] = idx5(cd[0], cd[1], cd[2], cd[3], cd[4], L4, Lw);
        }
    }
    return (void *)L;
}

void lat_free(void *ptr) {
    lat5d_t *L = (lat5d_t *)ptr;
    free(L->up); free(L->dn); free(L->w_of);
    free(L->even_sites); free(L->odd_sites); free(L);
}

void lat_reset_flux_counts(void *ptr) {
    lat5d_t *L = (lat5d_t *)ptr;
    L->acc_flux[0] = 0; L->acc_flux[1] = 0; L->acc_flux[2] = 0;
}

void lat_get_flux_counts(void *ptr, int *out3) {
    lat5d_t *L = (lat5d_t *)ptr;
    out3[0] = L->acc_flux[0]; out3[1] = L->acc_flux[1]; out3[2] = L->acc_flux[2];
}

void init_links(double *U, void *ptr, int hot) {
    lat5d_t *L = (lat5d_t *)ptr;
    int n = L->V5 * 5;
    if (!hot) {
        memset(U, 0, (size_t)n * sizeof(double));
        return;
    }
    for (int i = 0; i < n; i++) U[i] = TWO_PI * rng_u01(&L->rng) - PI;
}

void sweep_u1_5d(
    double *U, void *ptr, const double *bpar, const double *bperp,
    int n_hb, int n_or_per_hb
) {
    lat5d_t *L = (lat5d_t *)ptr;
    const int *up = L->up;
    const int *dn = L->dn;
    const int *w_of = L->w_of;
    int max_mu = (L->Lw == 1) ? 4 : 5;
    for (int ih = 0; ih < n_hb; ih++) {
        for (int sub = 0; sub < 1 + n_or_per_hb; sub++) {
            int do_hb = (sub == 0);
            for (int mu = 0; mu < max_mu; mu++) {
                for (int par = 0; par < 2; par++) {
                    const int *sites = (par == 0) ? L->even_sites : L->odd_sites;
                    int ns = (par == 0) ? L->n_even : L->n_odd;
                    for (int k = 0; k < ns; k++) {
                        int s0 = sites[k];
                        int w = w_of[s0];
                        int s_mu = up[s0 * 5 + mu];
                        double sr = 0.0, si = 0.0;
                        for (int nu = 0; nu < max_mu; nu++) {
                            if (nu == mu) continue;
                            int s_nu = up[s0 * 5 + nu];
                            double bf = (mu == 4 || nu == 4) ? bperp[w] : bpar[w];
                            double af = U[s0 * 5 + nu] + U[s_nu * 5 + mu] - U[s_mu * 5 + nu];
                            sr += bf * cos(af);
                            si += bf * sin(af);

                            int s_mnu = dn[s0 * 5 + nu];
                            int s_mu_mnu = dn[s_mu * 5 + nu];
                            int wb = (nu == 4) ? w_of[s_mnu] : w;
                            double bb = (mu == 4 || nu == 4) ? bperp[wb] : bpar[w];
                            double ab = U[s_mnu * 5 + mu] + U[s_mu_mnu * 5 + nu] - U[s_mnu * 5 + nu];
                            sr += bb * cos(ab);
                            si += bb * sin(ab);
                        }
                        double kap = hypot(sr, si);
                        double phi0 = atan2(si, sr);
                        int idx = s0 * 5 + mu;
                        if (do_hb) U[idx] = wrap_pi(phi0 + sample_von_mises(&L->rng, kap));
                        else if (kap > 1e-12) U[idx] = wrap_pi(2.0 * phi0 - U[idx]);
                    }
                }
            }
        }
        /* Exact detailed-balance topological flux-shift Metropolis step (prevents T^4 winding freezing) */
        {
            int pairs[6][2] = {{0,1},{0,2},{0,3},{1,2},{1,3},{2,3}};
            int perp_dirs[6][2] = {{2,3},{1,3},{1,2},{0,3},{0,2},{0,1}};
            int L4 = L->L4, Lw = L->Lw, V4 = L->V4;
            double dB = TWO_PI / (double)(L4 * L4);
            double dL = TWO_PI / (double)L4;

            /* Move 1: Global 2-torus Dirac-flux shift (uniform in all perpendicular coords & w) */
            for (int ip = 0; ip < 6; ip++) {
                int m = pairs[ip][0], n = pairs[ip][1];
                double sgn = (rng_u01(&L->rng) < 0.5) ? 1.0 : -1.0;
                double dS = 0.0;
                for (int s4 = 0; s4 < V4; s4++) {
                    int sb = s4 * Lw;
                    for (int w = 0; w < Lw; w++) {
                        int s0 = sb + w;
                        double th = U[s0*5+m] + U[up[s0*5+m]*5+n] - U[up[s0*5+n]*5+m] - U[s0*5+n];
                        dS -= bpar[w] * (cos(th + sgn * dB) - cos(th));
                    }
                }
                if (dS <= 0.0 || rng_u01(&L->rng) < exp(-dS)) {
                    L->acc_flux[0]++;
                    for (int s4 = 0; s4 < V4; s4++) {
                        int z = s4 % L4, tmp = s4 / L4;
                        int y = tmp % L4; tmp /= L4;
                        int x = tmp % L4; int t = tmp / L4;
                        int cc[4] = {t, x, y, z};
                        double dm = (cc[m] == L4 - 1) ? (-sgn * dL * (double)cc[n]) : 0.0;
                        double dn_v = sgn * dB * (double)cc[m];
                        int sb = s4 * Lw;
                        for (int w = 0; w < Lw; w++) {
                            int s0 = sb + w;
                            if (dm != 0.0) U[s0*5+m] = wrap_pi(U[s0*5+m] + dm);
                            if (dn_v != 0.0) U[s0*5+n] = wrap_pi(U[s0*5+n] + dn_v);
                        }
                    }
                }
            }

            /* Move 2: 4D Hyperplane wall-slide flux shift (one uniform random slice x_p = c per (ip,p), iterating ONLY L4^3 sites!) */
            for (int ip = 0; ip < 6; ip++) {
                int m = pairs[ip][0], n = pairs[ip][1];
                for (int ipd = 0; ipd < 2; ipd++) {
                    int p = perp_dirs[ip][ipd];
                    int q = perp_dirs[ip][1 - ipd];
                    int c = (int)(rng_u01(&L->rng) * (double)L4);
                    if (c >= L4) c = L4 - 1;
                    double sgn = (rng_u01(&L->rng) < 0.5) ? 1.0 : -1.0;
                    double dS = 0.0;
                    int cc[4];
                    cc[p] = c;
                    for (int xm = 0; xm < L4; xm++) {
                        cc[m] = xm;
                        double dn_v = sgn * dB * (double)xm;
                        for (int xn = 0; xn < L4; xn++) {
                            cc[n] = xn;
                            double dm = (xm == L4 - 1) ? (-sgn * dL * (double)xn) : 0.0;
                            for (int xq = 0; xq < L4; xq++) {
                                cc[q] = xq;
                                int s4 = (((cc[0] * L4 + cc[1]) * L4 + cc[2]) * L4 + cc[3]);
                                int sb = s4 * Lw;
                                for (int w = 0; w < Lw; w++) {
                                    int s0 = sb + w;
                                    double bp = bpar[w];
                                    double th_mn = U[s0*5+m] + U[up[s0*5+m]*5+n] - U[up[s0*5+n]*5+m] - U[s0*5+n];
                                    dS -= bp * (cos(th_mn + sgn * dB) - cos(th_mn));
                                    if (dm != 0.0) {
                                        double th_f = U[s0*5+m] + U[up[s0*5+m]*5+p] - U[up[s0*5+p]*5+m] - U[s0*5+p];
                                        dS -= bp * (cos(th_f + dm) - cos(th_f));
                                        int s_mp = dn[s0*5+p];
                                        double th_b = U[s_mp*5+m] + U[up[s_mp*5+m]*5+p] - U[s0*5+m] - U[s_mp*5+p];
                                        dS -= bp * (cos(th_b - dm) - cos(th_b));
                                    }
                                    if (dn_v != 0.0) {
                                        double th_f = U[s0*5+n] + U[up[s0*5+n]*5+p] - U[up[s0*5+p]*5+n] - U[s0*5+p];
                                        dS -= bp * (cos(th_f + dn_v) - cos(th_f));
                                        int s_np = dn[s0*5+p];
                                        double th_b = U[s_np*5+n] + U[up[s_np*5+n]*5+p] - U[s0*5+n] - U[s_np*5+p];
                                        dS -= bp * (cos(th_b - dn_v) - cos(th_b));
                                    }
                                }
                            }
                        }
                    }
                    if (dS <= 0.0 || rng_u01(&L->rng) < exp(-dS)) {
                        L->acc_flux[1]++;
                        for (int xm = 0; xm < L4; xm++) {
                            cc[m] = xm;
                            double dn_v = sgn * dB * (double)xm;
                            for (int xn = 0; xn < L4; xn++) {
                                cc[n] = xn;
                                double dm = (xm == L4 - 1) ? (-sgn * dL * (double)xn) : 0.0;
                                if (dm == 0.0 && dn_v == 0.0) continue;
                                for (int xq = 0; xq < L4; xq++) {
                                    cc[q] = xq;
                                    int s4 = (((cc[0] * L4 + cc[1]) * L4 + cc[2]) * L4 + cc[3]);
                                    int sb = s4 * Lw;
                                    for (int w = 0; w < Lw; w++) {
                                        int s0 = sb + w;
                                        if (dm != 0.0) U[s0*5+m] = wrap_pi(U[s0*5+m] + dm);
                                        if (dn_v != 0.0) U[s0*5+n] = wrap_pi(U[s0*5+n] + dn_v);
                                    }
                                }
                            }
                        }
                    }
                }
            }

            /* Move 3 (Lw > 1): Single-layer 2-torus flux shift (2 uniform random layers w per plane) */
            if (Lw > 1) {
                for (int iw_try = 0; iw_try < 2; iw_try++) {
                    int w = (int)(rng_u01(&L->rng) * (double)Lw);
                    if (w >= Lw) w = Lw - 1;
                    int wm1 = (w + Lw - 1) % Lw;
                    double bp = bpar[w];
                    double bt_f = bperp[w];
                    double bt_b = bperp[wm1];
                    for (int ip = 0; ip < 6; ip++) {
                        int m = pairs[ip][0], n = pairs[ip][1];
                        double sgn = (rng_u01(&L->rng) < 0.5) ? 1.0 : -1.0;
                        double dS = 0.0;
                        for (int s4 = 0; s4 < V4; s4++) {
                            int z = s4 % L4, tmp = s4 / L4;
                            int y = tmp % L4; tmp /= L4;
                            int x = tmp % L4; int t = tmp / L4;
                            int cc[4] = {t, x, y, z};
                            double dm = (cc[m] == L4 - 1) ? (-sgn * dL * (double)cc[n]) : 0.0;
                            double dn_v = sgn * dB * (double)cc[m];
                            int s0 = s4 * Lw + w;
                            double th_mn = U[s0*5+m] + U[up[s0*5+m]*5+n] - U[up[s0*5+n]*5+m] - U[s0*5+n];
                            dS -= bp * (cos(th_mn + sgn * dB) - cos(th_mn));
                            if (dm != 0.0) {
                                double th_f = U[s0*5+m] + U[up[s0*5+m]*5+4] - U[up[s0*5+4]*5+m] - U[s0*5+4];
                                dS -= bt_f * (cos(th_f + dm) - cos(th_f));
                                int s_mw = dn[s0*5+4];
                                double th_b = U[s_mw*5+m] + U[up[s_mw*5+m]*5+4] - U[s0*5+m] - U[s_mw*5+4];
                                dS -= bt_b * (cos(th_b - dm) - cos(th_b));
                            }
                            if (dn_v != 0.0) {
                                double th_f = U[s0*5+n] + U[up[s0*5+n]*5+4] - U[up[s0*5+4]*5+n] - U[s0*5+4];
                                dS -= bt_f * (cos(th_f + dn_v) - cos(th_f));
                                int s_nw = dn[s0*5+4];
                                double th_b = U[s_nw*5+n] + U[up[s_nw*5+n]*5+4] - U[s0*5+n] - U[s_nw*5+4];
                                dS -= bt_b * (cos(th_b - dn_v) - cos(th_b));
                            }
                        }
                        if (dS <= 0.0 || rng_u01(&L->rng) < exp(-dS)) {
                            L->acc_flux[2]++;
                            for (int s4 = 0; s4 < V4; s4++) {
                                int z = s4 % L4, tmp = s4 / L4;
                                int y = tmp % L4; tmp /= L4;
                                int x = tmp % L4; int t = tmp / L4;
                                int cc[4] = {t, x, y, z};
                                double dm = (cc[m] == L4 - 1) ? (-sgn * dL * (double)cc[n]) : 0.0;
                                double dn_v = sgn * dB * (double)cc[m];
                                int s0 = s4 * Lw + w;
                                if (dm != 0.0) U[s0*5+m] = wrap_pi(U[s0*5+m] + dm);
                                if (dn_v != 0.0) U[s0*5+n] = wrap_pi(U[s0*5+n] + dn_v);
                            }
                        }
                    }
                }
            }
        }
    }
}

double total_action_5d(const double *U, void *ptr, const double *bpar, const double *bperp) {
    lat5d_t *L = (lat5d_t *)ptr;
    const int *up = L->up;
    int max_mu = (L->Lw == 1) ? 4 : 5;
    double S = 0.0;
    for (int s0 = 0; s0 < L->V5; s0++) {
        int w = L->w_of[s0];
        for (int mu = 0; mu < max_mu; mu++) {
            for (int nu = mu + 1; nu < max_mu; nu++) {
                double b = (nu == 4) ? bperp[w] : bpar[w];
                double th = U[s0*5+mu] + U[up[s0*5+mu]*5+nu] - U[up[s0*5+nu]*5+mu] - U[s0*5+nu];
                S -= b * cos(th);
            }
        }
    }
    return S;
}

/* Independent verification of exact Delta-S for all 3 topological flux-shift moves against full total_action_5d */
void verify_flux_moves_ds(uint64_t seed, int L4, int Lw, const double *bpar, const double *bperp, double *out_max_err, int *out_n_checked) {
    void *ptr = lat_create(L4, Lw, seed);
    lat5d_t *L = (lat5d_t *)ptr;
    const int *up = L->up;
    const int *dn = L->dn;
    int V4 = L->V4;
    double *U = (double *)malloc((size_t)L->V5 * 5 * sizeof(double));
    init_links(U, ptr, 1);
    int pairs[6][2] = {{0,1},{0,2},{0,3},{1,2},{1,3},{2,3}};
    int perp_dirs[6][2] = {{2,3},{1,3},{1,2},{0,3},{0,2},{0,1}};
    double dB = TWO_PI / (double)(L4 * L4);
    double dL = TWO_PI / (double)L4;
    double max_err = 0.0;
    int n_chk = 0;

    /* Check Move 1 (global), Move 2 (hyperplane c=0), Move 3 (single-layer w=Lw/2) across all 6 planes */
    for (int ip = 0; ip < 6; ip++) {
        int m = pairs[ip][0], n = pairs[ip][1], p = perp_dirs[ip][0];
        double sgn = (ip & 1) ? -1.0 : 1.0;

        /* Move 1 */
        double s0_tot = total_action_5d(U, ptr, bpar, bperp);
        double dS1 = 0.0;
        for (int s4 = 0; s4 < V4; s4++) {
            for (int w = 0; w < Lw; w++) {
                int s0 = s4 * Lw + w;
                double th = U[s0*5+m] + U[up[s0*5+m]*5+n] - U[up[s0*5+n]*5+m] - U[s0*5+n];
                dS1 -= bpar[w] * (cos(th + sgn * dB) - cos(th));
            }
        }
        for (int s4 = 0; s4 < V4; s4++) {
            int z = s4 % L4, tmp = s4 / L4; int y = tmp % L4; tmp /= L4; int x = tmp % L4; int t = tmp / L4;
            int cc[4] = {t, x, y, z};
            double dm = (cc[m] == L4 - 1) ? (-sgn * dL * (double)cc[n]) : 0.0;
            double dn_v = sgn * dB * (double)cc[m];
            for (int w = 0; w < Lw; w++) {
                int s0 = s4 * Lw + w;
                if (dm != 0.0) U[s0*5+m] = wrap_pi(U[s0*5+m] + dm);
                if (dn_v != 0.0) U[s0*5+n] = wrap_pi(U[s0*5+n] + dn_v);
            }
        }
        double e1 = fabs((total_action_5d(U, ptr, bpar, bperp) - s0_tot) - dS1);
        if (e1 > max_err) max_err = e1;
        n_chk++;

        /* Move 2 at c = 1 */
        s0_tot = total_action_5d(U, ptr, bpar, bperp);
        double dS2 = 0.0;
        for (int s4 = 0; s4 < V4; s4++) {
            int z = s4 % L4, tmp = s4 / L4; int y = tmp % L4; tmp /= L4; int x = tmp % L4; int t = tmp / L4;
            int cc[4] = {t, x, y, z};
            if (cc[p] != 1) continue;
            double dm = (cc[m] == L4 - 1) ? (-sgn * dL * (double)cc[n]) : 0.0;
            double dn_v = sgn * dB * (double)cc[m];
            for (int w = 0; w < Lw; w++) {
                int s0 = s4 * Lw + w;
                double bp = bpar[w];
                double th_mn = U[s0*5+m] + U[up[s0*5+m]*5+n] - U[up[s0*5+n]*5+m] - U[s0*5+n];
                dS2 -= bp * (cos(th_mn + sgn * dB) - cos(th_mn));
                if (dm != 0.0) {
                    double th_f = U[s0*5+m] + U[up[s0*5+m]*5+p] - U[up[s0*5+p]*5+m] - U[s0*5+p];
                    dS2 -= bp * (cos(th_f + dm) - cos(th_f));
                    int s_mp = dn[s0*5+p];
                    double th_b = U[s_mp*5+m] + U[up[s_mp*5+m]*5+p] - U[s0*5+m] - U[s_mp*5+p];
                    dS2 -= bp * (cos(th_b - dm) - cos(th_b));
                }
                if (dn_v != 0.0) {
                    double th_f = U[s0*5+n] + U[up[s0*5+n]*5+p] - U[up[s0*5+p]*5+n] - U[s0*5+p];
                    dS2 -= bp * (cos(th_f + dn_v) - cos(th_f));
                    int s_np = dn[s0*5+p];
                    double th_b = U[s_np*5+n] + U[up[s_np*5+n]*5+p] - U[s0*5+n] - U[s_np*5+p];
                    dS2 -= bp * (cos(th_b - dn_v) - cos(th_b));
                }
            }
        }
        for (int s4 = 0; s4 < V4; s4++) {
            int z = s4 % L4, tmp = s4 / L4; int y = tmp % L4; tmp /= L4; int x = tmp % L4; int t = tmp / L4;
            int cc[4] = {t, x, y, z};
            if (cc[p] != 1) continue;
            double dm = (cc[m] == L4 - 1) ? (-sgn * dL * (double)cc[n]) : 0.0;
            double dn_v = sgn * dB * (double)cc[m];
            for (int w = 0; w < Lw; w++) {
                int s0 = s4 * Lw + w;
                if (dm != 0.0) U[s0*5+m] = wrap_pi(U[s0*5+m] + dm);
                if (dn_v != 0.0) U[s0*5+n] = wrap_pi(U[s0*5+n] + dn_v);
            }
        }
        double e2 = fabs((total_action_5d(U, ptr, bpar, bperp) - s0_tot) - dS2);
        if (e2 > max_err) max_err = e2;
        n_chk++;

        /* Move 3 at w = Lw / 2 */
        if (Lw > 1) {
            int w = Lw / 2, wm1 = (w + Lw - 1) % Lw;
            double bp = bpar[w], bt_f = bperp[w], bt_b = bperp[wm1];
            s0_tot = total_action_5d(U, ptr, bpar, bperp);
            double dS3 = 0.0;
            for (int s4 = 0; s4 < V4; s4++) {
                int z = s4 % L4, tmp = s4 / L4; int y = tmp % L4; tmp /= L4; int x = tmp % L4; int t = tmp / L4;
                int cc[4] = {t, x, y, z};
                double dm = (cc[m] == L4 - 1) ? (-sgn * dL * (double)cc[n]) : 0.0;
                double dn_v = sgn * dB * (double)cc[m];
                int s0 = s4 * Lw + w;
                double th_mn = U[s0*5+m] + U[up[s0*5+m]*5+n] - U[up[s0*5+n]*5+m] - U[s0*5+n];
                dS3 -= bp * (cos(th_mn + sgn * dB) - cos(th_mn));
                if (dm != 0.0) {
                    double th_f = U[s0*5+m] + U[up[s0*5+m]*5+4] - U[up[s0*5+4]*5+m] - U[s0*5+4];
                    dS3 -= bt_f * (cos(th_f + dm) - cos(th_f));
                    int s_mw = dn[s0*5+4];
                    double th_b = U[s_mw*5+m] + U[up[s_mw*5+m]*5+4] - U[s0*5+m] - U[s_mw*5+4];
                    dS3 -= bt_b * (cos(th_b - dm) - cos(th_b));
                }
                if (dn_v != 0.0) {
                    double th_f = U[s0*5+n] + U[up[s0*5+n]*5+4] - U[up[s0*5+4]*5+n] - U[s0*5+4];
                    dS3 -= bt_f * (cos(th_f + dn_v) - cos(th_f));
                    int s_nw = dn[s0*5+4];
                    double th_b = U[s_nw*5+n] + U[up[s_nw*5+n]*5+4] - U[s0*5+n] - U[s_nw*5+4];
                    dS3 -= bt_b * (cos(th_b - dn_v) - cos(th_b));
                }
            }
            for (int s4 = 0; s4 < V4; s4++) {
                int z = s4 % L4, tmp = s4 / L4; int y = tmp % L4; tmp /= L4; int x = tmp % L4; int t = tmp / L4;
                int cc[4] = {t, x, y, z};
                double dm = (cc[m] == L4 - 1) ? (-sgn * dL * (double)cc[n]) : 0.0;
                double dn_v = sgn * dB * (double)cc[m];
                int s0 = s4 * Lw + w;
                if (dm != 0.0) U[s0*5+m] = wrap_pi(U[s0*5+m] + dm);
                if (dn_v != 0.0) U[s0*5+n] = wrap_pi(U[s0*5+n] + dn_v);
            }
            double e3 = fabs((total_action_5d(U, ptr, bpar, bperp) - s0_tot) - dS3);
            if (e3 > max_err) max_err = e3;
            n_chk++;
        }
    }
    free(U);
    lat_free(ptr);
    *out_max_err = max_err;
    *out_n_checked = n_chk;
}

/*
 * Full gauge-invariant configuration measurement:
 *   - out_pp[Lw], out_pt[Lw], out_mon_par[Lw], out_mon_perp[Lw]
 *   - out_chi[24]:
 *       [0]  c_tot (all Lw)
 *       [1]  chi_out1  (all Lw, p_out1 = 2pi/L4, avg 2 out dirs)
 *       [2]  chi_out11 (all Lw, p_out11 = (2pi/L4, 2pi/L4) -> p_hat^2 = 2 p1_hat^2)
 *       [3]  chi_out2  (all Lw, p_out2 = 4pi/L4, avg 2 out dirs)
 *       [4]  chi_diag  (all Lw, p_diag = (2pi/L4, 2pi/L4) in+out, avg 2 pairs)
 *       [5]  chi_in1   (all Lw, p_in1  = 2pi/L4, avg 2 in dirs -> exact Ward == 0)
 *       [6]  c_slab       (slab [i0, i1) only)
 *       [7]  chi_slab_out1  (slab [i0, i1) only, p_out1)
 *       [8]  chi_slab_out11 (slab [i0, i1) only, p_out11)
 *       [9]  chi_slab_out2  (slab [i0, i1) only, p_out2)
 *       [10] chi_slab_in1   (slab [i0, i1) only, p_in1)
 *       [11] max_abs_winding (max over slab layers & 6 planes)
 *       [12] signed_winding_p0_mid (plane 0 at w_mid)
 *       [13] has_nonzero_winding (1.0 if max_abs_winding >= 0.5 else 0.0)
 *       [14..18] chi_kk_out1[0..4] (Neumann modes r = 1..5 at p_out1; 0 if r >= N)
 *       [19..23] chi_kk_in1[0..4]  (Neumann modes r = 1..5 at p_in1;  0 if r >= N)
 *   - out_wloops[48]: 3 slices (w_mid, w_edge, w_bulk) x 4x4 rectangular loops R,T in 1..4
 */
void measure_full(
    const double *U, void *ptr, const double *bpar,
    int i0, int i1, int w_mid, int w_edge, int w_bulk,
    double *out_pp, double *out_pt, double *out_mon_par, double *out_mon_perp,
    double *out_chi, double *out_wloops, double *out_kk_mat_in
) {
    lat5d_t *L = (lat5d_t *)ptr;
    int L4 = L->L4, Lw = L->Lw, V4 = L->V4;
    const int *up = L->up;
    int N = i1 - i0;
    for (int w = 0; w < Lw; w++) {
        out_pp[w] = 0.0; out_pt[w] = 0.0; out_mon_par[w] = 0.0; out_mon_perp[w] = 0.0;
    }

    int pairs[6][2] = {{0,1},{0,2},{0,3},{1,2},{1,3},{2,3}};
    int perp_dirs[6][2] = {{2,3},{1,3},{1,2},{0,3},{0,2},{0,1}};
    double k1 = TWO_PI / (double)L4;

    /* Complete excited Neumann basis psi_r(k) for r = 1..5 (active when r < N) */
    double psi[5][64];
    int n_kk = (N > 1) ? ((N - 1 < 5) ? (N - 1) : 5) : 0;
    for (int ir = 0; ir < 5; ir++) {
        int r = ir + 1;
        for (int k = 0; k < N; k++) {
            psi[ir][k] = (ir < n_kk) ? (sqrt(2.0) * cos(PI * (double)r * ((double)k + 0.5) / (double)N)) : 0.0;
        }
    }

    double cs_tab[64], sn_tab[64], cs2_tab[64], sn2_tab[64];
    for (int c = 0; c < L4; c++) {
        double a = k1 * (double)c;
        cs_tab[c] = cos(a); sn_tab[c] = sin(a);
        cs2_tab[c] = cos(2.0 * a); sn2_tab[c] = sin(2.0 * a);
    }

    double c_tot = 0.0, c_slab = 0.0;
    double c_kk[5] = {0, 0, 0, 0, 0};
    double c_kk_mat[5][5];
    double jk_i1_mat[5][5];
    for (int ir = 0; ir < 5; ir++) {
        for (int jr = 0; jr < 5; jr++) { c_kk_mat[ir][jr] = 0.0; jk_i1_mat[ir][jr] = 0.0; }
    }
    double je_o1 = 0.0, je_o11 = 0.0, je_o2 = 0.0, je_d = 0.0, je_i1 = 0.0;
    double js_o1 = 0.0, js_o11 = 0.0, js_o2 = 0.0, js_i1 = 0.0;
    double jk_o1[5] = {0, 0, 0, 0, 0};
    double jk_i1[5] = {0, 0, 0, 0, 0};
    double max_m = 0.0;
    double signed_m_p0_mid = 0.0;

    for (int ip = 0; ip < 6; ip++) {
        int m = pairs[ip][0], n = pairs[ip][1];
        int p1 = perp_dirs[ip][0], p2 = perp_dirs[ip][1];

        double eo1_r0=0, eo1_i0=0, eo1_r1=0, eo1_i1=0;
        double eo11_r=0, eo11_i=0;
        double eo2_r0=0, eo2_i0=0, eo2_r1=0, eo2_i1=0;
        double ed_r0=0, ed_i0=0, ed_r1=0, ed_i1=0;
        double ei_r0=0, ei_i0=0, ei_r1=0, ei_i1=0;

        double so1_r0=0, so1_i0=0, so1_r1=0, so1_i1=0;
        double so11_r=0, so11_i=0;
        double so2_r0=0, so2_i0=0, so2_r1=0, so2_i1=0;
        double si_r0=0, si_i0=0, si_r1=0, si_i1=0;

        double ko1_r0[5]={0}, ko1_i0[5]={0}, ko1_r1[5]={0}, ko1_i1[5]={0};
        double ki_r0[5]={0},  ki_i0[5]={0},  ki_r1[5]={0},  ki_i1[5]={0};

        double flux_w[64];
        for (int k = 0; k < N; k++) flux_w[k] = 0.0;

        for (int s4 = 0; s4 < V4; s4++) {
            int z = s4 % L4, tmp = s4 / L4;
            int y = tmp % L4; tmp /= L4;
            int x = tmp % L4; int t = tmp / L4;
            int cc[4] = {t, x, y, z};
            int cm = cc[m], cn = cc[n], cp1 = cc[p1], cp2 = cc[p2];

            double je = 0.0, js = 0.0;
            double jk[5] = {0, 0, 0, 0, 0};
            int sb = s4 * Lw;
            for (int w = 0; w < Lw; w++) {
                int s0 = sb + w;
                double th = wrap_pi(U[s0*5+m] + U[up[s0*5+m]*5+n] - U[up[s0*5+n]*5+m] - U[s0*5+n]);
                double cv = cos(th), sv = sin(th);
                double bw_cv = bpar[w] * cv;
                double bw_sv = bpar[w] * sv;
                out_pp[w] += cv;
                c_tot += bw_cv;
                je += bw_sv;
                if (w >= i0 && w < i1) {
                    int kk = w - i0;
                    c_slab += bw_cv;
                    js += bw_sv;
                    flux_w[kk] += th;
                    for (int ir = 0; ir < n_kk; ir++) {
                        double pw = psi[ir][kk];
                        c_kk[ir] += (pw * pw) * bw_cv;
                        jk[ir] += pw * bw_sv;
                        for (int jr = ir; jr < n_kk; jr++) {
                            c_kk_mat[ir][jr] += (pw * psi[jr][kk]) * bw_cv;
                        }
                    }
                }
            }
            double c_m = cs_tab[cm], s_m = sn_tab[cm];
            double c_n = cs_tab[cn], s_n = sn_tab[cn];
            double c_p1 = cs_tab[cp1], s_p1 = sn_tab[cp1];
            double c_p2 = cs_tab[cp2], s_p2 = sn_tab[cp2];
            double c2_p1 = cs2_tab[cp1], s2_p1 = sn2_tab[cp1];
            double c2_p2 = cs2_tab[cp2], s2_p2 = sn2_tab[cp2];
            double c_p12 = c_p1 * c_p2 - s_p1 * s_p2, s_p12 = s_p1 * c_p2 + c_p1 * s_p2;
            double cd0 = c_m * c_p1 - s_m * s_p1, sd0 = s_m * c_p1 + c_m * s_p1;
            double cd1 = c_n * c_p2 - s_n * s_p2, sd1 = s_n * c_p2 + c_n * s_p2;

            eo1_r0 += je * c_p1; eo1_i0 += je * s_p1;
            eo1_r1 += je * c_p2; eo1_i1 += je * s_p2;
            eo11_r += je * c_p12; eo11_i += je * s_p12;
            eo2_r0 += je * c2_p1; eo2_i0 += je * s2_p1;
            eo2_r1 += je * c2_p2; eo2_i1 += je * s2_p2;
            ed_r0  += je * cd0;  ed_i0  += je * sd0;
            ed_r1  += je * cd1;  ed_i1  += je * sd1;
            ei_r0  += je * c_m;  ei_i0  += je * s_m;
            ei_r1  += je * c_n;  ei_i1  += je * s_n;

            so1_r0 += js * c_p1; so1_i0 += js * s_p1;
            so1_r1 += js * c_p2; so1_i1 += js * s_p2;
            so11_r += js * c_p12; so11_i += js * s_p12;
            so2_r0 += js * c2_p1; so2_i0 += js * s2_p1;
            so2_r1 += js * c2_p2; so2_i1 += js * s2_p2;
            si_r0  += js * c_m;  si_i0  += js * s_m;
            si_r1  += js * c_n;  si_i1  += js * s_n;

            for (int ir = 0; ir < n_kk; ir++) {
                double jv = jk[ir];
                ko1_r0[ir] += jv * c_p1; ko1_i0[ir] += jv * s_p1;
                ko1_r1[ir] += jv * c_p2; ko1_i1[ir] += jv * s_p2;
                ki_r0[ir]  += jv * c_m;  ki_i0[ir]  += jv * s_m;
                ki_r1[ir]  += jv * c_n;  ki_i1[ir]  += jv * s_n;
            }
        }
        double fnorm = (double)(L4 * L4) * TWO_PI;
        for (int k = 0; k < N; k++) {
            double sw = flux_w[k] / fnorm;
            double mw = fabs(sw);
            if (mw > max_m) max_m = mw;
            if (ip == 0 && (i0 + k) == w_mid) signed_m_p0_mid = sw;
        }
        je_o1  += 0.5 * (eo1_r0*eo1_r0 + eo1_i0*eo1_i0 + eo1_r1*eo1_r1 + eo1_i1*eo1_i1);
        je_o11 += (eo11_r*eo11_r + eo11_i*eo11_i);
        je_o2  += 0.5 * (eo2_r0*eo2_r0 + eo2_i0*eo2_i0 + eo2_r1*eo2_r1 + eo2_i1*eo2_i1);
        je_d   += 0.5 * (ed_r0*ed_r0 + ed_i0*ed_i0 + ed_r1*ed_r1 + ed_i1*ed_i1);
        je_i1  += 0.5 * (ei_r0*ei_r0 + ei_i0*ei_i0 + ei_r1*ei_r1 + ei_i1*ei_i1);

        js_o1  += 0.5 * (so1_r0*so1_r0 + so1_i0*so1_i0 + so1_r1*so1_r1 + so1_i1*so1_i1);
        js_o11 += (so11_r*so11_r + so11_i*so11_i);
        js_o2  += 0.5 * (so2_r0*so2_r0 + so2_i0*so2_i0 + so2_r1*so2_r1 + so2_i1*so2_i1);
        js_i1  += 0.5 * (si_r0*si_r0 + si_i0*si_i0 + si_r1*si_r1 + si_i1*si_i1);

        for (int ir = 0; ir < n_kk; ir++) {
            jk_o1[ir] += 0.5 * (ko1_r0[ir]*ko1_r0[ir] + ko1_i0[ir]*ko1_i0[ir] + ko1_r1[ir]*ko1_r1[ir] + ko1_i1[ir]*ko1_i1[ir]);
            jk_i1[ir] += 0.5 * (ki_r0[ir]*ki_r0[ir]   + ki_i0[ir]*ki_i0[ir]   + ki_r1[ir]*ki_r1[ir]   + ki_i1[ir]*ki_i1[ir]);
            for (int jr = ir; jr < n_kk; jr++) {
                jk_i1_mat[ir][jr] += 0.5 * (ki_r0[ir]*ki_r0[jr] + ki_i0[ir]*ki_i0[jr] + ki_r1[ir]*ki_r1[jr] + ki_i1[ir]*ki_i1[jr]);
            }
        }
    }

    if (Lw > 1) {
        for (int s0 = 0; s0 < L->V5; s0++) {
            int w = L->w_of[s0];
            int sw = up[s0 * 5 + 4];
            for (int m = 0; m < 4; m++) {
                int sm = up[s0 * 5 + m];
                double th = U[s0*5+m] + U[sm*5+4] - U[sw*5+m] - U[s0*5+4];
                out_pt[w] += cos(th);
            }
        }
    }

    /* DeGrand-Toussaint 3-cube monopoles */
    int cubes4[4][3] = {{0,1,2},{0,1,3},{0,2,3},{1,2,3}};
    for (int s0 = 0; s0 < L->V5; s0++) {
        int w = L->w_of[s0];
        for (int ic = 0; ic < 4; ic++) {
            int a = cubes4[ic][0], b = cubes4[ic][1], d = cubes4[ic][2];
            int dirs[3][3] = {{b,d,a},{a,d,b},{a,b,d}};
            double sgn[3] = {1.0, -1.0, 1.0};
            double flux = 0.0;
            for (int f = 0; f < 3; f++) {
                int m = dirs[f][0], n = dirs[f][1], sh = dirs[f][2];
                int sA = s0, sB = up[s0 * 5 + sh];
                double th0 = wrap_pi(U[sA*5+m] + U[up[sA*5+m]*5+n] - U[up[sA*5+n]*5+m] - U[sA*5+n]);
                double th1 = wrap_pi(U[sB*5+m] + U[up[sB*5+m]*5+n] - U[up[sB*5+n]*5+m] - U[sB*5+n]);
                flux += sgn[f] * (th1 - th0);
            }
            int qm = (int)llround(flux / TWO_PI);
            if (qm != 0) out_mon_par[w] += (double)abs(qm);
        }
        if (Lw > 1) {
            for (int ip = 0; ip < 6; ip++) {
                int a = pairs[ip][0], b = pairs[ip][1], d = 4;
                int dirs[3][3] = {{b,d,a},{a,d,b},{a,b,d}};
                double sgn[3] = {1.0, -1.0, 1.0};
                double flux = 0.0;
                for (int f = 0; f < 3; f++) {
                    int m = dirs[f][0], n = dirs[f][1], sh = dirs[f][2];
                    int sA = s0, sB = up[s0 * 5 + sh];
                    double th0 = wrap_pi(U[sA*5+m] + U[up[sA*5+m]*5+n] - U[up[sA*5+n]*5+m] - U[sA*5+n]);
                    double th1 = wrap_pi(U[sB*5+m] + U[up[sB*5+m]*5+n] - U[up[sB*5+n]*5+m] - U[sB*5+n]);
                    flux += sgn[f] * (th1 - th0);
                }
                int qm = (int)llround(flux / TWO_PI);
                if (qm != 0) out_mon_perp[w] += (double)abs(qm);
            }
        }
    }

    for (int w = 0; w < Lw; w++) {
        out_pp[w] /= (6.0 * (double)V4);
        out_pt[w] /= (4.0 * (double)V4);
        out_mon_par[w] /= (4.0 * (double)V4);
        out_mon_perp[w] /= (6.0 * (double)V4);
    }

    double norm = 6.0 * (double)V4;
    out_chi[0]  = c_tot / norm;
    out_chi[1]  = (c_tot - je_o1)  / norm;
    out_chi[2]  = (c_tot - je_o11) / norm;
    out_chi[3]  = (c_tot - je_o2)  / norm;
    out_chi[4]  = (c_tot - je_d)   / norm;
    out_chi[5]  = (c_tot - je_i1)  / norm;
    out_chi[6]  = c_slab / norm;
    out_chi[7]  = (c_slab - js_o1)  / norm;
    out_chi[8]  = (c_slab - js_o11) / norm;
    out_chi[9]  = (c_slab - js_o2)  / norm;
    out_chi[10] = (c_slab - js_i1)  / norm;
    out_chi[11] = max_m;
    out_chi[12] = signed_m_p0_mid;
    out_chi[13] = (max_m >= 0.5) ? 1.0 : 0.0;
    for (int ir = 0; ir < 5; ir++) {
        out_chi[14 + ir] = (ir < n_kk) ? ((c_kk[ir] - jk_o1[ir]) / norm) : 0.0;
        out_chi[19 + ir] = (ir < n_kk) ? ((c_kk[ir] - jk_i1[ir]) / norm) : 0.0;
        for (int jr = 0; jr < 5; jr++) {
            if (ir < n_kk && jr < n_kk) {
                int a = (ir <= jr) ? ir : jr;
                int b = (ir <= jr) ? jr : ir;
                out_kk_mat_in[ir * 5 + jr] = (c_kk_mat[a][b] - jk_i1_mat[a][b]) / norm;
            } else {
                out_kk_mat_in[ir * 5 + jr] = 0.0;
            }
        }
    }

    /* 4x4 brane-parallel Wilson loops on 3 slices: w_mid, w_edge, w_bulk */
    int ws[3] = {w_mid, w_edge, w_bulk};
    for (int i = 0; i < 48; i++) out_wloops[i] = 0.0;
    for (int iw = 0; iw < 3; iw++) {
        int w = ws[iw];
        for (int ip = 0; ip < 6; ip++) {
            int m = pairs[ip][0], n = pairs[ip][1];
            for (int s4 = 0; s4 < V4; s4++) {
                int s0 = s4 * Lw + w;
                double side_m[5], side_n[5];
                int s_r[5], s_t[5];
                s_r[0] = s0; side_m[0] = 0.0;
                for (int r = 1; r <= 4; r++) { side_m[r] = side_m[r-1] + U[s_r[r-1]*5+m]; s_r[r] = up[s_r[r-1]*5+m]; }
                s_t[0] = s0; side_n[0] = 0.0;
                for (int t = 1; t <= 4; t++) { side_n[t] = side_n[t-1] + U[s_t[t-1]*5+n]; s_t[t] = up[s_t[t-1]*5+n]; }
                for (int r = 1; r <= 4; r++) {
                    int sr_cur = s_r[r];
                    double right_n = 0.0;
                    for (int t = 1; t <= 4; t++) {
                        right_n += U[sr_cur*5+n];
                        sr_cur = up[sr_cur*5+n];
                        int st_cur = s_t[t];
                        double top_m = 0.0;
                        for (int k = 0; k < r; k++) { top_m += U[st_cur*5+m]; st_cur = up[st_cur*5+m]; }
                        out_wloops[iw * 16 + (r - 1) * 4 + (t - 1)] += cos(side_m[r] + right_n - top_m - side_n[t]);
                    }
                }
            }
        }
        for (int i = 0; i < 16; i++) out_wloops[iw * 16 + i] /= norm;
    }
}
"""

_C_LIB_CACHE: Dict[str, ctypes.CDLL] = {}


def compute_script_sha256() -> str:
    return hashlib.sha256(pathlib.Path(__file__).read_bytes()).hexdigest()


def compute_c_kernel_sha256() -> str:
    return hashlib.sha256(C_KERNEL_SRC.encode("utf-8")).hexdigest()


def _load_c_kernel() -> ctypes.CDLL:
    key = compute_c_kernel_sha256()[:16]
    if key in _C_LIB_CACHE:
        return _C_LIB_CACHE[key]
    cache_dir = pathlib.Path(tempfile.gettempdir()) / f"kt3_u1_5d_kernel_v2_{key}"
    cache_dir.mkdir(parents=True, exist_ok=True)
    c_path = cache_dir / "kernel.c"
    so_path = cache_dir / "kernel.so"
    if not so_path.exists():
        pid = os.getpid()
        tmp_c = cache_dir / f"kernel_{pid}.c"
        tmp_so = cache_dir / f"kernel_{pid}.so"
        tmp_c.write_text(C_KERNEL_SRC, encoding="utf-8")
        subprocess.run(
            ["gcc", "-O3", "-Wall", "-Wextra", "-shared", "-fPIC", str(tmp_c), "-lm", "-o", str(tmp_so)],
            check=True,
        )
        os.replace(tmp_c, c_path)
        os.replace(tmp_so, so_path)
    lib = ctypes.CDLL(str(so_path))
    lib.lat_create.restype = ctypes.c_void_p
    _C_LIB_CACHE[key] = lib
    return lib


# =============================================================================
# SHARED MATH, RG, JACKKNIFE, AND VALIDATION HELPERS
# =============================================================================

def _is_finite_real(val: Any) -> bool:
    if not isinstance(val, (int, float)) or isinstance(val, bool):
        return False
    try:
        return math.isfinite(float(val))
    except OverflowError:
        return False


def _is_bool(val: Any, expected: bool) -> bool:
    return isinstance(val, bool) and val is expected


def _in_range(val: Any, lo: float, hi: float) -> bool:
    return _is_finite_real(val) and lo <= float(val) <= hi


def _close_rel(val: Any, ref: float, rtol: float = 1.0e-9) -> bool:
    if not (_is_finite_real(val) and isinstance(ref, (int, float)) and not isinstance(ref, bool) and math.isfinite(float(ref))):
        return False
    fv = float(val)
    fr = float(ref)
    if fr == 0.0:
        return abs(fv) <= 1.0e-15
    return abs(fv - fr) <= rtol * abs(fr)


def _close_exact_zero(val: Any) -> bool:
    return _is_finite_real(val) and float(val) == 0.0


def _run_qed_rg_downward(inv_a_uv: float, mu_start: float, rtol: float = 1.0e-13) -> float:
    """Exact 2-loop downward QED RG integration from mu_start to m_e across all 9 SM fermions."""
    thresholds = sorted(set([m for _, m, _, _ in P31_SM_FERMIONS if m < mu_start] + [mu_start]), reverse=True)
    inv_a = float(inv_a_uv)
    for i in range(len(thresholds) - 1):
        m_hi, m_lo = thresholds[i], thresholds[i + 1]
        if m_hi <= m_lo:
            continue
        s2 = sum(nc * (q ** 2) for _, m, nc, q in P31_SM_FERMIONS if m <= m_lo + 1.0e-12)
        s4 = sum(nc * (q ** 4) for _, m, nc, q in P31_SM_FERMIONS if m <= m_lo + 1.0e-12)
        c1 = 2.0 * s2 / (3.0 * math.pi)
        c2 = s4 / (2.0 * (math.pi ** 2))

        def rhs(_t: float, y: np.ndarray) -> List[float]:
            return [-c1 - c2 / y[0]]

        sol = spi.solve_ivp(
            rhs, [math.log(m_hi), math.log(m_lo)], [inv_a],
            method="DOP853", rtol=rtol, atol=1.0e-15,
        )
        if not sol.success:
            raise RuntimeError(f"Downward QED RG failed on [{m_hi}, {m_lo}]")
        inv_a = float(sol.y[0, -1])
    return float(inv_a)


def _block_means(samples: np.ndarray, n_blocks: int = P31_N_BLOCKS) -> np.ndarray:
    n_tot = len(samples)
    nb = min(n_blocks, n_tot)
    bs = n_tot // nb
    return samples[: nb * bs].reshape(nb, bs).mean(axis=1)


def _jackknife_from_blocks(b_means: np.ndarray) -> Tuple[float, float]:
    nb = len(b_means)
    full_mean = float(b_means.mean())
    if nb <= 1:
        return full_mean, 0.0
    loo = (float(b_means.sum()) - b_means) / float(nb - 1)
    var = float((nb - 1) / float(nb) * np.sum((loo - full_mean) ** 2))
    return full_mean, math.sqrt(max(var, 0.0))


def _jackknife_mean_se(samples: np.ndarray, n_blocks: int = P31_N_BLOCKS) -> Tuple[float, float]:
    return _jackknife_from_blocks(_block_means(samples, n_blocks))


def _jackknife_ratio_se(
    num_samples: np.ndarray, den_samples: np.ndarray, n_blocks: int = P31_N_BLOCKS
) -> Tuple[bool, Optional[float], Optional[float]]:
    """Blocked jackknife ratio <num>/<den> and SE with explicit validity flag (no silent zeroing)."""
    n_tot = min(len(num_samples), len(den_samples))
    nb = min(n_blocks, n_tot)
    bs = n_tot // nb
    bn = num_samples[: nb * bs].reshape(nb, bs).mean(axis=1)
    bd = den_samples[: nb * bs].reshape(nb, bs).mean(axis=1)
    mn, md = float(bn.mean()), float(bd.mean())
    if abs(md) <= 1.0e-3:
        return False, None, None
    full = mn / md
    if nb <= 1:
        return True, float(full), 0.0
    ln = (float(bn.sum()) - bn) / float(nb - 1)
    ld = (float(bd.sum()) - bd) / float(nb - 1)
    if np.any(np.abs(ld) <= 1.0e-6):
        return False, None, None
    loo = ln / ld
    var = float((nb - 1) / float(nb) * np.sum((loo - float(loo.mean())) ** 2))
    return True, float(full), math.sqrt(max(var, 0.0))


def _creutz_from_w4x4(w4: List[List[float]], r: int) -> Tuple[bool, Optional[float]]:
    num = float(w4[r - 1][r - 1]) * float(w4[r - 2][r - 2])
    den = float(w4[r - 1][r - 2]) * float(w4[r - 2][r - 1])
    if num <= 0.0 or den <= 0.0:
        return False, None
    return True, float(-math.log(num / den))


def _creutz_jackknife(wl_slice_hist: np.ndarray, r: int, n_blocks: int = P31_N_BLOCKS) -> Tuple[bool, Optional[float], Optional[float]]:
    """Exact Creutz ratio from full mean Wilson loops + delete-1-block jackknife SE."""
    n_tot = wl_slice_hist.shape[0]
    nb = min(n_blocks, n_tot)
    bs = n_tot // nb
    full_w = wl_slice_hist[: nb * bs].mean(axis=0).reshape(4, 4)
    ok, val = _creutz_from_w4x4(full_w.tolist(), r)
    if not ok or val is None:
        return False, None, None
    blocks = wl_slice_hist[: nb * bs].reshape(nb, bs, 4, 4).mean(axis=1)
    loo_vals: List[float] = []
    bsum = blocks.sum(axis=0)
    for ib in range(nb):
        lw = (bsum - blocks[ib]) / float(nb - 1)
        ok_b, vb = _creutz_from_w4x4(lw.tolist(), r)
        if not ok_b or vb is None:
            return True, float(val), None
        loo_vals.append(vb)
    arr = np.array(loo_vals, dtype=np.float64)
    var = float((nb - 1) / float(nb) * np.sum((arr - float(arr.mean())) ** 2))
    return True, float(val), math.sqrt(max(var, 0.0))


def _sharp_profile(lw: int, n_lay: int, b_in: float, b_bulk: float, sig: float = 0.0) -> Tuple[np.ndarray, np.ndarray, int, int, int, int, int]:
    if lw == 1:
        return np.array([b_in], dtype=np.float64), np.array([0.0], dtype=np.float64), 0, 1, 0, 0, 0
    if n_lay == 0:
        # Pure confining bulk control (no slab!)
        bp = np.full(lw, b_bulk, dtype=np.float64)
        bt = np.full(lw, b_bulk, dtype=np.float64)
        return bp, bt, 0, 0, lw // 2, 0, 0
    i0 = (lw - n_lay) // 2
    i1 = i0 + n_lay
    bp = np.full(lw, b_bulk, dtype=np.float64)
    bp[i0:i1] = b_in * (1.0 + sig)
    bt = np.full(lw, b_bulk, dtype=np.float64)
    if n_lay > 1:
        bt[i0:i1 - 1] = b_in / (1.0 + sig)
    return bp, bt, i0, i1, (i0 + i1 - 1) // 2, i0, 0


def _smooth_profile(lw: int, n_lay: int, b_in: float, b_bulk: float, dw: float) -> Tuple[np.ndarray, np.ndarray, int, int, int, int, int]:
    """
    Symmetric graded tanh wall profile with BOTH parallel and transverse coupling
    excess budgets normalized independently to machine precision against the
    corresponding sharp N_lay slab:
      sum_w (beta_par(w)  - beta_bulk) == N_lay     * (beta_in - beta_bulk)
      sum_w (beta_perp(w) - beta_bulk) == (N_lay-1) * (beta_in - beta_bulk)
    """
    i0 = (lw - n_lay) // 2
    i1 = i0 + n_lay
    w = np.arange(lw, dtype=np.float64) - 0.5 * float(lw - 1)
    env_p = 0.5 * (np.tanh((w + 0.5 * n_lay) / dw) - np.tanh((w - 0.5 * n_lay) / dw))
    env_p *= float(n_lay) / float(np.sum(env_p))

    n_bonds = max(n_lay - 1, 0)
    wt = np.arange(lw, dtype=np.float64) - 0.5 * float(i0 + i1 - 2)
    wt = ((wt + 0.5 * lw) % lw) - 0.5 * lw
    env_t = 0.5 * (np.tanh((wt + 0.5 * n_bonds) / dw) - np.tanh((wt - 0.5 * n_bonds) / dw))
    if n_bonds > 0:
        env_t *= float(n_bonds) / float(np.sum(env_t))
    else:
        env_t[:] = 0.0

    bp = b_bulk + (b_in - b_bulk) * env_p
    bt = b_bulk + (b_in - b_bulk) * env_t
    return bp, bt, i0, i1, (i0 + i1 - 1) // 2, i0, 0


def _profile_meta(lw: int, n_lay: int, b_in: float, b_bulk: float, sig: float = 0.0, dw: float = 0.0) -> Tuple[np.ndarray, float, float, int, int, int, int]:
    if dw > 0.0:
        bp, bt, i0, i1, wm, we, wb = _smooth_profile(lw, n_lay, b_in, b_bulk, dw)
    else:
        bp, bt, i0, i1, wm, we, wb = _sharp_profile(lw, n_lay, b_in, b_bulk, sig=sig)
    sbe_p = float(np.sum(bp - P31_BETA_BULK)) if lw > 1 else float(bp[0])
    sbe_t = float(np.sum(bt - P31_BETA_BULK)) if lw > 1 else 0.0
    return bp, sbe_p, sbe_t, i1 - i0, wm, we, wb


def _run_mc_chain(
    lib: ctypes.CDLL,
    l4: int, lw: int, bpar: np.ndarray, bperp: np.ndarray,
    i0: int, i1: int, w_mid: int, w_edge: int, w_bulk: int,
    init_mode: str, seed: int, n_therm: int, n_meas: int,
    record_profiles: bool = False,
) -> Dict[str, Any]:
    """
    Execute one deterministic, persistently seeded 5D compact U(1) MC chain.
    init_mode in {"cold", "hot_direct", "hot_cooled"}:
      - "cold":       all U = 0, followed by n_therm sweeps at target couplings.
      - "hot_direct": all U ~ Uniform[-pi, pi), followed directly by n_therm sweeps at target couplings.
      - "hot_cooled": all U ~ Uniform[-pi, pi), followed by a physical 5-stage cooling ramp through
                      the confining/crossover regime (so monopoles relax periodic-torus winding flux
                      to the equilibrium m = 0 sector before freezing out), then n_therm full sweeps
                      at the exact target couplings.
    """
    lat = lib.lat_create(l4, lw, ctypes.c_uint64(seed))
    v5 = (l4 ** 4) * lw
    u_arr = np.empty(v5 * 5, dtype=np.float64)
    hot_flag = 0 if init_mode == "cold" else 1
    lib.init_links(u_arr.ctypes.data_as(ctypes.c_void_p), ctypes.c_void_p(lat), hot_flag)

    if init_mode == "hot_cooled" and lw > 1:
        # Physical hot-start equilibration: cool from random links U ~ [-pi, pi) with an L4^2-scaled
        # critical-window dwell across the embedded slab ordering transition (~0.785) so monopoles
        # unwind periodic-torus winding flux naturally to m = 0 before freezing out.
        n_crit = max(18, int(round(18.0 * ((float(l4) / 6.0) ** 2))))
        cool_stages = ((0.48, 15), (0.55, 15), (0.61, n_crit), (0.65, n_crit), (0.72, n_crit), (0.85, 15))
        if float(np.max(bpar)) > 1.3:
            # First crystallize an isotropic slab from random links across the 5D transition,
            # then apply the anisotropic stretch ramp into the target (bpar, bperp)
            bp_iso = np.where(bpar > P31_BETA_BULK + 1.0e-9, P31_BETA_QED, P31_BETA_BULK)
            bt_iso = np.full(lw, P31_BETA_BULK, dtype=np.float64)
            if i1 - i0 > 1:
                bt_iso[i0:i1 - 1] = P31_BETA_QED
            for frac, n_st in cool_stages:
                bp_s = P31_BETA_BULK + frac * (bp_iso - P31_BETA_BULK)
                bt_s = P31_BETA_BULK + frac * (bt_iso - P31_BETA_BULK)
                lib.sweep_u1_5d(
                    u_arr.ctypes.data_as(ctypes.c_void_p), ctypes.c_void_p(lat),
                    bp_s.ctypes.data_as(ctypes.c_void_p), bt_s.ctypes.data_as(ctypes.c_void_p),
                    n_st, P31_N_OR,
                )
            for sfrac in (0.25, 0.50, 0.75, 1.00):
                bp_s = bp_iso + sfrac * (bpar - bp_iso)
                bt_s = bt_iso + sfrac * (bperp - bt_iso)
                lib.sweep_u1_5d(
                    u_arr.ctypes.data_as(ctypes.c_void_p), ctypes.c_void_p(lat),
                    bp_s.ctypes.data_as(ctypes.c_void_p), bt_s.ctypes.data_as(ctypes.c_void_p),
                    12, P31_N_OR,
                )
        else:
            for frac, n_st in cool_stages:
                bp_s = P31_BETA_BULK + frac * np.maximum(bpar - P31_BETA_BULK, 0.0)
                bt_s = P31_BETA_BULK + frac * np.maximum(bperp - P31_BETA_BULK, 0.0)
                lib.sweep_u1_5d(
                    u_arr.ctypes.data_as(ctypes.c_void_p), ctypes.c_void_p(lat),
                    bp_s.ctypes.data_as(ctypes.c_void_p), bt_s.ctypes.data_as(ctypes.c_void_p),
                    n_st, P31_N_OR,
                )

    lib.sweep_u1_5d(
        u_arr.ctypes.data_as(ctypes.c_void_p), ctypes.c_void_p(lat),
        bpar.ctypes.data_as(ctypes.c_void_p), bperp.ctypes.data_as(ctypes.c_void_p),
        n_therm, P31_N_OR,
    )
    lib.lat_reset_flux_counts(ctypes.c_void_p(lat))

    chi_h = np.zeros((n_meas, 24), dtype=np.float64)
    wl_h = np.zeros((n_meas, 48), dtype=np.float64)
    km_h = np.zeros((n_meas, 25), dtype=np.float64)
    pp_h = np.zeros((n_meas, lw), dtype=np.float64)
    pt_h = np.zeros((n_meas, lw), dtype=np.float64)
    mp_h = np.zeros((n_meas, lw), dtype=np.float64)
    mt_h = np.zeros((n_meas, lw), dtype=np.float64)

    pp_b = np.zeros(lw, dtype=np.float64)
    pt_b = np.zeros(lw, dtype=np.float64)
    mp_b = np.zeros(lw, dtype=np.float64)
    mt_b = np.zeros(lw, dtype=np.float64)
    ch_b = np.zeros(24, dtype=np.float64)
    wl_b = np.zeros(48, dtype=np.float64)
    km_b = np.zeros(25, dtype=np.float64)

    for im in range(n_meas):
        lib.sweep_u1_5d(
            u_arr.ctypes.data_as(ctypes.c_void_p), ctypes.c_void_p(lat),
            bpar.ctypes.data_as(ctypes.c_void_p), bperp.ctypes.data_as(ctypes.c_void_p),
            1, P31_N_OR,
        )
        lib.measure_full(
            u_arr.ctypes.data_as(ctypes.c_void_p), ctypes.c_void_p(lat),
            bpar.ctypes.data_as(ctypes.c_void_p),
            i0, i1, w_mid, w_edge, w_bulk,
            pp_b.ctypes.data_as(ctypes.c_void_p), pt_b.ctypes.data_as(ctypes.c_void_p),
            mp_b.ctypes.data_as(ctypes.c_void_p), mt_b.ctypes.data_as(ctypes.c_void_p),
            ch_b.ctypes.data_as(ctypes.c_void_p), wl_b.ctypes.data_as(ctypes.c_void_p),
            km_b.ctypes.data_as(ctypes.c_void_p),
        )
        chi_h[im] = ch_b
        wl_h[im] = wl_b
        km_h[im] = km_b
        pp_h[im] = pp_b
        pt_h[im] = pt_b
        mp_h[im] = mp_b
        mt_h[im] = mt_b

    acc_flux_buf = (ctypes.c_int * 3)()
    lib.lat_get_flux_counts(ctypes.c_void_p(lat), acc_flux_buf)
    flux_acc = [int(acc_flux_buf[0]), int(acc_flux_buf[1]), int(acc_flux_buf[2])]
    lib.lat_free(ctypes.c_void_p(lat))

    b_ctot = _block_means(chi_h[:, 0])
    b_co1 = _block_means(chi_h[:, 1])
    b_co11 = _block_means(chi_h[:, 2])
    b_co2 = _block_means(chi_h[:, 3])
    b_mpm = _block_means(mp_h[:, w_mid])
    b_sw0 = _block_means(chi_h[:, 12])

    c_tot_m, c_tot_se = _jackknife_from_blocks(b_ctot)
    co1_m, co1_se = _jackknife_from_blocks(b_co1)
    _, co1_se_b5 = _jackknife_mean_se(chi_h[:, 1], n_blocks=5)
    se_ratio_b5_b10 = float(co1_se_b5 / co1_se) if co1_se > 1.0e-15 else 1.0

    co11_m, co11_se = _jackknife_from_blocks(b_co11)
    co2_m, co2_se = _jackknife_from_blocks(b_co2)
    cd_m, cd_se = _jackknife_mean_se(chi_h[:, 4])
    ci_m, ci_se = _jackknife_mean_se(chi_h[:, 5])

    c_slab_m, c_slab_se = _jackknife_mean_se(chi_h[:, 6])
    cs_o1_m, cs_o1_se = _jackknife_mean_se(chi_h[:, 7])
    cs_o11_m, cs_o11_se = _jackknife_mean_se(chi_h[:, 8])
    cs_o2_m, cs_o2_se = _jackknife_mean_se(chi_h[:, 9])
    cs_i1_m, cs_i1_se = _jackknife_mean_se(chi_h[:, 10])

    dip_ok, dip_m, dip_se = _jackknife_ratio_se(chi_h[:, 4], chi_h[:, 1])
    loo_co1 = (float(b_co1.sum()) - b_co1) / float(P31_N_BLOCKS - 1)
    dip_resolved = bool(
        dip_ok
        and abs(co1_m) > 3.0 * co1_se
        and ((co1_m > 0.0 and bool(np.all(loo_co1 > 0.0))) or (co1_m < 0.0 and bool(np.all(loo_co1 < 0.0))))
    )

    n_lay = i1 - i0
    n_kk_active = min(max(n_lay - 1, 0), 5)
    p0_hat2 = (2.0 * math.sin(math.pi / float(l4))) ** 2
    kk_modes: List[Dict[str, Any]] = []
    for ir in range(5):
        if ir < n_kk_active:
            ko_m, ko_se = _jackknife_mean_se(chi_h[:, 14 + ir])
            ki_m, ki_se = _jackknife_mean_se(chi_h[:, 19 + ir])
            rok, rm, rse = _jackknife_ratio_se(chi_h[:, 19 + ir], chi_h[:, 14 + ir])
            if rok and rm is not None and 0.0 < rm < 0.99:
                mkk_ok = True
                mkk_val: Optional[float] = float(math.sqrt(p0_hat2 * rm / (1.0 - rm)))
            else:
                mkk_ok = False
                mkk_val = None
            kk_modes.append({
                "r": ir + 1,
                "active": True,
                "chi_out1": float(ko_m),
                "chi_out1_se": float(ko_se),
                "chi_in1": float(ki_m),
                "chi_in1_se": float(ki_se),
                "ratio_valid": bool(rok),
                "ratio": rm,
                "ratio_se": rse,
                "m_kk_valid": bool(mkk_ok),
                "m_kk_mc": mkk_val,
            })
        else:
            kk_modes.append({
                "r": ir + 1,
                "active": False,
                "chi_out1": 0.0,
                "chi_out1_se": 0.0,
                "chi_in1": 0.0,
                "chi_in1_se": 0.0,
                "ratio_valid": False,
                "ratio": None,
                "ratio_se": None,
                "m_kk_valid": False,
                "m_kk_mc": None,
            })

    # Full symmetric n_kk_active x n_kk_active excited Neumann-complement in-plane susceptibility matrix
    km_full = km_h.mean(axis=0).reshape(5, 5)
    km_sym = 0.5 * (km_full + km_full.T)
    kk_mat_5x5 = [[float(km_sym[ir, jr]) for jr in range(5)] for ir in range(5)]
    if n_kk_active > 0:
        act_eigs = [float(ev) for ev in np.linalg.eigvalsh(km_sym[:n_kk_active, :n_kk_active])]
        eig_min_v: Optional[float] = float(act_eigs[0])
        bs = n_meas // P31_N_BLOCKS
        km_blocks = km_h[: P31_N_BLOCKS * bs].reshape(P31_N_BLOCKS, bs, 5, 5).mean(axis=1)
        km_bsum = km_blocks.sum(axis=0)
        loo_emin: List[float] = []
        for ib in range(P31_N_BLOCKS):
            ml = (km_bsum - km_blocks[ib]) / float(P31_N_BLOCKS - 1)
            ml = 0.5 * (ml + ml.T)
            loo_emin.append(float(np.linalg.eigvalsh(ml[:n_kk_active, :n_kk_active])[0]))
        arr_em = np.array(loo_emin, dtype=np.float64)
        eig_min_se: Optional[float] = float(math.sqrt(max(float((P31_N_BLOCKS - 1) / float(P31_N_BLOCKS) * np.sum((arr_em - float(arr_em.mean())) ** 2)), 0.0)))
    else:
        act_eigs = []
        eig_min_v = None
        eig_min_se = None

    pp_mid_m, pp_mid_se = _jackknife_mean_se(pp_h[:, w_mid])
    pt_mid_m, pt_mid_se = _jackknife_mean_se(pt_h[:, w_mid]) if lw > 1 else (0.0, 0.0)
    mp_mid_m, mp_mid_se = _jackknife_from_blocks(b_mpm)
    mp_edge_m, mp_edge_se = _jackknife_mean_se(mp_h[:, w_edge])
    mp_bulk_m, mp_bulk_se = _jackknife_mean_se(mp_h[:, w_bulk])
    mt_mid_m, mt_mid_se = _jackknife_mean_se(mt_h[:, w_mid]) if lw > 1 else (0.0, 0.0)

    wl_reshaped = wl_h.reshape(n_meas, 3, 4, 4)
    wlm = wl_reshaped.mean(axis=0)
    w_mid_4x4 = [[float(wlm[0, r, t]) for t in range(4)] for r in range(4)]
    w_edge_4x4 = [[float(wlm[1, r, t]) for t in range(4)] for r in range(4)]
    w_bulk_4x4 = [[float(wlm[2, r, t]) for t in range(4)] for r in range(4)]

    c2m_ok, c2m_v, c2m_se = _creutz_jackknife(wl_reshaped[:, 0], 2)
    c3m_ok, c3m_v, c3m_se = _creutz_jackknife(wl_reshaped[:, 0], 3)
    c2e_ok, c2e_v = _creutz_from_w4x4(w_edge_4x4, 2)
    c3e_ok, c3e_v = _creutz_from_w4x4(w_edge_4x4, 3)
    c2b_ok, c2b_v = _creutz_from_w4x4(w_bulk_4x4, 2)

    exp_ratio_ok = mp_mid_m > 1.0e-12
    exp_ratio_val: Optional[float] = float(mp_bulk_m / mp_mid_m) if exp_ratio_ok else None

    out: Dict[str, Any] = {
        "l4": int(l4),
        "lw": int(lw),
        "n_lay": int(n_lay),
        "init_mode": str(init_mode),
        "seed": int(seed),
        "n_therm": int(n_therm),
        "n_meas": int(n_meas),
        "sum_beta_par_excess": float(np.sum(bpar - P31_BETA_BULK)) if lw > 1 else float(bpar[0]),
        "sum_beta_perp_excess": float(np.sum(bperp - P31_BETA_BULK)) if lw > 1 else 0.0,
        "flux_move_accept_counts": flux_acc,
        "c_tot": float(c_tot_m),
        "c_tot_se": float(c_tot_se),
        "chi_out1": float(co1_m),
        "chi_out1_se": float(co1_se),
        "chi_out1_se_ratio_b5_b10": float(se_ratio_b5_b10),
        "chi_out11": float(co11_m),
        "chi_out11_se": float(co11_se),
        "chi_out2": float(co2_m),
        "chi_out2_se": float(co2_se),
        "chi_diag": float(cd_m),
        "chi_diag_se": float(cd_se),
        "chi_in1": float(ci_m),
        "chi_in1_se": float(ci_se),
        "c_slab": float(c_slab_m),
        "c_slab_se": float(c_slab_se),
        "chi_slab_out1": float(cs_o1_m),
        "chi_slab_out1_se": float(cs_o1_se),
        "chi_slab_out11": float(cs_o11_m),
        "chi_slab_out11_se": float(cs_o11_se),
        "chi_slab_out2": float(cs_o2_m),
        "chi_slab_out2_se": float(cs_o2_se),
        "chi_slab_in1": float(cs_i1_m),
        "chi_slab_in1_se": float(cs_i1_se),
        "dipole_ratio_valid": bool(dip_ok),
        "dipole_ratio_resolved": bool(dip_resolved),
        "dipole_ratio": dip_m,
        "dipole_ratio_se": dip_se,
        "kk_modes": kk_modes,
        "kk_mat_in_5x5": kk_mat_5x5,
        "kk_mat_in_active_eigs": act_eigs,
        "kk_mat_in_eig_min": eig_min_v,
        "kk_mat_in_eig_min_se": eig_min_se,
        "inv_alpha_mc": float(4.0 * math.pi * co1_m),
        "inv_alpha_mc_se": float(4.0 * math.pi * co1_se),
        "inv_alpha_slab_mc": float(4.0 * math.pi * cs_o1_m),
        "inv_alpha_slab_mc_se": float(4.0 * math.pi * cs_o1_se),
        "plaq_par_mid": float(pp_mid_m),
        "plaq_par_mid_se": float(pp_mid_se),
        "plaq_perp_mid": float(pt_mid_m),
        "plaq_perp_mid_se": float(pt_mid_se),
        "mon_par_mid": float(mp_mid_m),
        "mon_par_mid_se": float(mp_mid_se),
        "mon_par_edge": float(mp_edge_m),
        "mon_par_edge_se": float(mp_edge_se),
        "mon_par_bulk": float(mp_bulk_m),
        "mon_par_bulk_se": float(mp_bulk_se),
        "mon_expulsion_valid": bool(exp_ratio_ok),
        "mon_expulsion_ratio": exp_ratio_val,
        "mon_perp_mid": float(mt_mid_m),
        "mon_perp_mid_se": float(mt_mid_se),
        "max_abs_winding_mean": float(chi_h[:, 11].mean()),
        "signed_winding_p0_mid_mean": float(b_sw0.mean()),
        "frac_nonzero_winding_sweeps": float(chi_h[:, 13].mean()),
        "block_chi_out1": [float(x) for x in b_co1],
        "block_chi_out11": [float(x) for x in b_co11],
        "block_chi_out2": [float(x) for x in b_co2],
        "block_c_tot": [float(x) for x in b_ctot],
        "block_mon_par_mid": [float(x) for x in b_mpm],
        "block_signed_winding_p0_mid": [float(x) for x in b_sw0],
        "wloop_mid_4x4": w_mid_4x4,
        "wloop_edge_4x4": w_edge_4x4,
        "wloop_bulk_4x4": w_bulk_4x4,
        "creutz2_mid_valid": bool(c2m_ok),
        "creutz2_mid": c2m_v,
        "creutz2_mid_se": c2m_se,
        "creutz3_mid_valid": bool(c3m_ok),
        "creutz3_mid": c3m_v,
        "creutz3_mid_se": c3m_se,
        "creutz2_edge_valid": bool(c2e_ok),
        "creutz2_edge": c2e_v,
        "creutz3_edge_valid": bool(c3e_ok),
        "creutz3_edge": c3e_v,
        "creutz2_bulk_valid": bool(c2b_ok),
        "creutz2_bulk": c2b_v,
    }
    if record_profiles:
        out["mon_par_profile"] = [float(x) for x in mp_h.mean(axis=0)]
        out["plaq_par_profile"] = [float(x) for x in pp_h.mean(axis=0)]
    return out


# =============================================================================
# MODULE P31A: SYMPY WARD IDENTITIES, FULL 6-MODE NEUMANN SPECTRUM, & 4D CALIBS
# =============================================================================

def _verify_sympy_p31a() -> Dict[str, bool]:
    # 1. Exact 2D periodic-torus character-expansion truncation identity for M = 1, 2, 3
    #    and exponential decay of leading r = I_1/I_0 < 1 term as A -> oo
    A_s, phi_s, r_s = sp.symbols("A_s phi_s r_s", positive=True)
    I0_s, I1_s, I2_s, I3_s = sp.symbols("I0_s I1_s I2_s I3_s", positive=True)
    ok_2d_all = True
    Is = [I0_s, I1_s, I2_s, I3_s]
    for m_trunc in (1, 2, 3):
        z_m = I0_s ** A_s + 2 * sum((Is[n] ** A_s) * sp.cos(n * A_s * phi_s) for n in range(1, m_trunc + 1))
        ups_m = sp.simplify(-(1 / A_s) * sp.diff(sp.log(z_m), phi_s, 2).subs(phi_s, 0))
        num_m = 2 * A_s * sum((n ** 2) * (Is[n] ** A_s) for n in range(1, m_trunc + 1))
        den_m = I0_s ** A_s + 2 * sum((Is[n] ** A_s) for n in range(1, m_trunc + 1))
        if sp.simplify(ups_m - num_m / den_m) != 0:
            ok_2d_all = False
    # Leading exponential suppression for 0 < r < 1 (verified at symbolic r = exp(-c), c > 0)
    c_s = sp.symbols("c_s", positive=True)
    if sp.limit(2 * A_s * sp.exp(-c_s * A_s), A_s, sp.oo) != 0:
        ok_2d_all = False

    # 2. Separated exact compact-model Ward shift invariance vs. Gaussian dipole = 1/2 benchmark
    #    (a) Exact shift invariance: for a uniform-in-w link shift U_1(x,w) -> U_1(x,w) + eps * f(x_0),
    #        plaquette theta_01(x,w) shifts by eps*(f(x_0+1) - f(x_0)), so an in-plane Fourier twist
    #        with p = (p_0, 0, 0, 0) is a pure gauge change of variables on periodic T^4 => chi_even(p_in) == 0!
    eps_s, u0, u1_0, u1_p0, u0_p1, f0, fp0 = sp.symbols("eps_s u0 u1_0 u1_p0 u0_p1 f0 fp0", real=True)
    th_orig = u0 + u1_p0 - u0_p1 - u1_0
    th_shift = u0 + (u1_p0 + eps_s * fp0) - u0_p1 - (u1_0 + eps_s * f0)
    # Absorbing source delta_th = -eps*(fp0 - f0) leaves shifted plaquette IDENTICALLY equal to th_orig
    ward_shift_exact = sp.simplify((th_shift - eps_s * (fp0 - f0)) - th_orig) == 0
    #    (b) Gaussian 4D field-strength benchmark: chi_01(p0, p2) = (1/e^2)(p2^2 + m^2)/(p0^2 + p2^2 + m^2)
    p0, p2, m_s, e2_s = sp.symbols("p0 p2 m_s e2_s", positive=True)
    f01_sq = (p0 ** 2) * e2_s / (p0 ** 2 + p2 ** 2 + m_s ** 2)
    chi_4d = sp.simplify(1 / e2_s - f01_sq / (e2_s ** 2))
    chi_m0 = sp.simplify(chi_4d.subs(m_s, 0))
    dipole_m0 = sp.simplify(chi_m0.subs(p2, p0) / sp.limit(chi_m0, p0, 0))
    sympy_4d_ward_dipole = bool(
        ward_shift_exact
        and sp.simplify(chi_4d - (p2 ** 2 + m_s ** 2) / (e2_s * (p0 ** 2 + p2 ** 2 + m_s ** 2))) == 0
        and sp.limit(chi_m0, p2, 0) == 0
        and sp.simplify(sp.limit(chi_m0, p0, 0) - 1 / e2_s) == 0
        and sp.simplify(dipole_m0 - sp.Rational(1, 2)) == 0
    )

    # 3. Exact 2-layer quadratic slab even/odd in-plane susceptibility at fixed p0 > 0
    bp_s, bt_s, ph_s = sp.symbols("bp_s bt_s ph_s", positive=True)
    A0, A1 = sp.symbols("A0 A1", real=True)
    S_ev = sp.Rational(1, 2) * bp_s * ((p0 * A0 + ph_s) ** 2 + (p0 * A1 + ph_s) ** 2) + sp.Rational(1, 2) * bt_s * ((A1 - A0) ** 2)
    S_od = sp.Rational(1, 2) * bp_s * ((p0 * A0 - ph_s) ** 2 + (p0 * A1 + ph_s) ** 2) + sp.Rational(1, 2) * bt_s * ((A1 - A0) ** 2)
    sol_ev = sp.solve([sp.diff(S_ev, A0), sp.diff(S_ev, A1)], [A0, A1])
    sol_od = sp.solve([sp.diff(S_od, A0), sp.diff(S_od, A1)], [A0, A1])
    chi_ev_in = sp.simplify(sp.diff(S_ev.subs(sol_ev), ph_s, 2))
    chi_od_in = sp.simplify(sp.diff(S_od.subs(sol_od), ph_s, 2))
    mkk2_2l = 2 * bt_s / bp_s
    sympy_2layer_quad = bool(
        chi_ev_in == 0
        and sp.simplify(chi_od_in - (2 * bp_s) * mkk2_2l / (p0 ** 2 + mkk2_2l)) == 0
        and sp.limit(chi_od_in, bt_s, 0) == 0
    )

    # 4. Complete 6-mode discrete Neumann transverse Laplacian eigendecomposition L_6 P = P Lambda, P^T P = 6 I_6
    L6 = sp.zeros(6, 6)
    for k in range(6):
        if k > 0:
            L6[k, k] += 1
            L6[k, k - 1] = -1
        if k < 5:
            L6[k, k] += 1
            L6[k, k + 1] = -1
    P6 = sp.zeros(6, 6)
    Lam6 = sp.zeros(6, 6)
    for r in range(6):
        Lam6[r, r] = sp.simplify(4 * (sp.sin(sp.pi * r / 12) ** 2))
        for k in range(6):
            P6[k, r] = sp.Integer(1) if r == 0 else sp.sqrt(2) * sp.cos(sp.pi * r * (sp.Rational(k) + sp.Rational(1, 2)) / 6)
    eig_err = sp.simplify(L6 * P6 - P6 * Lam6)
    orth_err = sp.simplify(P6.T * P6 - 6 * sp.eye(6))
    sympy_neumann_full = bool(
        all(eig_err[i, j] == 0 for i in range(6) for j in range(6))
        and all(orth_err[i, j] == 0 for i in range(6) for j in range(6))
        and sp.simplify(Lam6[1, 1] - (2 - sp.sqrt(3))) == 0
    )

    return {
        "sympy_2d_character_truncation_exact": bool(ok_2d_all),
        "sympy_4d_ward_shift_and_gaussian_dipole_exact": sympy_4d_ward_dipole,
        "sympy_2layer_quadratic_even_odd_exact": sympy_2layer_quad,
        "sympy_neumann_n6_full_6mode_spectrum_exact": sympy_neumann_full,
    }


def _compute_p31a(lib: ctypes.CDLL) -> Dict[str, Any]:
    sym = _verify_sympy_p31a()

    # Exact von Mises verification across BOTH small-kappa rejection (1e-8, 1e-4) AND Best-Fisher (0.5, 2.0, 10.0)
    vm_rows: Dict[str, Any] = {}
    for tag, kap, seed in (
        ("kap_1e_8", 1.0e-8, 11001),
        ("kap_1e_4", 1.0e-4, 11002),
        ("kap_0p5", 0.5, 11003),
        ("kap_2p0", 2.0, 11004),
        ("kap_10p0", 10.0, 11005),
    ):
        m_c, se_c = ctypes.c_double(), ctypes.c_double()
        lib.verify_von_mises(ctypes.c_uint64(seed), ctypes.c_double(kap), ctypes.c_int(500000), ctypes.byref(m_c), ctypes.byref(se_c))
        exact = float(spsp.i1e(kap) / spsp.i0e(kap))
        z_sc = abs(m_c.value - exact) / max(se_c.value, 1.0e-15)
        vm_rows[tag] = {
            "kappa": float(kap),
            "n_samples": 500000,
            "sim_mean_cos": float(m_c.value),
            "sim_se": float(se_c.value),
            "exact_i1_over_i0": exact,
            "z_score": float(z_sc),
        }

    # Exact topological flux-shift detailed-balance verification (all 3 moves vs full 5D action)
    bp_v, bt_v, _, _, _, _, _ = _sharp_profile(16, 6, P31_BETA_QED, P31_BETA_BULK)
    ds_err_c, ds_n_c = ctypes.c_double(), ctypes.c_int()
    lib.verify_flux_moves_ds(
        ctypes.c_uint64(11099), ctypes.c_int(4), ctypes.c_int(16),
        bp_v.ctypes.data_as(ctypes.c_void_p), bt_v.ctypes.data_as(ctypes.c_void_p),
        ctypes.byref(ds_err_c), ctypes.byref(ds_n_c),
    )
    flux_db_check = {
        "n_moves_checked": int(ds_n_c.value),
        "max_abs_ds_error": float(ds_err_c.value),
    }

    # Pure 4D compact U(1) MC calibrations (L4 = 6, Lw = 1): Coulomb (1.15) PASS vs Confined (0.85) MUST-FAIL
    bp_c, bt_c, i0_c, i1_c, wm_c, we_c, wb_c = _sharp_profile(1, 1, 1.15, 1.15)
    c4_cold = _run_mc_chain(lib, 6, 1, bp_c, bt_c, i0_c, i1_c, wm_c, we_c, wb_c, "cold", 21001, 140, 200)
    c4_hot = _run_mc_chain(lib, 6, 1, bp_c, bt_c, i0_c, i1_c, wm_c, we_c, wb_c, "hot_direct", 21002, 140, 200)

    bp_f, bt_f, i0_f, i1_f, wm_f, we_f, wb_f = _sharp_profile(1, 1, 0.85, 0.85)
    f4_cold = _run_mc_chain(lib, 6, 1, bp_f, bt_f, i0_f, i1_f, wm_f, we_f, wb_f, "cold", 21003, 140, 200)
    f4_hot = _run_mc_chain(lib, 6, 1, bp_f, bt_f, i0_f, i1_f, wm_f, we_f, wb_f, "hot_direct", 21004, 140, 200)

    return {
        "c_kernel_sha256": compute_c_kernel_sha256(),
        "sympy_ward_and_kk_identities": sym,
        "von_mises_calibration": vm_rows,
        "flux_moves_detailed_balance_check": flux_db_check,
        "cal_4d_coulomb_b1p15_cold": c4_cold,
        "cal_4d_coulomb_b1p15_hot": c4_hot,
        "cal_4d_confined_b0p85_cold_mustfail": f4_cold,
        "cal_4d_confined_b0p85_hot_mustfail": f4_hot,
    }


# =============================================================================
# MODULE P31B: PHASE DIAGRAM, MATCHED SHARP vs SMOOTH WALLS, & DECOUPLING
# =============================================================================

def _compute_p31b(lib: ctypes.CDLL) -> Dict[str, Any]:
    lw = P31_LW_SLAB

    # 0. Pure confining bulk background control (L4 = 6, Lw = 16, uniform beta = 0.40, NO slab)
    bp_bk, bt_bk, i0_b, i1_b, wm_b, we_b, wb_b = _sharp_profile(lw, 0, P31_BETA_BULK, P31_BETA_BULK)
    bulk_l6 = _run_mc_chain(lib, 6, lw, bp_bk, bt_bk, i0_b, i1_b, wm_b, we_b, wb_b, "cold", 30001, 140, 200)

    # 1. Embedded sharp-wall slab phase scan (L4 = 6, Lw = 16, beta_bulk = 0.40)
    scan_specs = [
        ("n6_b0p70_confined_mustfail", 6, 0.70, "hot_direct", 31000, False),
        ("n6_b0p85_dim_crossover", 6, 0.85, "hot_direct", 32000, False),
        ("n2_b1p02_thin_check", 2, 1.02, "hot_cooled", 33000, False),
        ("n6_b1p02_qed_sharp", 6, P31_BETA_QED, "hot_cooled", 34000, True),
        ("n7_b1p02_qed_sharp", 7, P31_BETA_QED, "hot_cooled", 35000, False),
        ("n9_b1p10_ew_sharp", 9, P31_BETA_EW, "hot_cooled", 36000, False),
        ("n10_b1p10_ew_sharp", 10, P31_BETA_EW, None, 37000, False),
    ]
    phase_scan: Dict[str, Any] = {}
    for name, nlay, b_in, hot_mode, seed_base, rec_p in scan_specs:
        bp, bt, i0, i1, wm, we, wb = _sharp_profile(lw, nlay, b_in, P31_BETA_BULK)
        entry: Dict[str, Any] = {
            "n_lay": int(nlay),
            "beta_in": float(b_in),
            "cold": _run_mc_chain(lib, 6, lw, bp, bt, i0, i1, wm, we, wb, "cold", seed_base + 1, 140, 200, record_profiles=rec_p),
        }
        if hot_mode is not None:
            entry["hot"] = _run_mc_chain(lib, 6, lw, bp, bt, i0, i1, wm, we, wb, hot_mode, seed_base + 2, 140, 200, record_profiles=rec_p)
        phase_scan[name] = entry

    # 2. Matched-Budget Sharp vs. Graded Wall Comparison (N = 6, beta_in = 1.02, Lw = 16, hot_cooled, full profiles)
    #    BOTH sum(bpar - 0.40) == 3.720000 AND sum(bperp - 0.40) == 3.100000 matched to machine precision!
    walls: Dict[str, Any] = {}
    bp_sh, bt_sh, i0_s, i1_s, wm_s, we_s, wb_s = _sharp_profile(lw, 6, P31_BETA_QED, P31_BETA_BULK)
    walls["sharp_step_hot"] = _run_mc_chain(lib, 6, lw, bp_sh, bt_sh, i0_s, i1_s, wm_s, we_s, wb_s, "hot_cooled", 41001, 140, 200, record_profiles=True)
    for tag, dw, seed in (("smooth_dw0p8_hot", 0.8, 41002), ("smooth_dw1p5_hot", 1.5, 41003), ("smooth_dw2p0_hot", 2.0, 41004)):
        bp_sm, bt_sm, i0_m, i1_m, wm_m, we_m, wb_m = _smooth_profile(lw, 6, P31_BETA_QED, P31_BETA_BULK, dw)
        walls[tag] = _run_mc_chain(lib, 6, lw, bp_sm, bt_sm, i0_m, i1_m, wm_m, we_m, wb_m, "hot_cooled", seed, 140, 200, record_profiles=True)

    # 3. Anisotropic Stretch (near-local sig=0.05 + secant sig=0.25) & Interlayer Decoupling Diagnostic (sig=2.50)
    delam: Dict[str, Any] = {}
    for tag, sig, seed, imode, nm in (
        ("sig_0p00_cold", 0.00, 51001, "cold", 200),
        ("sig_0p05_cold", 0.05, 51002, "cold", 200),
        ("sig_0p25_cold", 0.25, 51003, "cold", 200),
        ("sig_0p75_cold", 0.75, 51004, "cold", 200),
        ("sig_1p50_cold", 1.50, 51005, "cold", 200),
        ("sig_2p50_cold_decoupled_mustfail", 2.50, 51006, "cold", 400),
        ("sig_2p50_hot_cooled_decoupled_mustfail", 2.50, 51007, "hot_cooled", 400),
    ):
        bp_d, bt_d, i0_d, i1_d, wm_d, we_d, wb_d = _sharp_profile(lw, 6, P31_BETA_QED, P31_BETA_BULK, sig=sig)
        delam[tag] = _run_mc_chain(lib, 6, lw, bp_d, bt_d, i0_d, i1_d, wm_d, we_d, wb_d, imode, seed, 140, nm)

    ia0 = delam["sig_0p00_cold"]["inv_alpha_mc"]
    ia05 = delam["sig_0p05_cold"]["inv_alpha_mc"]
    ia25 = delam["sig_0p25_cold"]["inv_alpha_mc"]
    dln_005 = math.log(ia05 / ia0) / 0.05
    dln_025 = math.log(ia25 / ia0) / 0.25
    ir0 = _run_qed_rg_downward(ia0, P31_LAM_GRAIN_GEV)
    ir05 = _run_qed_rg_downward(ia05, P31_LAM_GRAIN_GEV / 1.05)
    ir25 = _run_qed_rg_downward(ia25, P31_LAM_GRAIN_GEV / 1.25)
    ba_005 = -(math.log(ir05 / ir0) / math.log(1.05))
    ba_025 = -(math.log(ir25 / ir0) / math.log(1.25))

    return {
        "pure_bulk_control_l6": bulk_l6,
        "embedded_phase_scan": phase_scan,
        "sharp_vs_smooth_walls": walls,
        "stretch_and_interlayer_decoupling": delam,
        "stretch_summary": {
            "dln_inv_alpha_mc_secant_0_to_0p05": float(dln_005),
            "dln_inv_alpha_mc_secant_0_to_0p25": float(dln_025),
            "inv_alpha_ir_sig0": float(ir0),
            "inv_alpha_ir_sig0p05": float(ir05),
            "inv_alpha_ir_sig0p25": float(ir25),
            "beta_alpha_mc_secant_0_to_0p05": float(ba_005),
            "beta_alpha_mc_secant_0_to_0p25": float(ba_025),
        },
    }


# =============================================================================
# MODULE P31C: MULTI-SIZE & FIXED-VOLUME MULTI-MOMENTUM FSS, BULK CONTROL, SCORECARD
# =============================================================================

def _fit_inv_chi_wls(p_hat2_list: List[float], chi_list: List[float], se_list: List[float]) -> Dict[str, float]:
    """
    Weighted linear least-squares fit of 1 / chi(p) = a + b * (1 / p_hat^2),
    plus exact 3-point sensitivity to an analytic lattice-dispersion term c * p_hat^2.
    Reports stiffness amplitude 1/a, conditional M_d^2 = b/a, WLS chi^2 / dof,
    and nominal Gaussian clamped upper value max(0, M_d^2) + 1.96 * SE (conditional
    on the supplied block-jackknife errors and 2-parameter lattice-scale fit form).
    """
    p2 = np.array(p_hat2_list, dtype=np.float64)
    x = 1.0 / p2
    y = np.array([1.0 / c for c in chi_list], dtype=np.float64)
    sy = np.array([se / (c * c) for c, se in zip(chi_list, se_list)], dtype=np.float64)
    w = 1.0 / np.maximum(sy * sy, 1.0e-30)
    s0 = float(np.sum(w))
    sx = float(np.sum(w * x))
    sy_s = float(np.sum(w * y))
    sxx = float(np.sum(w * x * x))
    sxy = float(np.sum(w * x * y))
    det = s0 * sxx - sx * sx
    a = (sxx * sy_s - sx * sxy) / det
    b = (s0 * sxy - sx * sy_s) / det
    se_a = math.sqrt(max(sxx / det, 0.0))
    se_b = math.sqrt(max(s0 / det, 0.0))
    cov_ab = -sx / det
    chi2 = float(np.sum(w * ((y - (a + b * x)) ** 2)))
    dof = len(p_hat2_list) - 2

    amp = 1.0 / a
    amp_se = se_a / (a * a)
    md2 = b / a
    var_md2 = (se_b / a) ** 2 + ((b * se_a) / (a * a)) ** 2 - 2.0 * b * cov_ab / (a ** 3)
    md2_se = math.sqrt(max(var_md2, 0.0))
    md2_upper = max(0.0, md2) + 1.96 * md2_se

    # Exact 3-parameter sensitivity (a + b/p^2 + c*p^2, dof=0) for honest lattice-systematics check
    M = np.column_stack([np.ones_like(x), x, p2])
    coef3 = np.linalg.solve(M, y)
    cov3 = np.linalg.inv(M) @ np.diag(sy * sy) @ np.linalg.inv(M).T
    a3, b3 = float(coef3[0]), float(coef3[1])
    md2_cp2 = b3 / a3
    var_md2_cp2 = (
        float(cov3[1, 1]) / (a3 * a3)
        + (b3 * b3 * float(cov3[0, 0])) / (a3 ** 4)
        - 2.0 * b3 * float(cov3[0, 1]) / (a3 ** 3)
    )
    md2_cp2_se = math.sqrt(max(var_md2_cp2, 0.0))

    return {
        "se_method": "diagonal_wls",
        "stiffness_amp_fit": float(amp),
        "stiffness_amp_se": float(amp_se),
        "inv_alpha_amp_fit": float(4.0 * math.pi * amp),
        "inv_alpha_amp_se": float(4.0 * math.pi * amp_se),
        "m_d2_fit": float(md2),
        "m_d2_se": float(md2_se),
        "chi2": float(chi2),
        "dof": int(dof),
        "m_d2_upper_95_nominal": float(md2_upper),
        "m_d_upper_95_nominal": float(math.sqrt(md2_upper)),
        "m_d2_with_cp2_sensitivity": float(md2_cp2),
        "m_d2_with_cp2_se": float(md2_cp2_se),
    }


def _fit_inv_chi_joint_jackknife(p_hat2_list: List[float], block_lists: List[List[float]]) -> Dict[str, Any]:
    """
    Fixed-volume multi-momentum fit with CORRELATED joint delete-1-block jackknife SEs
    computed from the shared 10-block momentum histories (accounting for all cross-momentum
    covariances from measuring p_out1, p_out11, p_out2 on the same configurations).
    """
    p2 = np.array(p_hat2_list, dtype=np.float64)
    x = 1.0 / p2
    blocks = np.array(block_lists, dtype=np.float64)  # shape (3, 10)
    nb = blocks.shape[1]
    means = blocks.mean(axis=1)
    loo_c = (blocks.sum(axis=1, keepdims=True) - blocks) / float(nb - 1)
    ses = np.sqrt(np.maximum((nb - 1) / float(nb) * np.sum((loo_c - means[:, None]) ** 2, axis=1), 0.0))

    # Fixed inverse-variance weights (using full-sample marginal variances)
    y_full = 1.0 / means
    sy = ses / (means * means)
    w = 1.0 / np.maximum(sy * sy, 1.0e-30)

    def _solve_2p(y_v: np.ndarray) -> Tuple[float, float, float]:
        s0 = float(np.sum(w))
        sx = float(np.sum(w * x))
        sy_s = float(np.sum(w * y_v))
        sxx = float(np.sum(w * x * x))
        sxy = float(np.sum(w * x * y_v))
        det = s0 * sxx - sx * sx
        a_v = (sxx * sy_s - sx * sxy) / det
        b_v = (s0 * sxy - sx * sy_s) / det
        return 1.0 / a_v, b_v / a_v, float(np.sum(w * ((y_v - (a_v + b_v * x)) ** 2)))

    M3 = np.column_stack([np.ones_like(x), x, p2])

    def _solve_3p(y_v: np.ndarray) -> float:
        c3 = np.linalg.solve(M3, y_v)
        return float(c3[1] / c3[0])

    amp, md2, chi2_diag = _solve_2p(y_full)
    md2_cp2 = _solve_3p(y_full)

    loo_amp = np.empty(nb, dtype=np.float64)
    loo_md2 = np.empty(nb, dtype=np.float64)
    loo_cp2 = np.empty(nb, dtype=np.float64)
    loo_y = 1.0 / loo_c
    for ib in range(nb):
        a_i, m_i, _ = _solve_2p(loo_y[:, ib])
        loo_amp[ib] = a_i
        loo_md2[ib] = m_i
        loo_cp2[ib] = _solve_3p(loo_y[:, ib])

    def _jk_se(arr: np.ndarray) -> float:
        return float(math.sqrt(max(float((nb - 1) / float(nb) * np.sum((arr - float(arr.mean())) ** 2)), 0.0)))

    amp_se = _jk_se(loo_amp)
    md2_se = _jk_se(loo_md2)
    md2_cp2_se = _jk_se(loo_cp2)
    md2_upper = max(0.0, md2) + 1.96 * md2_se

    return {
        "se_method": "joint_block_jackknife",
        "stiffness_amp_fit": float(amp),
        "stiffness_amp_se": float(amp_se),
        "inv_alpha_amp_fit": float(4.0 * math.pi * amp),
        "inv_alpha_amp_se": float(4.0 * math.pi * amp_se),
        "m_d2_fit": float(md2),
        "m_d2_se": float(md2_se),
        "chi2": float(chi2_diag),
        "dof": int(len(p_hat2_list) - 2),
        "m_d2_upper_95_nominal": float(md2_upper),
        "m_d_upper_95_nominal": float(math.sqrt(md2_upper)),
        "m_d2_with_cp2_sensitivity": float(md2_cp2),
        "m_d2_with_cp2_se": float(md2_cp2_se),
    }


def _agree_sigma(r1: Dict[str, Any], r2: Dict[str, Any], key: str, se_key: str) -> float:
    se = math.hypot(float(r1[se_key]), float(r2[se_key]))
    return abs(float(r1[key]) - float(r2[key])) / max(se, 1.0e-12)


def _compute_kt3_scorecard(p31a: Dict[str, Any], p31b: Dict[str, Any], p31c: Dict[str, Any]) -> Dict[str, bool]:
    ps = p31b["embedded_phase_scan"]
    wl = p31b["sharp_vs_smooth_walls"]
    dl = p31b["stretch_and_interlayer_decoupling"]
    ss = p31b["stretch_summary"]
    fsh = p31c["fss_sharp_n6_b1p02"]
    fsm = p31c["fss_smooth_dw1p5_n6_b1p02"]
    fcf = p31c["fss_confined_n6_b0p70_mustfail"]
    bk8 = p31c["pure_bulk_control_l8"]
    fit_sh = p31c["fss_fit_sharp_n6_all16"]
    fit_sh_s = p31c["fss_fit_sharp_n6_slab_only"]
    fit_sm = p31c["fss_fit_smooth_dw1p5_n6_all16"]
    fit_fm = p31c["fixed_vol_multimom_fit_sharp_l10"]

    c_sh8 = fsh["L4_8_cold"]
    c_sh10 = fsh["L4_10_cold"]
    h_sh10 = fsh["L4_10_hot"]
    d_cold = dl["sig_2p50_cold_decoupled_mustfail"]
    d_hot = dl["sig_2p50_hot_cooled_decoupled_mustfail"]

    # Check full 5x5 excited Neumann-complement susceptibility matrix is strictly positive-definite
    # AND all 5 diagonal single-mode projections are gapped and ordered at L4 = 10
    kk10 = c_sh10["kk_modes"]
    all5_kk_gapped = all(
        m["active"] is True
        and float(m["chi_in1"]) > 3.0 * float(m["chi_in1_se"])
        and m["m_kk_valid"] is True
        and m["m_kk_mc"] is not None
        for m in kk10
    )
    all5_kk_ordered = all5_kk_gapped and all(
        float(kk10[i]["m_kk_mc"]) < float(kk10[i + 1]["m_kk_mc"]) for i in range(4)
    )
    kk_mat_posdef_l10 = bool(
        c_sh10["kk_mat_in_eig_min"] is not None
        and c_sh10["kk_mat_in_eig_min_se"] is not None
        and float(c_sh10["kk_mat_in_eig_min"]) > 10.0 * float(c_sh10["kk_mat_in_eig_min_se"])
        and float(c_sh10["kk_mat_in_eig_min"]) > 1.0
        and h_sh10["kk_mat_in_eig_min"] is not None
        and h_sh10["kk_mat_in_eig_min_se"] is not None
        and float(h_sh10["kk_mat_in_eig_min"]) > 10.0 * float(h_sh10["kk_mat_in_eig_min_se"])
        and float(h_sh10["kk_mat_in_eig_min"]) > 1.0
    )

    # Hot vs cold equilibration across ALL key observables (INCLUDING Creutz(3,3)!) at L4 = 6, 8, 10
    equil_pairs = [
        (fsh["L4_6_cold"], fsh["L4_6_hot"], 0.0),
        (fsh["L4_8_cold"], fsh["L4_8_hot"], 0.0),
        (c_sh10, h_sh10, 0.0),
        (fsm["L4_6_cold"], fsm["L4_6_hot"], 0.05),
        (fsm["L4_8_cold"], fsm["L4_8_hot"], 0.05),
    ]
    equil_ok = all(
        _agree_sigma(rc, rh, "chi_out1", "chi_out1_se") < 3.5
        and _agree_sigma(rc, rh, "c_tot", "c_tot_se") < 4.0
        and _agree_sigma(rc, rh, "mon_par_mid", "mon_par_mid_se") < 4.0
        and _agree_sigma(rc["kk_modes"][0], rh["kk_modes"][0], "chi_in1", "chi_in1_se") < 4.0
        and rc["creutz2_mid_valid"] is True and rh["creutz2_mid_valid"] is True
        and rc["creutz2_mid_se"] is not None and rh["creutz2_mid_se"] is not None
        and _agree_sigma(rc, rh, "creutz2_mid", "creutz2_mid_se") < 4.0
        and rc["creutz3_mid_valid"] is True and rh["creutz3_mid_valid"] is True
        and rc["creutz3_mid_se"] is not None and rh["creutz3_mid_se"] is not None
        and _agree_sigma(rc, rh, "creutz3_mid", "creutz3_mid_se") < 4.0
        and float(rc["frac_nonzero_winding_sweeps"]) <= w_tol
        and float(rh["frac_nonzero_winding_sweeps"]) <= w_tol
        for rc, rh, w_tol in equil_pairs
    ) and _agree_sigma(ps["n6_b0p70_confined_mustfail"]["cold"], ps["n6_b0p70_confined_mustfail"]["hot"], "mon_par_mid", "mon_par_mid_se") < 4.0

    # Two-sided 5-mode decoupling check across BOTH cold & hot_cooled at sig = 2.50
    def _all5_decoupled(rec_d: Dict[str, Any]) -> bool:
        kms = rec_d["kk_modes"]
        return (
            abs(float(kms[0]["chi_in1"])) < 3.25 * float(kms[0]["chi_in1_se"])
            and all(
                abs(float(m["chi_in1"])) < 4.0 * float(m["chi_in1_se"])
                and abs(float(m["chi_in1"])) < 0.20 * float(m["chi_out1"])
                for m in kms
            )
        )

    delam_all5_cold = _all5_decoupled(d_cold)
    delam_all5_hot = _all5_decoupled(d_hot)

    return {
        "kt3_sympy_ward_and_full_6mode_neumann_4of4": bool(all(p31a["sympy_ward_and_kk_identities"].values())),
        "kt3_4d_coulomb_vs_confined_calibration": bool(
            float(p31a["cal_4d_coulomb_b1p15_cold"]["chi_out1"]) > 0.65
            and p31a["cal_4d_coulomb_b1p15_cold"]["dipole_ratio_resolved"] is True
            and abs(float(p31a["cal_4d_coulomb_b1p15_cold"]["dipole_ratio"]) - 0.5) < 0.12
            and abs(float(p31a["cal_4d_confined_b0p85_cold_mustfail"]["chi_out1"])) < 0.08
            and float(p31a["cal_4d_confined_b0p85_cold_mustfail"]["mon_par_mid"]) > 0.18
            and p31a["cal_4d_confined_b0p85_cold_mustfail"]["creutz2_mid_valid"] is True
            and float(p31a["cal_4d_confined_b0p85_cold_mustfail"]["creutz2_mid"]) > 0.45
        ),
        "kt3_hot_cold_equilibration_l6_l8_l10_zero_trapped_flux": bool(equil_ok),
        "kt3_bulk_monopoles_expelled_over_200x_and_pure_bulk_small": bool(
            c_sh8["mon_expulsion_valid"] is True and float(c_sh8["mon_expulsion_ratio"]) > 200.0
            and c_sh10["mon_expulsion_valid"] is True and float(c_sh10["mon_expulsion_ratio"]) > 200.0
            and float(ps["n6_b0p70_confined_mustfail"]["cold"]["mon_par_mid"]) > 0.20
            and abs(float(bk8["chi_out1"])) < 0.15
        ),
        "kt3_sharp_n6_coulomb_fss_and_fixed_vol_multimom": bool(
            float(fit_sh["inv_alpha_amp_fit"]) > 45.0
            and float(fit_sh_s["inv_alpha_amp_fit"]) > 45.0
            and abs(float(fit_sh["m_d2_fit"])) <= 3.0 * float(fit_sh["m_d2_se"]) + 0.04
            and float(fit_sh["m_d2_upper_95_nominal"]) < 0.25
            and float(fit_fm["inv_alpha_amp_fit"]) > 45.0
            and float(fit_fm["m_d2_upper_95_nominal"]) < 0.25
            and c_sh8["dipole_ratio_resolved"] is True and abs(float(c_sh8["dipole_ratio"]) - 0.5) < 0.12
            and c_sh10["dipole_ratio_resolved"] is True and abs(float(c_sh10["dipole_ratio"]) - 0.5) < 0.15
            and c_sh8["creutz2_mid_valid"] is True and c_sh8["creutz3_mid_valid"] is True
            and 0.0 <= float(c_sh8["creutz3_mid"]) < float(c_sh8["creutz2_mid"])
        ),
        "kt3_5x5_neumann_kk_matrix_posdef_and_ordered_l10": bool(
            all5_kk_ordered
            and kk_mat_posdef_l10
            and 0.35 < float(kk10[0]["m_kk_mc"]) < 0.68
            and 1.50 < float(kk10[4]["m_kk_mc"]) < 2.60
        ),
        "kt3_matched_smooth_wall_survives_fss_with_softened_coupling": bool(
            float(wl["smooth_dw2p0_hot"]["mon_par_edge"]) > 5.0 * float(wl["sharp_step_hot"]["mon_par_edge"])
            and float(wl["smooth_dw2p0_hot"]["inv_alpha_mc"]) < float(wl["sharp_step_hot"]["inv_alpha_mc"]) - 5.0
            and float(fit_sm["inv_alpha_amp_fit"]) > 35.0
            and abs(float(fit_sm["m_d2_fit"])) <= 3.0 * float(fit_sm["m_d2_se"]) + 0.04
            and float(fit_sm["m_d2_upper_95_nominal"]) < 0.30
        ),
        "kt3_nonperturbative_brackets_qed_and_ew_alpha_em": bool(
            float(ps["n6_b1p02_qed_sharp"]["cold"]["inv_alpha_mc"]) < P31_TARGET_INV_A_QED_LAMG < float(ps["n7_b1p02_qed_sharp"]["cold"]["inv_alpha_mc"])
            and float(ps["n9_b1p10_ew_sharp"]["cold"]["inv_alpha_mc"]) < P31_TARGET_INV_A_EW_LAMG < float(ps["n10_b1p10_ew_sharp"]["cold"]["inv_alpha_mc"])
        ),
        "kt3_confined_mustfail_stays_confined_l6_to_l8": bool(
            abs(float(fcf["L4_6_cold"]["chi_out1"])) < 0.15
            and abs(float(fcf["L4_8_cold"]["chi_out1"])) < 0.15
            and fcf["L4_8_cold"]["creutz2_mid_valid"] is True
            and float(fcf["L4_8_cold"]["creutz2_mid"]) > 0.70
        ),
        "kt3_stretch_amp_and_twosided_5mode_decoupling_mustfail": bool(
            float(ss["dln_inv_alpha_mc_secant_0_to_0p25"]) > 1.0
            and float(d_cold["mon_perp_mid"]) > 50.0 * float(dl["sig_0p00_cold"]["mon_perp_mid"])
            and float(d_hot["mon_perp_mid"]) > 50.0 * float(dl["sig_0p00_cold"]["mon_perp_mid"])
            and float(d_cold["plaq_perp_mid"]) < 0.25
            and float(d_hot["plaq_perp_mid"]) < 0.25
            and delam_all5_cold
            and delam_all5_hot
            and float(d_hot["frac_nonzero_winding_sweeps"]) == 0.0
        ),
    }


def _compute_p31c(lib: ctypes.CDLL, p31a: Dict[str, Any], p31b: Dict[str, Any]) -> Dict[str, Any]:
    lw = P31_LW_SLAB
    bp_sh, bt_sh, i0_s, i1_s, wm_s, we_s, wb_s = _sharp_profile(lw, 6, P31_BETA_QED, P31_BETA_BULK)
    bp_sm, bt_sm, i0_m, i1_m, wm_m, we_m, wb_m = _smooth_profile(lw, 6, P31_BETA_QED, P31_BETA_BULK, 1.5)
    bp_cf, bt_cf, i0_c, i1_c, wm_c, we_c, wb_c = _sharp_profile(lw, 6, 0.70, P31_BETA_BULK)
    bp_bk, bt_bk, i0_b, i1_b, wm_b, we_b, wb_b = _sharp_profile(lw, 0, P31_BETA_BULK, P31_BETA_BULK)

    # 1. Sharp N=6 FSS (L4 = 6, 8, 10: BOTH cold & hot_cooled at ALL THREE sizes!)
    fss_sharp = {
        "L4_6_cold":  _run_mc_chain(lib, 6,  lw, bp_sh, bt_sh, i0_s, i1_s, wm_s, we_s, wb_s, "cold",       61001, 140, 240),
        "L4_6_hot":   _run_mc_chain(lib, 6,  lw, bp_sh, bt_sh, i0_s, i1_s, wm_s, we_s, wb_s, "hot_cooled", 61002, 140, 240),
        "L4_8_cold":  _run_mc_chain(lib, 8,  lw, bp_sh, bt_sh, i0_s, i1_s, wm_s, we_s, wb_s, "cold",       61003, 120, 200, record_profiles=True),
        "L4_8_hot":   _run_mc_chain(lib, 8,  lw, bp_sh, bt_sh, i0_s, i1_s, wm_s, we_s, wb_s, "hot_cooled", 61004, 120, 200),
        "L4_10_cold": _run_mc_chain(lib, 10, lw, bp_sh, bt_sh, i0_s, i1_s, wm_s, we_s, wb_s, "cold",       61005, 120, 200),
        "L4_10_hot":  _run_mc_chain(lib, 10, lw, bp_sh, bt_sh, i0_s, i1_s, wm_s, we_s, wb_s, "hot_cooled", 61006, 120, 200),
    }

    # 2. Matched-Budget Smooth dw=1.5 N=6 FSS (L4 = 6, 8 cold+hot_cooled; L4 = 10 cold)
    fss_smooth = {
        "L4_6_cold":  _run_mc_chain(lib, 6,  lw, bp_sm, bt_sm, i0_m, i1_m, wm_m, we_m, wb_m, "cold",       62001, 140, 200),
        "L4_6_hot":   _run_mc_chain(lib, 6,  lw, bp_sm, bt_sm, i0_m, i1_m, wm_m, we_m, wb_m, "hot_cooled", 62002, 140, 200),
        "L4_8_cold":  _run_mc_chain(lib, 8,  lw, bp_sm, bt_sm, i0_m, i1_m, wm_m, we_m, wb_m, "cold",       62003, 120, 200, record_profiles=True),
        "L4_8_hot":   _run_mc_chain(lib, 8,  lw, bp_sm, bt_sm, i0_m, i1_m, wm_m, we_m, wb_m, "hot_cooled", 62004, 120, 200),
        "L4_10_cold": _run_mc_chain(lib, 10, lw, bp_sm, bt_sm, i0_m, i1_m, wm_m, we_m, wb_m, "cold",       62005, 120, 200),
    }

    # 3. Confined MUST-FAIL scale-up (L4 = 6 -> 8) & Pure-Bulk background control (L4 = 8)
    fss_conf = {
        "L4_6_cold": _run_mc_chain(lib, 6, lw, bp_cf, bt_cf, i0_c, i1_c, wm_c, we_c, wb_c, "cold", 63001, 140, 200),
        "L4_8_cold": _run_mc_chain(lib, 8, lw, bp_cf, bt_cf, i0_c, i1_c, wm_c, we_c, wb_c, "cold", 63002, 120, 200),
    }
    bulk_l8 = _run_mc_chain(lib, 8, lw, bp_bk, bt_bk, i0_b, i1_b, wm_b, we_b, wb_b, "cold", 64001, 120, 200)

    p2_fss = [(2.0 * math.sin(math.pi / float(l4))) ** 2 for l4 in (6, 8, 10)]
    fit_sh_all = _fit_inv_chi_wls(
        p2_fss,
        [fss_sharp["L4_6_cold"]["chi_out1"], fss_sharp["L4_8_cold"]["chi_out1"], fss_sharp["L4_10_cold"]["chi_out1"]],
        [fss_sharp["L4_6_cold"]["chi_out1_se"], fss_sharp["L4_8_cold"]["chi_out1_se"], fss_sharp["L4_10_cold"]["chi_out1_se"]],
    )
    fit_sh_slab = _fit_inv_chi_wls(
        p2_fss,
        [fss_sharp["L4_6_cold"]["chi_slab_out1"], fss_sharp["L4_8_cold"]["chi_slab_out1"], fss_sharp["L4_10_cold"]["chi_slab_out1"]],
        [fss_sharp["L4_6_cold"]["chi_slab_out1_se"], fss_sharp["L4_8_cold"]["chi_slab_out1_se"], fss_sharp["L4_10_cold"]["chi_slab_out1_se"]],
    )
    fit_sm_all = _fit_inv_chi_wls(
        p2_fss,
        [fss_smooth["L4_6_cold"]["chi_out1"], fss_smooth["L4_8_cold"]["chi_out1"], fss_smooth["L4_10_cold"]["chi_out1"]],
        [fss_smooth["L4_6_cold"]["chi_out1_se"], fss_smooth["L4_8_cold"]["chi_out1_se"], fss_smooth["L4_10_cold"]["chi_out1_se"]],
    )

    # Correlated fixed-volume multi-momentum fit at L4 = 10 using joint 10-block jackknife!
    p1_10 = (2.0 * math.sin(math.pi / 10.0)) ** 2
    p2_10 = (2.0 * math.sin(2.0 * math.pi / 10.0)) ** 2
    p2_fixed10 = [p1_10, 2.0 * p1_10, p2_10]
    r10 = fss_sharp["L4_10_cold"]
    fit_fixed_l10 = _fit_inv_chi_joint_jackknife(
        p2_fixed10,
        [r10["block_chi_out1"], r10["block_chi_out11"], r10["block_chi_out2"]],
    )

    # Exact downward 2-loop QED RG external comparison (pure-gauge UV stiffness matched to continuum 1/alpha_bare)
    ia_n6_amp = fit_sh_all["inv_alpha_amp_fit"]
    ia_n7_l6 = float(p31b["embedded_phase_scan"]["n7_b1p02_qed_sharp"]["cold"]["inv_alpha_mc"])
    ia_sm_amp = fit_sm_all["inv_alpha_amp_fit"]
    rg_bridge = {
        "sharp_n6_amp_inv_alpha_bare": float(ia_n6_amp),
        "sharp_n6_amp_inv_alpha_ir_2l": _run_qed_rg_downward(ia_n6_amp, P31_LAM_GRAIN_GEV),
        "sharp_n7_l6_inv_alpha_bare": float(ia_n7_l6),
        "sharp_n7_l6_inv_alpha_ir_2l": _run_qed_rg_downward(ia_n7_l6, P31_LAM_GRAIN_GEV),
        "smooth_dw1p5_n6_amp_inv_alpha_bare": float(ia_sm_amp),
        "smooth_dw1p5_n6_amp_inv_alpha_ir_2l": _run_qed_rg_downward(ia_sm_amp, P31_LAM_GRAIN_GEV),
        "observed_inv_alpha_em_0": float(P31_ALPHA_EM_INV_0),
    }

    res: Dict[str, Any] = {
        "fss_sharp_n6_b1p02": fss_sharp,
        "fss_smooth_dw1p5_n6_b1p02": fss_smooth,
        "fss_confined_n6_b0p70_mustfail": fss_conf,
        "pure_bulk_control_l8": bulk_l8,
        "fss_fit_sharp_n6_all16": fit_sh_all,
        "fss_fit_sharp_n6_slab_only": fit_sh_slab,
        "fss_fit_smooth_dw1p5_n6_all16": fit_sm_all,
        "fixed_vol_multimom_fit_sharp_l10": fit_fixed_l10,
        "qed_2loop_ir_bridge": rg_bridge,
    }
    res["kt3_scorecard"] = _compute_kt3_scorecard(p31a, p31b, res)
    return res


# =============================================================================
# STRICT FAST OFFLINE VALIDATORS (ZERO LOOPHOLES, PHYSICAL IDENTITIES & BOUNDS)
# =============================================================================

_MC_CHAIN_KEYS_BASE = {
    "l4", "lw", "n_lay", "init_mode", "seed", "n_therm", "n_meas",
    "sum_beta_par_excess", "sum_beta_perp_excess", "flux_move_accept_counts",
    "c_tot", "c_tot_se", "chi_out1", "chi_out1_se", "chi_out1_se_ratio_b5_b10",
    "chi_out11", "chi_out11_se", "chi_out2", "chi_out2_se",
    "chi_diag", "chi_diag_se", "chi_in1", "chi_in1_se",
    "c_slab", "c_slab_se", "chi_slab_out1", "chi_slab_out1_se",
    "chi_slab_out11", "chi_slab_out11_se", "chi_slab_out2", "chi_slab_out2_se",
    "chi_slab_in1", "chi_slab_in1_se",
    "dipole_ratio_valid", "dipole_ratio_resolved", "dipole_ratio", "dipole_ratio_se",
    "kk_modes", "kk_mat_in_5x5", "kk_mat_in_active_eigs", "kk_mat_in_eig_min", "kk_mat_in_eig_min_se",
    "inv_alpha_mc", "inv_alpha_mc_se", "inv_alpha_slab_mc", "inv_alpha_slab_mc_se",
    "plaq_par_mid", "plaq_par_mid_se", "plaq_perp_mid", "plaq_perp_mid_se",
    "mon_par_mid", "mon_par_mid_se", "mon_par_edge", "mon_par_edge_se",
    "mon_par_bulk", "mon_par_bulk_se", "mon_expulsion_valid", "mon_expulsion_ratio",
    "mon_perp_mid", "mon_perp_mid_se",
    "max_abs_winding_mean", "signed_winding_p0_mid_mean", "frac_nonzero_winding_sweeps",
    "block_chi_out1", "block_chi_out11", "block_chi_out2", "block_c_tot",
    "block_mon_par_mid", "block_signed_winding_p0_mid",
    "wloop_mid_4x4", "wloop_edge_4x4", "wloop_bulk_4x4",
    "creutz2_mid_valid", "creutz2_mid", "creutz2_mid_se",
    "creutz3_mid_valid", "creutz3_mid", "creutz3_mid_se",
    "creutz2_edge_valid", "creutz2_edge", "creutz3_edge_valid", "creutz3_edge",
    "creutz2_bulk_valid", "creutz2_bulk",
}


def _check_w4x4(mat: Any) -> bool:
    if not isinstance(mat, list) or len(mat) != 4:
        return False
    for row in mat:
        if not isinstance(row, list) or len(row) != 4:
            return False
        for v in row:
            if not _in_range(v, -1.0, 1.0):
                return False
    return True


def _is_quantized_density(val: float, denom: int, tol: float = 1.0e-6) -> bool:
    scaled = val * float(denom)
    return abs(scaled - round(scaled)) <= tol


def _check_block_history(arr: Any, mean_val: float, se_val: float, lo: float, hi: float) -> bool:
    if not isinstance(arr, list) or len(arr) != P31_N_BLOCKS:
        return False
    if not all(_in_range(x, lo, hi) for x in arr):
        return False
    bm = np.array([float(x) for x in arr], dtype=np.float64)
    m_ref, se_ref = _jackknife_from_blocks(bm)
    return _close_rel(mean_val, m_ref, 1.0e-10) and _close_rel(se_val, se_ref, 1.0e-10)


def _check_mc_chain(
    row: Any,
    exp_l4: int,
    exp_lw: int,
    exp_n_lay: int,
    exp_init_mode: str,
    exp_seed: int,
    exp_n_therm: int,
    exp_n_meas: int,
    exp_bpar: np.ndarray,
    exp_sbe_p: float,
    exp_sbe_t: float,
    has_profiles: bool = False,
    exp_wmid: int = 0,
    exp_wedge: int = 0,
    exp_wbulk: int = 0,
) -> bool:
    if not isinstance(row, dict):
        return False
    exp_keys = set(_MC_CHAIN_KEYS_BASE) | ({"mon_par_profile", "plaq_par_profile"} if has_profiles else set())
    if set(row.keys()) != exp_keys:
        return False
    if not (type(row["l4"]) is int and row["l4"] == exp_l4):
        return False
    if not (type(row["lw"]) is int and row["lw"] == exp_lw):
        return False
    if not (type(row["n_lay"]) is int and row["n_lay"] == exp_n_lay):
        return False
    if row["init_mode"] != exp_init_mode:
        return False
    if not (type(row["seed"]) is int and row["seed"] == exp_seed):
        return False
    if not (type(row["n_therm"]) is int and row["n_therm"] == exp_n_therm and type(row["n_meas"]) is int and row["n_meas"] == exp_n_meas):
        return False
    if not (_close_rel(row["sum_beta_par_excess"], exp_sbe_p, 1.0e-11) and _close_rel(row["sum_beta_perp_excess"], exp_sbe_t, 1.0e-11)):
        return False
    facc = row["flux_move_accept_counts"]
    if not (isinstance(facc, list) and len(facc) == 3 and all(type(x) is int and x >= 0 for x in facc)):
        return False
    if facc[0] > 6 * exp_n_meas or facc[1] > 12 * exp_n_meas or facc[2] > (12 * exp_n_meas if exp_lw > 1 else 0):
        return False

    # Required finite scalar fields
    scalar_req = (
        "c_tot", "c_tot_se", "chi_out1", "chi_out1_se", "chi_out1_se_ratio_b5_b10",
        "chi_out11", "chi_out11_se", "chi_out2", "chi_out2_se",
        "chi_diag", "chi_diag_se", "chi_in1", "chi_in1_se",
        "c_slab", "c_slab_se", "chi_slab_out1", "chi_slab_out1_se",
        "chi_slab_out11", "chi_slab_out11_se", "chi_slab_out2", "chi_slab_out2_se",
        "chi_slab_in1", "chi_slab_in1_se",
        "inv_alpha_mc", "inv_alpha_mc_se", "inv_alpha_slab_mc", "inv_alpha_slab_mc_se",
        "plaq_par_mid", "plaq_par_mid_se", "plaq_perp_mid", "plaq_perp_mid_se",
        "mon_par_mid", "mon_par_mid_se", "mon_par_edge", "mon_par_edge_se",
        "mon_par_bulk", "mon_par_bulk_se", "mon_perp_mid", "mon_perp_mid_se",
        "max_abs_winding_mean", "signed_winding_p0_mid_mean", "frac_nonzero_winding_sweeps",
    )
    for k in scalar_req:
        if not _is_finite_real(row[k]):
            return False

    # Non-negative SEs & physical domain bounds
    for k in (
        "c_tot_se", "chi_out1_se", "chi_out1_se_ratio_b5_b10", "chi_out11_se", "chi_out2_se",
        "chi_diag_se", "chi_in1_se", "c_slab_se", "chi_slab_out1_se", "chi_slab_out11_se",
        "chi_slab_out2_se", "chi_slab_in1_se", "inv_alpha_mc_se", "inv_alpha_slab_mc_se",
        "plaq_par_mid_se", "plaq_perp_mid_se", "mon_par_mid_se", "mon_par_edge_se",
        "mon_par_bulk_se", "mon_perp_mid_se",
    ):
        if float(row[k]) < 0.0:
            return False

    c_bound = float(np.sum(np.abs(exp_bpar))) + 1.0e-9
    if not (_in_range(row["c_tot"], -c_bound, c_bound) and _in_range(row["c_slab"], -c_bound, c_bound)):
        return False
    # Exact physical inequality: chi_even(p) = C_tot - <|J(p)|^2>/(6 V4) <= C_tot ALWAYS!
    c_tot_v = float(row["c_tot"])
    for ck in ("chi_out1", "chi_out11", "chi_out2", "chi_diag", "chi_in1"):
        if float(row[ck]) > c_tot_v + 1.0e-10:
            return False
    c_slab_v = float(row["c_slab"])
    for ck in ("chi_slab_out1", "chi_slab_out11", "chi_slab_out2", "chi_slab_in1"):
        if float(row[ck]) > c_slab_v + 1.0e-10:
            return False
    if exp_n_lay == 0:
        for ck in ("c_slab", "c_slab_se", "chi_slab_out1", "chi_slab_out1_se", "chi_slab_out11", "chi_slab_out11_se", "chi_slab_out2", "chi_slab_out2_se", "chi_slab_in1", "chi_slab_in1_se", "max_abs_winding_mean", "signed_winding_p0_mid_mean", "frac_nonzero_winding_sweeps"):
            if not _close_exact_zero(row[ck]):
                return False
        # Pure-bulk edge and bulk indices both point to w = 0 -> identical slices!
        if not (row["wloop_edge_4x4"] == row["wloop_bulk_4x4"]
                and _close_rel(row["mon_par_edge"], float(row["mon_par_bulk"]), 1.0e-12)
                and _close_rel(row["mon_par_edge_se"], float(row["mon_par_bulk_se"]), 1.0e-12)
                and row["creutz2_edge_valid"] is row["creutz2_bulk_valid"]
                and (row["creutz2_edge"] == row["creutz2_bulk"] if row["creutz2_edge"] is None else _close_rel(row["creutz2_edge"], float(row["creutz2_bulk"]), 1.0e-12))):
            return False

    # Plaquette, monopole (max |q_m| <= 2 per 3-cube), and winding physical bounds & inequalities
    if not (_in_range(row["plaq_par_mid"], -1.0, 1.0) and _in_range(row["plaq_perp_mid"], -1.0, 1.0)):
        return False
    for mk in ("mon_par_mid", "mon_par_edge", "mon_par_bulk", "mon_perp_mid"):
        if not _in_range(row[mk], 0.0, 2.0):
            return False
    v4 = exp_l4 ** 4
    for mk in ("mon_par_mid", "mon_par_edge", "mon_par_bulk"):
        if not _is_quantized_density(float(row[mk]), 4 * v4 * exp_n_meas):
            return False
    if not _is_quantized_density(float(row["mon_perp_mid"]), 6 * v4 * exp_n_meas):
        return False
    max_w_bound = 0.5 * float(exp_l4 * exp_l4)
    mw_v = float(row["max_abs_winding_mean"])
    sw_v = float(row["signed_winding_p0_mid_mean"])
    wf_v = float(row["frac_nonzero_winding_sweeps"])
    if not (_in_range(mw_v, 0.0, max_w_bound)
            and _in_range(sw_v, -max_w_bound, max_w_bound)
            and _in_range(wf_v, 0.0, 1.0)
            and _is_quantized_density(wf_v, exp_n_meas, 1.0e-8)
            and abs(sw_v) <= mw_v + 1.0e-12
            and mw_v >= 0.5 * wf_v - 1.0e-12
            and mw_v <= 0.5 * (1.0 - wf_v) + max_w_bound * wf_v + 1.0e-12):
        return False

    # Saved 10-block histories MUST exactly reproduce jackknife means, SEs, & block-level quantization!
    if not (_check_block_history(row["block_chi_out1"], float(row["chi_out1"]), float(row["chi_out1_se"]), -1.0e6, c_bound)
            and _check_block_history(row["block_chi_out11"], float(row["chi_out11"]), float(row["chi_out11_se"]), -1.0e6, c_bound)
            and _check_block_history(row["block_chi_out2"], float(row["chi_out2"]), float(row["chi_out2_se"]), -1.0e6, c_bound)
            and _check_block_history(row["block_c_tot"], c_tot_v, float(row["c_tot_se"]), -c_bound, c_bound)
            and _check_block_history(row["block_mon_par_mid"], float(row["mon_par_mid"]), float(row["mon_par_mid_se"]), 0.0, 2.0)):
        return False
    blk_n = exp_n_meas // P31_N_BLOCKS
    if not all(_is_quantized_density(float(bx), 4 * v4 * blk_n) for bx in row["block_mon_par_mid"]):
        return False
    bsw = row["block_signed_winding_p0_mid"]
    if not (isinstance(bsw, list) and len(bsw) == P31_N_BLOCKS and all(_in_range(x, -max_w_bound, max_w_bound) for x in bsw)):
        return False
    if not _close_rel(sw_v, float(np.mean([float(x) for x in bsw])), 1.0e-10):
        return False
    if exp_n_lay == 0 and not all(_close_exact_zero(x) for x in bsw):
        return False

    # Check 5-block vs 10-block SE ratio from saved 10-block history!
    b10 = np.array([float(x) for x in row["block_chi_out1"]], dtype=np.float64)
    b5 = b10.reshape(5, 2).mean(axis=1)
    _, se5 = _jackknife_from_blocks(b5)
    _, se10 = _jackknife_from_blocks(b10)
    exp_b5_b10 = float(se5 / se10) if se10 > 1.0e-15 else 1.0
    if not _close_rel(row["chi_out1_se_ratio_b5_b10"], exp_b5_b10, 1.0e-10):
        return False

    # Wilson loops & 1x1 == plaquette identity
    if not (_check_w4x4(row["wloop_mid_4x4"]) and _check_w4x4(row["wloop_edge_4x4"]) and _check_w4x4(row["wloop_bulk_4x4"])):
        return False
    if not _close_rel(row["wloop_mid_4x4"][0][0], float(row["plaq_par_mid"]), 1.0e-11):
        return False

    # Pure-4D (Lw == 1) exact structural invariants (closes ALL 8 R2 4D edits!)
    if exp_lw == 1:
        for zk in ("plaq_perp_mid", "plaq_perp_mid_se", "mon_perp_mid", "mon_perp_mid_se"):
            if not _close_exact_zero(row[zk]):
                return False
        if not (_close_rel(row["c_tot"], float(exp_bpar[0]) * float(row["plaq_par_mid"]), 1.0e-11)
                and _close_rel(row["c_tot_se"], float(exp_bpar[0]) * float(row["plaq_par_mid_se"]), 1.0e-11)
                and _close_rel(row["c_slab"], float(row["c_tot"]), 1.0e-11)
                and _close_rel(row["c_slab_se"], float(row["c_tot_se"]), 1.0e-11)
                and _close_rel(row["chi_slab_out1"], float(row["chi_out1"]), 1.0e-11)
                and _close_rel(row["chi_slab_out1_se"], float(row["chi_out1_se"]), 1.0e-11)
                and _close_rel(row["chi_slab_out11"], float(row["chi_out11"]), 1.0e-11)
                and _close_rel(row["chi_slab_out11_se"], float(row["chi_out11_se"]), 1.0e-11)
                and _close_rel(row["chi_slab_out2"], float(row["chi_out2"]), 1.0e-11)
                and _close_rel(row["chi_slab_out2_se"], float(row["chi_out2_se"]), 1.0e-11)
                and _close_rel(row["chi_slab_in1"], float(row["chi_in1"]), 1.0e-11)
                and _close_rel(row["chi_slab_in1_se"], float(row["chi_in1_se"]), 1.0e-11)
                and _close_rel(row["mon_par_edge"], float(row["mon_par_mid"]), 1.0e-12)
                and _close_rel(row["mon_par_bulk"], float(row["mon_par_mid"]), 1.0e-12)
                and _close_rel(row["mon_par_edge_se"], float(row["mon_par_mid_se"]), 1.0e-12)
                and _close_rel(row["mon_par_bulk_se"], float(row["mon_par_mid_se"]), 1.0e-12)
                and row["wloop_edge_4x4"] == row["wloop_mid_4x4"]
                and row["wloop_bulk_4x4"] == row["wloop_mid_4x4"]):
            return False

    # Exact algebraic identities: 1/alpha_MC, dipole validity/resolution (recomputed from block_chi_out1!)
    if not (_close_rel(row["inv_alpha_mc"], 4.0 * math.pi * float(row["chi_out1"]), 1.0e-11)
            and _close_rel(row["inv_alpha_mc_se"], 4.0 * math.pi * float(row["chi_out1_se"]), 1.0e-11)
            and _close_rel(row["inv_alpha_slab_mc"], 4.0 * math.pi * float(row["chi_slab_out1"]), 1.0e-11)
            and _close_rel(row["inv_alpha_slab_mc_se"], 4.0 * math.pi * float(row["chi_slab_out1_se"]), 1.0e-11)):
        return False

    loo_co1 = (float(b10.sum()) - b10) / float(P31_N_BLOCKS - 1)
    co1_v = float(row["chi_out1"])
    co1_se_v = float(row["chi_out1_se"])
    exp_dip_ok = (abs(co1_v) > 1.0e-3) and bool(np.all(np.abs(loo_co1) > 1.0e-6))
    exp_dip_res = bool(
        exp_dip_ok
        and abs(co1_v) > 3.0 * co1_se_v
        and ((co1_v > 0.0 and bool(np.all(loo_co1 > 0.0))) or (co1_v < 0.0 and bool(np.all(loo_co1 < 0.0))))
    )
    if not (_is_bool(row["dipole_ratio_valid"], exp_dip_ok) and _is_bool(row["dipole_ratio_resolved"], exp_dip_res)):
        return False
    if exp_dip_ok:
        if not (_is_finite_real(row["dipole_ratio"]) and _is_finite_real(row["dipole_ratio_se"]) and float(row["dipole_ratio_se"]) >= 0.0):
            return False
        if not _close_rel(row["dipole_ratio"], float(row["chi_diag"]) / co1_v, 1.0e-11):
            return False
    else:
        if row["dipole_ratio"] is not None or row["dipole_ratio_se"] is not None:
            return False

    exp_mok = float(row["mon_par_mid"]) > 1.0e-12
    if not _is_bool(row["mon_expulsion_valid"], exp_mok):
        return False
    if exp_mok:
        if not _close_rel(row["mon_expulsion_ratio"], float(row["mon_par_bulk"]) / float(row["mon_par_mid"]), 1.0e-11):
            return False
    elif row["mon_expulsion_ratio"] is not None:
        return False

    # Creutz validity + exact formula + mandatory SE when all 4 bounded-by-1 Wilson entries > 0.1!
    for ok_k, val_k, se_k, w_k, r in (
        ("creutz2_mid_valid", "creutz2_mid", "creutz2_mid_se", "wloop_mid_4x4", 2),
        ("creutz3_mid_valid", "creutz3_mid", "creutz3_mid_se", "wloop_mid_4x4", 3),
        ("creutz2_edge_valid", "creutz2_edge", None, "wloop_edge_4x4", 2),
        ("creutz3_edge_valid", "creutz3_edge", None, "wloop_edge_4x4", 3),
        ("creutz2_bulk_valid", "creutz2_bulk", None, "wloop_bulk_4x4", 2),
    ):
        e_ok, e_val = _creutz_from_w4x4(row[w_k], r)
        if not _is_bool(row[ok_k], e_ok):
            return False
        if e_ok:
            if not _close_rel(row[val_k], float(e_val), 1.0e-11):
                return False
            if se_k is not None:
                wm = row[w_k]
                sub4 = (wm[r - 1][r - 1], wm[r - 2][r - 2], wm[r - 1][r - 2], wm[r - 2][r - 1])
                if all(float(v) > 0.1 + 1.0e-9 for v in sub4) and row[se_k] is None:
                    return False
                if row[se_k] is not None and not (_is_finite_real(row[se_k]) and float(row[se_k]) >= 0.0):
                    return False
        else:
            if row[val_k] is not None:
                return False
            if se_k is not None and row[se_k] is not None:
                return False

    # Complete 5-mode Neumann KK list & full 5x5 symmetric susceptibility matrix checks
    kk_list = row["kk_modes"]
    if not isinstance(kk_list, list) or len(kk_list) != 5:
        return False
    n_kk_exp = min(max(exp_n_lay - 1, 0), 5)
    i0_exp = (exp_lw - exp_n_lay) // 2 if exp_n_lay > 0 else 0
    i1_exp = i0_exp + exp_n_lay
    kk_c_bound = 2.0 * float(np.sum(np.abs(exp_bpar[i0_exp:i1_exp]))) + 1.0e-9 if exp_n_lay > 0 else 0.0
    p0_hat2 = (2.0 * math.sin(math.pi / float(exp_l4))) ** 2
    exp_kk_keys = {"r", "active", "chi_out1", "chi_out1_se", "chi_in1", "chi_in1_se", "ratio_valid", "ratio", "ratio_se", "m_kk_valid", "m_kk_mc"}
    for ir, km in enumerate(kk_list):
        if not isinstance(km, dict) or set(km.keys()) != exp_kk_keys:
            return False
        if not (type(km["r"]) is int and km["r"] == ir + 1 and _is_bool(km["active"], ir < n_kk_exp)):
            return False
        for fld in ("chi_out1", "chi_out1_se", "chi_in1", "chi_in1_se"):
            if not _is_finite_real(km[fld]):
                return False
        if float(km["chi_out1_se"]) < 0.0 or float(km["chi_in1_se"]) < 0.0:
            return False
        if not km["active"]:
            if not (all(_close_exact_zero(km[fld]) for fld in ("chi_out1", "chi_out1_se", "chi_in1", "chi_in1_se"))
                    and _is_bool(km["ratio_valid"], False) and km["ratio"] is None and km["ratio_se"] is None
                    and _is_bool(km["m_kk_valid"], False) and km["m_kk_mc"] is None):
                return False
        else:
            if float(km["chi_out1"]) > kk_c_bound or float(km["chi_in1"]) > kk_c_bound:
                return False
            if not (isinstance(km["ratio_valid"], bool) and isinstance(km["m_kk_valid"], bool)):
                return False
            if km["ratio_valid"]:
                if abs(float(km["chi_out1"])) <= 1.0e-3:
                    return False
                if not (_is_finite_real(km["ratio"]) and _is_finite_real(km["ratio_se"]) and float(km["ratio_se"]) >= 0.0):
                    return False
                if not _close_rel(km["ratio"], float(km["chi_in1"]) / float(km["chi_out1"]), 1.0e-11):
                    return False
                kr = float(km["ratio"])
                exp_mok_k = 0.0 < kr < 0.99
                if not _is_bool(km["m_kk_valid"], exp_mok_k):
                    return False
                if exp_mok_k:
                    if not _close_rel(km["m_kk_mc"], math.sqrt(p0_hat2 * kr / (1.0 - kr)), 1.0e-11):
                        return False
                elif km["m_kk_mc"] is not None:
                    return False
            else:
                if km["ratio"] is not None or km["ratio_se"] is not None or km["m_kk_valid"] is not False or km["m_kk_mc"] is not None:
                    return False

    # Validate full 5x5 symmetric KK matrix, diagonal consistency, & eigenvalues
    kmat = row["kk_mat_in_5x5"]
    if not (isinstance(kmat, list) and len(kmat) == 5 and all(isinstance(r_m, list) and len(r_m) == 5 and all(_is_finite_real(v) for v in r_m) for r_m in kmat)):
        return False
    for ir in range(5):
        for jr in range(5):
            if not _close_rel(kmat[ir][jr], float(kmat[jr][ir]), 1.0e-12):
                return False
            if (ir >= n_kk_exp or jr >= n_kk_exp) and not _close_exact_zero(kmat[ir][jr]):
                return False
        if ir < n_kk_exp and not _close_rel(kmat[ir][ir], float(kk_list[ir]["chi_in1"]), 1.0e-10):
            return False
    aeigs = row["kk_mat_in_active_eigs"]
    if not (isinstance(aeigs, list) and len(aeigs) == n_kk_exp and all(_is_finite_real(v) for v in aeigs)):
        return False
    if n_kk_exp > 0:
        mat_act = np.array([[float(kmat[ir][jr]) for jr in range(n_kk_exp)] for ir in range(n_kk_exp)], dtype=np.float64)
        eigs_ref = np.linalg.eigvalsh(0.5 * (mat_act + mat_act.T))
        if not all(_close_rel(aeigs[k], float(eigs_ref[k]), 1.0e-10) for k in range(n_kk_exp)):
            return False
        if not (_close_rel(row["kk_mat_in_eig_min"], float(eigs_ref[0]), 1.0e-10)
                and _is_finite_real(row["kk_mat_in_eig_min_se"]) and float(row["kk_mat_in_eig_min_se"]) >= 0.0):
            return False
    else:
        if row["kk_mat_in_eig_min"] is not None or row["kk_mat_in_eig_min_se"] is not None:
            return False

    # Exact ensemble Ward identity check: chi_in1 consistent with 0 (< 4.5 nominal SE)
    if float(row["chi_in1_se"]) <= 0.0 or abs(float(row["chi_in1"])) > 4.5 * float(row["chi_in1_se"]):
        return False

    # Profiled 5D exact identities (c_tot AND c_slab from plaq_par_profile!)
    if has_profiles:
        mp_p, pp_p = row["mon_par_profile"], row["plaq_par_profile"]
        if not (isinstance(mp_p, list) and len(mp_p) == exp_lw and all(_in_range(x, 0.0, 2.0) and _is_quantized_density(float(x), 4 * v4 * exp_n_meas) for x in mp_p)):
            return False
        if not (isinstance(pp_p, list) and len(pp_p) == exp_lw and all(_in_range(x, -1.0, 1.0) for x in pp_p)):
            return False
        pp_arr = np.array([float(x) for x in pp_p], dtype=np.float64)
        exp_ctot_prof = float(np.sum(exp_bpar * pp_arr))
        exp_cslab_prof = float(np.sum(exp_bpar[i0_exp:i1_exp] * pp_arr[i0_exp:i1_exp])) if exp_n_lay > 0 else 0.0
        if not (_close_rel(c_tot_v, exp_ctot_prof, 1.0e-10)
                and _close_rel(c_slab_v, exp_cslab_prof, 1.0e-10)
                and _close_rel(mp_p[exp_wbulk], float(row["mon_par_bulk"]), 1.0e-11)
                and _close_rel(mp_p[exp_wmid], float(row["mon_par_mid"]), 1.0e-11)
                and _close_rel(mp_p[exp_wedge], float(row["mon_par_edge"]), 1.0e-11)
                and _close_rel(pp_p[exp_wmid], float(row["plaq_par_mid"]), 1.0e-11)
                and _close_rel(pp_p[exp_wedge], float(row["wloop_edge_4x4"][0][0]), 1.0e-11)
                and _close_rel(pp_p[exp_wbulk], float(row["wloop_bulk_4x4"][0][0]), 1.0e-11)):
            return False
    return True


def _check_p31a(a: Dict[str, Any]) -> bool:
    exp_top = {
        "c_kernel_sha256", "sympy_ward_and_kk_identities", "von_mises_calibration",
        "flux_moves_detailed_balance_check",
        "cal_4d_coulomb_b1p15_cold", "cal_4d_coulomb_b1p15_hot",
        "cal_4d_confined_b0p85_cold_mustfail", "cal_4d_confined_b0p85_hot_mustfail", "passed",
    }
    if not isinstance(a, dict) or set(a.keys()) != exp_top:
        return False
    if a["c_kernel_sha256"] != compute_c_kernel_sha256():
        return False
    sy = a["sympy_ward_and_kk_identities"]
    sym_ref = _verify_sympy_p31a()
    if not isinstance(sy, dict) or set(sy.keys()) != set(sym_ref.keys()):
        return False
    if not all(_is_bool(sy[k], True) and sym_ref[k] is True for k in sym_ref):
        return False

    fdb = a["flux_moves_detailed_balance_check"]
    if not (isinstance(fdb, dict) and set(fdb.keys()) == {"n_moves_checked", "max_abs_ds_error"}):
        return False
    if not (type(fdb["n_moves_checked"]) is int and fdb["n_moves_checked"] == 18
            and _in_range(fdb["max_abs_ds_error"], 0.0, 1.0e-9)):
        return False

    vm = a["von_mises_calibration"]
    vm_specs = (("kap_1e_8", 1.0e-8), ("kap_1e_4", 1.0e-4), ("kap_0p5", 0.5), ("kap_2p0", 2.0), ("kap_10p0", 10.0))
    if not isinstance(vm, dict) or set(vm.keys()) != {t for t, _ in vm_specs}:
        return False
    for tag, kap in vm_specs:
        row = vm[tag]
        exp_vk = {"kappa", "n_samples", "sim_mean_cos", "sim_se", "exact_i1_over_i0", "z_score"}
        if not isinstance(row, dict) or set(row.keys()) != exp_vk:
            return False
        if not (type(row["n_samples"]) is int and row["n_samples"] == 500000):
            return False
        if not all(_is_finite_real(row[k]) for k in exp_vk - {"n_samples"}):
            return False
        # Strict physical bounds: cos(theta) in [-1, 1], SE of n=500,000 bounded samples <= 1/sqrt(n-1)
        max_vm_se = 1.0 / math.sqrt(500000 - 1) + 1.0e-12
        if not (_in_range(row["sim_mean_cos"], -1.0, 1.0) and _in_range(row["sim_se"], 1.0e-12, max_vm_se)):
            return False
        ex = float(spsp.i1e(kap) / spsp.i0e(kap))
        if not (_close_rel(row["kappa"], kap, 1.0e-12) and _close_rel(row["exact_i1_over_i0"], ex, 1.0e-12)):
            return False
        zs = abs(float(row["sim_mean_cos"]) - ex) / float(row["sim_se"])
        if not (_close_rel(row["z_score"], zs, 1.0e-10) and zs < 4.5):
            return False

    bp_c, sbp_c, sbt_c, nl_c, wm_c, we_c, wb_c = _profile_meta(1, 1, 1.15, 1.15)
    bp_f, sbp_f, sbt_f, nl_f, wm_f, we_f, wb_f = _profile_meta(1, 1, 0.85, 0.85)
    if not (_check_mc_chain(a["cal_4d_coulomb_b1p15_cold"], 6, 1, nl_c, "cold", 21001, 140, 200, bp_c, sbp_c, sbt_c)
            and _check_mc_chain(a["cal_4d_coulomb_b1p15_hot"], 6, 1, nl_c, "hot_direct", 21002, 140, 200, bp_c, sbp_c, sbt_c)
            and _check_mc_chain(a["cal_4d_confined_b0p85_cold_mustfail"], 6, 1, nl_f, "cold", 21003, 140, 200, bp_f, sbp_f, sbt_f)
            and _check_mc_chain(a["cal_4d_confined_b0p85_hot_mustfail"], 6, 1, nl_f, "hot_direct", 21004, 140, 200, bp_f, sbp_f, sbt_f)):
        return False
    cc, ch = a["cal_4d_coulomb_b1p15_cold"], a["cal_4d_coulomb_b1p15_hot"]
    fc, fh = a["cal_4d_confined_b0p85_cold_mustfail"], a["cal_4d_confined_b0p85_hot_mustfail"]
    if not (float(cc["chi_out1"]) > 0.65 and float(ch["chi_out1"]) > 0.65
            and _agree_sigma(cc, ch, "chi_out1", "chi_out1_se") < 4.0
            and cc["dipole_ratio_valid"] is True and abs(float(cc["dipole_ratio"]) - 0.5) < 0.12
            and float(cc["mon_par_mid"]) < 0.02
            and cc["creutz2_mid_valid"] is True and float(cc["creutz2_mid"]) < 0.16
            and abs(float(fc["chi_out1"])) < 0.08 and abs(float(fh["chi_out1"])) < 0.08
            and float(fc["mon_par_mid"]) > 0.18 and float(fh["mon_par_mid"]) > 0.18
            and fc["creutz2_mid_valid"] is True and float(fc["creutz2_mid"]) > 0.45):
        return False
    return True


def _check_p31b(b: Dict[str, Any]) -> bool:
    exp_top = {"pure_bulk_control_l6", "embedded_phase_scan", "sharp_vs_smooth_walls", "stretch_and_interlayer_decoupling", "stretch_summary", "passed"}
    if not isinstance(b, dict) or set(b.keys()) != exp_top:
        return False
    bk6, ps, wl, dl, ss = b["pure_bulk_control_l6"], b["embedded_phase_scan"], b["sharp_vs_smooth_walls"], b["stretch_and_interlayer_decoupling"], b["stretch_summary"]
    if not all(isinstance(x, dict) for x in (bk6, ps, wl, dl, ss)):
        return False

    bp_bk, sbp_bk, sbt_bk, nl_bk, wm_bk, we_bk, wb_bk = _profile_meta(P31_LW_SLAB, 0, P31_BETA_BULK, P31_BETA_BULK)
    if not _check_mc_chain(bk6, 6, P31_LW_SLAB, nl_bk, "cold", 30001, 140, 200, bp_bk, sbp_bk, sbt_bk):
        return False

    scan_specs = [
        ("n6_b0p70_confined_mustfail", 6, 0.70, "hot_direct", 31000, False),
        ("n6_b0p85_dim_crossover", 6, 0.85, "hot_direct", 32000, False),
        ("n2_b1p02_thin_check", 2, 1.02, "hot_cooled", 33000, False),
        ("n6_b1p02_qed_sharp", 6, P31_BETA_QED, "hot_cooled", 34000, True),
        ("n7_b1p02_qed_sharp", 7, P31_BETA_QED, "hot_cooled", 35000, False),
        ("n9_b1p10_ew_sharp", 9, P31_BETA_EW, "hot_cooled", 36000, False),
        ("n10_b1p10_ew_sharp", 10, P31_BETA_EW, None, 37000, False),
    ]
    if set(ps.keys()) != {x[0] for x in scan_specs}:
        return False
    for name, nl, bin0, hot_mode, sb, has_prof in scan_specs:
        ent = ps[name]
        exp_ek = {"n_lay", "beta_in", "cold"} | ({"hot"} if hot_mode is not None else set())
        if not isinstance(ent, dict) or set(ent.keys()) != exp_ek:
            return False
        if not (type(ent["n_lay"]) is int and ent["n_lay"] == nl and _close_rel(ent["beta_in"], bin0, 1.0e-12)):
            return False
        bp, sbp, sbt, nlc, wm, we, wb = _profile_meta(P31_LW_SLAB, nl, bin0, P31_BETA_BULK)
        if not _check_mc_chain(ent["cold"], 6, P31_LW_SLAB, nlc, "cold", sb + 1, 140, 200, bp, sbp, sbt, has_prof, wm, we, wb):
            return False
        if hot_mode is not None and not _check_mc_chain(ent["hot"], 6, P31_LW_SLAB, nlc, hot_mode, sb + 2, 140, 200, bp, sbp, sbt, has_prof, wm, we, wb):
            return False

    wall_specs = [
        ("sharp_step_hot", 0.0, 41001), ("smooth_dw0p8_hot", 0.8, 41002),
        ("smooth_dw1p5_hot", 1.5, 41003), ("smooth_dw2p0_hot", 2.0, 41004),
    ]
    if set(wl.keys()) != {x[0] for x in wall_specs}:
        return False
    for tag, dw, sd in wall_specs:
        bp, sbp, sbt, nlc, wm, we, wb = _profile_meta(P31_LW_SLAB, 6, P31_BETA_QED, P31_BETA_BULK, dw=dw)
        if not _check_mc_chain(wl[tag], 6, P31_LW_SLAB, nlc, "hot_cooled", sd, 140, 200, bp, sbp, sbt, True, wm, we, wb):
            return False

    delam_specs = [
        ("sig_0p00_cold", 0.00, "cold", 51001, 200),
        ("sig_0p05_cold", 0.05, "cold", 51002, 200),
        ("sig_0p25_cold", 0.25, "cold", 51003, 200),
        ("sig_0p75_cold", 0.75, "cold", 51004, 200),
        ("sig_1p50_cold", 1.50, "cold", 51005, 200),
        ("sig_2p50_cold_decoupled_mustfail", 2.50, "cold", 51006, 400),
        ("sig_2p50_hot_cooled_decoupled_mustfail", 2.50, "hot_cooled", 51007, 400),
    ]
    if set(dl.keys()) != {x[0] for x in delam_specs}:
        return False
    for tag, sig, imode, sd, nm in delam_specs:
        bp, sbp, sbt, nlc, wm, we, wb = _profile_meta(P31_LW_SLAB, 6, P31_BETA_QED, P31_BETA_BULK, sig=sig)
        if not _check_mc_chain(dl[tag], 6, P31_LW_SLAB, nlc, imode, sd, 140, nm, bp, sbp, sbt):
            return False

    exp_ss = {
        "dln_inv_alpha_mc_secant_0_to_0p05", "dln_inv_alpha_mc_secant_0_to_0p25",
        "inv_alpha_ir_sig0", "inv_alpha_ir_sig0p05", "inv_alpha_ir_sig0p25",
        "beta_alpha_mc_secant_0_to_0p05", "beta_alpha_mc_secant_0_to_0p25",
    }
    if set(ss.keys()) != exp_ss or not all(_is_finite_real(ss[k]) for k in exp_ss):
        return False
    ia0 = float(dl["sig_0p00_cold"]["inv_alpha_mc"])
    ia05 = float(dl["sig_0p05_cold"]["inv_alpha_mc"])
    ia25 = float(dl["sig_0p25_cold"]["inv_alpha_mc"])
    if not (1.0 <= ia0 <= 1000.0 and 1.0 <= ia05 <= 1000.0 and 1.0 <= ia25 <= 1000.0):
        return False
    dln05_e = math.log(ia05 / ia0) / 0.05
    dln25_e = math.log(ia25 / ia0) / 0.25
    ir0_e = _run_qed_rg_downward(ia0, P31_LAM_GRAIN_GEV)
    ir05_e = _run_qed_rg_downward(ia05, P31_LAM_GRAIN_GEV / 1.05)
    ir25_e = _run_qed_rg_downward(ia25, P31_LAM_GRAIN_GEV / 1.25)
    if not (ir0_e > 0.0 and ir05_e > 0.0 and ir25_e > 0.0):
        return False
    ba05_e = -(math.log(ir05_e / ir0_e) / math.log(1.05))
    ba25_e = -(math.log(ir25_e / ir0_e) / math.log(1.25))
    if not (_close_rel(ss["dln_inv_alpha_mc_secant_0_to_0p05"], dln05_e, 1.0e-10)
            and _close_rel(ss["dln_inv_alpha_mc_secant_0_to_0p25"], dln25_e, 1.0e-10)
            and _close_rel(ss["inv_alpha_ir_sig0"], ir0_e, 1.0e-10)
            and _close_rel(ss["inv_alpha_ir_sig0p05"], ir05_e, 1.0e-10)
            and _close_rel(ss["inv_alpha_ir_sig0p25"], ir25_e, 1.0e-10)
            and _close_rel(ss["beta_alpha_mc_secant_0_to_0p05"], ba05_e, 1.0e-10)
            and _close_rel(ss["beta_alpha_mc_secant_0_to_0p25"], ba25_e, 1.0e-10)):
        return False
    return True


def _check_fit_dict(
    fd: Any,
    p2_list: List[float],
    chis: Optional[List[float]] = None,
    ses: Optional[List[float]] = None,
    block_lists: Optional[List[List[float]]] = None,
) -> bool:
    exp_fk = {
        "se_method", "stiffness_amp_fit", "stiffness_amp_se", "inv_alpha_amp_fit", "inv_alpha_amp_se",
        "m_d2_fit", "m_d2_se", "chi2", "dof", "m_d2_upper_95_nominal", "m_d_upper_95_nominal",
        "m_d2_with_cp2_sensitivity", "m_d2_with_cp2_se",
    }
    if not isinstance(fd, dict) or set(fd.keys()) != exp_fk:
        return False
    exp_method = "joint_block_jackknife" if block_lists is not None else "diagonal_wls"
    if fd["se_method"] != exp_method:
        return False
    if not (type(fd["dof"]) is int and fd["dof"] == len(p2_list) - 2):
        return False
    num_keys = exp_fk - {"dof", "se_method"}
    if not all(_is_finite_real(fd[k]) for k in num_keys):
        return False
    try:
        if block_lists is not None:
            if any(not (isinstance(bl, list) and len(bl) == P31_N_BLOCKS and all(_in_range(x, 1.0e-6, 1.0e6) for x in bl)) for bl in block_lists):
                return False
            ref = _fit_inv_chi_joint_jackknife(p2_list, block_lists)
        else:
            if chis is None or ses is None:
                return False
            if any(not (_in_range(c, 1.0e-6, 1.0e6) and _in_range(s, 1.0e-12, 1.0e6)) for c, s in zip(chis, ses)):
                return False
            ref = _fit_inv_chi_wls(p2_list, chis, ses)
    except (ZeroDivisionError, ValueError, OverflowError, np.linalg.LinAlgError):
        return False
    if not all(_is_finite_real(ref[k]) for k in num_keys):
        return False
    return all(_close_rel(fd[k], ref[k], 1.0e-10) for k in num_keys)


def _check_p31c(c: Dict[str, Any], p31a: Dict[str, Any], p31b: Dict[str, Any]) -> bool:
    exp_top = {
        "fss_sharp_n6_b1p02", "fss_smooth_dw1p5_n6_b1p02", "fss_confined_n6_b0p70_mustfail",
        "pure_bulk_control_l8", "fss_fit_sharp_n6_all16", "fss_fit_sharp_n6_slab_only",
        "fss_fit_smooth_dw1p5_n6_all16", "fixed_vol_multimom_fit_sharp_l10",
        "qed_2loop_ir_bridge", "kt3_scorecard", "passed",
    }
    if not isinstance(c, dict) or set(c.keys()) != exp_top:
        return False
    fsh, fsm, fcf, bk8, msh, mshs, msm, mfm, rgb, sc = (
        c["fss_sharp_n6_b1p02"], c["fss_smooth_dw1p5_n6_b1p02"], c["fss_confined_n6_b0p70_mustfail"],
        c["pure_bulk_control_l8"], c["fss_fit_sharp_n6_all16"], c["fss_fit_sharp_n6_slab_only"],
        c["fss_fit_smooth_dw1p5_n6_all16"], c["fixed_vol_multimom_fit_sharp_l10"],
        c["qed_2loop_ir_bridge"], c["kt3_scorecard"],
    )
    if not all(isinstance(x, dict) for x in (fsh, fsm, fcf, bk8, msh, mshs, msm, mfm, rgb, sc)):
        return False

    bp_sh, sbp_s, sbt_s, nl_s, wm_s, we_s, wb_s = _profile_meta(P31_LW_SLAB, 6, P31_BETA_QED, P31_BETA_BULK)
    bp_sm, sbp_m, sbt_m, nl_m, wm_m, we_m, wb_m = _profile_meta(P31_LW_SLAB, 6, P31_BETA_QED, P31_BETA_BULK, dw=1.5)
    bp_cf, sbp_c, sbt_c, nl_c, _, _, _ = _profile_meta(P31_LW_SLAB, 6, 0.70, P31_BETA_BULK)
    bp_bk, sbp_b, sbt_b, nl_b, _, _, _ = _profile_meta(P31_LW_SLAB, 0, P31_BETA_BULK, P31_BETA_BULK)

    if set(fsh.keys()) != {"L4_6_cold", "L4_6_hot", "L4_8_cold", "L4_8_hot", "L4_10_cold", "L4_10_hot"}:
        return False
    if not (_check_mc_chain(fsh["L4_6_cold"],  6,  P31_LW_SLAB, nl_s, "cold",       61001, 140, 240, bp_sh, sbp_s, sbt_s)
            and _check_mc_chain(fsh["L4_6_hot"],   6,  P31_LW_SLAB, nl_s, "hot_cooled", 61002, 140, 240, bp_sh, sbp_s, sbt_s)
            and _check_mc_chain(fsh["L4_8_cold"],  8,  P31_LW_SLAB, nl_s, "cold",       61003, 120, 200, bp_sh, sbp_s, sbt_s, True, wm_s, we_s, wb_s)
            and _check_mc_chain(fsh["L4_8_hot"],   8,  P31_LW_SLAB, nl_s, "hot_cooled", 61004, 120, 200, bp_sh, sbp_s, sbt_s)
            and _check_mc_chain(fsh["L4_10_cold"], 10, P31_LW_SLAB, nl_s, "cold",       61005, 120, 200, bp_sh, sbp_s, sbt_s)
            and _check_mc_chain(fsh["L4_10_hot"],  10, P31_LW_SLAB, nl_s, "hot_cooled", 61006, 120, 200, bp_sh, sbp_s, sbt_s)):
        return False

    if set(fsm.keys()) != {"L4_6_cold", "L4_6_hot", "L4_8_cold", "L4_8_hot", "L4_10_cold"}:
        return False
    if not (_check_mc_chain(fsm["L4_6_cold"],  6,  P31_LW_SLAB, nl_m, "cold",       62001, 140, 200, bp_sm, sbp_m, sbt_m)
            and _check_mc_chain(fsm["L4_6_hot"],   6,  P31_LW_SLAB, nl_m, "hot_cooled", 62002, 140, 200, bp_sm, sbp_m, sbt_m)
            and _check_mc_chain(fsm["L4_8_cold"],  8,  P31_LW_SLAB, nl_m, "cold",       62003, 120, 200, bp_sm, sbp_m, sbt_m, True, wm_m, we_m, wb_m)
            and _check_mc_chain(fsm["L4_8_hot"],   8,  P31_LW_SLAB, nl_m, "hot_cooled", 62004, 120, 200, bp_sm, sbp_m, sbt_m)
            and _check_mc_chain(fsm["L4_10_cold"], 10, P31_LW_SLAB, nl_m, "cold",       62005, 120, 200, bp_sm, sbp_m, sbt_m)):
        return False

    if set(fcf.keys()) != {"L4_6_cold", "L4_8_cold"}:
        return False
    if not (_check_mc_chain(fcf["L4_6_cold"], 6, P31_LW_SLAB, nl_c, "cold", 63001, 140, 200, bp_cf, sbp_c, sbt_c)
            and _check_mc_chain(fcf["L4_8_cold"], 8, P31_LW_SLAB, nl_c, "cold", 63002, 120, 200, bp_cf, sbp_c, sbt_c)
            and _check_mc_chain(bk8, 8, P31_LW_SLAB, nl_b, "cold", 64001, 120, 200, bp_bk, sbp_b, sbt_b)):
        return False

    p2_fss = [(2.0 * math.sin(math.pi / float(l4))) ** 2 for l4 in (6, 8, 10)]
    if not _check_fit_dict(
        msh, p2_fss,
        [float(fsh["L4_6_cold"]["chi_out1"]), float(fsh["L4_8_cold"]["chi_out1"]), float(fsh["L4_10_cold"]["chi_out1"])],
        [float(fsh["L4_6_cold"]["chi_out1_se"]), float(fsh["L4_8_cold"]["chi_out1_se"]), float(fsh["L4_10_cold"]["chi_out1_se"])],
    ):
        return False
    if not _check_fit_dict(
        mshs, p2_fss,
        [float(fsh["L4_6_cold"]["chi_slab_out1"]), float(fsh["L4_8_cold"]["chi_slab_out1"]), float(fsh["L4_10_cold"]["chi_slab_out1"])],
        [float(fsh["L4_6_cold"]["chi_slab_out1_se"]), float(fsh["L4_8_cold"]["chi_slab_out1_se"]), float(fsh["L4_10_cold"]["chi_slab_out1_se"])],
    ):
        return False
    if not _check_fit_dict(
        msm, p2_fss,
        [float(fsm["L4_6_cold"]["chi_out1"]), float(fsm["L4_8_cold"]["chi_out1"]), float(fsm["L4_10_cold"]["chi_out1"])],
        [float(fsm["L4_6_cold"]["chi_out1_se"]), float(fsm["L4_8_cold"]["chi_out1_se"]), float(fsm["L4_10_cold"]["chi_out1_se"])],
    ):
        return False

    p1_10 = (2.0 * math.sin(math.pi / 10.0)) ** 2
    p2_10 = (2.0 * math.sin(2.0 * math.pi / 10.0)) ** 2
    r10 = fsh["L4_10_cold"]
    if not _check_fit_dict(
        mfm, [p1_10, 2.0 * p1_10, p2_10],
        block_lists=[r10["block_chi_out1"], r10["block_chi_out11"], r10["block_chi_out2"]],
    ):
        return False

    exp_rgb = {
        "sharp_n6_amp_inv_alpha_bare", "sharp_n6_amp_inv_alpha_ir_2l",
        "sharp_n7_l6_inv_alpha_bare", "sharp_n7_l6_inv_alpha_ir_2l",
        "smooth_dw1p5_n6_amp_inv_alpha_bare", "smooth_dw1p5_n6_amp_inv_alpha_ir_2l",
        "observed_inv_alpha_em_0",
    }
    if set(rgb.keys()) != exp_rgb or not all(_is_finite_real(rgb[k]) for k in exp_rgb):
        return False
    ia6 = float(msh["inv_alpha_amp_fit"])
    ia7 = float(p31b["embedded_phase_scan"]["n7_b1p02_qed_sharp"]["cold"]["inv_alpha_mc"])
    ias = float(msm["inv_alpha_amp_fit"])
    if not (1.0 <= ia6 <= 1000.0 and 1.0 <= ia7 <= 1000.0 and 1.0 <= ias <= 1000.0):
        return False
    if not (_close_rel(rgb["sharp_n6_amp_inv_alpha_bare"], ia6, 1.0e-11)
            and _close_rel(rgb["sharp_n6_amp_inv_alpha_ir_2l"], _run_qed_rg_downward(ia6, P31_LAM_GRAIN_GEV), 1.0e-10)
            and _close_rel(rgb["sharp_n7_l6_inv_alpha_bare"], ia7, 1.0e-11)
            and _close_rel(rgb["sharp_n7_l6_inv_alpha_ir_2l"], _run_qed_rg_downward(ia7, P31_LAM_GRAIN_GEV), 1.0e-10)
            and _close_rel(rgb["smooth_dw1p5_n6_amp_inv_alpha_bare"], ias, 1.0e-11)
            and _close_rel(rgb["smooth_dw1p5_n6_amp_inv_alpha_ir_2l"], _run_qed_rg_downward(ias, P31_LAM_GRAIN_GEV), 1.0e-10)
            and _close_rel(rgb["observed_inv_alpha_em_0"], P31_ALPHA_EM_INV_0, 1.0e-12)):
        return False

    sc_ref = _compute_kt3_scorecard(p31a, p31b, c)
    if set(sc.keys()) != set(sc_ref.keys()):
        return False
    if not all(_is_bool(sc[k], True) and sc_ref[k] is True for k in sc_ref):
        return False
    return True


def run_p31a(lib: ctypes.CDLL) -> Dict[str, Any]:
    res = _compute_p31a(lib)
    res["passed"] = False
    res["passed"] = _check_p31a(res)
    return res


def run_p31b(lib: ctypes.CDLL) -> Dict[str, Any]:
    res = _compute_p31b(lib)
    res["passed"] = False
    res["passed"] = _check_p31b(res)
    return res


def run_p31c(lib: ctypes.CDLL, p31a: Dict[str, Any], p31b: Dict[str, Any]) -> Dict[str, Any]:
    res = _compute_p31c(lib, p31a, p31b)
    res["passed"] = False
    res["passed"] = _check_p31c(res, p31a, p31b)
    return res


def validate_results(p31a: Dict[str, Any], p31b: Dict[str, Any], p31c: Dict[str, Any]) -> bool:
    if not _check_p31a(p31a):
        return False
    if not _check_p31b(p31b):
        return False
    if not _check_p31c(p31c, p31a, p31b):
        return False
    if not (_is_bool(p31a.get("passed"), True) and _is_bool(p31b.get("passed"), True) and _is_bool(p31c.get("passed"), True)):
        return False
    return True


def evaluate_record_valid(record: Dict[str, Any]) -> bool:
    exp_rec = {
        "probe_version", "script_sha256", "elapsed_seconds", "warnings_count",
        "all_modules_executed_ok", "n_passed", "n_total", "run_valid", "modules",
    }
    if not isinstance(record, dict) or set(record.keys()) != exp_rec:
        return False
    if record.get("probe_version") != PROBE_VERSION:
        return False
    sha = record.get("script_sha256")
    if not (isinstance(sha, str) and re.fullmatch(r"[0-9a-f]{64}", sha) is not None and sha == compute_script_sha256()):
        return False
    elapsed = record.get("elapsed_seconds")
    if not (_is_finite_real(elapsed) and float(elapsed) >= 0.0):
        return False
    if not (type(record.get("warnings_count")) is int and record["warnings_count"] == 0):
        return False
    if not _is_bool(record.get("all_modules_executed_ok"), True):
        return False
    if not (type(record.get("n_passed")) is int and record["n_passed"] == 3):
        return False
    if not (type(record.get("n_total")) is int and record["n_total"] == 3):
        return False
    if not _is_bool(record.get("run_valid"), True):
        return False
    mods = record.get("modules")
    if not isinstance(mods, dict) or set(mods.keys()) != {"P31A", "P31B", "P31C"}:
        return False
    return validate_results(mods["P31A"], mods["P31B"], mods["P31C"])


def format_stdout_summary(record: Dict[str, Any]) -> str:
    a, b, c = record["modules"]["P31A"], record["modules"]["P31B"], record["modules"]["P31C"]
    ps, wl, dl, ss = (
        b["embedded_phase_scan"], b["sharp_vs_smooth_walls"],
        b["stretch_and_interlayer_decoupling"], b["stretch_summary"],
    )
    fsh, fsm, fcf = c["fss_sharp_n6_b1p02"], c["fss_smooth_dw1p5_n6_b1p02"], c["fss_confined_n6_b0p70_mustfail"]
    msh, mshs, msm, mfm, rgb = (
        c["fss_fit_sharp_n6_all16"], c["fss_fit_sharp_n6_slab_only"],
        c["fss_fit_smooth_dw1p5_n6_all16"], c["fixed_vol_multimom_fit_sharp_l10"],
        c["qed_2loop_ir_bridge"],
    )
    kk10 = [f"{m['m_kk_mc']:.3f}" if m["m_kk_mc"] is not None else "NA" for m in fsh["L4_10_cold"]["kk_modes"]]

    lines: List[str] = [
        "=== PROBE 31 (STAGE 3, KILL-TEST KT-3, v3): NON-PERTURBATIVE 5D COMPACT U(1) MONTE CARLO OF EMBEDDED N=6..10 SLAB ===",
        f"version={record['probe_version']} | sha256={record['script_sha256'][:16]} | c_sha256={a['c_kernel_sha256'][:16]} | warnings={record['warnings_count']} | "
        f"passed={record['n_passed']}/{record['n_total']} | all_exec_ok={record['all_modules_executed_ok']} | run_valid={record['run_valid']}",
        "Scope: pure compact U(1) 5D Wilson MC (distinct per-chain SplitMix64-seeded persistent xoshiro256**, exact small-kappa rejection + stable Best-Fisher + 3x OR + exact detailed-balance topological flux shifts, 10-block jackknife + joint-block correlated fixed-vol fit, matched-budget walls, L4=6->8->10 FSS, pure-bulk controls, full 5x5 excited Neumann susceptibility matrix). Lattice-scale M_d sensitivity (p_hat*a >= 0.618) and equal-time matrix positivity do NOT establish an IR photon mass bound or asymptotic S-matrix pole count. Open: KT-4 emergent weak/strong, KT-5 dynamical Volovik q, KT-6 microscopic SO(3,1)/moduli/G/0PN.",
        "",
        f"[P31A] PASS={a['passed']} | SymPy 4/4={all(a['sympy_ward_and_kk_identities'].values())} | vM 5-pt max|z|={max(v['z_score'] for v in a['von_mises_calibration'].values()):.2f} | Flux-DB {a['flux_moves_detailed_balance_check']['n_moves_checked']} moves max|dS|={a['flux_moves_detailed_balance_check']['max_abs_ds_error']:.1e} | 4D Calib (L4=6): Coulomb b=1.15 chi_o1={a['cal_4d_coulomb_b1p15_cold']['chi_out1']:.3f}+-{a['cal_4d_coulomb_b1p15_cold']['chi_out1_se']:.3f} (hot={a['cal_4d_coulomb_b1p15_hot']['chi_out1']:.3f}, dip={a['cal_4d_coulomb_b1p15_cold']['dipole_ratio']:.3f}, mon={a['cal_4d_coulomb_b1p15_cold']['mon_par_mid']:.4f}) vs Confined MUST-FAIL b=0.85 chi_o1={a['cal_4d_confined_b0p85_cold_mustfail']['chi_out1']:+.3f} (mon={a['cal_4d_confined_b0p85_cold_mustfail']['mon_par_mid']:.4f}, c2={a['cal_4d_confined_b0p85_cold_mustfail']['creutz2_mid']:.3f})",
        "",
        f"[P31B] PASS={b['passed']} | Bulk ctrl L6 chi_o1={b['pure_bulk_control_l6']['chi_out1']:+.4f} | Phase Scan (L4=6, Lw=16, b_bulk=0.40): Confined b=0.70 1/a={ps['n6_b0p70_confined_mustfail']['cold']['inv_alpha_mc']:+.2f} (mon={ps['n6_b0p70_confined_mustfail']['cold']['mon_par_mid']:.3f}, c2={ps['n6_b0p70_confined_mustfail']['cold']['creutz2_mid']:.3f}) | Dim-Crossover b=0.85 1/a={ps['n6_b0p85_dim_crossover']['cold']['inv_alpha_mc']:.2f} | Path A QED b=1.02 N=(6,7) -> 1/a=({ps['n6_b1p02_qed_sharp']['cold']['inv_alpha_mc']:.2f}, {ps['n7_b1p02_qed_sharp']['cold']['inv_alpha_mc']:.2f}) [target 60.77] | EW b=1.10 N=(9,10) -> 1/a=({ps['n9_b1p10_ew_sharp']['cold']['inv_alpha_mc']:.2f}, {ps['n10_b1p10_ew_sharp']['cold']['inv_alpha_mc']:.2f}) [target 103.98]",
        f"  Matched-Budget Walls (sum_bp=3.72, sum_bt=3.10, hot_cooled): Sharp 1/a={wl['sharp_step_hot']['inv_alpha_mc']:.2f} (mon_edge={wl['sharp_step_hot']['mon_par_edge']:.4f}) -> dw=(0.8, 1.5, 2.0) 1/a=({wl['smooth_dw0p8_hot']['inv_alpha_mc']:.2f}, {wl['smooth_dw1p5_hot']['inv_alpha_mc']:.2f}, {wl['smooth_dw2p0_hot']['inv_alpha_mc']:.2f}), mon_edge=({wl['smooth_dw0p8_hot']['mon_par_edge']:.4f}, {wl['smooth_dw1p5_hot']['mon_par_edge']:.4f}, {wl['smooth_dw2p0_hot']['mon_par_edge']:.4f})",
        f"  Stretch & Interlayer Decoupling (N=6): secant dln(1/a)/dsig (0.05, 0.25)=({ss['dln_inv_alpha_mc_secant_0_to_0p05']:.3f}, {ss['dln_inv_alpha_mc_secant_0_to_0p25']:.3f}), beta_a_secant=({ss['beta_alpha_mc_secant_0_to_0p05']:+.3f}, {ss['beta_alpha_mc_secant_0_to_0p25']:+.3f}) | sig=2.50 DECOUPLED MUST-FAIL (cold/hot): pt=({dl['sig_2p50_cold_decoupled_mustfail']['plaq_perp_mid']:.3f}, {dl['sig_2p50_hot_cooled_decoupled_mustfail']['plaq_perp_mid']:.3f}), mon_perp=({dl['sig_2p50_cold_decoupled_mustfail']['mon_perp_mid']:.4f}, {dl['sig_2p50_hot_cooled_decoupled_mustfail']['mon_perp_mid']:.4f}), KK1 o_in=({dl['sig_2p50_cold_decoupled_mustfail']['kk_modes'][0]['chi_in1']:+.2f}+-{dl['sig_2p50_cold_decoupled_mustfail']['kk_modes'][0]['chi_in1_se']:.2f}, {dl['sig_2p50_hot_cooled_decoupled_mustfail']['kk_modes'][0]['chi_in1']:+.2f}+-{dl['sig_2p50_hot_cooled_decoupled_mustfail']['kk_modes'][0]['chi_in1_se']:.2f})",
        "",
        f"[P31C] PASS={c['passed']} | Multi-Size FSS (L4=6->8->10, Lw=16, N=6): Sharp cold/hot 1/a=({fsh['L4_6_cold']['inv_alpha_mc']:.2f}/{fsh['L4_6_hot']['inv_alpha_mc']:.2f}, {fsh['L4_8_cold']['inv_alpha_mc']:.2f}/{fsh['L4_8_hot']['inv_alpha_mc']:.2f}, {fsh['L4_10_cold']['inv_alpha_mc']:.2f}/{fsh['L4_10_hot']['inv_alpha_mc']:.2f}) -> amp_16={msh['inv_alpha_amp_fit']:.2f}+-{msh['inv_alpha_amp_se']:.2f} (M_d^2={msh['m_d2_fit']:+.4f}+-{msh['m_d2_se']:.4f}, chi2/1={msh['chi2']:.2f}, nom M_d<{msh['m_d_upper_95_nominal']:.3f} a^-1; slab_only={mshs['inv_alpha_amp_fit']:.2f}; fixed-L10 corr-JK amp={mfm['inv_alpha_amp_fit']:.2f}+-{mfm['inv_alpha_amp_se']:.2f}, M_d^2={mfm['m_d2_fit']:+.4f}+-{mfm['m_d2_se']:.4f}); 5x5 KK eig_min(L10)={fsh['L4_10_cold']['kk_mat_in_eig_min']:.3f}+-{fsh['L4_10_cold']['kk_mat_in_eig_min_se']:.3f}, m_diag=({', '.join(kk10)}); mon_exp={fsh['L4_10_cold']['mon_expulsion_ratio']:.0f}x; L8 c2/c3={fsh['L4_8_cold']['creutz2_mid']:.3f}/{fsh['L4_8_cold']['creutz3_mid']:.3f}",
        f"  Matched Smooth dw=1.5 FSS: 1/a=({fsm['L4_6_cold']['inv_alpha_mc']:.2f}, {fsm['L4_8_cold']['inv_alpha_mc']:.2f}, {fsm['L4_10_cold']['inv_alpha_mc']:.2f}) -> amp={msm['inv_alpha_amp_fit']:.2f}+-{msm['inv_alpha_amp_se']:.2f} (M_d^2={msm['m_d2_fit']:+.4f}+-{msm['m_d2_se']:.4f}, chi2/1={msm['chi2']:.2f}) | Pure-bulk L8 chi_o1={c['pure_bulk_control_l8']['chi_out1']:+.4f} | Confined L8 chi_o1={fcf['L4_8_cold']['chi_out1']:+.3f} (c2={fcf['L4_8_cold']['creutz2_mid']:.3f}) | External 2L QED RG: N=6 -> {rgb['sharp_n6_amp_inv_alpha_ir_2l']:.2f}, N=7 -> {rgb['sharp_n7_l6_inv_alpha_ir_2l']:.2f} (obs 137.04)",
    ]
    return "\n".join(lines) + "\n"


def main() -> int:
    t0 = time.perf_counter()
    with warnings.catch_warnings(record=True) as caught_warnings:
        warnings.simplefilter("always")
        lib = _load_c_kernel()
        p31a = run_p31a(lib)
        p31b = run_p31b(lib)
        p31c = run_p31c(lib, p31a, p31b)
        valid_modules = bool(validate_results(p31a, p31b, p31c))
        elapsed = time.perf_counter() - t0
        n_passed = sum(1 for m in (p31a, p31b, p31c) if m.get("passed") is True)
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
                "P31A": p31a,
                "P31B": p31b,
                "P31C": p31c,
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
