#!/usr/bin/env python3
"""
Sprint 24 Active (S24A):
Kill-First 5D Villain Magnetic-Sheet Diagnostic Screen:
  - S24A-G1: Numerical reproduction of external Bulk/Stack lower-bound formulas,
    independent (D, X) Wall metastability verification on S23A-G2, and moving-wall
    positivity audit (naive arithmetic q=pi obstruction ~1/a_z^2, bare Gaussian
    Gram-overlap prefactor S_pref ~1/a_z, exact uncoupled 1-cube cancellation of
    S_pref against -(u-v)^2/(4(u+v)) m^2 at small u, and negative-tau_in S^2 cell).
  - S24A-G2: 5D Villain C Monte Carlo Engine (Gaussian link heat-bath + overrelaxation
    + high-accuracy truncated discrete-Gaussian plaquette heat-bath + global harmonic
    flux update + gauge-compensated W-slice normal-plaquette ramp heat-bath), verifying
    full-array ramp/rebuild identities, isotropic pure-Maxwell Y_5 helicity (beta=0.05),
    approximate finite-volume beta=0 duality on 6^5, kinetic phase-bracket jumps and
    single-pole dual lattice response mass M(beta), and a=1/4 negative-tau ramp mixing.
  - S24A-G3: Continuous-z screen at beta = 0.35 across a = 1, 1/2, 1/4 with a single
    shared bulk free-energy table between thermodynamic integration and the wall solver,
    live-link chirality target masses M_w = 1.4 (a=1) and 1.8 (a=1/2, 1/4) on quenched
    U=1 links (dz=1/12, L=6), converged stationary wall stability gates, and matched-
    excursion (0.64) live-slab 4D photon stiffness vs no-core MUST-FAIL control.
  - S24A-G4: Fully discrete a = 1 Villain screen at beta = 0.40 (honoring Ledger Rule A.3):
    4-shift harmonic pinning screen (b=1 steep MUST-FAIL vs b=3 gentle/short), matched-
    width and matched-endpoint MC interface tensions (b=1 long, b=3 long, b=3 short) with
    a single consistent bulk functional, exact discrete a=1 5D Euclidean Shamir-Wilson sea
    (bare midpoint-chord anomaly + explicit local quadratic counterterm modification),
    phenomenological 1.2*ln cosh overlap-prefactor proxy, and bond vs site registry table.

Zero AST Assert, zero _scratch reads, 100% self-contained C library compiled into
a temporary directory cleaned up automatically at exit.
"""
from __future__ import annotations

import ctypes
import json
import math
import os
import subprocess
import sys
import tempfile
import time
from functools import lru_cache
from itertools import combinations_with_replacement
from pathlib import Path

import mpmath as mp
import numpy as np
import scipy.linalg as la
from scipy.interpolate import CubicSpline, PchipInterpolator
from scipy.optimize import brentq

TIER1_DIR = Path(__file__).resolve().parent
RESULTS_DIR = TIER1_DIR / "results"
if str(TIER1_DIR) not in sys.path:
    sys.path.insert(0, str(TIER1_DIR))

import s21a_smooth_conversion_live_vacuum_and_tilted_cones as s21a
import s23a_matter_pitch_pinning_villain_sheets_and_cone as s23a

PI_LOAD = float(s21a.PI_LOAD)
V_REL = float(s21a.V_REL)
MU_REL = float(s21a.MU_REL)
K_TARGET = float(s21a.K_TARGET)
TF_BASE = 0.1996036
T_BUDGET = 0.738


# ---------------------------------------------------------------------------
# Embedded 5D Villain C Monte Carlo Engine (compiled into TemporaryDirectory)
# Includes:
#   1. Gaussian link heat-bath + overrelaxation (A)
#   2. Truncated discrete-Gaussian single-plaquette heat-bath (n)
#   3. Global harmonic flux heat-bath (w_p -> w_p + k, preserving m = dn)
#   4. Gauge-compensated normal-plaquette ramp heat-bath (n_{mu,z} + W-slice
#      linear ramp in A_mu, mitigating the exp(-2 pi^2 beta / a_z) barrier as a_z -> 0)
# ---------------------------------------------------------------------------
_VILLAIN5D_C_SRC = r"""
#include <math.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

enum { D = 5, NP = 10, NC = 10 };
typedef struct { int cube, dir, sgn; } PC;

typedef struct {
    int L[D], Lz;
    long V;
    double beta, az;
    double bp[NP];
    double harm[NP];
    long harm_int[NP];
    int *nn, *zc;
    double *A, *F, *tau_in, *tau_sp;
    int *n, *m;
    int pa[NP], pb[NP], pid[D][D], ca[NC], cb[NC], cc[NC], cid[D][D][D];
    PC pc[NP][3];
    uint64_t s[4];
    double zx[129], zr[128];
} Sim;

static inline uint64_t rotl(uint64_t x, int k) { return (x << k) | (x >> (64 - k)); }
static inline uint64_t nxt(Sim *S) {
    uint64_t r = rotl(S->s[0] + S->s[3], 23) + S->s[0], t = S->s[1] << 17;
    S->s[2] ^= S->s[0]; S->s[3] ^= S->s[1]; S->s[1] ^= S->s[2]; S->s[0] ^= S->s[3];
    S->s[2] ^= t; S->s[3] = rotl(S->s[3], 45);
    return r;
}
static inline double uni(Sim *S) { return (nxt(S) >> 11) * (1.0 / 9007199254740992.0); }
static void seed_rng(Sim *S, uint64_t z) {
    for (int i = 0; i < 4; i++) {
        z += 0x9e3779b97f4a7c15ULL; uint64_t q = z;
        q = (q ^ (q >> 30)) * 0xbf58476d1ce4e5b9ULL;
        q = (q ^ (q >> 27)) * 0x94d049bb133111ebULL;
        S->s[i] = q ^ (q >> 31);
    }
}
static const double ZR = 3.442619855899;
static void zig_init(Sim *S) {
    const double vn = 9.91256303526217e-3;
    double f = exp(-0.5 * ZR * ZR);
    S->zx[0] = vn / f; S->zx[1] = ZR; S->zx[128] = 0.0;
    for (int i = 2; i < 128; i++)
        S->zx[i] = sqrt(-2.0 * log(vn / S->zx[i - 1] + exp(-0.5 * S->zx[i - 1] * S->zx[i - 1])));
    for (int i = 0; i < 128; i++) S->zr[i] = S->zx[i + 1] / S->zx[i];
}
static inline double gaus(Sim *S) {
    for (;;) {
        uint64_t r = nxt(S); int i = (int)(r & 127);
        double u = 2.0 * ((r >> 11) * (1.0 / 9007199254740992.0)) - 1.0;
        if (fabs(u) < S->zr[i]) return u * S->zx[i];
        if (i == 0) {
            double x, y;
            do { x = -log(uni(S) + 1e-300) / ZR; y = -log(uni(S) + 1e-300); } while (y + y < x * x);
            return u < 0 ? -(ZR + x) : ZR + x;
        }
        double x = u * S->zx[i];
        double f0 = exp(-0.5 * (S->zx[i] * S->zx[i] - x * x));
        double f1 = exp(-0.5 * (S->zx[i + 1] * S->zx[i + 1] - x * x));
        if (f1 + uni(S) * (f0 - f1) < 1.0) return x;
    }
}
static inline int sample_dgauss(Sim *S, double a, double b) {
    /* Sample integer k with prob proportional to exp(-(a k^2 + b k)), a > 0. */
    if (a <= 1e-12) return 0;
    if (a - fabs(b) > 42.0) return 0;
    double c0 = -b / (2.0 * a);
    int k0 = (int)llround(c0);
    int hw = a > 3.0 ? 2 : (int)ceil(7.0 / sqrt(2.0 * a)) + 1;
    if (hw > 31) hw = 31;
    double w[64], Z = 0.0;
    double y0 = k0 - c0;
    for (int j = -hw; j <= hw; j++) {
        double y = k0 + j - c0;
        double val = exp(-a * (y * y - y0 * y0));
        w[j + hw] = val;
        Z += val;
    }
    double u = uni(S) * Z;
    int j = 0;
    while (j < 2 * hw && u >= w[j]) { u -= w[j]; j++; }
    return k0 + j - hw;
}

#define UP(S, x, i) ((S)->nn[(x) * 2 * D + 2 * (i)])
#define DN(S, x, i) ((S)->nn[(x) * 2 * D + 2 * (i) + 1])
static inline double tauc(const Sim *S, long x, int q) {
    return S->cc[q] == D - 1 ? S->tau_sp[S->zc[x]] : S->tau_in[S->zc[x]];
}

static void rebuild(Sim *S) {
    for (long x = 0; x < S->V; x++) {
        for (int p = 0; p < NP; p++) {
            int a = S->pa[p], b = S->pb[p];
            S->F[x * NP + p] = S->A[x * D + a] + S->A[(long)UP(S, x, a) * D + b]
                             - S->A[(long)UP(S, x, b) * D + a] - S->A[x * D + b]
                             + 2.0 * M_PI * S->n[x * NP + p] + S->harm[p];
        }
        for (int q = 0; q < NC; q++) {
            int bc = S->pid[S->cb[q]][S->cc[q]];
            int ac = S->pid[S->ca[q]][S->cc[q]];
            int ab = S->pid[S->ca[q]][S->cb[q]];
            S->m[x * NC + q] = S->n[(long)UP(S, x, S->ca[q]) * NP + bc] - S->n[x * NP + bc]
                             - S->n[(long)UP(S, x, S->cb[q]) * NP + ac] + S->n[x * NP + ac]
                             + S->n[(long)UP(S, x, S->cc[q]) * NP + ab] - S->n[x * NP + ab];
        }
    }
}

static double total_action(const Sim *S) {
    double s = 0.0;
    for (long x = 0; x < S->V; x++) {
        for (int p = 0; p < NP; p++) {
            double f = S->F[x * NP + p];
            s += 0.5 * S->bp[p] * f * f;
        }
        for (int q = 0; q < NC; q++) {
            double mv = (double)S->m[x * NC + q];
            s += 0.5 * tauc(S, x, q) * mv * mv;
        }
    }
    return s;
}

static void sweep_A(Sim *S, int over) {
    double w[D], sd[D];
    for (int mu = 0; mu < D; mu++) {
        w[mu] = 0.0;
        for (int nu = 0; nu < D; nu++) if (nu != mu) w[mu] += 2.0 * S->bp[S->pid[mu][nu]];
        sd[mu] = w[mu] > 0.0 ? 1.0 / sqrt(w[mu]) : 0.0;
    }
    for (long x = 0; x < S->V; x++) {
        for (int mu = 0; mu < D; mu++) {
            if (w[mu] <= 0.0) continue;
            double g = 0.0, *f[8]; int sg[8], k = 0;
            for (int nu = 0; nu < D; nu++) {
                if (nu == mu) continue;
                int p = S->pid[mu][nu], e = mu < nu ? 1 : -1;
                double *f1 = S->F + x * NP + p;
                double *f2 = S->F + (long)DN(S, x, nu) * NP + p;
                g += S->bp[p] * e * (*f1 - *f2);
                f[k] = f1; sg[k++] = e;
                f[k] = f2; sg[k++] = -e;
            }
            double d = over ? -2.0 * g / w[mu] : -g / w[mu] + sd[mu] * gaus(S);
            S->A[x * D + mu] += d;
            for (int j = 0; j < 8; j++) *f[j] += sg[j] * d;
        }
    }
}

static void sweep_n(Sim *S) {
    for (long x = 0; x < S->V; x++) {
        for (int p = 0; p < NP; p++) {
            double *f = S->F + x * NP + p;
            double b = 2.0 * M_PI * S->bp[p] * (*f);
            double a = 2.0 * M_PI * M_PI * S->bp[p];
            int *mp[6], sg[6], k = 0;
            for (int j = 0; j < 3; j++) {
                PC q = S->pc[p][j];
                long xd = DN(S, x, q.dir);
                int *m1 = S->m + x * NC + q.cube;
                int *m2 = S->m + xd * NC + q.cube;
                double t1 = tauc(S, x, q.cube), t2 = tauc(S, xd, q.cube);
                b += q.sgn * (t2 * (*m2) - t1 * (*m1));
                a += 0.5 * (t1 + t2);
                mp[k] = m1; sg[k++] = -q.sgn;
                mp[k] = m2; sg[k++] = q.sgn;
            }
            int dk = sample_dgauss(S, a, b);
            if (dk) {
                S->n[x * NP + p] += dk;
                *f += 2.0 * M_PI * dk;
                for (int i = 0; i < 6; i++) *mp[i] += sg[i] * dk;
            }
        }
    }
}

static void sweep_harm(Sim *S) {
    if (S->beta <= 0.0) return;
    for (int p = 0; p < NP; p++) {
        double step = 2.0 * M_PI / ((double)S->L[S->pa[p]] * (double)S->L[S->pb[p]]);
        double sumF = 0.0;
        for (long x = 0; x < S->V; x++) sumF += S->F[x * NP + p];
        double a = 0.5 * S->bp[p] * (double)S->V * step * step;
        double b = S->bp[p] * step * sumF;
        int dk = sample_dgauss(S, a, b);
        if (dk) {
            S->harm_int[p] += dk;
            double d = step * dk;
            S->harm[p] += d;
            for (long x = 0; x < S->V; x++) S->F[x * NP + p] += d;
        }
    }
}

/* Gauge-compensated normal-plaquette ramp heat-bath for W >= 2 (eliminates 1/az barrier). */
static void ramp_coeffs(Sim *S, long x, int mu, int W, double *a_out, double *b_out) {
    int p = S->pid[mu][D - 1];
    double step_n = 2.0 * M_PI / (double)W;
    double a = 0.0, b = 0.0;
    long xr = x;
    for (int r = 0; r < W; r++) {
        a += 0.5 * S->bp[p] * step_n * step_n;
        b += S->bp[p] * S->F[xr * NP + p] * step_n;
        if (r > 0) {
            double dAr = 2.0 * M_PI * (1.0 - (double)r / (double)W);
            for (int nu = 0; nu < 4; nu++) {
                if (nu == mu) continue;
                int qp = S->pid[mu][nu], e = mu < nu ? 1 : -1;
                double c1 = e * dAr, c2 = -e * dAr;
                a += 0.5 * S->bp[qp] * (c1 * c1 + c2 * c2);
                b += S->bp[qp] * (S->F[xr * NP + qp] * c1 + S->F[(long)DN(S, xr, nu) * NP + qp] * c2);
            }
        }
        xr = UP(S, xr, D - 1);
    }
    for (int j = 0; j < 3; j++) {
        PC q = S->pc[p][j];
        long xd = DN(S, x, q.dir);
        double t1 = tauc(S, x, q.cube), t2 = tauc(S, xd, q.cube);
        b += q.sgn * (t2 * S->m[xd * NC + q.cube] - t1 * S->m[x * NC + q.cube]);
        a += 0.5 * (t1 + t2);
    }
    *a_out = a;
    *b_out = b;
}

static void apply_ramp(Sim *S, long x, int mu, int W, int dk) {
    int p = S->pid[mu][D - 1];
    double step_n = 2.0 * M_PI * dk / (double)W;
    S->n[x * NP + p] += dk;
    long xr = x;
    for (int r = 0; r < W; r++) {
        S->F[xr * NP + p] += step_n;
        if (r > 0) {
            double dAr = 2.0 * M_PI * dk * (1.0 - (double)r / (double)W);
            S->A[xr * D + mu] += dAr;
            for (int nu = 0; nu < 4; nu++) {
                if (nu == mu) continue;
                int qp = S->pid[mu][nu], e = mu < nu ? 1 : -1;
                S->F[xr * NP + qp] += e * dAr;
                S->F[(long)DN(S, xr, nu) * NP + qp] -= e * dAr;
            }
        }
        xr = UP(S, xr, D - 1);
    }
    for (int j = 0; j < 3; j++) {
        PC q = S->pc[p][j];
        long xd = DN(S, x, q.dir);
        S->m[x * NC + q.cube] -= q.sgn * dk;
        S->m[xd * NC + q.cube] += q.sgn * dk;
    }
}

static void sweep_n_perp_ramp(Sim *S, int W) {
    if (W < 2 || W >= S->Lz) return;
    for (long x = 0; x < S->V; x++) {
        for (int mu = 0; mu < 4; mu++) {
            double a = 0.0, b = 0.0;
            ramp_coeffs(S, x, mu, W, &a, &b);
            int dk = sample_dgauss(S, a, b);
            if (dk) apply_ramp(S, x, mu, W, dk);
        }
    }
}

static Sim *sim_create(const int *L_in, double beta, double az, const double *tin, const double *tsp, int start, double hotthr, uint64_t seed) {
    Sim *S = (Sim *)calloc(1, sizeof(Sim));
    for (int i = 0; i < D; i++) S->L[i] = L_in[i];
    S->beta = beta; S->az = az; S->Lz = S->L[D - 1];
    int k = 0;
    for (int a = 0; a < D; a++) for (int b = a + 1; b < D; b++) { S->pa[k] = a; S->pb[k] = b; S->pid[a][b] = S->pid[b][a] = k++; }
    k = 0;
    for (int a = 0; a < D; a++) for (int b = a + 1; b < D; b++) for (int c = b + 1; c < D; c++) { S->ca[k] = a; S->cb[k] = b; S->cc[k] = c; S->cid[a][b][c] = k++; }
    for (int p = 0; p < NP; p++) {
        int j = 0, a = S->pa[p], b = S->pb[p];
        for (int r = 0; r < D; r++) {
            if (r == a || r == b) continue;
            PC q = {0, r, 1};
            if (r < a) q.cube = S->cid[r][a][b];
            else if (r < b) { q.cube = S->cid[a][r][b]; q.sgn = -1; }
            else q.cube = S->cid[a][b][r];
            S->pc[p][j++] = q;
        }
        S->bp[p] = (S->pb[p] == D - 1) ? beta / az : beta * az;
    }
    S->V = 1; for (int i = 0; i < D; i++) S->V *= S->L[i];
    S->nn = (int *)malloc(sizeof(int) * S->V * 2 * D);
    S->zc = (int *)malloc(sizeof(int) * S->V);
    S->A = (double *)calloc(S->V * D, sizeof(double));
    S->F = (double *)calloc(S->V * NP, sizeof(double));
    S->n = (int *)calloc(S->V * NP, sizeof(int));
    S->m = (int *)calloc(S->V * NC, sizeof(int));
    S->tau_in = (double *)malloc(sizeof(double) * S->Lz);
    S->tau_sp = (double *)malloc(sizeof(double) * S->Lz);
    for (int z = 0; z < S->Lz; z++) { S->tau_in[z] = tin[z]; S->tau_sp[z] = tsp[z]; }
    for (long x = 0; x < S->V; x++) {
        long y = x, st = 1;
        for (int i = 0; i < D; i++) {
            int c = (int)(y % S->L[i]); y /= S->L[i];
            S->nn[x * 2 * D + 2 * i] = (int)(x + (c + 1 == S->L[i] ? -(long)(S->L[i] - 1) * st : st));
            S->nn[x * 2 * D + 2 * i + 1] = (int)(x + (c == 0 ? (long)(S->L[i] - 1) * st : -st));
            st *= S->L[i];
            if (i == D - 1) S->zc[x] = c;
        }
    }
    seed_rng(S, seed); zig_init(S);
    for (long x = 0; x < S->V; x++) {
        int hot = (start == 1) || (start == 2 && S->zc[x] < S->Lz / 2) || (start == 3 && S->tau_in[S->zc[x]] < hotthr);
        if (hot) for (int p = 0; p < NP; p++) S->n[x * NP + p] = (int)floor(3.0 * uni(S)) - 1;
    }
    rebuild(S);
    return S;
}

static void sim_free(Sim *S) {
    free(S->nn); free(S->zc); free(S->A); free(S->F); free(S->n); free(S->m);
    free(S->tau_in); free(S->tau_sp); free(S);
}

/* Exposed C API */
void villain_verify_identities(double beta, double az, double tau_in_val, double tau_sp_val, int ramp_W, double *out_errs) {
    /* out_errs[0]: max rel action err; out_errs[1]: max abs action err; out_errs[2]: max full-array F/m rebuild err */
    int L[D] = {4, 4, 4, 4, (int)llround(4.0 / az)};
    double *tin = (double *)malloc(sizeof(double) * L[4]);
    double *tsp = (double *)malloc(sizeof(double) * L[4]);
    for (int z = 0; z < L[4]; z++) { tin[z] = tau_in_val; tsp[z] = tau_sp_val; }
    Sim *S = sim_create(L, beta, az, tin, tsp, 1, 0.0, 999);
    sweep_A(S, 0); sweep_n(S); sweep_harm(S);
    double max_rel = 0.0, max_abs = 0.0, max_arr = 0.0;
    double *F_save = (double *)malloc(sizeof(double) * (size_t)S->V * NP);
    int *m_save = (int *)malloc(sizeof(int) * (size_t)S->V * NC);
    for (int trial = 0; trial < 20; trial++) {
        long x = (long)(nxt(S) % (uint64_t)S->V);
        int mu = (int)(nxt(S) % 4);
        int dk = (trial % 2 == 0) ? 1 : -2;
        double s0 = total_action(S);
        double a = 0.0, b = 0.0;
        ramp_coeffs(S, x, mu, ramp_W, &a, &b);
        apply_ramp(S, x, mu, ramp_W, dk);
        double s1 = total_action(S);
        double pred = a * dk * dk + b * dk;
        double abs_err = fabs((s1 - s0) - pred);
        double rel_err = abs_err / fmax(1.0, fabs(s0));
        if (abs_err > max_abs) max_abs = abs_err;
        if (rel_err > max_rel) max_rel = rel_err;
        /* Full-array verification that incremental F and m match rebuild(S) everywhere */
        memcpy(F_save, S->F, sizeof(double) * (size_t)S->V * NP);
        memcpy(m_save, S->m, sizeof(int) * (size_t)S->V * NC);
        rebuild(S);
        for (long i = 0; i < S->V * NP; i++) {
            double ferr = fabs(S->F[i] - F_save[i]);
            if (ferr > max_arr) max_arr = ferr;
        }
        for (long i = 0; i < S->V * NC; i++) {
            double merr = fabs((double)(S->m[i] - m_save[i]));
            if (merr > max_arr) max_arr = merr;
        }
    }
    free(F_save); free(m_save);
    sim_free(S); free(tin); free(tsp);
    out_errs[0] = max_rel;
    out_errs[1] = max_abs;
    out_errs[2] = max_arr;
}

void villain_run(
    const int *L_in, double beta, double az,
    const double *tin, const double *tsp,
    int start, double hotthr, int nth, int nme, int every, int nover,
    int use_harm, int ramp_W, int calc_corr, uint64_t seed,
    double *out_series,       /* [nme * 2]: <F^2>, <m^2> */
    double *out_rk_mean,      /* [D * 3]: mean <|m(p)|^2>/(6 V) */
    double *out_rk_err,       /* [D * 3]: 20-block SE */
    double *out_beta4_mean,   /* [4 * 3]: beta4(p) */
    double *out_beta4_err,    /* [4 * 3]: 20-block SE */
    double *out_layers,       /* [Lz * 4]: m2_in, m2_sp, f2_in, f2_sp */
    double *out_y5            /* [2]: Y5_mean, Y5_se (over 10 planes, 20 blocks) */
) {
    Sim *S = sim_create(L_in, beta, az, tin, tsp, start, hotthr, seed);
    for (int t = 0; t < nth; t++) {
        sweep_A(S, 0);
        for (int q = 0; q < nover; q++) sweep_A(S, 1);
        sweep_n(S);
        if (ramp_W >= 2) sweep_n_perp_ramp(S, ramp_W);
        if (use_harm) sweep_harm(S);
        if (t % 1000 == 999) rebuild(S);
    }
    int Lm = 0; for (int i = 0; i < D; i++) if (S->L[i] > Lm) Lm = S->L[i];
    double *lay = calc_corr ? (double *)malloc(sizeof(double) * Lm * NC) : NULL;
    double *mz = (double *)calloc(2 * S->Lz, sizeof(double));
    double *fz = (double *)calloc(2 * S->Lz, sizeof(double));
    double *rk_all = calc_corr ? (double *)calloc((size_t)nme * D * 3, sizeof(double)) : NULL;
    double *in_all = calc_corr ? (double *)calloc((size_t)nme * 4 * 3, sizeof(double)) : NULL;
    double *fsum2_all = (double *)calloc((size_t)nme, sizeof(double));
    double V4 = (double)S->V / (double)S->Lz;

    for (int t = 0; t < nme; t++) {
        for (int e = 0; e < every; e++) {
            sweep_A(S, 0);
            for (int q = 0; q < nover; q++) sweep_A(S, 1);
            sweep_n(S);
            if (ramp_W >= 2) sweep_n_perp_ramp(S, ramp_W);
            if (use_harm) sweep_harm(S);
        }
        if (t % 500 == 499) rebuild(S);
        double f2 = 0.0, m2 = 0.0;
        double sumF[NP] = {0};
        for (long x = 0; x < S->V; x++) {
            int z = S->zc[x];
            for (int p = 0; p < NP; p++) {
                double fv = S->F[x * NP + p];
                sumF[p] += fv;
                double q = fv * fv;
                f2 += q; fz[2 * z + (S->pb[p] == D - 1)] += q;
            }
            for (int q = 0; q < NC; q++) {
                double mv = (double)S->m[x * NC + q];
                double q2 = mv * mv;
                m2 += q2; mz[2 * z + (S->cc[q] == D - 1)] += q2;
            }
        }
        double fs2 = 0.0;
        for (int p = 0; p < NP; p++) fs2 += (sumF[p] * sumF[p]) / (double)S->V;
        fsum2_all[t] = fs2 / (double)NP;
        out_series[2 * t] = f2 / ((double)S->V * NP);
        out_series[2 * t + 1] = m2 / ((double)S->V * NC);

        if (calc_corr) {
            long st = 1;
            for (int mu = 0; mu < D; mu++) {
                memset(lay, 0, sizeof(double) * Lm * NC);
                for (long x = 0; x < S->V; x++) {
                    int kk = (int)((x / st) % S->L[mu]);
                    for (int q = 0; q < NC; q++) lay[kk * NC + q] += S->m[x * NC + q];
                }
                st *= S->L[mu];
                for (int j = 1; j <= 3; j++) {
                    double all = 0.0, in_v = 0.0, kv = 2.0 * M_PI * j / (double)S->L[mu];
                    for (int q = 0; q < NC; q++) {
                        if (S->ca[q] != mu && S->cb[q] != mu && S->cc[q] != mu) continue;
                        double re = 0.0, im = 0.0;
                        for (int i = 0; i < S->L[mu]; i++) {
                            re += cos(kv * i) * lay[i * NC + q];
                            im += sin(kv * i) * lay[i * NC + q];
                        }
                        double amp2 = re * re + im * im;
                        all += amp2;
                        if (mu < 4 && S->cc[q] != D - 1) in_v += amp2;
                    }
                    rk_all[(size_t)t * D * 3 + mu * 3 + (j - 1)] = all / (6.0 * (double)S->V);
                    if (mu < 4) in_all[(size_t)t * 12 + mu * 3 + (j - 1)] = in_v / 3.0;
                }
            }
        }
    }

    int nb = nme >= 20 ? 20 : (nme >= 4 ? 4 : 1);
    int bsz = nme / nb;
    if (calc_corr) {
        for (int mu = 0; mu < D; mu++) {
            for (int j = 0; j < 3; j++) {
                double bm[20] = {0}, mean = 0.0;
                for (int b = 0; b < nb; b++) {
                    for (int i = 0; i < bsz; i++) bm[b] += rk_all[(size_t)(b * bsz + i) * D * 3 + mu * 3 + j];
                    bm[b] /= (double)bsz; mean += bm[b];
                }
                mean /= (double)nb;
                double var = 0.0;
                if (nb > 1) { for (int b = 0; b < nb; b++) var += (bm[b] - mean) * (bm[b] - mean); var /= (double)(nb * (nb - 1)); }
                out_rk_mean[mu * 3 + j] = mean;
                out_rk_err[mu * 3 + j] = sqrt(var);
            }
        }
        for (int mu = 0; mu < 4; mu++) {
            for (int j = 0; j < 3; j++) {
                double qv = 2.0 * sin(M_PI * (j + 1) / (double)S->L[mu]);
                double B = beta * az;
                double kfac = 4.0 * M_PI * M_PI * B * B / (V4 * qv * qv);
                double bm[20] = {0}, mean = 0.0;
                for (int b = 0; b < nb; b++) {
                    for (int i = 0; i < bsz; i++) bm[b] += in_all[(size_t)(b * bsz + i) * 12 + mu * 3 + j];
                    bm[b] /= (double)bsz; mean += bm[b];
                }
                mean /= (double)nb;
                double var = 0.0;
                if (nb > 1) { for (int b = 0; b < nb; b++) var += (bm[b] - mean) * (bm[b] - mean); var /= (double)(nb * (nb - 1)); }
                out_beta4_mean[mu * 3 + j] = B * (double)S->Lz - kfac * mean;
                out_beta4_err[mu * 3 + j] = kfac * sqrt(var);
            }
        }
    }
    double ybm[20] = {0}, ymean = 0.0;
    for (int b = 0; b < nb; b++) {
        for (int i = 0; i < bsz; i++) ybm[b] += fsum2_all[b * bsz + i];
        ybm[b] /= (double)bsz;
        ybm[b] = beta - beta * beta * ybm[b];
        ymean += ybm[b];
    }
    ymean /= (double)nb;
    double yvar = 0.0;
    if (nb > 1) { for (int b = 0; b < nb; b++) yvar += (ybm[b] - ymean) * (ybm[b] - ymean); yvar /= (double)(nb * (nb - 1)); }
    out_y5[0] = ymean; out_y5[1] = sqrt(yvar);

    for (int z = 0; z < S->Lz; z++) {
        out_layers[4 * z + 0] = mz[2 * z] / ((double)nme * V4 * 4.0);
        out_layers[4 * z + 1] = mz[2 * z + 1] / ((double)nme * V4 * 6.0);
        out_layers[4 * z + 2] = fz[2 * z] / ((double)nme * V4 * 6.0);
        out_layers[4 * z + 3] = fz[2 * z + 1] / ((double)nme * V4 * 4.0);
    }

    if (lay) free(lay); free(mz); free(fz); if (rk_all) free(rk_all); if (in_all) free(in_all); free(fsum2_all);
    sim_free(S);
}
"""


class VillainEngine:
    def __init__(self):
        self._tmpdir = tempfile.TemporaryDirectory(prefix="s24a_villain_")
        c_path = Path(self._tmpdir.name) / "villain5d.c"
        so_path = Path(self._tmpdir.name) / "libvillain5d.so"
        c_path.write_text(_VILLAIN5D_C_SRC)
        subprocess.run(
            ["gcc", "-O3", "-shared", "-fPIC", "-o", str(so_path), str(c_path), "-lm"],
            check=True,
            capture_output=True,
        )
        self.lib = ctypes.CDLL(str(so_path))
        dp = ctypes.POINTER(ctypes.c_double)
        ip = ctypes.POINTER(ctypes.c_int)
        self.lib.villain_verify_identities.argtypes = [
            ctypes.c_double, ctypes.c_double, ctypes.c_double, ctypes.c_double, ctypes.c_int, dp,
        ]
        self.lib.villain_verify_identities.restype = None
        self.lib.villain_run.argtypes = [
            ip, ctypes.c_double, ctypes.c_double, dp, dp,
            ctypes.c_int, ctypes.c_double, ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_int,
            ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_uint64,
            dp, dp, dp, dp, dp, dp, dp,
        ]
        self.lib.villain_run.restype = None

    def close(self):
        self._tmpdir.cleanup()

    def verify_identities(self, beta=0.4, az=0.25, tau_in=0.1, tau_sp=2.8, ramp_W=4) -> dict[str, float]:
        errs = np.zeros(3, dtype=np.float64)
        self.lib.villain_verify_identities(beta, az, tau_in, tau_sp, ramp_W, errs.ctypes.data_as(ctypes.POINTER(ctypes.c_double)))
        return {
            "max_rel_action_err": float(errs[0]),
            "max_abs_action_err": float(errs[1]),
            "max_full_array_rebuild_err": float(errs[2]),
        }

    def run(
        self, L, beta: float, az: float, tau_in, tau_sp,
        start: int, nth: int, nme: int, every: int = 2, nover: int = 1,
        hotthr: float = 0.0, use_harm: int = 1, ramp_W: int = 0, seed: int = 1, calc_corr: int = 0,
    ):
        L_arr = np.ascontiguousarray(L, dtype=np.int32)
        Lz = int(L_arr[4])
        tin = np.ascontiguousarray(np.full(Lz, tau_in, dtype=np.float64) if np.isscalar(tau_in) else tau_in, dtype=np.float64)
        tsp = np.ascontiguousarray(np.full(Lz, tau_sp, dtype=np.float64) if np.isscalar(tau_sp) else tau_sp, dtype=np.float64)
        series = np.zeros((nme, 2), dtype=np.float64)
        rk_m = np.zeros((5, 3), dtype=np.float64)
        rk_e = np.zeros((5, 3), dtype=np.float64)
        b4_m = np.zeros((4, 3), dtype=np.float64)
        b4_e = np.zeros((4, 3), dtype=np.float64)
        layers = np.zeros((Lz, 4), dtype=np.float64)
        y5 = np.zeros(2, dtype=np.float64)
        self.lib.villain_run(
            L_arr.ctypes.data_as(ctypes.POINTER(ctypes.c_int)),
            float(beta), float(az),
            tin.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            tsp.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            int(start), float(hotthr), int(nth), int(nme), int(every), int(nover),
            int(use_harm), int(ramp_W), int(calc_corr), ctypes.c_uint64(seed),
            series.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            rk_m.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            rk_e.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            b4_m.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            b4_e.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            layers.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            y5.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        )
        return {
            "series": series,
            "F2_mean": float(series[:, 0].mean()),
            "m2_mean": float(series[:, 1].mean()),
            "density_per_z": float((4.0 * layers[:, 0].mean() + 6.0 * layers[:, 1].mean() / az) / 10.0),
            "rk_mean": rk_m,
            "rk_err": rk_e,
            "beta4_mean": b4_m,
            "beta4_err": b4_e,
            "layers": layers,
            "Y5_mean": float(y5[0]),
            "Y5_se": float(y5[1]),
        }


def s_profile(z, D_val: float, b_val: float):
    y = lambda h: np.sin(0.5 * math.pi * h)
    return 0.5 * (1.0 - y(np.tanh((z + 0.5 * D_val) / b_val)) * y(np.tanh((z - 0.5 * D_val) / b_val)))


def cont_z_couplings(t_fn, z: np.ndarray, a: float):
    return a * t_fn(z), t_fn(z + 0.5 * a) - 2.0 * math.log(a)


# ---------------------------------------------------------------------------
# Gate 1: Analytic Bulk/Stack/Wall Foundations + Landmine A Positivity No-Go
# ---------------------------------------------------------------------------
def _theta_log(a: float) -> float:
    return math.log1p(2.0 * (sum(math.exp(-a * i * i) for i in range(1, 18)) + math.exp(-324.0 * a) / (1.0 - math.exp(-37.0 * a))))


@lru_cache(None)
def _cosine_moments_5d(N_m: int = 96) -> np.ndarray:
    u = [1] + [0] * N_m
    for _ in range(5):
        u = [sum(math.comb(2 * j, 2 * i) * u[j - i] * math.comb(2 * i, i) for i in range(j + 1)) for j in range(N_m + 1)]
    return np.array([u[j] / (10.0 ** (2 * j)) for j in range(1, N_m + 1)], dtype=float)


@lru_cache(None)
def _bulk_W_bounds_inf(beta: float, t: float):
    c = 4.0 * math.pi * math.pi * beta
    u = _cosine_moments_5d()
    N_m = len(u)
    m = np.arange(1, N_m + 1, dtype=float)
    p = 10.0 * t / (c + 10.0 * t)
    q = p ** (2.0 * m)
    g = 1.5 * (math.log(10.0) - float(np.sum(u / (2.0 * m)))) - 3.0 * (math.log((c + 10.0 * t) / (2.0 * math.pi)) - float(np.sum(u * q / (2.0 * m))))
    rem = ((5.0 * math.pi / 16.0) ** 2.5) * (N_m ** (-2.5)) / 2.5
    lo, hi = g - 1.5 * rem, g + 3.0 * rem * (p ** (2 * N_m + 2))
    ve = 0.6 * beta + 6.0 * t / (4.0 * math.pi * math.pi)
    vm = 0.6 * 10.0 / (c + 10.0 * t) * (1.0 - (1.0 - p) * float(np.sum(u * (p ** (2.0 * m - 1.0)))))
    up1 = 6.0 * _theta_log(0.5 / vm) if vm <= 1.0 else float("inf")
    up2 = hi + 6.0 * _theta_log(0.5 / ve) if ve <= 1.0 else float("inf")
    return max(0.0, lo), min(up1, up2)


def _bulk_chord_and_stack_floor(beta: float, e: float, i_val: float, nbin: int = 512, boost: float = 0.0, tf: float = 0.1996):
    x = np.linspace(0.0, 1.0, 81)
    a_b, b_b = _bulk_W_bounds_inf(beta, e), _bulk_W_bounds_inf(beta, i_val)
    y = np.maximum(0.0, (1.0 - x) * a_b[0] + x * b_b[0] - np.array([_bulk_W_bounds_inf(beta, e + s * (i_val - e))[1] for s in x]))
    hull = [0]
    for j in range(1, len(x)):
        while len(hull) >= 2:
            v, w = hull[-2:]
            if (y[w] - y[v]) * (j - w) > (y[j] - y[w]) * (w - v):
                break
            hull.pop()
        hull.append(j)
    xh, yh = x[hull], y[hull]
    delta_lb = max(0.0, a_b[0] - b_b[1])

    u = np.linspace(0.0, 2.0, nbin + 1)
    s = np.sin(u * math.pi / 4.0) ** 2
    z = np.log(e + (i_val - e) * s)
    pv = np.interp(s, xh, yh)
    w = np.minimum(pv[:-1], pv[1:])
    lam = np.arange(17) / 16.0
    b_arr = np.array([2.5, 3.0])[:, None]
    t_g = 0.75 * tf * b_arr
    f = np.zeros((nbin, 2, len(lam)))
    for j in range(1, nbin):
        h = (u[j] - u[1:j + 1]) ** 2
        jump = 1.2 * boost * np.log(np.cosh(0.5 * (z[j] - z[1:j + 1])))
        f[j] = w[j] + np.min(f[:j] + jump[:, None, None] + 0.5 * t_g * lam * h[:, None, None], axis=0)
    T = np.min((2.0 * f - w[:, None, None])[s[1:] >= 0.8], axis=0)
    c_val = 1.0 / (3.0 * 7.0 * b_arr)
    T_tot = (T + 2.0 * tf * (np.sqrt(1.0 - lam + c_val * c_val) - c_val)).max(axis=1)
    return {
        "delta_lb": float(delta_lb),
        "peak_chord": float(np.max(yh)),
        "T_b2p5": float(T_tot[0]),
        "T_b3p0": float(T_tot[1]),
    }


def _s2_transfer_min_eig(beta: float, tau: float, M_cut: int = 8) -> float:
    """Gauge-projected S^2 2-plaquette cell transfer matrix min eigenvalue (S23A-G3 cochain cell).
    Tests whether negative tau_in at beta > 0 breaks single-step reflection positivity.
    """
    n_vals = np.arange(-2, 3)
    f_grid = np.linspace(-1.2, 1.2, 5)
    states = [(f, n1, n2) for f in f_grid for n1 in n_vals for n2 in n_vals]
    ns = len(states)
    T_mat = np.zeros((ns, ns))
    m_vals = np.arange(-M_cut, M_cut + 1)
    for i, (fa, n1a, n2a) in enumerate(states):
        for j, (fb, n1b, n2b) in enumerate(states):
            df = fa - fb
            dn1 = n1a - n1b
            dn2 = n2a - n2b
            exps = -0.25 * beta * (df + 2.0 * math.pi * m_vals) ** 2 - 0.5 * tau * ((dn1 - m_vals) ** 2 + (dn2 + m_vals) ** 2)
            # Guard against overflow if tau < 0 drives unbounded large m
            if float(np.max(exps)) > 500.0:
                return float("-inf")
            T_mat[i, j] = math.sqrt(math.pi / beta) * float(np.sum(np.exp(exps)))
    T_mat = 0.5 * (T_mat + T_mat.T)
    eigs = np.linalg.eigvalsh(T_mat)
    return float(eigs[0])


def _s23a_eval_exact(phi: np.ndarray, me: float, b_val: float, N_s: int, L: int, j: int, reg: str):
    """Exact energy, gradient, Hessian of S23A-G2 Hamiltonian calling s23a._eval_nonlocal_sea."""
    n = N_s * j + int(reg == "site")
    dt = 1.0 / j
    tg = 0.75 * b_val * TF_BASE
    t_arr = np.array([tg, tg, 1.0])
    free = np.arange(3 * n).reshape(3, -1)[:, 1:-1].ravel()
    lap = np.diff(np.eye(n), axis=0)
    lap = lap.T @ lap / (dt * dt)
    ii = np.arange(n)
    sh = 0 if reg == "site" else (j - 1) // 2
    row = slice(sh, N_s * j, j)

    h = phi[:2]
    z = 0.5 * math.pi
    y = np.sin(h * z)
    d = z * np.cos(h * z)
    dd = -z * z * y
    s = 0.5 * (1.0 - y.prod(0))
    J_r = phi[2] + 0.5 * V_REL * y.sum(0)
    r_vec = np.vstack((0.5 * V_REL * d, np.ones(n)))
    B_vec = np.vstack((-0.5 * d * y[::-1], np.zeros(n)))
    E_bare = (
        0.5 * float(np.sum(t_arr[:, None] * phi * (phi @ lap)))
        + 0.5 * (tg / (b_val * b_val)) * float(np.sum((h * h - 1.0) ** 2))
        + 0.5 * (MU_REL ** 2) * float(J_r @ J_r)
        + PI_LOAD * float(s.sum())
    )
    g = t_arr[:, None] * (phi @ lap) + (MU_REL ** 2) * J_r * r_vec
    g[:2] += (2.0 * tg / (b_val * b_val)) * h * (h * h - 1.0)
    H_mat = np.kron(np.diag(t_arr), lap)
    GV = np.full(n, PI_LOAD)
    HV = np.zeros((n, n))
    e_v, b_v, Hs, _ = s23a._eval_nonlocal_sea(s[row], me, L, True, False)
    GV[row] += float(j) * b_v
    HV[row, row] += float(j) * Hs
    ev_tot = float(j) * e_v
    g += B_vec * GV
    for f_i in range(3):
        for h_i in range(3):
            blk = H_mat[f_i * n:(f_i + 1) * n, h_i * n:(h_i + 1) * n]
            if f_i < 2 and h_i < 2:
                blk += B_vec[f_i, :, None] * HV * B_vec[h_i, None, :]
                if f_i == h_i:
                    blk[ii, ii] += (2.0 * tg / (b_val * b_val)) * (3.0 * h[f_i] ** 2 - 1.0) + 0.5 * dd[f_i] * (
                        V_REL * (MU_REL ** 2) * J_r - GV * y[1 - f_i]
                    )
                else:
                    blk[ii, ii] -= 0.5 * GV * d[0] * d[1]
            blk[ii, ii] += (MU_REL ** 2) * r_vec[f_i] * r_vec[h_i]
    return float((E_bare + ev_tot) * dt), dt * g.ravel()[free], dt * H_mat[np.ix_(free, free)]


def _solve_s23a_constrained_DX(me: float, b_val: float, N_s: int, reg: str, D_tgt: float, X_tgt: float, phi_init: np.ndarray, L: int = 8, j: int = 7):
    """Constrained stationary solve of the exact S23A-G2 Hamiltonian at fixed (D, X)."""
    a_c = 1.0 / j
    M = N_s * j + int(reg == "site")
    phi = phi_init.copy()
    lam = np.zeros(2)
    n_free = 3 * (M - 2)
    for _ in range(45):
        E_val, g, H = _s23a_eval_exact(phi, me, b_val, N_s, L, j, reg)
        h1, h2 = phi[0], phi[1]
        y1 = np.sin(0.5 * math.pi * h1)
        y2 = np.sin(0.5 * math.pi * h2)
        dy1 = 0.5 * math.pi * np.cos(0.5 * math.pi * h1)
        dy2 = 0.5 * math.pi * np.cos(0.5 * math.pi * h2)
        s_v = 0.5 * (1.0 - y1 * y2)
        D_cur = float(a_c * np.sum(s_v))
        X_cur = float(-0.25 * a_c * np.sum(y1 + y2))
        c_res = np.array([D_cur - D_tgt, X_cur - X_tgt])

        B = np.zeros((n_free, 2))
        idx1 = np.arange(M - 2)
        idx2 = (M - 2) + idx1
        B[idx1, 0] = -0.5 * a_c * dy1[1:-1] * y2[1:-1]
        B[idx2, 0] = -0.5 * a_c * y1[1:-1] * dy2[1:-1]
        B[idx1, 1] = -0.25 * a_c * dy1[1:-1]
        B[idx2, 1] = -0.25 * a_c * dy2[1:-1]

        H_L = H.copy()
        d2y1 = -(0.5 * math.pi) ** 2 * y1[1:-1]
        d2y2 = -(0.5 * math.pi) ** 2 * y2[1:-1]
        H_L[idx1, idx1] -= lam[0] * (-0.5 * a_c * d2y1 * y2[1:-1]) + lam[1] * (-0.25 * a_c * d2y1)
        H_L[idx2, idx2] -= lam[0] * (-0.5 * a_c * y1[1:-1] * d2y2) + lam[1] * (-0.25 * a_c * d2y2)
        cross = -lam[0] * (-0.5 * a_c * dy1[1:-1] * dy2[1:-1])
        H_L[idx1, idx2] += cross
        H_L[idx2, idx1] += cross

        g_L = g - B @ lam
        if float(np.linalg.norm(g_L)) < 1e-9 and float(np.linalg.norm(c_res)) < 1e-11:
            break
        K_kkt = np.block([[H_L, -B], [-B.T, np.zeros((2, 2))]])
        rhs = np.concatenate([-g_L, c_res])
        step = la.solve(K_kkt, rhs)
        dphi = step[:n_free]
        dlam = step[n_free:]
        scl = min(1.0, 0.25 / max(1e-12, float(np.max(np.abs(dphi)))))
        phi_free = phi[:, 1:-1].ravel() + scl * dphi
        phi[:, 1:-1] = phi_free.reshape(3, M - 2)
        lam += scl * dlam

    E_val, g, H = _s23a_eval_exact(phi, me, b_val, N_s, L, j, reg)
    h1, h2 = phi[0], phi[1]
    y1, y2 = np.sin(0.5 * math.pi * h1), np.sin(0.5 * math.pi * h2)
    dy1, dy2 = 0.5 * math.pi * np.cos(0.5 * math.pi * h1), 0.5 * math.pi * np.cos(0.5 * math.pi * h2)
    D_cur = float(a_c * np.sum(0.5 * (1.0 - y1 * y2)))
    X_cur = float(-0.25 * a_c * np.sum(y1 + y2))
    c_res = np.array([D_cur - D_tgt, X_cur - X_tgt])
    B = np.zeros((n_free, 2))
    idx1 = np.arange(M - 2)
    idx2 = (M - 2) + idx1
    B[idx1, 0] = -0.5 * a_c * dy1[1:-1] * y2[1:-1]
    B[idx2, 0] = -0.5 * a_c * y1[1:-1] * dy2[1:-1]
    B[idx1, 1] = -0.25 * a_c * dy1[1:-1]
    B[idx2, 1] = -0.25 * a_c * dy2[1:-1]
    g_L_norm = float(np.linalg.norm(g - B @ lam))
    c_res_norm = float(np.linalg.norm(c_res))
    return {
        "E_loaded": float(E_val),
        "D": D_cur,
        "X": X_cur,
        "lam": [float(lam[0]), float(lam[1])],
        "grad_L_norm": g_L_norm,
        "c_res_norm": c_res_norm,
        "phi": phi,
    }


def run_g1_foundations_and_landmine_a():
    # 1A. GPT Pro Bulk + Stack rigorous inequalities
    area_02_01 = max(0.0, 1.0 / (2.0 * (0.2 + 20.0 * 0.1 / (4.0 * math.pi**2))) - math.log(7.0))
    area_01_02 = max(0.0, 1.0 / (2.0 * (0.1 + 20.0 * 0.2 / (4.0 * math.pi**2))) - math.log(7.0))
    # Coset supermodularity gap
    av = np.arange(-15, 16)
    u_g, v_g = np.meshgrid(av, av)
    def th2(s0, s1):
        return float(np.log(np.sum(np.exp(-0.5 * ((0.91 + s0) * u_g**2 + (0.91 + s1) * v_g**2 + 1.29 * u_g * v_g)))))
    supermod_gap = th2(0.2, 0.2) + th2(0.8, 0.8) - 2.0 * th2(0.2, 0.8)

    bulk_02_01_2 = _bulk_chord_and_stack_floor(0.2, 0.1, 2.0, nbin=512, boost=0.0)
    bulk_02_01_4 = _bulk_chord_and_stack_floor(0.2, 0.1, 4.0, nbin=512, boost=0.0)
    stack_02_01_3p5 = _bulk_chord_and_stack_floor(0.2, 0.1, 3.5, nbin=512, boost=1.0)
    stack_02_01_3p525 = _bulk_chord_and_stack_floor(0.2, 0.1, 3.525, nbin=512, boost=1.0)
    stack_02_01_4 = _bulk_chord_and_stack_floor(0.2, 0.1, 4.0, nbin=512, boost=1.0)

    # 1B. GPT Pro Wall.py independent (D, X) metastability verification on S23A-G2 b=3 & b=3.5
    phi_cont = None
    for b_step in (1.0, 1.5, 2.0, 2.5, 3.0):
        r_s = s23a._solve_sea_wall(0.25, b_val=b_step, N=56, L=8, j=7, include_W=True, reg="bond", phi_init=phi_cont, return_phi=True)
        phi_cont = r_s["_phi"]
    r_b3 = r_s
    # Shift one face by +1 pitch: (D -> D + 1, X -> X + 0.5)
    E0_b3, g0_b3, H_b3 = _s23a_eval_exact(r_b3["_phi"], 0.25, 3.0, 56, 8, 7, "bond")
    tr_p1 = _solve_s23a_constrained_DX(0.25, 3.0, 56, "bond", r_b3["D"] + 1.0, 0.5, r_b3["_phi"])
    dE_trial_p1_over_Pi = (tr_p1["E_loaded"] - float(E0_b3)) / PI_LOAD

    # b = 3.5 center saddle decomposition & opposite-registry X = 0.5 minimum
    r_b35_saddle = s23a._solve_sea_wall(0.25, b_val=3.5, N=56, L=8, j=7, include_W=True, reg="bond", phi_init=phi_cont, return_phi=True)
    # Compute independent (k, kx) at b = 3.5 saddle via Schur complement
    E_sad, _, H_sad = _s23a_eval_exact(r_b35_saddle["_phi"], 0.25, 3.5, 56, 8, 7, "bond")
    a_c = 1.0 / 7.0
    M = 56 * 7
    h1s, h2s = r_b35_saddle["_phi"][0], r_b35_saddle["_phi"][1]
    y1s, y2s = np.sin(0.5 * math.pi * h1s), np.sin(0.5 * math.pi * h2s)
    dy1s, dy2s = 0.5 * math.pi * np.cos(0.5 * math.pi * h1s), 0.5 * math.pi * np.cos(0.5 * math.pi * h2s)
    B_sad = np.zeros((3 * (M - 2), 2))
    idx1 = np.arange(M - 2)
    idx2 = (M - 2) + idx1
    B_sad[idx1, 0] = -0.5 * a_c * dy1s[1:-1] * y2s[1:-1]
    B_sad[idx2, 0] = -0.5 * a_c * y1s[1:-1] * dy2s[1:-1]
    B_sad[idx1, 1] = -0.25 * a_c * dy1s[1:-1]
    B_sad[idx2, 1] = -0.25 * a_c * dy2s[1:-1]
    K_2x2 = np.linalg.inv(B_sad.T @ la.solve(H_sad, B_sad))
    b35_k = float(K_2x2[0, 0] / K_TARGET)
    b35_kx = float(K_2x2[1, 1] / (4.0 * K_TARGET))
    # Opposite-registry site minimum at b = 3.5 (shifted by half pitch)
    r_b35_site = s23a._solve_sea_wall(0.25, b_val=3.5, N=56, L=8, j=7, include_W=True, reg="site", H0=9.5, return_phi=True)

    # 1C. LANDMINE A: 90-digit Moving-Wall Positivity & Continuous-z 1/a Divergence Proof
    mp.mp.dps = 90
    def logpi_mp(t_val):
        t_m = mp.mpf(t_val)
        return mp.log(2 * mp.sqrt(2 * mp.pi / t_m) * mp.fsum(mp.exp(-((2 * m + 1) * mp.pi) ** 2 / (2 * t_m)) for m in range(52)))
    def tg_min_iso(te, ti, x_val, y_val, use_overlap):
        u, v = [mp.mpf(te) + (mp.mpf(ti) - mp.mpf(te)) * (1 - mp.sin(mp.pi * mp.mpf(z) / 2)) / 2 for z in (x_val, y_val)]
        t_eff = 2 * u * v / (u + v) if use_overlap else (u + v) / 2
        extra = mp.log(2 * mp.sqrt(u * v) / (u + v)) / 2 if use_overlap else mp.mpf(0)
        return float(6 * (2 * (logpi_mp(t_eff) + extra) - logpi_mp(u) - logpi_mp(v)) / (mp.mpf(x_val) - mp.mpf(y_val)) ** 2)

    moving_iso_a1 = {
        "tau_0p30_to_0p94_arith_endpoints": tg_min_iso(0.30, 0.94, -1, 1, False),
        "tau_0p30_to_0p94_arith_local": tg_min_iso(0.30, 0.94, 0.4999, 0.5001, False),
        "tau_0p30_to_0p94_overlap_endpoints": tg_min_iso(0.30, 0.94, -1, 1, True),
        "tau_0p10_to_1p00_arith_endpoints": tg_min_iso(0.10, 1.00, -1, 1, False),
        "bare_tg_b3": float(0.75 * 3.0 * TF_BASE),
        "bare_tg_b1": float(0.75 * 1.0 * TF_BASE),
    }

    # Gram matrix positivity check at 90-digit working precision for Gaussian overlap at q = 0, pi/3, pi
    gram_min_eigs = {}
    v_pts = [mp.mpf(x) for x in ("0.15", "0.30", "0.60", "0.94", "2.0", "4.0")]
    for q_lbl, q_m in (("0", mp.mpf(0)), ("pi_over_3", mp.pi / 3), ("pi", mp.pi)):
        def ch_mp(t_m):
            return mp.sqrt(2 * mp.pi / t_m) * mp.fsum(mp.exp(-(q_m + 2 * mp.pi * k) ** 2 / (2 * t_m)) for k in range(-24, 25))
        G_mp = mp.matrix([
            [mp.sqrt(2 * mp.sqrt(x * y) / (x + y)) * ch_mp(2 * x * y / (x + y)) / mp.sqrt(ch_mp(x) * ch_mp(y)) for x in v_pts]
            for y in v_pts
        ])
        gram_min_eigs[q_lbl] = float(mp.eigsy(G_mp, eigvals_only=True)[0])

    # Explicit negative tau_in check at beta_in = 0.20, tau_in = -0.0115 (Claude a = 1/2, beta = 0.4)
    neg_tau_s2 = {
        "beta_in_0p20_tau_pos_0p0115_min_eig": _s2_transfer_min_eig(0.20, +0.0115),
        "beta_in_0p20_tau_neg_0p0115_min_eig": _s2_transfer_min_eig(0.20, -0.0115),
        "single_cube_sum_tau_neg_0p0115": "DIVERGES_UNBOUNDED_WITHOUT_MAXWELL_COUPLING",
    }

    # LANDMINE A AUDIT: Moving-wall positivity & prefactor vs full 1-cube kernel scaling (a_t = 1, a_z -> 0)
    # Smooth wall profile tau(z) = 0.30 + 0.64 * s(z; D=8.5, b=1.0) (strictly positive everywhere).
    # We explicitly separate:
    #   (i)  Corrected naive arithmetic q=pi positivity obstruction (~1/a_z^2 for 3 in-layer timelike cubes);
    #   (ii) Bare Gaussian Gram-overlap prefactor S_pref = 0.5 ln cosh(0.5 ln(v/u)) (~1/a_z in-layer, ~1/(a_z (ln a_z)^2) spanning);
    #   (iii) EXACT uncoupled 1-cube full kernel free-energy shift dF_1cube = S_pref - ln(Z_0(2uv/(u+v))/sqrt(Z_0(u) Z_0(v))),
    #         which includes the harmonic-mean magnetic coupling shift -(u-v)^2/(4(u+v)) m^2 and CANCELS S_pref at small u
    #         to O(exp(-2 pi^2 / u))!
    def Z0_mp(u_val):
        u_m = mp.mpf(u_val)
        return mp.sqrt(2 * mp.pi / u_m) * (1 + 2 * mp.fsum(mp.exp(-2 * (mp.pi * k) ** 2 / u_m) for k in range(1, 45)))

    landmine_a_rows = []
    v_test = 1e-3
    for a_z in (1.0, 0.5, 0.25, 0.125, 0.0625):
        n_z = int(round(24.0 / a_z))
        z_g = (np.arange(n_z) - 0.5 * n_z) * a_z
        t0_in = a_z * (0.30 + 0.64 * s_profile(z_g, 8.5, 1.0))
        t1_in = a_z * (0.30 + 0.64 * s_profile(z_g - v_test, 8.5, 1.0))
        # Bare prefactor S_pref only (3 in-layer timelike cubes per slice):
        dS_in_v = 3.0 * float(np.sum(0.5 * np.log(np.cosh(0.5 * np.log(t1_in / t0_in)))))
        I_in_pref_at1 = 2.0 * dS_in_v / (v_test * v_test)

        # Bare prefactor S_pref only (3 spanning timelike cubes per slice):
        t0_sp = (0.30 + 0.64 * s_profile(z_g + 0.5 * a_z, 8.5, 1.0)) - 2.0 * math.log(a_z)
        t1_sp = (0.30 + 0.64 * s_profile(z_g + 0.5 * a_z - v_test, 8.5, 1.0)) - 2.0 * math.log(a_z)
        dS_sp_v = 3.0 * float(np.sum(0.5 * np.log(np.cosh(0.5 * np.log(t1_sp / t0_sp)))))
        I_sp_pref_at1 = 2.0 * dS_sp_v / (v_test * v_test)

        # Rescaled in-layer prefactor control (dt = a_z, in-layer prefactor only — not full anisotropic action):
        t1_in_iso = a_z * (0.30 + 0.64 * s_profile(z_g - v_test * a_z, 8.5, 1.0))
        dS_in_iso = 3.0 * float(np.sum(0.5 * np.log(np.cosh(0.5 * np.log(t1_in_iso / t0_in)))))
        I_in_pref_rescaled_dt_eq_az = 2.0 * (dS_in_iso / a_z) / (v_test * v_test)

        # Exact uncoupled 1-cube comparison at mid-wall u = a_z * 0.62, v = u + a_z * 1e-3 (working precision 90 digits):
        u_1c = mp.mpf(str(a_z)) * mp.mpf("0.62")
        v_1c = mp.mpf(str(a_z)) * mp.mpf("0.621")
        th_1c = 2 * u_1c * v_1c / (u_1c + v_1c)
        pref_1c = mp.mpf("0.5") * mp.log((u_1c + v_1c) / (2 * mp.sqrt(u_1c * v_1c)))
        full_1c = pref_1c - mp.log(Z0_mp(th_1c) / mp.sqrt(Z0_mp(u_1c) * Z0_mp(v_1c)))

        # Corrected naive arithmetic q = pi positivity obstruction (3 in-layer cubes/slice * (1/a_z) slices/unit z):
        # At h = 0.5: s = (1 - sin(pi/4))/2, (t')^2 = (a_z * 0.64 * pi/4)^2 * cos^2(pi/4) = 0.5 * (a_z * 0.64 * pi/4)^2,
        # and t_g^{min} = -(N/4) f''(t) (t')^2 (matching 0.5 * 6-cube moving_iso_a1 at a_z = 1!).
        s_mid = (1.0 - math.sqrt(0.5)) * 0.5
        t_wall_in = mp.mpf(str(a_z)) * (mp.mpf("0.30") + mp.mpf("0.64") * mp.mpf(str(s_mid)))
        dt_in = mp.mpf(str(a_z)) * mp.mpf("0.64") * mp.mpf("1e-4")
        fpp_num = -(logpi_mp(t_wall_in + dt_in) + logpi_mp(t_wall_in - dt_in) - 2 * logpi_mp(t_wall_in)) / (dt_in * dt_in)
        t_prime_sq = 0.5 * (a_z * 0.64 * math.pi / 4.0) ** 2
        arith_req_per_z = float((3.0 / a_z) * 0.25 * fpp_num * t_prime_sq)

        landmine_a_rows.append({
            "a_z": a_z,
            "I_in_prefactor_only_at1": I_in_pref_at1,
            "a_z_times_I_in_pref": a_z * I_in_pref_at1,
            "I_span_prefactor_only_at1": I_sp_pref_at1,
            "I_in_pref_rescaled_dt_eq_az": I_in_pref_rescaled_dt_eq_az,
            "uncoupled_1cube_S_pref": float(pref_1c),
            "uncoupled_1cube_full_dF": float(full_1c),
            "uncoupled_1cube_full_over_pref": float(abs(full_1c) / pref_1c),
            "naive_arith_qpi_req_per_z_at1": arith_req_per_z,
        })

    r_1, r_h, r_q, r_8, r_16 = landmine_a_rows
    ratio_I_in_8_to_16 = r_16["I_in_prefactor_only_at1"] / r_8["I_in_prefactor_only_at1"]
    span_grows_q_to_16 = r_16["I_span_prefactor_only_at1"] > r_q["I_span_prefactor_only_at1"]
    arith_a1_vs_half_6cube_rel = abs(r_1["naive_arith_qpi_req_per_z_at1"] - 0.5 * moving_iso_a1["tau_0p30_to_0p94_arith_local"]) / (0.5 * moving_iso_a1["tau_0p30_to_0p94_arith_local"])

    checks = {
        "external_bulk_and_supermodularity_formulas_reproduced": area_02_01 > 0.048 and area_01_02 > 0.53 and supermod_gap > 0.035,
        "external_stack_floor_threshold_reproduced": (
            bulk_02_01_4["T_b3p0"] > T_BUDGET
            and stack_02_01_3p5["T_b3p0"] < T_BUDGET
            and stack_02_01_3p525["T_b2p5"] > T_BUDGET
            and stack_02_01_3p525["T_b3p0"] > T_BUDGET
        ),
        "wall_DX_metastability_and_b35_center_saddle_verified": (
            r_b3["converged"]
            and r_b35_saddle["converged"]
            and dE_trial_p1_over_Pi < -0.25
            and tr_p1["grad_L_norm"] < 1e-8
            and tr_p1["c_res_norm"] < 1e-10
            and b35_k > 1.0
            and b35_kx < -0.1
            and r_b35_site["converged"]
            and r_b35_site["w2_min"] > 0.002
        ),
        "moving_positivity_and_gram_90digit_working_prec_verified": (
            moving_iso_a1["tau_0p30_to_0p94_arith_local"] > 10.0 * moving_iso_a1["bare_tg_b3"]
            and all(v > -1e-78 for v in gram_min_eigs.values())
            and neg_tau_s2["beta_in_0p20_tau_neg_0p0115_min_eig"] < -1.0
        ),
        "moving_wall_arith_obstruction_prefactor_scaling_and_1cube_cancellation_verified": (
            arith_a1_vs_half_6cube_rel < 1e-3
            and 1.98 < ratio_I_in_8_to_16 < 2.02
            and abs(r_16["a_z_times_I_in_pref"] - r_8["a_z_times_I_in_pref"]) / r_16["a_z_times_I_in_pref"] < 1e-4
            and span_grows_q_to_16
            and r_16["naive_arith_qpi_req_per_z_at1"] > 100.0 * r_1["naive_arith_qpi_req_per_z_at1"]
            and r_q["uncoupled_1cube_full_over_pref"] < 1e-30
            and abs(r_16["I_in_pref_rescaled_dt_eq_az"] - r_8["I_in_pref_rescaled_dt_eq_az"]) / r_16["I_in_pref_rescaled_dt_eq_az"] < 1e-3
        ),
    }

    return {
        "bulk_and_stack_formula_reproduction": {
            "scope_note": "Numerical reproduction of external Bulk/Stack lower-bound formulas and one two-variable supermodularity test (not a standalone microscopic proof; tau=3.5 floor < 0.738 does not imply an admissible wall exists).",
            "area_rate_0p2_0p1": area_02_01,
            "area_rate_0p1_0p2": area_01_02,
            "supermodularity_gap": supermod_gap,
            "bulk_0p2_0p1_tau2": bulk_02_01_2,
            "bulk_0p2_0p1_tau4": bulk_02_01_4,
            "stack_0p2_0p1_tau3p5": stack_02_01_3p5,
            "stack_0p2_0p1_tau3p525": stack_02_01_3p525,
            "stack_0p2_0p1_tau4": stack_02_01_4,
        },
        "wall_DX_metastability": {
            "b3_converged": bool(r_b3["converged"]),
            "b3_D": r_b3["D"],
            "b3_K_over_KD": r_b3["K_over_KD"],
            "b3_trial_p1_dE_over_Pi": dE_trial_p1_over_Pi,
            "b3_trial_p1_grad_L_norm": tr_p1["grad_L_norm"],
            "b3_trial_p1_c_res_norm": tr_p1["c_res_norm"],
            "b35_bond_saddle_converged": bool(r_b35_saddle["converged"]),
            "b35_bond_saddle_D": r_b35_saddle["D"],
            "b35_bond_saddle_k": b35_k,
            "b35_bond_saddle_kx": b35_kx,
            "b35_site_min_converged": bool(r_b35_site["converged"]),
            "b35_site_min_D": r_b35_site["D"],
            "b35_site_min_T": r_b35_site["T_unloaded"],
            "b35_site_min_K_over_KD": r_b35_site["K_over_KD"],
            "b35_site_min_w2": r_b35_site["w2_min"],
        },
        "moving_positivity_iso_a1": moving_iso_a1,
        "gram_90digit_working_prec_min_eigs": gram_min_eigs,
        "negative_tau_in_s2_check": neg_tau_s2,
        "landmine_a_moving_wall_audit": landmine_a_rows,
        "landmine_a_arith_a1_vs_half_6cube_rel": arith_a1_vs_half_6cube_rel,
        "landmine_a_I_in_pref_ratio_8_to_16": ratio_I_in_8_to_16,
        "checks": checks,
        "PASS": all(checks.values()),
        "physics_scope_note": (
            "Strict moving-wall positivity audit (no unproved universal trilemma claimed): "
            "(1) naive arithmetic time-averaging violates single-step reflection positivity with 3-cube in-layer "
            "q=pi threshold scaling as ~1/a_z^2 (15.02 at a_z=1, matching 0.5 * 6-cube 30.03, rising to ~3917 at a_z=1/16); "
            "(2) the bare Gaussian Gram-overlap prefactor S_pref = 0.5 ln cosh(0.5 ln(v/u)) alone scales as ~1/a_z "
            "(in-layer) and ~1/(a_z (ln a_z)^2) (spanning) at fixed a_t=1 (with I_in_pref_rescaled_dt_eq_az rescaling "
            "the in-layer prefactor only, not the full anisotropic action); "
            "(3) writing h = 2uv/(u+v) and a = (u+v)/2, the uncoupled 1-cube free-energy difference against the "
            "GEOMETRIC diagonal normalization sqrt(Z(u) Z(v)) satisfies S_pref - ln(Z(h)/sqrt(Z(u) Z(v))) = O(exp(-2 pi^2/max(u,v))), "
            "canceling S_pref to ~3.5e-51 at a_z=1/4 (the ~1.4e-91 floor at a_z=1/8, 1/16 is unresolved 90-digit working-precision "
            "saturation). Relative to ARITHMETIC averaging Z(a), however, S_pref - ln(Z(h)/Z(a)) ~ -S_pref != 0. "
            "Determining the net moving-wall effective inertia in a coupled Coulomb-core Villain wall remains open and "
            "requires full coupled gauge integration."
        ),
    }


# ---------------------------------------------------------------------------
# Gate 2: Upgraded 5D Villain C Engine Verification, Phase Line, Mass, & Ramp
# ---------------------------------------------------------------------------
def _fit_dual_mass(eng: VillainEngine, L, beta: float, tau: float, seed: int = 7, nth: int = 250, nme: int = 700):
    res = eng.run(L, beta, 1.0, tau, tau, start=1, nth=nth, nme=nme, every=2, nover=1, use_harm=1, ramp_W=0, seed=seed, calc_corr=1)
    ws = []
    for mu in range(5):
        l_mu = int(L[mu])
        for j in (1, 2, 3):
            p2 = 4.0 * math.sin(math.pi * j / l_mu) ** 2
            kfac = 4.0 * math.pi * math.pi * beta / p2
            R = 1.0 - kfac * float(res["rk_mean"][mu, j - 1])
            eR = kfac * float(res["rk_err"][mu, j - 1])
            if R > 3.0 * eR and eR > 0.0:
                m2_val = p2 * (1.0 - R) / R
                m2_err = eR * p2 / (R * R)
                ws.append((m2_val, m2_err))
    v = np.array([x[0] for x in ws])
    e = np.array([x[1] for x in ws])
    w = 1.0 / (e * e)
    m2 = float(np.sum(v * w) / np.sum(w))
    m2_se = float(1.0 / math.sqrt(np.sum(w)))
    return {
        "beta": beta,
        "tau": tau,
        "M2": m2,
        "M2_se": m2_se,
        "M": float(math.sqrt(max(0.0, m2))),
        "tau_eff": float(4.0 * math.pi * math.pi * beta / max(1e-12, m2)),
        "n_momenta": len(ws),
    }


def _bracket_tau_c(eng: VillainEngine, beta: float, a_z: float, lo: float, hi: float, L_b: int = 4, n_iter: int = 6):
    k = int(round(1.0 / a_z))
    Lz = 12 * k
    ramp_W = k if k >= 2 else 0
    for it in range(n_iter):
        mid = 0.5 * (lo + hi)
        tin, tsp = cont_z_couplings(lambda z: np.full_like(z, mid), np.arange(Lz) * a_z, a_z)
        # Half-and-half start on L_b^4 x Lz
        r_half = eng.run((L_b, L_b, L_b, L_b, Lz), beta, a_z, tin, tsp, start=2, nth=350, nme=80, every=2, ramp_W=ramp_W, seed=100 + it)
        tin6, tsp6 = cont_z_couplings(lambda z: np.full_like(z, mid), np.arange(6 * k) * a_z, a_z)
        r_c = eng.run((L_b, L_b, L_b, L_b, 6 * k), beta, a_z, tin6, tsp6, start=0, nth=150, nme=120, every=2, ramp_W=ramp_W, seed=200 + it)
        r_h = eng.run((L_b, L_b, L_b, L_b, 6 * k), beta, a_z, tin6, tsp6, start=1, nth=150, nme=120, every=2, ramp_W=ramp_W, seed=300 + it)
        if abs(r_half["density_per_z"] - r_h["density_per_z"]) < abs(r_half["density_per_z"] - r_c["density_per_z"]):
            lo = mid
        else:
            hi = mid
    tc = 0.5 * (lo + hi)
    tin6, tsp6 = cont_z_couplings(lambda z: np.full_like(z, tc), np.arange(6 * k) * a_z, a_z)
    r_c = eng.run((L_b, L_b, L_b, L_b, 6 * k), beta, a_z, tin6, tsp6, start=0, nth=250, nme=250, every=2, ramp_W=ramp_W, seed=401)
    r_h = eng.run((L_b, L_b, L_b, L_b, 6 * k), beta, a_z, tin6, tsp6, start=1, nth=250, nme=250, every=2, ramp_W=ramp_W, seed=402)
    return {
        "beta": beta,
        "a_z": a_z,
        "tau_c_lo": lo,
        "tau_c_hi": hi,
        "tau_c_mid": tc,
        "tau_in_at_tc": float(a_z * tc),
        "tau_span_at_tc": float(tc - 2.0 * math.log(a_z)),
        "density_coulomb": r_c["density_per_z"],
        "density_screened": r_h["density_per_z"],
        "density_jump": r_h["density_per_z"] - r_c["density_per_z"],
    }


def run_g2_mc_engine_and_bulk(eng: VillainEngine):
    # 1. Exact C ramp & rebuild identity checks
    id_err_a05 = eng.verify_identities(0.4, 0.5, 0.05, 1.4, 2)
    id_err_a025 = eng.verify_identities(0.35, 0.25, 0.05, 2.8, 4)

    # 2. Pure Maxwell Y5 helicity check at L = 4, beta = 0.05, large tau = 100 (zero monopoles;
    #    beta = 0.05 gives exp(-2 pi^2 beta L) = 0.0193 so harmonic sector fluctuates actively,
    #    cleanly separating use_harm = 1 from use_harm = 0!)
    beta_y5 = 0.05
    m_int = np.arange(-14, 15)
    x_ex = np.exp(-2.0 * math.pi * math.pi * beta_y5 * 4.0 * m_int * m_int)
    Y5_exact = float(beta_y5 - (beta_y5 ** 2) * 4.0 * math.pi * math.pi * 4.0 * np.sum(x_ex * m_int * m_int) / np.sum(x_ex))
    r_maxw = eng.run((4, 4, 4, 4, 4), beta_y5, 1.0, 100.0, 100.0, start=0, nth=200, nme=2400, every=2, use_harm=1, seed=41)
    r_maxw_noharm = eng.run((4, 4, 4, 4, 4), beta_y5, 1.0, 100.0, 100.0, start=0, nth=200, nme=600, every=2, use_harm=0, seed=42)

    # 3. Approximate finite-volume beta = 0 duality on 6^5 (direct m=dn trivial cohomology vs unrestricted dual)
    duality_rows = []
    for tau_v in (1.0, 1.6, 2.6):
        st_m = 1 if tau_v < 2.07 else 0
        r_dir = eng.run((6, 6, 6, 6, 6), 0.0, 1.0, tau_v, tau_v, start=st_m, nth=250, nme=700, every=2, use_harm=0, seed=11)
        r_dul = eng.run((6, 6, 6, 6, 6), 1.0 / tau_v, 1.0, 0.0, 0.0, start=1 - st_m, nth=250, nme=700, every=2, use_harm=1, seed=12)
        direct_m2 = r_dir["m2_mean"]
        dual_m2 = 1.0 / tau_v - r_dul["F2_mean"] / (tau_v * tau_v)
        duality_rows.append({"tau": tau_v, "direct_m2": direct_m2, "dual_m2": dual_m2, "abs_diff": abs(direct_m2 - dual_m2)})

    # 4. Kinetic half-and-half metastability brackets at beta = 0.2, 0.35, 0.4 on 6^5 (a = 1)
    phase_a1 = {}
    for b_v, lo, hi in ((0.20, 1.08, 1.28), (0.35, 0.44, 0.64), (0.40, 0.24, 0.44)):
        phase_a1[f"beta_{b_v:.2f}"] = _bracket_tau_c(eng, b_v, 1.0, lo, hi, L_b=6, n_iter=6)

    # 5. Uncorrelated single-pole lattice response mass M(beta) on screened side across beta = 0.01, 0.1, 0.2, 0.4
    dual_masses = [
        _fit_dual_mass(eng, (12, 6, 6, 6, 6), 0.01, 2.00, seed=51, nth=250, nme=600),
        _fit_dual_mass(eng, (12, 6, 6, 6, 6), 0.10, 1.61, seed=52, nth=250, nme=600),
        _fit_dual_mass(eng, (6, 6, 6, 6, 6), 0.20, 1.16, seed=53, nth=250, nme=600),
        _fit_dual_mass(eng, (6, 6, 6, 6, 6), 0.40, 0.32, seed=54, nth=250, nme=600),
    ]

    # 6. a = 1/4 ramp cold-vs-hot <m^2> mixing benchmark at beta = 0.4, tau = -0.25 (equilibrium not certified)
    tin4, tsp4 = cont_z_couplings(lambda z: np.full_like(z, -0.25), np.arange(16) * 0.25, 0.25)
    r_noramp_c = eng.run((4, 4, 4, 4, 16), 0.4, 0.25, tin4, tsp4, start=0, nth=400, nme=200, every=2, ramp_W=0, seed=61)
    r_noramp_h = eng.run((4, 4, 4, 4, 16), 0.4, 0.25, tin4, tsp4, start=1, nth=400, nme=200, every=2, ramp_W=0, seed=62)
    r_ramp_c = eng.run((4, 4, 4, 4, 16), 0.4, 0.25, tin4, tsp4, start=0, nth=400, nme=200, every=2, ramp_W=4, seed=63)
    r_ramp_h = eng.run((4, 4, 4, 4, 16), 0.4, 0.25, tin4, tsp4, start=1, nth=400, nme=200, every=2, ramp_W=4, seed=64)

    checks = {
        "c_ramp_and_full_array_rebuild_identities_verified": (
            id_err_a05["max_rel_action_err"] < 1e-11
            and id_err_a05["max_abs_action_err"] < 1e-9
            and id_err_a05["max_full_array_rebuild_err"] < 1e-11
            and id_err_a025["max_rel_action_err"] < 1e-11
            and id_err_a025["max_abs_action_err"] < 1e-9
            and id_err_a025["max_full_array_rebuild_err"] < 1e-11
        ),
        "pure_maxwell_Y5_helicity_matches_exact": (
            abs(r_maxw["Y5_mean"] - Y5_exact) < 5.0 * max(r_maxw["Y5_se"], 1e-4)
            and abs(r_maxw_noharm["Y5_mean"] - Y5_exact) > 5.0 * max(r_maxw["Y5_se"], 1e-4)
        ),
        "beta0_approx_finite_volume_duality_verified": all(r["abs_diff"] < 2e-3 for r in duality_rows),
        "kinetic_phase_bracket_jump_and_single_pole_response_mass_measured": (
            all(v["density_jump"] > 0.14 for v in phase_a1.values())
            and dual_masses[0]["M"] < 0.5
            and dual_masses[2]["M"] > 1.8
            and dual_masses[3]["M"] > 3.2
        ),
        "ramp_heat_bath_improves_a0p25_cold_hot_m2_mixing": (
            abs(r_ramp_c["m2_mean"] - r_ramp_h["m2_mean"]) < 0.02
            and abs(r_noramp_c["m2_mean"] - r_noramp_h["m2_mean"]) > 0.04
        ),
    }

    return {
        "identity_err_a0p5": id_err_a05,
        "identity_err_a0p25": id_err_a025,
        "pure_maxwell_Y5": {
            "exact": Y5_exact,
            "mc_mean": r_maxw["Y5_mean"],
            "mc_se": r_maxw["Y5_se"],
            "mc_no_harm_mean": r_maxw_noharm["Y5_mean"],
        },
        "duality_beta0_6pow5": duality_rows,
        "phase_line_a1_6pow5": phase_a1,
        "dual_photon_mass_screened": dual_masses,
        "a0p25_ramp_equilibration_beta0p4_tau_m0p25": {
            "no_ramp_cold_m2": r_noramp_c["m2_mean"],
            "no_ramp_hot_m2": r_noramp_h["m2_mean"],
            "no_ramp_gap": abs(r_noramp_c["m2_mean"] - r_noramp_h["m2_mean"]),
            "ramp_W4_cold_m2": r_ramp_c["m2_mean"],
            "ramp_W4_hot_m2": r_ramp_h["m2_mean"],
            "ramp_W4_gap": abs(r_ramp_c["m2_mean"] - r_ramp_h["m2_mean"]),
        },
        "checks": checks,
        "PASS": all(checks.values()),
    }


# ---------------------------------------------------------------------------
# Continuous-z and Exact Discrete a = 1 5D Euclidean Wilson Sea + Wall Solvers
# ---------------------------------------------------------------------------
@lru_cache(None)
def _kset_4d_ap(L: int):
    q = (np.arange(L) + 0.5) * 2.0 * math.pi / L
    u = (1.0 - np.cos(q))[: L // 2]
    v, c = np.unique(
        np.round(np.sort(np.array(np.meshgrid(u, u, u, u)).reshape(4, -1), axis=0), 12).T,
        axis=0,
        return_counts=True,
    )
    return v.sum(1), (v * (2.0 - v)).sum(1), c / c.sum()


def _sea_cont_z(m: np.ndarray, a: float, L: int):
    """O(a^2)-improved continuous-z 4D-lattice Euclidean Wilson sea: F, grad, Hess."""
    n = len(m)
    i = np.arange(n)
    ip = (i + 1) % n
    im = (i - 1) % n
    sg = np.ones(n)
    sg[-1] = -1.0
    F = 0.0
    g = np.zeros(n)
    H = np.zeros((n, n))
    for t_k, p_k, wt in zip(*_kset_4d_ap(L)):
        mu = t_k + m
        u = -sg * np.exp(0.5 * a * (mu - mu[ip])) / (a * a)
        A = np.diag(p_k + 2.0 * np.cosh(a * mu) / (a * a))
        A[i, ip] += u
        A[ip, i] += u
        c = la.cho_factor(A, lower=True)
        G = la.cho_solve(c, np.eye(n))
        F -= 4.0 * wt * float(np.sum(np.log(np.diag(c[0]))))
        al = 2.0 * np.sinh(a * mu) / a
        go = G[i, ip]
        g -= 2.0 * wt * (al * np.diag(G) + a * (u * go - u[im] * go[im]))
        V = np.zeros((n, n))
        V[i, i] = 0.5 * al
        V[ip, i] += 0.5 * a * u
        V[im, i] -= 0.5 * a * u[im]
        GV = G @ V
        q = 0.5 * a * a
        h = -2.0 * (G * (V.T @ GV) + GV * GV.T)
        h[i, i] += 2.0 * np.cosh(a * mu) * np.diag(G) + q * (u * go + u[im] * go[im])
        h[i, ip] -= q * u * go
        h[ip, i] -= q * u * go
        H -= 2.0 * wt * h
    return F, g, H


def _sea_cont_z_sym(m: np.ndarray, a: float, L: int):
    A = _sea_cont_z(m, a, L)
    B = _sea_cont_z(m[::-1], a, L)
    return 0.5 * (A[0] + B[0]), 0.5 * (A[1] + B[1][::-1]), 0.5 * (A[2] + B[2][::-1, ::-1])


def _sea_cont_z_uniform(m_val: float, a: float, L: int) -> float:
    t_k, p_k, w_k = _kset_4d_ap(L)
    return float(-2.0 * np.sum(w_k * (np.arccosh(np.cosh(a * (t_k + m_val)) + 0.5 * a * a * p_k) - 2.0 * math.log(a))))


def _sea_discrete_a1(m: np.ndarray, L: int):
    """Exact 5D Euclidean hypercubic lattice (a = 1) Wilson sea:
    -2 sum_k w_k ln det(p_4^2 I + W_z^T W_z),  (W_z psi)_z = (t_k + m_z + 1) psi_z - sg_z psi_{z+1}.
    Returns exact F, grad, Hess w.r.t. site mass array m[0..N-1].
    """
    n = len(m)
    i = np.arange(n)
    ip = (i + 1) % n
    im = (i - 1) % n
    sg = np.ones(n)
    sg[-1] = -1.0
    F = 0.0
    g = np.zeros(n)
    H = np.zeros((n, n))
    for t_k, p_k, wt in zip(*_kset_4d_ap(L)):
        b = t_k + m + 1.0
        # M = p_k I + W^T W:
        #   M[z, z] = p_k + b[z]^2 + 1
        #   M[z, z+1] = -sg[z] * b[z],  M[z+1, z] = -sg[z] * b[z]
        A = np.diag(p_k + b * b + 1.0)
        A[i, ip] -= sg * b
        A[ip, i] -= sg * b
        c = la.cho_factor(A, lower=True)
        G = la.cho_solve(c, np.eye(n))
        F -= 4.0 * wt * float(np.sum(np.log(np.diag(c[0]))))
        # dA / dm_z has entries: (z,z): 2 b_z; (z, z+1): -sg_z; (z+1, z): -sg_z
        # Note V_z = dA/dm_z is rank-2! Tr(G V_z) = 2 b_z G[z,z] - 2 sg_z G[z, z+1]
        g -= 2.0 * wt * (2.0 * b * np.diag(G) - 2.0 * sg * G[i, ip])
        # Second derivative: -2 wt * [ d^2A_diag - Tr(G V_a G V_b) ]
        # Wait: V_a = 2 b_a E_{aa} - sg_a (E_{a,a+1} + E_{a+1,a})
        # Let S_{ab} = Tr(G V_a G V_b)
        # Since V_a = (b_a e_a - sg_a e_{a+1}) e_a^T + e_a (b_a e_a - sg_a e_{a+1})^T = u_a e_a^T + e_a u_a^T
        # where u_a = b_a e_a - sg_a e_{a+1}:
        # Tr(G (u_a e_a^T + e_a u_a^T) G (u_b e_b^T + e_b u_b^T))
        #   = 2 (e_a^T G u_b)(e_b^T G u_a) + 2 (e_a^T G e_b)(u_a^T G u_b)
        # Let U[:, a] = u_a => U = diag(b) - S_down(sg)
        U = np.diag(b)
        U[ip, i] -= sg
        GU = G @ U            # GU[a, b] = e_a^T G u_b
        UTGU = U.T @ GU       # UTGU[a, b] = u_a^T G u_b
        S_mat = 2.0 * (GU * GU.T + G * UTGU)
        h = -S_mat
        h[i, i] += 2.0 * np.diag(G)  # from d^2(b_z^2)/dm_z^2 = 2
        H -= 2.0 * wt * h
    return F, g, H


def _sea_discrete_a1_sym(m: np.ndarray, L: int):
    A = _sea_discrete_a1(m, L)
    B = _sea_discrete_a1(m[::-1], L)
    return 0.5 * (A[0] + B[0]), 0.5 * (A[1] + B[1][::-1]), 0.5 * (A[2] + B[2][::-1, ::-1])


def _sea_discrete_a1_uniform(m_val: float, L: int) -> float:
    t_k, p_k, w_k = _kset_4d_ap(L)
    b = t_k + m_val + 1.0
    c = p_k + b * b + 1.0
    # 1/(2pi) int ln(c - 2 b cos th) dth = ln((c + sqrt(c^2 - 4 b^2))/2)
    return float(-2.0 * np.sum(w_k * np.log(0.5 * (c + np.sqrt(np.maximum(0.0, c * c - 4.0 * b * b))))))


def _build_bulk_free_energy_table(scan_pts_coul, scan_pts_scr, tc: float, te: float, ti: float, smooth: float = 0.05):
    """Single shared smoothed bulk free-energy functional F_bulk(tau) used identically by BOTH
    thermodynamic integration (_measure_interface_tension) and wall-solver bulk chord (_make_Vg_from_scan).
    Guarantees F_bulk(ti) - F_bulk(te) == wide_force_plateau and identical interior chord subtraction/restoration."""
    tC = np.array([p[0] for p in sorted(scan_pts_coul)])
    mC = np.array([p[1] for p in sorted(scan_pts_coul)])
    tS = np.array([p[0] for p in sorted(scan_pts_scr)])
    mS = np.array([p[1] for p in sorted(scan_pts_scr)])
    lc = PchipInterpolator(tC, np.log(np.maximum(mC, 1e-7)))
    sp = CubicSpline(tS, mS)
    t = np.linspace(te, ti, 4001)
    # Branch endpoint slopes computed strictly inside the sampled branch intervals (no out-of-range PCHIP/spline blowup)
    t0_c = min(max(tc, float(tC[0])), float(tC[-1]) - 0.02)
    s0 = float((lc(t0_c + 0.02) - lc(t0_c)) / 0.02)
    t1_s = max(min(tc, float(tS[-1])), float(tS[0]) + 0.03)
    s1 = float((sp(t1_s) - sp(t1_s - 0.03)) / 0.03)
    log_coul = np.where(t < tC[0], lc(tC[0]) + s0 * (t - tC[0]), lc(np.clip(t, tC[0], tC[-1])))
    coul = np.exp(np.clip(log_coul, -40.0, 20.0))
    scr = np.maximum(0.0, np.where(t <= tS[-1], sp(np.clip(t, tS[0], tS[-1])), sp(tS[-1]) + s1 * (t - tS[-1])))
    w = 1.0 / (1.0 + np.exp(np.clip(-(t - tc) / smooth, -60.0, 60.0)))
    mm = (1.0 - w) * scr + w * coul
    F = 5.0 * np.r_[0.0, np.cumsum(0.5 * (mm[1:] + mm[:-1]) * np.diff(t))]
    return t, F


def _make_Vg_from_scan(scan_pts_coul, scan_pts_scr, tc: float, te: float, ti: float, smooth: float = 0.05):
    t, F = _build_bulk_free_energy_table(scan_pts_coul, scan_pts_scr, tc, te, ti, smooth=smooth)
    s = (t - te) / (ti - te)
    V_cs = CubicSpline(s, F - (1.0 - s) * F[0] - s * F[-1])
    return (lambda o: tuple(V_cs(np.clip(o, 0.0, 1.0), k) for k in range(3))), float(F[-1]), float(V_cs(np.linspace(0.0, 1.0, 401)).max())


def _solve_cont_z_wall(M_w: float, tf: float, b_val: float, j: int, N: int, L: int, Vg=None, H0: float = 8.3):
    """Continuous-z wall solver with O(dz^2) Euclidean Wilson sea at arbitrary M_w & bare 2*tf."""
    n = N * j
    dz = 1.0 / j
    x = (np.arange(n) - 0.5 * (n - 1)) / j
    tg = 0.75 * b_val * tf
    t_vec = np.array([tg, tg, 1.0])
    f0 = _sea_cont_z_uniform(M_w, dz, L)
    f1 = _sea_cont_z_uniform(-M_w, dz, L)
    lap_d = np.diff(np.eye(n), axis=0)
    lap = (lap_d.T @ lap_d) / (dz * dz)
    xq_r, wq_r = np.polynomial.legendre.leggauss(10)
    xq = 0.5 * (xq_r + 1.0)
    wq = 0.5 * wq_r * dz
    ii = np.arange(n)
    I_seg = np.arange(n - 1)
    zh = 0.5 * math.pi

    def calc(Q):
        h = Q[:2]
        y = np.sin(h * zh)
        d = zh * np.cos(h * zh)
        dd = -zh * zh * y
        o = 0.5 * (1.0 - y[0] * y[1])
        J = Q[2] + 0.5 * V_REL * y.sum(0)
        r = np.vstack((0.5 * V_REL * d, np.ones(n)))
        B = np.vstack((-0.5 * d * y[::-1], np.zeros(n)))
        F_s, gm, Hm = _sea_cont_z_sym(M_w * (1.0 - 2.0 * o), dz, L)
        df = f0 - f1
        Ev = F_s - n * f0 + df * o.sum()
        gs = dz * PI_LOAD - 2.0 * M_w * gm + df
        Hv = 4.0 * (M_w ** 2) * Hm
        LQ = Q @ lap
        E_val = dz * (0.5 * (t_vec[:, None] * Q * LQ).sum() + 0.5 * tg / (b_val**2) * ((h * h - 1.0) ** 2).sum() + 0.5 * (MU_REL**2) * (J @ J) + PI_LOAD * o.sum()) + Ev
        g = dz * (t_vec[:, None] * LQ + (MU_REL**2) * J * r)
        g[:2] += dz * 2.0 * tg / (b_val**2) * h * (h * h - 1.0)
        g += B * gs
        H = dz * np.kron(np.diag(t_vec), lap)
        g_bulk = 0.0
        if Vg is not None:
            hq = h[:, :-1, None] * (1.0 - xq) + h[:, 1:, None] * xq
            yq = np.sin(zh * hq)
            dq = zh * np.cos(zh * hq)
            v, dv, ddv = Vg(0.5 * (1.0 - yq[0] * yq[1]))
            g_bulk = float((wq * v).sum())
            E_val += g_bulk
            so = (-0.5 * dq[0] * yq[1], -0.5 * dq[1] * yq[0])
            ph = (1.0 - xq, xq)
            for f_i in range(2):
                for p_i in range(2):
                    np.add.at(g[f_i], I_seg + p_i, (wq * dv * so[f_i] * ph[p_i]).sum(1))
                for k_i in range(2):
                    c_seg = wq * (ddv * so[f_i] * so[k_i] + dv * (0.5 * zh * zh * yq[0] * yq[1] if f_i == k_i else -0.5 * dq[0] * dq[1]))
                    X_seg = np.zeros((n, n))
                    for p_i in range(2):
                        for q_i in range(2):
                            np.add.at(X_seg, (I_seg + p_i, I_seg + q_i), (c_seg * ph[p_i] * ph[q_i]).sum(1))
                    H[f_i * n:(f_i + 1) * n, k_i * n:(k_i + 1) * n] += X_seg
        for f_i in range(3):
            for k_i in range(3):
                blk = H[f_i * n:(f_i + 1) * n, k_i * n:(k_i + 1) * n]
                if f_i < 2 and k_i < 2:
                    blk += B[f_i][:, None] * Hv * B[k_i][None, :]
                    if f_i == k_i:
                        blk[ii, ii] += dz * 2.0 * tg / (b_val**2) * (3.0 * h[f_i] ** 2 - 1.0) + 0.5 * dd[f_i] * (dz * V_REL * (MU_REL**2) * J - gs * y[1 - f_i])
                    else:
                        blk[ii, ii] += -0.5 * gs * d[0] * d[1]
                blk[ii, ii] += dz * (MU_REL**2) * r[f_i] * r[k_i]
        parts = {
            "bare_walls": float(dz * tg * (0.5 * (h * LQ[:2]).sum() + 0.5 / (b_val**2) * ((h * h - 1.0) ** 2).sum())),
            "relay": float(dz * (0.5 * Q[2] @ LQ[2] + 0.5 * (MU_REL**2) * (J @ J))),
            "fermions": float(Ev),
            "gauge_bulk": g_bulk,
        }
        return E_val, g, H, B * dz, o, parts

    hi = np.array([np.tanh((x + 0.5 * H0) / b_val), np.tanh((x - 0.5 * H0) / b_val)])
    phi = np.vstack((hi, -0.5 * V_REL * np.sin(zh * hi).sum(0)))
    phi[:, 0] = [-1.0, -1.0, V_REL]
    phi[:, -1] = [1.0, 1.0, -V_REL]
    fr = np.arange(3 * n).reshape(3, -1)[:, 1:-1].ravel()
    gn = 1e9
    for _ in range(70):
        E_val, g, H, Bd, o, parts = calc(phi)
        gn = float(la.norm(g.ravel()[fr]))
        if gn < 1e-9:
            break
        st = la.solve(H[np.ix_(fr, fr)] + 1e-12 * np.eye(len(fr)), g.ravel()[fr], assume_a="sym").reshape(3, -1)
        st = 0.5 * (st - st[[1, 0, 2], ::-1])
        phi.flat[fr] -= st.ravel() / max(1.0, float(np.max(np.abs(st))) / 0.15)
    E_val, g, H, Bd, o, parts = calc(phi)
    im = np.repeat((t_vec * dz) ** -0.5, n - 2)
    ev, O = la.eigh(im[:, None] * H[np.ix_(fr, fr)] * im[None, :])
    even = np.array([-(O[:, k] @ O[:, k].reshape(3, -1)[[1, 0, 2], ::-1].ravel()) > 0 if k < 6 else True for k in range(len(ev))])
    bw = (Bd.ravel()[fr] * im) @ O
    chi = float(np.sum((bw[even] ** 2) / ev[even]))
    W_val = float(o.sum() * dz)
    return {
        "T_no_interface": float(E_val - PI_LOAD * W_val),
        "D": W_val,
        "K_over_KD": float(1.0 / (chi * K_TARGET)),
        "translation_w2": float(ev[:6][~even[:6]][0]),
        "breathing_w2": float(ev[:6][even[:6]][0]),
        "grad": gn,
        "parts": parts,
    }


def _solve_discrete_a1_wall(M_w: float, tf: float, b_val: float, N_sites: int, j: int, L: int, Vg, te: float, ti: float, overlap_coeff: float = 1.2, reg: str = "bond", H0: float = 8.5, use_counterterm: bool = True):
    """Fully discrete a = 1 (matter on unit-spaced sites, conversion mesh spacing 1/j) wall solver
    with quenched U=1 5D Euclidean hypercubic Shamir-Wilson sea (_sea_discrete_a1_sym) + optional
    explicit mass-dependent local quadratic bare-theory modification c_ct * s * (1 - s) canceling
    the negative s = 1/2 midpoint chord + consistent-table bulk gauge chord Vg + optional
    phenomenological 1.2 * sum ln cosh(0.5 ln(t_{w+1}/t_w)) overlap-prefactor proxy.
    """
    n_c = N_sites * j + int(reg == "site")
    a_c = 1.0 / j
    x = (np.arange(n_c) - 0.5 * (n_c - 1)) * a_c
    # Matter site indices on unit-spaced lattice (exact mirror symmetry under index reversal!)
    m_idx = np.arange(j // 2, n_c, j) if reg == "bond" else np.arange(0, n_c, j)
    n_m = len(m_idx)
    tg = 0.75 * b_val * tf
    t_vec = np.array([tg, tg, 1.0])
    f0 = _sea_discrete_a1_uniform(M_w, L)
    f1 = _sea_discrete_a1_uniform(-M_w, L)
    fm0 = _sea_discrete_a1_uniform(0.0, L)
    c_ct = -4.0 * (fm0 - 0.5 * (f0 + f1)) if use_counterterm else 0.0
    lap_d = np.diff(np.eye(n_c), axis=0)
    lap = (lap_d.T @ lap_d) / (a_c * a_c)
    zh = 0.5 * math.pi
    ii = np.arange(n_c)

    def calc(Q):
        h = Q[:2]
        y = np.sin(h * zh)
        d = zh * np.cos(h * zh)
        dd = -zh * zh * y
        o = 0.5 * (1.0 - y[0] * y[1])
        J = Q[2] + 0.5 * V_REL * y.sum(0)
        r = np.vstack((0.5 * V_REL * d, np.ones(n_c)))
        B = np.vstack((-0.5 * d * y[::-1], np.zeros(n_c)))

        o_m = o[m_idx]
        # Exact discrete a = 1 Euclidean Shamir-Wilson sea (+ local quadratic counterterm if enabled)
        F_s, gm_m, Hm_m = _sea_discrete_a1_sym(M_w * (1.0 - 2.0 * o_m), L)
        df = f0 - f1
        Ev_ferm = F_s - n_m * f0 + df * o_m.sum() + c_ct * float(np.sum(o_m * (1.0 - o_m)))
        gs_m = -2.0 * M_w * gm_m + df + c_ct * (1.0 - 2.0 * o_m)
        Hv_m = 4.0 * (M_w ** 2) * Hm_m + np.diag(np.full(n_m, -2.0 * c_ct))

        # Gauge bulk chord Vg(o_m) on unit matter sites
        v_g, dv_g, ddv_g = Vg(o_m)
        E_gbulk = float(np.sum(v_g))
        gs_m = gs_m + dv_g
        Hv_m = Hv_m + np.diag(ddv_g)

        # GPT Pro isotropic Gaussian-overlap positivity stress on adjacent matter sites:
        # E_ov = overlap_coeff * sum_{w=0}^{n_m-2} ln cosh(0.5 * (z_{w+1} - z_w)), z_w = ln(te + (ti - te) s_w)
        E_ov = 0.0
        if overlap_coeff > 0.0:
            tau_m = te + (ti - te) * o_m
            z_m = np.log(tau_m)
            dz_m = z_m[1:] - z_m[:-1]
            E_ov = float(overlap_coeff * np.sum(np.log(np.cosh(0.5 * dz_m))))
            th = np.tanh(0.5 * dz_m)
            sech2 = 1.0 - th * th
            # dE/dz_w
            dE_dz = np.zeros(n_m)
            dE_dz[:-1] -= 0.5 * overlap_coeff * th
            dE_dz[1:] += 0.5 * overlap_coeff * th
            # d^2E/dz^2
            H_z = np.zeros((n_m, n_m))
            w2 = 0.25 * overlap_coeff * sech2
            idx_e = np.arange(n_m - 1)
            H_z[idx_e, idx_e] += w2
            H_z[idx_e + 1, idx_e + 1] += w2
            H_z[idx_e, idx_e + 1] -= w2
            H_z[idx_e + 1, idx_e] -= w2
            # Chain rule z(s) = ln(te + (ti - te) s): z' = (ti-te)/tau_m, z'' = -((ti-te)/tau_m)^2
            zp = (ti - te) / tau_m
            zpp = -(zp * zp)
            gs_m = gs_m + dE_dz * zp
            Hv_m = Hv_m + (zp[:, None] * H_z * zp[None, :]) + np.diag(dE_dz * zpp)

        # Bare conversion + Relay + external load Pi * (a_c * sum o)
        LQ = Q @ lap
        E_bare = float(a_c * tg * (0.5 * (h * LQ[:2]).sum() + 0.5 / (b_val**2) * ((h * h - 1.0) ** 2).sum()))
        E_rel = float(a_c * (0.5 * Q[2] @ LQ[2] + 0.5 * (MU_REL**2) * (J @ J)))
        E_load = float(a_c * PI_LOAD * o.sum())
        E_val = E_bare + E_rel + E_load + Ev_ferm + E_gbulk + E_ov

        gs_full = np.full(n_c, a_c * PI_LOAD)
        gs_full[m_idx] += gs_m

        g = a_c * (t_vec[:, None] * LQ + (MU_REL**2) * J * r)
        g[:2] += a_c * 2.0 * tg / (b_val**2) * h * (h * h - 1.0)
        g += B * gs_full

        H = a_c * np.kron(np.diag(t_vec), lap)
        for f_i in range(3):
            for k_i in range(3):
                blk = H[f_i * n_c:(f_i + 1) * n_c, k_i * n_c:(k_i + 1) * n_c]
                if f_i < 2 and k_i < 2:
                    sub = B[f_i, m_idx][:, None] * Hv_m * B[k_i, m_idx][None, :]
                    blk[np.ix_(m_idx, m_idx)] += sub
                    if f_i == k_i:
                        blk[ii, ii] += a_c * 2.0 * tg / (b_val**2) * (3.0 * h[f_i] ** 2 - 1.0) + 0.5 * dd[f_i] * (a_c * V_REL * (MU_REL**2) * J - gs_full * y[1 - f_i])
                    else:
                        blk[ii, ii] += -0.5 * gs_full * d[0] * d[1]
                blk[ii, ii] += a_c * (MU_REL**2) * r[f_i] * r[k_i]
        parts = {
            "bare_walls": E_bare,
            "relay": E_rel,
            "fermions_a1_renorm": float(Ev_ferm),
            "c_ct_counterterm": float(c_ct),
            "gauge_bulk": E_gbulk,
            "overlap_positivity_stress": E_ov,
        }
        return E_val, g, H, B * a_c, o, parts

    hi = np.array([np.tanh((x + 0.5 * H0) / b_val), np.tanh((x - 0.5 * H0) / b_val)])
    phi = np.vstack((hi, -0.5 * V_REL * np.sin(zh * hi).sum(0)))
    phi[:, 0] = [-1.0, -1.0, V_REL]
    phi[:, -1] = [1.0, 1.0, -V_REL]
    fr = np.arange(3 * n_c).reshape(3, -1)[:, 1:-1].ravel()
    gn = 1e9
    for _ in range(60):
        E_val, g, H, Bd, o, parts = calc(phi)
        gn = float(la.norm(g.ravel()[fr]))
        if gn < 1e-10:
            break
        st = la.solve(H[np.ix_(fr, fr)] + 1e-12 * np.eye(len(fr)), g.ravel()[fr], assume_a="sym").reshape(3, -1)
        st = 0.5 * (st - st[[1, 0, 2], ::-1])
        phi.flat[fr] -= st.ravel() / max(1.0, float(np.max(np.abs(st))) / 0.15)
    E_val, g, H, Bd, o, parts = calc(phi)
    # Exact FD verification of total energy gradient along a random symmetric perturbation (on demand via reg == "bond")
    rng_fd = np.random.default_rng(2026)
    dp_raw = rng_fd.normal(size=phi.shape)
    dp_raw[:, 0] = 0.0
    dp_raw[:, -1] = 0.0
    eps_fd = 1e-6
    Ep = calc(phi + eps_fd * dp_raw)[0]
    Em = calc(phi - eps_fd * dp_raw)[0]
    fd_grad_err = abs((Ep - Em) / (2.0 * eps_fd) - float(np.sum(g * dp_raw)))
    H_fr = H[np.ix_(fr, fr)]
    im = np.repeat((t_vec * a_c) ** -0.5, n_c - 2)
    ev = la.eigvalsh(im[:, None] * H_fr * im[None, :])
    # Compute independent (D, X) stiffnesses k and kx via Schur complement
    h1, h2 = phi[0], phi[1]
    y1, y2 = np.sin(zh * h1), np.sin(zh * h2)
    dy1, dy2 = zh * np.cos(zh * h1), zh * np.cos(zh * h2)
    n_f1 = n_c - 2
    B_dx = np.zeros((3 * n_f1, 2))
    idx1 = np.arange(n_f1)
    idx2 = n_f1 + idx1
    B_dx[idx1, 0] = -0.5 * a_c * dy1[1:-1] * y2[1:-1]
    B_dx[idx2, 0] = -0.5 * a_c * y1[1:-1] * dy2[1:-1]
    B_dx[idx1, 1] = -0.25 * a_c * dy1[1:-1]
    B_dx[idx2, 1] = -0.25 * a_c * dy2[1:-1]
    K_2x2 = np.linalg.inv(B_dx.T @ la.solve(H_fr, B_dx))
    D_val = float(o.sum() * a_c)
    return {
        "T_no_interface": float(E_val - PI_LOAD * D_val),
        "D": D_val,
        "K_over_KD": float(K_2x2[0, 0] / K_TARGET),
        "Kx_over_4KD": float(K_2x2[1, 1] / (4.0 * K_TARGET)),
        "w2_min": float(ev[0]),
        "grad": gn,
        "fd_grad_err": float(fd_grad_err),
        "parts": parts,
        "_phi": phi,
    }


# ---------------------------------------------------------------------------
# Gate 3: Continuous-z Tension Cliff (a = 1 -> 1/2 -> 1/4) + Live-M_w Sea + Photon
# ---------------------------------------------------------------------------
def _measure_interface_tension(eng: VillainEngine, beta: float, a_z: float, tc_est: float, L_b: int = 4, d_lo: float = 0.038, d_hi: float = 0.602, b_prof: float = 1.0, precomputed_scans=None, smooth: float = 0.05):
    """Measure gauge interface tension beyond bulk-local free energy via heuristic thermodynamic
    integration averaging hot (start=1) and profile-conditioned (start=3) trajectories (bump
    lam: 0..1 at D=0 + widening D: 0..D_max at lam=1), using the shared smoothed
    _build_bulk_free_energy_table 1D bulk curve."""
    k = int(round(1.0 / a_z))
    ramp_W = k if k >= 2 else 0
    te = tc_est - d_lo
    ti = tc_est + d_hi
    Lz = (12 if b_prof <= 1.5 else 20) * k
    z = (np.arange(Lz) - 0.5 * Lz) * a_z

    # 1. Bulk density scan on both branches (or reuse matched precomputed scans for same beta, a_z)
    if precomputed_scans is not None:
        scan_coul, scan_scr = precomputed_scans
    else:
        Lz_b = 6 * k
        zb = np.arange(Lz_b) * a_z
        nme_sc = 180 if L_b == 4 else 120
        scan_coul = []
        for d in (0.0, 0.04, 0.10, 0.20, 0.35, 0.55, 0.75):
            tv = tc_est + d
            tin, tsp = cont_z_couplings(lambda u: np.full_like(u, tv), zb, a_z)
            r = eng.run((L_b, L_b, L_b, L_b, Lz_b), beta, a_z, tin, tsp, start=0, nth=140, nme=nme_sc, every=2, ramp_W=ramp_W, seed=1001 + int(1000 * d))
            scan_coul.append((tv, r["density_per_z"]))
        scan_scr = []
        for d in (0.0, 0.03, 0.08, 0.15):
            tv = tc_est - d
            tin, tsp = cont_z_couplings(lambda u: np.full_like(u, tv), zb, a_z)
            r = eng.run((L_b, L_b, L_b, L_b, Lz_b), beta, a_z, tin, tsp, start=1, nth=140, nme=nme_sc, every=2, ramp_W=ramp_W, seed=2001 + int(1000 * d))
            scan_scr.append((tv, r["density_per_z"]))

    # 2. Bump integration lam in [0..1] at D = 0
    lams = [0.0, 0.2, 0.4, 0.55, 0.65, 0.75, 0.85, 1.0]
    nme_b = 240 if L_b == 4 else 140
    nth_b = 150 if k <= 2 else 220
    bump_f = []
    for lam in lams:
        ds_z = s_profile(z, 0.0, b_prof)
        ds_sp = s_profile(z + 0.5 * a_z, 0.0, b_prof)
        tin, tsp = cont_z_couplings(lambda u: te + lam * (ti - te) * s_profile(u, 0.0, b_prof), z, a_z)
        fs = []
        for st in (1, 3):
            r = eng.run((L_b, L_b, L_b, L_b, Lz), beta, a_z, tin, tsp, start=st, hotthr=a_z * (te + 0.03), nth=nth_b, nme=nme_b, every=2, ramp_W=ramp_W, seed=3000 + int(100 * lam) + st)
            f_val = 0.5 * (ti - te) * float(4.0 * a_z * np.sum(ds_z * r["layers"][:, 0]) + 6.0 * np.sum(ds_sp * r["layers"][:, 1]))
            fs.append(f_val)
        bump_f.append(float(np.mean(fs)))

    # 3. Widening integration D in [0..4] (b=1) or [0..8] (b=3) at lam = 1
    Ds = [0.0, 0.5, 1.0, 1.5, 2.0, 2.5, 3.0, 3.5, 4.0] if b_prof <= 1.5 else [0.0, 1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0]
    plat_cut = 2.0 if b_prof <= 1.5 else 5.0
    wide_f = []
    for D_v in Ds:
        ds_z = (s_profile(z, D_v + 1e-4, b_prof) - s_profile(z, D_v - 1e-4, b_prof)) / 2e-4
        ds_sp = (s_profile(z + 0.5 * a_z, D_v + 1e-4, b_prof) - s_profile(z + 0.5 * a_z, D_v - 1e-4, b_prof)) / 2e-4
        tin, tsp = cont_z_couplings(lambda u: te + (ti - te) * s_profile(u, D_v, b_prof), z, a_z)
        fs = []
        for st in (1, 3):
            r = eng.run((L_b, L_b, L_b, L_b, Lz), beta, a_z, tin, tsp, start=st, hotthr=a_z * (te + 0.03), nth=nth_b, nme=nme_b, every=2, ramp_W=ramp_W, seed=4000 + int(100 * D_v) + st)
            f_val = 0.5 * (ti - te) * float(4.0 * a_z * np.sum(ds_z * r["layers"][:, 0]) + 6.0 * np.sum(ds_sp * r["layers"][:, 1]))
            fs.append(f_val)
        wide_f.append(float(np.mean(fs)))

    # Fix tc_implied using the EXACT SAME smoothed _build_bulk_free_energy_table used in _make_Vg_from_scan!
    w_plat = float(np.mean([fv for dv, fv in zip(Ds, wide_f) if dv >= plat_cut]))
    lo_r, hi_r = te - 0.50, ti + 0.50
    f_lo = _build_bulk_free_energy_table(scan_coul, scan_scr, lo_r, te, ti, smooth=smooth)[1][-1] - w_plat
    f_hi = _build_bulk_free_energy_table(scan_coul, scan_scr, hi_r, te, ti, smooth=smooth)[1][-1] - w_plat
    tc_imp = float(brentq(lambda t_x: _build_bulk_free_energy_table(scan_coul, scan_scr, t_x, te, ti, smooth=smooth)[1][-1] - w_plat, lo_r, hi_r)) if f_lo * f_hi < 0 else tc_est
    u_tab, f_tab = _build_bulk_free_energy_table(scan_coul, scan_scr, tc_imp, te, ti, smooth=smooth)
    zz = np.linspace(-18.0, 18.0, 12001)
    loc = np.array([float(np.trapz(np.interp(te + (ti - te) * s_profile(zz, dv, b_prof), u_tab, f_tab), zz)) for dv in Ds])
    e_raw = float(np.trapz(bump_f, lams)) + np.r_[0.0, np.cumsum(0.5 * (np.array(wide_f[1:]) + np.array(wide_f[:-1])) * np.diff(Ds))]
    exc = e_raw - loc
    exc_plat = exc[np.array(Ds) >= plat_cut]
    return {
        "beta": beta,
        "a_z": a_z,
        "b_prof": b_prof,
        "L_brane": L_b,
        "te": te,
        "ti": ti,
        "tc_implied": tc_imp,
        "tau_in_ext": float(a_z * te),
        "wide_force_plateau": w_plat,
        "bulk_df_consistent": float(f_tab[-1]),
        "bulk_df_minus_wplat": float(f_tab[-1] - w_plat),
        "interface_tension_2face": float(np.mean(exc_plat)),
        "interface_tension_halfspan": float(0.5 * np.ptp(exc_plat)),
        "scan_coul": scan_coul,
        "scan_scr": scan_scr,
    }


def run_g3_continuous_z_cliff_and_live_mw(eng: VillainEngine):
    # 1. Derivative checks for both continuous-z and discrete a=1 Euclidean Wilson sea
    rng = np.random.default_rng(19)
    m_test = rng.uniform(-0.9, 0.9, 20)
    p_dir = rng.normal(size=20)
    eps = 1e-5
    F0, g0, H0 = _sea_cont_z(m_test, 0.25, 6)
    Fp, gp, _ = _sea_cont_z(m_test + eps * p_dir, 0.25, 6)
    Fm, gm, _ = _sea_cont_z(m_test - eps * p_dir, 0.25, 6)
    cont_sea_grad_err = abs((Fp - Fm) / (2.0 * eps) - float(g0 @ p_dir))
    cont_sea_hess_err = float(la.norm((gp - gm) / (2.0 * eps) - H0 @ p_dir))

    Fd0, gd0, Hd0 = _sea_discrete_a1(m_test, 6)
    Fdp, gdp, _ = _sea_discrete_a1(m_test + eps * p_dir, 6)
    Fdm, gdm, _ = _sea_discrete_a1(m_test - eps * p_dir, 6)
    disc_sea_grad_err = abs((Fdp - Fdm) / (2.0 * eps) - float(gd0 @ p_dir))
    disc_sea_hess_err = float(la.norm((gdp - gdm) / (2.0 * eps) - Hd0 @ p_dir))

    # 2. Phase boundary drift at beta = 0.35 across a = 1, 1/2, 1/4 (testing whether tau_c stays positive!)
    drift_035 = {
        "a_1": _bracket_tau_c(eng, 0.35, 1.0, 0.44, 0.64, L_b=4, n_iter=6),
        "a_0p5": _bracket_tau_c(eng, 0.35, 0.5, 0.14, 0.34, L_b=4, n_iter=6),
        "a_0p25": _bracket_tau_c(eng, 0.35, 0.25, -0.05, 0.20, L_b=4, n_iter=6),
    }

    # 3. Interface tension across a = 1 -> 1/2 -> 1/4 at beta = 0.35 (L=4) + finite-size L=6 check at a=1, 1/2
    it_035_a1_L4 = _measure_interface_tension(eng, 0.35, 1.0, drift_035["a_1"]["tau_c_mid"], L_b=4)
    it_035_a05_L4 = _measure_interface_tension(eng, 0.35, 0.5, drift_035["a_0p5"]["tau_c_mid"], L_b=4)
    it_035_a025_L4 = _measure_interface_tension(eng, 0.35, 0.25, drift_035["a_0p25"]["tau_c_mid"], L_b=4)
    it_035_a1_L6 = _measure_interface_tension(eng, 0.35, 1.0, drift_035["a_1"]["tau_c_mid"], L_b=6)
    it_035_a05_L6 = _measure_interface_tension(eng, 0.35, 0.5, drift_035["a_0p5"]["tau_c_mid"], L_b=6)

    # 4. Continuous-z wall tensions at M_w = 0.875 vs LIVE-LINK chirality masses M_w = 1.4 (a=1) & M_w = 1.8 (a=1/2, 1/4)
    Vg_a1, df_a1, vm_a1 = _make_Vg_from_scan(it_035_a1_L6["scan_coul"], it_035_a1_L6["scan_scr"], it_035_a1_L6["tc_implied"], it_035_a1_L6["te"], it_035_a1_L6["ti"])
    Vg_a05, df_a05, vm_a05 = _make_Vg_from_scan(it_035_a05_L6["scan_coul"], it_035_a05_L6["scan_scr"], it_035_a05_L6["tc_implied"], it_035_a05_L6["te"], it_035_a05_L6["ti"])
    Vg_a025, df_a025, vm_a025 = _make_Vg_from_scan(it_035_a025_L4["scan_coul"], it_035_a025_L4["scan_scr"], it_035_a025_L4["tc_implied"], it_035_a025_L4["te"], it_035_a025_L4["ti"])

    L_shift_a1 = it_035_a1_L6["interface_tension_2face"] - it_035_a1_L4["interface_tension_2face"]
    L_shift_a05 = it_035_a05_L6["interface_tension_2face"] - it_035_a05_L4["interface_tension_2face"]
    # Conservative L=6 estimate at a=1/4 adds the measured L=4->6 finite-size shift at a=1/2
    it_035_a025_L6_est = it_035_a025_L4["interface_tension_2face"] + max(0.0, L_shift_a05)

    wall_budget_rows = []
    fermion_jumps_cont = {}
    for mw_v in (0.875, 1.4, 1.8):
        f_p = _sea_cont_z_uniform(mw_v, 1.0 / 12.0, 6)
        f_m = _sea_cont_z_uniform(-mw_v, 1.0 / 12.0, 6)
        fermion_jumps_cont[f"Mw_{mw_v}"] = float((f_m - f_p) * 12.0)

    for sp_lbl, a_z, Vg_fn, df_g, it_val, mw_list in (
        ("a_1_L6", 1.0, Vg_a1, df_a1, it_035_a1_L6["interface_tension_2face"], (0.875, 1.4)),
        ("a_0p5_L6", 0.5, Vg_a05, df_a05, it_035_a05_L6["interface_tension_2face"], (0.875, 1.8)),
        ("a_0p25_L4", 0.25, Vg_a025, df_a025, it_035_a025_L4["interface_tension_2face"], (0.875, 1.8)),
    ):
        for M_w in mw_list:
            df_f = fermion_jumps_cont[f"Mw_{M_w}"]
            for two_tf in (0.3992, 0.20, 0.12):
                w_sol = _solve_cont_z_wall(M_w, 0.5 * two_tf, 1.0, j=12, N=26, L=6, Vg=Vg_fn)
                T_tot = w_sol["T_no_interface"] + it_val
                wall_budget_rows.append({
                    "spacing": sp_lbl,
                    "a_z": a_z,
                    "M_w": M_w,
                    "two_tf": two_tf,
                    "T_no_interface": w_sol["T_no_interface"],
                    "interface_tension": it_val,
                    "T_total": T_tot,
                    "exceeds_0p738": bool(T_tot > T_BUDGET),
                    "D": w_sol["D"],
                    "K_over_KD": w_sol["K_over_KD"],
                    "grad": w_sol["grad"],
                    "translation_w2": w_sol["translation_w2"],
                    "breathing_w2": w_sol["breathing_w2"],
                    "is_both_translation_and_breathing_positive": bool(w_sol["translation_w2"] > 0.0 and w_sol["breathing_w2"] > 0.0),
                    "gauge_pressure_jump": df_g,
                    "fermion_pressure_jump_per_z": df_f,
                    "total_pressure_jump_per_z": df_g + df_f,
                    "parts": w_sol["parts"],
                })

    # 5. Live-slab 4D photon stiffness beta_4(p) at beta = 0.35 (a = 1) MATCHED to the exact 0.64
    #    tension-screen excursion (te = tc1 - 0.038 -> ti = tc1 + 0.602) vs NO-CORE MUST-FAIL control!
    tc1 = drift_035["a_1"]["tau_c_mid"]
    te1, ti1 = tc1 - 0.038, tc1 + 0.602
    z_ph = (np.arange(16) - 8.0) * 1.0
    tin_sl, tsp_sl = cont_z_couplings(lambda u: te1 + (ti1 - te1) * s_profile(u, 8.5, 1.0), z_ph, 1.0)
    r_ph_slab = eng.run((12, 6, 6, 6, 16), 0.35, 1.0, tin_sl, tsp_sl, start=3, hotthr=te1 + 0.03, nth=280, nme=750, every=2, seed=701, calc_corr=1)
    tin_nc, tsp_nc = cont_z_couplings(lambda u: np.full_like(u, te1), z_ph, 1.0)
    r_ph_nocore = eng.run((12, 6, 6, 6, 16), 0.35, 1.0, tin_nc, tsp_nc, start=1, nth=280, nme=450, every=2, seed=702, calc_corr=1)

    # Check convergence, bulk consistency, and live-link M_w = 1.8 impact on a = 1/2 (L=6) and a = 1/4 (L=4)
    row_05_0875 = next(r for r in wall_budget_rows if r["spacing"] == "a_0p5_L6" and r["M_w"] == 0.875 and r["two_tf"] == 0.12)
    row_05_18 = next(r for r in wall_budget_rows if r["spacing"] == "a_0p5_L6" and r["M_w"] == 1.8 and r["two_tf"] == 0.12)
    row_025_18 = next(r for r in wall_budget_rows if r["spacing"] == "a_0p25_L4" and r["M_w"] == 1.8 and r["two_tf"] == 0.12)
    all_cont_live_mw_exceed_budget = all(
        r["exceeds_0p738"] for r in wall_budget_rows if r["a_z"] < 1.0 and r["M_w"] >= 1.8
    )
    max_g3_wall_grad = max(r["grad"] for r in wall_budget_rows)
    min_g3_breathing_w2 = min(r["breathing_w2"] for r in wall_budget_rows)
    max_g3_bulk_consistency_err = max(
        abs(df_a1 - it_035_a1_L6["wide_force_plateau"]),
        abs(df_a05 - it_035_a05_L6["wide_force_plateau"]),
        abs(df_a025 - it_035_a025_L4["wide_force_plateau"]),
    )

    checks = {
        "euclid_wilson_sea_grad_and_hess_exact": (
            cont_sea_grad_err < 1e-7
            and cont_sea_hess_err < 1e-6
            and disc_sea_grad_err < 1e-7
            and disc_sea_hess_err < 1e-6
        ),
        "beta_0p35_positive_tau_c_consistent_bulk_and_interface_tensions": (
            all(v["tau_in_at_tc"] > 0.02 for v in drift_035.values())
            and max_g3_bulk_consistency_err < 1e-5
            and all(it["interface_tension_2face"] > 0.10 and it["interface_tension_halfspan"] < 0.02 for it in (it_035_a1_L4, it_035_a05_L4, it_035_a025_L4, it_035_a1_L6, it_035_a05_L6))
            and abs(L_shift_a1) < 0.03
            and abs(L_shift_a05) < 0.03
        ),
        "matched_excursion_live_slab_photon_stiffness_vs_nocore_MUST_FAIL": (
            float(r_ph_slab["beta4_mean"][0, 0]) > 2.0
            and float(r_ph_nocore["beta4_mean"][0, 0]) < 0.5
        ),
        "converged_headline_live_mw_1p8_walls_both_modes_positive_and_over_0p738": (
            max_g3_wall_grad < 1e-8
            and min_g3_breathing_w2 > 0.0
            and row_05_18["is_both_translation_and_breathing_positive"]
            and row_025_18["is_both_translation_and_breathing_positive"]
            and row_05_18["parts"]["fermions"] > 3.0 * row_05_0875["parts"]["fermions"]
            and all_cont_live_mw_exceed_budget
        ),
    }

    g3_n_neg_trans = sum(1 for r in wall_budget_rows if r["translation_w2"] <= 0.0)
    return {
        "sea_derivative_checks": {
            "cont_z_grad_err": cont_sea_grad_err,
            "cont_z_hess_err": cont_sea_hess_err,
            "disc_a1_grad_err": disc_sea_grad_err,
            "disc_a1_hess_err": disc_sea_hess_err,
        },
        "beta_0p35_phase_drift": drift_035,
        "interface_tensions_beta_0p35": {
            "a1_L4": {k: v for k, v in it_035_a1_L4.items() if not k.startswith("scan_")},
            "a0p5_L4": {k: v for k, v in it_035_a05_L4.items() if not k.startswith("scan_")},
            "a0p25_L4": {k: v for k, v in it_035_a025_L4.items() if not k.startswith("scan_")},
            "a1_L6": {k: v for k, v in it_035_a1_L6.items() if not k.startswith("scan_")},
            "a0p5_L6": {k: v for k, v in it_035_a05_L6.items() if not k.startswith("scan_")},
            "L4_to_L6_shift_a1": L_shift_a1,
            "L4_to_L6_shift_a0p5": L_shift_a05,
        },
        "bulk_pressure_jumps_beta_0p35": {
            "gauge_a1_L6": df_a1,
            "gauge_a0p5_L6": df_a05,
            "gauge_a0p25_L4": df_a025,
            "max_bulk_df_vs_wplat_err": max_g3_bulk_consistency_err,
            "fermion_cont_z_per_unit_z": fermion_jumps_cont,
        },
        "max_wall_grad": max_g3_wall_grad,
        "min_wall_breathing_w2": min_g3_breathing_w2,
        "n_rows_negative_translation_w2": g3_n_neg_trans,
        "wall_budget_table": wall_budget_rows,
        "headline_lightest_2tf_0p12_a0p25_Mw1p8_L4": row_025_18,
        "headline_lightest_2tf_0p12_a0p5_Mw1p8_L6": row_05_18,
        "photon_beta4_dir0_L12_matched_0p64_excursion": {
            "te": te1,
            "ti": ti1,
            "slab_mean": [float(x) for x in r_ph_slab["beta4_mean"][0]],
            "slab_err": [float(x) for x in r_ph_slab["beta4_err"][0]],
            "nocore_must_fail_mean": [float(x) for x in r_ph_nocore["beta4_mean"][0]],
            "nocore_must_fail_err": [float(x) for x in r_ph_nocore["beta4_err"][0]],
        },
        "checks": checks,
        "PASS": all(checks.values()),
    }


# ---------------------------------------------------------------------------
# Gate 4: Fully Discrete a = 1 Villain (Honoring Rule A.3) — Landmine C
# ---------------------------------------------------------------------------
def _measure_pinning_a1(eng: VillainEngine, beta: float, b_val: float, te: float, ti: float, L_b: int = 6, Lz: int = 20):
    z = (np.arange(Lz) - 0.5 * Lz) * 1.0
    wrap = lambda u: (u + 0.5 * Lz) % Lz - 0.5 * Lz
    xs, ys = [], []
    for k_i, z0 in enumerate((0.0, 0.25, 0.5, 0.75)):
        t_fn = lambda u: te + (ti - te) * s_profile(wrap(u - z0), 8.5, b_val)
        dt_fn = lambda u: (t_fn(u + 1e-5) - t_fn(u - 1e-5)) / 2e-5
        tin, tsp = cont_z_couplings(t_fn, z, 1.0)
        r = eng.run((L_b, L_b, L_b, L_b, Lz), beta, 1.0, tin, tsp, start=3, hotthr=te + 0.03, nth=240, nme=420, every=2, seed=800 + k_i)
        dt_z = dt_fn(z)
        dt_sp = dt_fn(z + 0.5)
        l_z = z < z0
        l_sp = (z + 0.5) < z0
        f_l = -0.5 * float(4.0 * np.sum(dt_z[l_z] * r["layers"][l_z, 0]) + 6.0 * np.sum(dt_sp[l_sp] * r["layers"][l_sp, 1]))
        f_r = -0.5 * float(4.0 * np.sum(dt_z[~l_z] * r["layers"][~l_z, 0]) + 6.0 * np.sum(dt_sp[~l_sp] * r["layers"][~l_sp, 1]))
        xs.extend([-4.25 + z0, -4.25 - z0])
        ys.extend([-f_l, f_r])
    X = np.array(xs)
    Y = np.array(ys)
    q = 2.0 * math.pi
    A = np.column_stack([np.ones_like(X), np.cos(q * X), np.sin(q * X)])
    c = np.linalg.lstsq(A, Y, rcond=None)[0]
    s2 = float(np.sum((Y - A @ c) ** 2) / (len(Y) - 3))
    cov = np.linalg.inv(A.T @ A) * s2
    amp = float(math.hypot(c[1], c[2]))
    amp_se = float(math.sqrt(0.5 * (cov[1, 1] + cov[2, 2])))
    return {
        "b": b_val,
        "te": te,
        "ti": ti,
        "mean_force": float(c[0]),
        "modulation": amp,
        "modulation_se": amp_se,
        "stiffness_KD_per_face": float(q * amp / K_TARGET),
        "stiffness_se_KD": float(q * amp_se / K_TARGET),
    }


def run_g4_discrete_a1_screen(eng: VillainEngine, g3_out):
    # 0. Exact bare a = 1 5D Euclidean Shamir-Wilson midpoint-chord anomaly & fermion pressure jump:
    bare_a1_chord = {}
    for mw_v in (0.875, 1.4):
        f0 = _sea_discrete_a1_uniform(mw_v, 6)
        f1 = _sea_discrete_a1_uniform(-mw_v, 6)
        fm0 = _sea_discrete_a1_uniform(0.0, 6)
        chord_mid = fm0 - 0.5 * (f0 + f1)
        bare_a1_chord[f"Mw_{mw_v}"] = {
            "f_plus_Mw": f0,
            "f_minus_Mw": f1,
            "fermion_pressure_jump_fminus_minus_fplus": f1 - f0,
            "f_zero": fm0,
            "bare_chord_at_s0p5": chord_mid,
            "local_quad_counterterm_c_ct": -4.0 * chord_mid,
        }

    # 1. Measure 4-shift single-harmonic gauge pinning amplitude at beta = 0.4, a = 1:
    #    - b = 1 steep (0.20 -> 3.00) pinned MUST-FAIL control
    #    - b = 3 gentle (0.30 -> 0.94) and shorter (0.30 -> 0.60)
    pin_b1_steep = _measure_pinning_a1(eng, 0.4, 1.0, 0.20, 3.00, L_b=6, Lz=20)
    pin_b3_gentle = _measure_pinning_a1(eng, 0.4, 3.0, 0.30, 0.94, L_b=6, Lz=24)
    pin_b3_short = _measure_pinning_a1(eng, 0.4, 3.0, 0.30, 0.60, L_b=6, Lz=24)

    # 2. Matched interface tensions AND consistent shared bulk potentials Vg at beta = 0.4, a = 1:
    #    - b_prof = 1.0, tau: 0.30 -> 0.94 at L = 6 (matches b = 1 rows)
    #    - b_prof = 3.0, tau: 0.30 -> 0.94 at L = 4 (matches b = 3 long rows; reuses L=6 bulk scans)
    #    - b_prof = 3.0, tau: 0.30 -> 0.60 at L = 4 (matches b = 3 short rows — eliminates C2!)
    it_040_a1_L6_b1 = _measure_interface_tension(eng, 0.40, 1.0, 0.338, L_b=6, d_lo=0.038, d_hi=0.602, b_prof=1.0)
    scans_040 = (it_040_a1_L6_b1["scan_coul"], it_040_a1_L6_b1["scan_scr"])
    it_040_a1_L4_b3_long = _measure_interface_tension(eng, 0.40, 1.0, 0.338, L_b=4, d_lo=0.038, d_hi=0.602, b_prof=3.0, precomputed_scans=scans_040)
    it_040_a1_L4_b3_short = _measure_interface_tension(eng, 0.40, 1.0, 0.338, L_b=4, d_lo=0.038, d_hi=0.262, b_prof=3.0, precomputed_scans=scans_040)

    Vg_040_b1_long, df_040_b1_long, _ = _make_Vg_from_scan(scans_040[0], scans_040[1], it_040_a1_L6_b1["tc_implied"], 0.30, 0.94)
    Vg_040_b3_long, df_040_b3_long, _ = _make_Vg_from_scan(scans_040[0], scans_040[1], it_040_a1_L4_b3_long["tc_implied"], 0.30, 0.94)
    Vg_040_b3_short, df_040_b3_short, _ = _make_Vg_from_scan(scans_040[0], scans_040[1], it_040_a1_L4_b3_short["tc_implied"], 0.30, 0.60)

    max_g4_bulk_consistency_err = max(
        abs(df_040_b1_long - it_040_a1_L6_b1["wide_force_plateau"]),
        abs(df_040_b3_long - it_040_a1_L4_b3_long["wide_force_plateau"]),
        abs(df_040_b3_short - it_040_a1_L4_b3_short["wide_force_plateau"]),
    )

    # 3. Full discrete a = 1 matched wall solves (explicitly counterterm-modified discrete a = 1 5D
    #    Euclidean Shamir-Wilson sea + consistent MC gauge bulk + phenomenological 1.2 * ln cosh
    #    overlap-prefactor proxy + matched-width & matched-endpoint MC interface tension)
    #    across BOTH bond (34 matter sites) and site (35 matter sites) registries!
    a1_wall_rows = []
    for label, Vg_fn, df_g, te, ti, b_val, M_w, two_tf, ov_c, reg, it_val in (
        ("b1_bond_Mw0p875_2tf0p12_ov", Vg_040_b1_long, df_040_b1_long, 0.30, 0.94, 1.0, 0.875, 0.12, 1.2, "bond", it_040_a1_L6_b1["interface_tension_2face"]),
        ("b1_bond_Mw1p4_2tf0p12_ov", Vg_040_b1_long, df_040_b1_long, 0.30, 0.94, 1.0, 1.40, 0.12, 1.2, "bond", it_040_a1_L6_b1["interface_tension_2face"]),
        ("b3_bond_Mw0p875_2tf0p40_ov", Vg_040_b3_long, df_040_b3_long, 0.30, 0.94, 3.0, 0.875, 0.3992, 1.2, "bond", it_040_a1_L4_b3_long["interface_tension_2face"]),
        ("b3_bond_Mw0p875_2tf0p12_ov", Vg_040_b3_long, df_040_b3_long, 0.30, 0.94, 3.0, 0.875, 0.12, 1.2, "bond", it_040_a1_L4_b3_long["interface_tension_2face"]),
        ("b3_bond_Mw1p4_2tf0p12_ov", Vg_040_b3_long, df_040_b3_long, 0.30, 0.94, 3.0, 1.40, 0.12, 1.2, "bond", it_040_a1_L4_b3_long["interface_tension_2face"]),
        ("b3_site_Mw1p4_2tf0p12_ov", Vg_040_b3_long, df_040_b3_long, 0.30, 0.94, 3.0, 1.40, 0.12, 1.2, "site", it_040_a1_L4_b3_long["interface_tension_2face"]),
        ("b3_short_bond_Mw1p4_2tf0p12_ov", Vg_040_b3_short, df_040_b3_short, 0.30, 0.60, 3.0, 1.40, 0.12, 1.2, "bond", it_040_a1_L4_b3_short["interface_tension_2face"]),
        ("b3_short_site_Mw1p4_2tf0p12_ov", Vg_040_b3_short, df_040_b3_short, 0.30, 0.60, 3.0, 1.40, 0.12, 1.2, "site", it_040_a1_L4_b3_short["interface_tension_2face"]),
        ("b3_short_bond_Mw1p4_2tf0p12_no_ov", Vg_040_b3_short, df_040_b3_short, 0.30, 0.60, 3.0, 1.40, 0.12, 0.0, "bond", it_040_a1_L4_b3_short["interface_tension_2face"]),
    ):
        sol = _solve_discrete_a1_wall(M_w, 0.5 * two_tf, b_val, N_sites=34, j=7, L=6, Vg=Vg_fn, te=te, ti=ti, overlap_coeff=ov_c, reg=reg, H0=8.5, use_counterterm=True)
        T_tot = sol["T_no_interface"] + it_val
        df_f = bare_a1_chord[f"Mw_{M_w}"]["fermion_pressure_jump_fminus_minus_fplus"]
        a1_wall_rows.append({
            "label": label,
            "reg": reg,
            "n_matter_sites": 34 if reg == "bond" else 35,
            "b": b_val,
            "M_w": M_w,
            "two_tf": two_tf,
            "te": te,
            "ti": ti,
            "overlap_coeff": ov_c,
            "D": sol["D"],
            "T_no_interface": sol["T_no_interface"],
            "interface_tension_matched_b_and_path": it_val,
            "T_total": T_tot,
            "exceeds_0p738": bool(T_tot > T_BUDGET),
            "K_over_KD": sol["K_over_KD"],
            "Kx_over_4KD": sol["Kx_over_4KD"],
            "w2_min": sol["w2_min"],
            "is_stable_minimum": bool(sol["w2_min"] > 0.0),
            "grad": sol["grad"],
            "fd_grad_err": sol["fd_grad_err"],
            "gauge_pressure_jump": df_g,
            "fermion_pressure_jump": df_f,
            "total_pressure_jump": df_g + df_f,
            "parts": sol["parts"],
        })

    r_b1_mw14 = next(r for r in a1_wall_rows if r["label"] == "b1_bond_Mw1p4_2tf0p12_ov")
    max_a1_grad = max(r["grad"] for r in a1_wall_rows)
    max_a1_fd_err = max(r["fd_grad_err"] for r in a1_wall_rows)

    # Check whether ANY enumerated discrete a = 1 wall with M_w = 1.4 and overlap proxy simultaneously clears
    # T_total <= 0.738 AND 0 < K/K_D < 5 AND 0 < Kx/(4 K_D) < 5 AND w2_min > 0
    any_a1_survivor = any(
        (r["M_w"] >= 1.4)
        and (r["overlap_coeff"] > 0.0)
        and (r["T_total"] <= T_BUDGET)
        and (r["w2_min"] > 0.0)
        and (0.0 < r["K_over_KD"] < 5.0)
        and (0.0 < r["Kx_over_4KD"] < 5.0)
        for r in a1_wall_rows
    )

    checks = {
        "a1_bare_shamir_wilson_negative_midpoint_chord_quantified": (
            bare_a1_chord["Mw_0.875"]["bare_chord_at_s0p5"] < -0.04
            and bare_a1_chord["Mw_1.4"]["bare_chord_at_s0p5"] < -0.10
        ),
        "a1_b1_steep_gauge_pinning_MUST_FAIL": pin_b1_steep["stiffness_KD_per_face"] > 400.0,
        "a1_b3_gentle_cuts_gauge_pinning_sharply": pin_b3_gentle["stiffness_KD_per_face"] < 0.2 * pin_b1_steep["stiffness_KD_per_face"],
        "a1_beta0p4_matched_interface_tensions_and_consistent_bulk": (
            max_g4_bulk_consistency_err < 1e-5
            and 0.14 < it_040_a1_L6_b1["interface_tension_2face"] < 0.26
            and it_040_a1_L4_b3_long["interface_tension_2face"] > 0.0
            and it_040_a1_L4_b3_long["interface_tension_halfspan"] < 0.02
            and it_040_a1_L4_b3_short["interface_tension_2face"] > 0.0
            and it_040_a1_L4_b3_short["interface_tension_halfspan"] < 0.02
        ),
        "a1_discrete_walls_converged_and_fd_verified": (
            max_a1_grad < 1e-8
            and max_a1_fd_err < 1e-6
            and r_b1_mw14["K_over_KD"] > 50.0
        ),
    }

    return {
        "bare_a1_shamir_wilson_midpoint_chord_anomaly": bare_a1_chord,
        "pinning_mc_a1_beta0p4": {
            "scope_note": (
                f"4-shift single-harmonic amplitude fit with correlated two-face residuals (distinct from local relaxed "
                f"Schur stiffness). Observed amp/SE ratios are {pin_b3_gentle['modulation'] / max(1e-12, pin_b3_gentle['modulation_se']):.2f} "
                f"(gentle) and {pin_b3_short['modulation'] / max(1e-12, pin_b3_short['modulation_se']):.2f} (short); correlated "
                f"faces limit formal significance interpretation and small pinning below O(30-50 K_D) is unresolved. "
                f"Changing both b and (te, ti) does not isolate width alone."
            ),
            "b1_steep_0p20_to_3p00_must_fail": pin_b1_steep,
            "b3_gentle_0p30_to_0p94": pin_b3_gentle,
            "b3_short_0p30_to_0p60": pin_b3_short,
        },
        "interface_tension_beta0p4_a1_L6_b1_long": {k: v for k, v in it_040_a1_L6_b1.items() if not k.startswith("scan_")},
        "interface_tension_beta0p4_a1_L4_b3_long": {k: v for k, v in it_040_a1_L4_b3_long.items() if not k.startswith("scan_")},
        "interface_tension_beta0p4_a1_L4_b3_short": {k: v for k, v in it_040_a1_L4_b3_short.items() if not k.startswith("scan_")},
        "bulk_pressure_jumps_beta0p4_a1": {
            "gauge_b1_long": df_040_b1_long,
            "gauge_b3_long": df_040_b3_long,
            "gauge_b3_short": df_040_b3_short,
            "max_bulk_df_vs_wplat_err": max_g4_bulk_consistency_err,
            "fermion_Mw_0p875": bare_a1_chord["Mw_0.875"]["fermion_pressure_jump_fminus_minus_fplus"],
            "fermion_Mw_1p4": bare_a1_chord["Mw_1.4"]["fermion_pressure_jump_fminus_minus_fplus"],
        },
        "discrete_a1_wall_table": a1_wall_rows,
        "max_a1_wall_grad": max_a1_grad,
        "max_a1_wall_fd_grad_err": max_a1_fd_err,
        "any_enumerated_discrete_a1_Mw1p4_ov_proxy_survivor": any_a1_survivor,
        "checks": checks,
        "PASS": all(checks.values()),
    }


def main():
    t0 = time.perf_counter()
    eng = VillainEngine()
    try:
        g1 = run_g1_foundations_and_landmine_a()
        g2 = run_g2_mc_engine_and_bulk(eng)
        g3 = run_g3_continuous_z_cliff_and_live_mw(eng)
        g4 = run_g4_discrete_a1_screen(eng, g3)
    finally:
        eng.close()

    elapsed = time.perf_counter() - t0
    all_pass = bool(g1["PASS"] and g2["PASS"] and g3["PASS"] and g4["PASS"])

    # Build dynamic registry summary directly from computed G4 rows so ledger never drifts from data
    g4_by_lbl = {r["label"]: r for r in g4["discrete_a1_wall_table"]}
    rl_b = g4_by_lbl["b3_bond_Mw1p4_2tf0p12_ov"]
    rl_s = g4_by_lbl["b3_site_Mw1p4_2tf0p12_ov"]
    rs_b = g4_by_lbl["b3_short_bond_Mw1p4_2tf0p12_ov"]
    rs_s = g4_by_lbl["b3_short_site_Mw1p4_2tf0p12_ov"]
    g3_h05 = g3["headline_lightest_2tf_0p12_a0p5_Mw1p8_L6"]
    g3_h025 = g3["headline_lightest_2tf_0p12_a0p25_Mw1p8_L4"]

    ledger = {
        "diagnostic_screen_and_pass_scope": (
            "S24A is a diagnostic kill-screen combining MC gauge estimates with quenched free-link (U=1) fermion-sea "
            "and phenomenological overlap-proxy wall models. ALL_PASS certifies the 19 programmed regression gates; "
            "any_enumerated_discrete_a1_Mw1p4_ov_proxy_survivor is a separate descriptive outcome flag (applying strictly "
            "to the 9 enumerated G4 rows; unexamined branches remain open). Neither G3 nor G4 constitutes a universal "
            "microscopic no-go theorem over all bare theories."
        ),
        "consistent_bare_parameter_audit": (
            "Explicitly declares every bare-parameter match, mismatch, and model assumption across G1..G4: "
            "(1) Pointwise bulk curve & path matching (C1/C2): EVERY G3 and G4 interface tension and wall bulk chord Vg "
            "uses the identical 1D smoothed _build_bulk_free_energy_table curve matched to wide_force_plateau (<1e-12), "
            "every G4 wall uses matched-width AND matched-endpoint MC interface tension (b=1 long, b=3 long, b=3 short), "
            "and G3's live-slab photon check matches the exact 0.64 excursion used in G3's beta=0.35 tension screen. "
            "(2) Spatial-measure differences (H1/C1): sharing the 1D bulk curve does NOT establish identical spatial "
            "functionals across sectors — G3 subtracts the fermion chord on dz=1/12 nodes while integrating Vg via "
            "Gauss-Legendre quadrature over interpolated fields; G4 sums Vg on discrete unit-spaced matter sites (34 or 35) "
            "while TI subtracts a continuous profile integral (and G4 b=3 TI uses L=4 with reused L=6 bulk scans alongside "
            "an L=6 sea). Thus one exact common coexistence operator and registry-independent restoration are NOT demonstrated. "
            "(3) Full coexistence pressure jumps (H1): EVERY G3 and G4 preparation reports gauge Delta_f_gauge, fermion "
            "Delta_f_ferm = f(-M_w) - f(+M_w), and their sum. "
            "(4) Quenched U=1 seas, external M_w targets, counterterm & overlap proxy (H3/H4/M4/LOW-4): BOTH G3 (dz=1/12, L=6) "
            "AND G4 (discrete a=1, L=6) evaluate quenched free-link (U=1) fermion seas at externally targeted heavy masses "
            "(M_w=1.4, 1.8; not re-derived inside S24A, S23A, or S21A). G4 modifies the bare a=1 Shamir-Wilson sea with an "
            "explicit mass-dependent local quadratic bare-theory term +c_ct*s*(1-s) that cancels the negative s=1/2 midpoint "
            "chord exactly (leaving small residual variations including a tiny negative dip ~-9.4e-6/site near s=0.49 at M_w=1.4; "
            "single-spacing a=1 does not prove an a->0 UV-log origin), adds a phenomenological 1.2*ln cosh overlap-prefactor "
            "proxy NOT matched to harmonic-mean magnetic couplings in the MC action, and forms additive composite totals "
            "(T_no_interface + interface_tension). Dual response mass M(beta) in G2 is an uncorrelated single-pole lattice fit."
        ),
        "gauge_slicing_topology_and_registry_scope": (
            "(1) Gauge invariance & helicity (M6): MC observables built from F and dn respect 1-form U(1) gauge redundancy; "
            "Y_5 is validated strictly in the isotropic a_z=1 pure-Maxwell limit (beta=0.05). "
            "(2) Finite-torus duality & heuristic sampling (H5/H7/LOW-1): beta=0 duality on 6^5 is approximate finite-volume "
            "agreement (<3e-4), not an exact finite-torus identity (direct m=dn has trivial magnetic cohomology while "
            "unrestricted dual summation includes winding sectors); _bracket_tau_c is a kinetic metastability-bracket estimator; "
            "a=1/4 ramp improves cold-vs-hot <m^2> mixing at the tested tau=-0.25 benchmark (gap 0.128 -> 0.0097; equilibrium "
            "not certified); TI averages hot (start=1) and profile-conditioned (start=3) starts with plateau-matched tc_implied; "
            "discrete-Gaussian plaquette updates use finite support and exponent cutoff 42. "
            "(3) Moving-wall positivity & 1-cube reference ensemble (C3/M6/LOW-3): naive arithmetic time-averaging violates "
            "positivity (~1/a_z^2; 15.02 at a_z=1 matching 0.5*30.03), and bare S_pref scales as ~1/a_z (with rescaled dt=a_z "
            "checked for the in-layer prefactor only). Writing h=2uv/(u+v) and a=(u+v)/2, the uncoupled 1-cube cancellation "
            "S_pref - ln(Z(h)/sqrt(Z(u)Z(v))) = O(exp(-2 pi^2/max(u,v))) holds against the geometric diagonal normalization "
            "sqrt(Z(u)Z(v)) (hitting the 90-digit ~1.4e-91 roundoff floor at a_z=1/8, 1/16), whereas relative to arithmetic "
            "averaging S_pref - ln(Z(h)/Z(a)) ~ -S_pref != 0; full coupled moving-wall inertia remains open. "
            "(4) Stability & registry scope (H2/H6/M5): In G3, all 18 rows converge (grad < 1e-8) with breathing_w2 > 0, "
            f"{g3['n_rows_negative_translation_w2']} of 18 rows have negative translation_w2 (translation-unstable saddles), "
            f"while both headline 2*tf=0.12, M_w=1.8 rows are translation-positive and breathing-positive "
            f"(T_tot={g3_h05['T_total']:.4f} at a=1/2, {g3_h025['T_total']:.4f} at a=1/4). "
            f"In G4, bond (34 matter sites, 238 nodes) vs site (35 matter sites, 239 nodes) comparisons cannot isolate pure "
            f"registry dependence due to the +-1 boundary difference; observed M_w=1.4 overlap pairs are: "
            f"b3_long bond (D={rl_b['D']:.3f}, w2={rl_b['w2_min']:+.4f}, T_tot={rl_b['T_total']:.4f}, minimum) vs "
            f"site (D={rl_s['D']:.3f}, w2={rl_s['w2_min']:+.4f}, T_tot={rl_s['T_total']:.4f}, saddle); and "
            f"b3_short bond (D={rs_b['D']:.3f}, w2={rs_b['w2_min']:+.4f}, T_tot={rs_b['T_total']:.4f}, saddle) vs "
            f"site (D={rs_s['D']:.3f}, w2={rs_s['w2_min']:+.4f}, T_tot={rs_s['T_total']:.4f}, minimum)."
        ),
    }

    payload = {
        "sprint": "S24A",
        "elapsed_seconds": elapsed,
        "ALL_PASS": all_pass,
        "parameter_and_scope_ledger": ledger,
        "S24A_G1": g1,
        "S24A_G2": g2,
        "S24A_G3": g3,
        "S24A_G4": g4,
    }
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    out_path = RESULTS_DIR / "s24a_villain_kill_screen_positivity_and_tension.json"
    out_path.write_text(json.dumps(payload, indent=2) + "\n")

    print(
        f"S24A DONE in {elapsed:.2f}s | ALL_PASS={all_pass} | "
        f"G1={g1['PASS']} ({sum(g1['checks'].values())}/{len(g1['checks'])}) | "
        f"G2={g2['PASS']} ({sum(g2['checks'].values())}/{len(g2['checks'])}) | "
        f"G3={g3['PASS']} ({sum(g3['checks'].values())}/{len(g3['checks'])}) | "
        f"G4={g4['PASS']} ({sum(g4['checks'].values())}/{len(g4['checks'])})"
    )
    if not all_pass:
        for gn, gd in (("G1", g1), ("G2", g2), ("G3", g3), ("G4", g4)):
            bad = [k for k, v in gd["checks"].items() if not v]
            if bad:
                print(f"  FAILED {gn}: {bad}")
        sys.exit(1)


if __name__ == "__main__":
    main()
