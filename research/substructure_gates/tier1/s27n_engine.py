#!/usr/bin/env python3
"""
Sprint 27 Neutral (S27N / N3b) Shared Compiled Engine & Helpers:
4+1D Asymmetric Warped-Slab Einstein-Scalar-Confined-Maxwell + Charged-Lump Solver.

Shared durable module used by S27N-G1, S27N-G2 (coarse), and S27N-G2 (fine).
Zero AST Assert, zero scratch-directory reads, zero hardcoded finite-size lookup tables.

Key physics & numerical design:
  - Exact two-sided asymmetric thick-brane superpotential family (b >= 1, |D| < k):
      A(w) = -ln(cosh(b^2 k w))/b^2 - D w - A0,  b theta = gd(b^2 k w),
      W(theta) = k sin(b theta) + D,  k_+- = k +- D,
      V2B_ZeroEps_AsymLocked ratio: k_-/k_+ = 2.806975 => D/k = -0.474648487664...
    Warp peak A' = 0 sits at conformal z = 0 (Omega(0) = 1), theta_* = arcsin(-D/k)/b.
  - Pinned conformal-GH gauge (eliminates the two-sided anti-reflection drift):
      H_z = (3/2) L' (ghat_zz - 1) - (3 + m) theta' dtheta - gam (theta'/k) ghat_tz,
      constraint addition -2 a2(z) ghat_ab L' ghat^{1d} C_d (default a2 = -2.5 Omega^2),
      tapered GH damping kd(z) = kd Omega^2 (constant near wall, zero at AdS tails).
    Supports alternative healthy gauges (e.g. Gauge B: m=2, gam=0.3, a2=-2.0 Omega^2, kd=0.6)
    for explicit two-gauge coordinate/slicing invariance verification.
  - Confined Maxwell sector with Z(theta) = cos^n(b theta) + ez (default n = 6, ez = 1e-4),
    exact 5D trace-reversed EM stress coefficient etr = 1/6 (wrong 4D 1/4 testable),
    and gauge-covariant complex matter D_a chi_f = (d_a - i q_f A_a) chi_f with
    exact variational derivative Up = -ln(s + eps)/R^2 + eps/(R^2 (s + eps)) + G(theta).
  - Spatial differencing: 6th-order centered axial differences (ORD=6 main, ORD=4 sparse
    Newton Jacobian) with 4th-order mixed off-diagonal derivatives.
  - AVX2 4-wide SIMD (VL = 4, vector_size(32)) compiled with strict IEEE-754 flags
    (-O3 -march=native -fno-math-errno -fopenmp -fPIC -shared; NO -ffast-math).
  - Independent physical diagnostics computed directly inside C on the time slice:
      * GH constraint C_a and conformal coordinate Lorenz gauge residual Lz
      * Physical 4+1D ADM Hamiltonian H and Momentum M_k (raw 5D G^{00}, G^0_k with d_t^2 ghat = 0)
      * Physical Maxwell Gauss constraint G_EM = N Omega (div_a(Z F^{a0}) + g^{0b} J_b) (no d_t^2 A)
      * Exact shift-included ADM Noether charge density per species:
          rho_ADM_f = Omega^3 sqrt(-ghat) (-ghat^{0b}) * 2 Im(chi_f^* D_b chi_f)
      * Bulk midpoint tide E = R^{(5)}_{txtx}/(g_tx^2 - g_tt g_xx) and electric field E_tx
      * Live level-surface pullback curvature E_level = (R^{(5)}_{ueue} + K_uu K_ee - K_ue^2)/D_lv
        on theta = const (exact 5D -> 4D Gauss equation; vanishes identically on the bare slab),
        with runtime check for spacelike level normal and timelike tangent plane.
  - Exact level-following proper clock d(tau_level)/dt = sqrt(-(g_tt + 2 g_tz zdot + g_zz zdot^2))
    with exact pointwise zdot = -d_t theta / d_z theta, exact observable parity for F_em,
    fail-closed level-surface root validation, fail-closed least-squares fit validation,
    truly static frozen = 1 control, leak-free setup(), and automatic _ACTIVE_ENGINE resync.
"""
from __future__ import annotations

import atexit
import ctypes as ct
import hashlib
import math
import shutil
import subprocess
import tempfile
import threading
from pathlib import Path
from typing import Any, Callable, Dict, List, Optional, Sequence, Tuple

import numpy as np
import scipy.integrate as si
import scipy.interpolate as sint
import scipy.optimize as sopt
import scipy.sparse as sp
import scipy.sparse.linalg as spla
import scipy.special as sspec

G_GHOST = 3
EPS_LOG = 1e-12

# Pinned Probe 54 (V2B_ZeroEps_AsymLocked, bvp_fine) exterior AdS curvature scales
V2B_K_MINUS = 0.0002980645136239697
V2B_K_PLUS = 0.00010618709768188105
V2B_K_EFF = 0.00015658864300602357
V2B_H_GRAD = 12.530346022837634
V2B_MPL4_GEOM = 6395.429315473228
DV_V2B = (V2B_K_PLUS - V2B_K_MINUS) / (V2B_K_PLUS + V2B_K_MINUS)  # -0.4746484876640777


def sha256_file(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def sha256_obj(obj: Any) -> str:
    import json
    raw = json.dumps(obj, sort_keys=True, separators=(",", ":"), allow_nan=False).encode("utf-8")
    return hashlib.sha256(raw).hexdigest()


# ---------------------------------------------------------------------------
# Embedded 4+1D Asymmetric Warped-Slab Einstein-Scalar-Maxwell C Engine
# AVX2 4-wide SIMD (VL = 4, 32-byte vectors), OpenMP, strict IEEE-754.
# ---------------------------------------------------------------------------
S27N_SLAB_C = r"""
#include <math.h>
#include <omp.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#ifdef DIM3
#define NA 4
#define NS 1
#else
#define NA 3
#define NS 2
#endif

#ifndef NFLD
#define NFLD 1
#endif

#ifndef EM
#define EM 1
#endif

#ifndef ORD
#define ORD 6
#endif

#define NG (NA * (NA + 1) / 2 + 1)
#define IA (NG + 1 + 2 * NFLD)
#define NQ (IA + (EM ? NA : 0))
#define NF (2 * NQ)
#define G 3
#define VL 4
#define VBYTES 32

typedef double V __attribute__((vector_size(VBYTES)));
#define LANE for (int l_ = 0; l_ < VL; l_++)
static inline V vsqrt(V x) { V r; LANE r[l_] = sqrt(x[l_]); return r; }
static inline V vlog(V x)  { V r; LANE r[l_] = log(x[l_]);  return r; }
static inline V vsin(V x)  { V r; LANE r[l_] = sin(x[l_]);  return r; }
static inline V vcos(V x)  { V r; LANE r[l_] = cos(x[l_]);  return r; }
static inline V vpowi(V x, int n) {
  V r = (V){1.0, 1.0, 1.0, 1.0};
  for (int i = 0; i < n; i++) r *= x;
  return r;
}

static int nz, nr, nx, NZ, NR, NX, full = 1, halfx = 1, zn = 6, sA = 1;
static double h[4], kw, dlt, bw = 1.0, A00 = 0.0, kd, qd = 1.0 / 3.0, ko, ke = 0.5;
static double cpl[2], RR[2], qh[2], ce = 1.0, gb2, s0 = 0.0, dl2 = 0.01;
static double trc = 1.0 / 3.0, etr = 1.0 / 6.0, ez = 1e-4;
static double spg = 0.0, spr = 15.0, al1 = 0.0;
static int frozen = 0, cov = 0, pin = 0, gp = 0;

static double *zc = NULL, *z1 = NULL, *z2 = NULL;
static double *rc = NULL, *r1 = NULL, *r2 = NULL;
static double *xc = NULL, *x1 = NULL, *x2 = NULL;
static double *Lp = NULL, *Lpp = NULL, *Om2 = NULL, *tb = NULL, *tb1 = NULL, *tb2 = NULL;
static double *pz = NULL, *pz1 = NULL, *gz = NULL, *gz1 = NULL;
static double *hz = NULL, *hz1 = NULL, *a2z = NULL, *kdz = NULL;

static const double eps = 1e-12;
static int KK[NA][NA];
static long NTOT = 0;
static int par_z[NQ], par_r[NQ], par_x[NQ];

#define LINE(i, j) ((long)((i) * NR + (j)) * NF * NZ)

static void free_arrays(void) {
  free(zc); free(z1); free(z2);
  free(rc); free(r1); free(r2);
  free(xc); free(x1); free(x2);
  free(Lp); free(Lpp); free(Om2); free(tb); free(tb1); free(tb2);
  free(pz); free(pz1); free(gz); free(gz1); free(hz); free(hz1);
  free(a2z); free(kdz);
  zc = z1 = z2 = rc = r1 = r2 = xc = x1 = x2 = NULL;
  Lp = Lpp = Om2 = tb = tb1 = tb2 = NULL;
  pz = pz1 = gz = gz1 = hz = hz1 = a2z = kdz = NULL;
}

static void axis(int n, int lo, double hh, double L, double **c, double **a, double **b) {
  size_t sz = (size_t)(n + 2 * G + VL) * sizeof(double);
  *c = (double *)malloc(sz);
  *a = (double *)malloc(sz);
  *b = (double *)malloc(sz);
  for (int i = 0; i < n + 2 * G + VL; i++) {
    double s = (i - G + 0.5 - lo) * hh;
    if (L > 0.0) {
      double ch = cosh(s / L), sh = sinh(s / L);
      (*c)[i] = L * sh;
      (*a)[i] = 1.0 / ch;
      (*b)[i] = -sh / (L * ch * ch * ch);
    } else {
      (*c)[i] = s;
      (*a)[i] = 1.0;
      (*b)[i] = 0.0;
    }
  }
}

static void copy_vec(double **dst, const double *src, int n) {
  size_t sz = (size_t)(n + VL) * sizeof(double);
  *dst = (double *)malloc(sz);
  for (int i = 0; i < n; i++) (*dst)[i] = src[i];
  for (int i = n; i < n + VL; i++) (*dst)[i] = src[n - 1];
}

void set_bg(const double *O, const double *L1, const double *L2,
            const double *t, const double *t1, const double *t2,
            const double *p, const double *p1, const double *g_, const double *g1,
            const double *h_, const double *h1, const double *a2_, const double *kd_) {
  free(Om2); free(Lp); free(Lpp); free(tb); free(tb1); free(tb2);
  free(pz); free(pz1); free(gz); free(gz1); free(hz); free(hz1);
  free(a2z); free(kdz);
  copy_vec(&Om2, O, NZ);  copy_vec(&Lp, L1, NZ);   copy_vec(&Lpp, L2, NZ);
  copy_vec(&tb, t, NZ);   copy_vec(&tb1, t1, NZ);  copy_vec(&tb2, t2, NZ);
  copy_vec(&pz, p, NZ);   copy_vec(&pz1, p1, NZ);
  copy_vec(&gz, g_, NZ);  copy_vec(&gz1, g1, NZ);
  copy_vec(&hz, h_, NZ);  copy_vec(&hz1, h1, NZ);
  copy_vec(&a2z, a2_, NZ); copy_vec(&kdz, kd_, NZ);
}

long setup(int nz_, int nr_, int nx_, const double *hs, const double *L,
           int fullz, int halfx_, double k, double D_, double kd_, double ko_,
           double ke_, const double *cpl_, const double *R_, const double *q_,
           double gb, double s0_, int sA_) {
  free_arrays();
  nz = nz_; nr = nr_; full = fullz; halfx = halfx_;
  kw = k; dlt = D_; bw = 1.0; A00 = 0.0; kd = kd_; ko = ko_; ke = ke_;
  gb2 = gb * gb; s0 = s0_; sA = sA_;
  qd = 1.0 / 3.0; trc = 1.0 / 3.0; etr = 1.0 / 6.0; ez = 1e-4; zn = 6; dl2 = 0.01;
  frozen = 0; cov = 0; pin = 0; gp = 0; spg = 0.0; spr = 15.0; al1 = 0.0;
  for (int f = 0; f < NFLD; f++) { cpl[f] = cpl_[f]; RR[f] = R_[f]; qh[f] = q_[f]; }
  ce = cpl_[0] > 0.0 ? cpl_[0] : 1.0;
  NZ = nz + 2 * G; NR = nr + 2 * G;
  h[1] = hs[0]; h[2] = hs[1]; h[3] = hs[2];
  axis(nz, full ? nz / 2 : 0, h[1], L[0], &zc, &z1, &z2);
  axis(nr, 0, h[2], L[1], &rc, &r1, &r2);
#ifdef DIM3
  nx = nx_; NX = nx + 2 * G;
  axis(nx, halfx ? 0 : nx / 2, h[3], L[2], &xc, &x1, &x2);
#else
  nx = 1; NX = 1; (void)nx_;
#endif
  int q = 0;
  for (int a = 0; a < NA; a++) {
    for (int b = a; b < NA; b++) {
      KK[a][b] = KK[b][a] = q;
      par_z[q] = ((a == 1) != (b == 1)) ? -1 : 1;
      par_r[q] = ((a == 2) != (b == 2)) ? -1 : 1;
      par_x[q] = ((a == 3) != (b == 3)) ? -1 : 1;
      q++;
    }
  }
  for (; q < IA; q++) { par_z[q] = 1; par_r[q] = 1; par_x[q] = 1; }
  par_z[NG] = -1;
#if EM
  for (int a = 0; a < NA; a++) {
    par_z[IA + a] = (a == 1) ? -1 : 1;
    par_r[IA + a] = (a == 2) ? -1 : 1;
    par_x[IA + a] = (a == 3) ? -sA : sA;
  }
#endif
  NTOT = (long)NX * NR * NF * NZ;
  return NTOT;
}

void setopt(const char *n, double v) {
  if (!strcmp(n, "frozen")) frozen = (int)v;
  else if (!strcmp(n, "q")) qd = v;
  else if (!strcmp(n, "trace")) trc = v;
  else if (!strcmp(n, "etr")) etr = v;
  else if (!strcmp(n, "kd")) kd = v;
  else if (!strcmp(n, "ko")) ko = v;
  else if (!strcmp(n, "ke")) ke = v;
  else if (!strcmp(n, "halfx")) halfx = (int)v;
  else if (!strcmp(n, "gb")) gb2 = v * v;
  else if (!strcmp(n, "s0")) s0 = v;
  else if (!strcmp(n, "pin")) pin = (int)v;
  else if (!strcmp(n, "cov")) cov = (int)v;
  else if (!strcmp(n, "gp")) gp = (int)v;
  else if (!strcmp(n, "dl")) dl2 = v * v;
  else if (!strcmp(n, "ez")) ez = v;
  else if (!strcmp(n, "zn")) zn = (int)v;
  else if (!strcmp(n, "ce")) ce = v;
  else if (!strcmp(n, "sponge")) spg = v;
  else if (!strcmp(n, "spr")) spr = v;
  else if (!strcmp(n, "a1")) al1 = v;
  else if (!strcmp(n, "bw")) bw = v;
  else if (!strcmp(n, "A00")) A00 = v;
  else if (!strcmp(n, "sA")) {
    sA = (int)v;
#if EM
    for (int a = 0; a < NA; a++) par_x[IA + a] = (a == 3) ? -sA : sA;
#endif
  }
}

void info(int *o) { o[0] = NZ; o[1] = NR; o[2] = NX; o[3] = NF; o[4] = NQ; o[5] = NG; o[6] = IA; }
void coords(double *z, double *r, double *x) {
  memcpy(z, zc, (size_t)NZ * sizeof(double));
  memcpy(r, rc, (size_t)NR * sizeof(double));
#ifdef DIM3
  memcpy(x, xc, (size_t)NX * sizeof(double));
#else
  (void)x;
#endif
}

static void ghosts(double *u) {
  const int i0 = 0, i1 = NX;
#pragma omp parallel for schedule(static)
  for (int i = i0; i < i1; i++) {
    for (int j = 0; j < G; j++) {
      for (int f = 0; f < NF; f++) {
        double s = (double)par_r[f % NQ];
        double *d = u + LINE(i, G - 1 - j) + (long)f * NZ;
        double *c = u + LINE(i, G + j) + (long)f * NZ;
        for (int k = 0; k < NZ; k++) d[k] = s * c[k];
      }
    }
  }
#ifdef DIM3
  if (halfx) {
#pragma omp parallel for schedule(static)
    for (int j = 0; j < NR; j++) {
      for (int i = 0; i < G; i++) {
        for (int f = 0; f < NF; f++) {
          int q = f % NQ, p = f - q, w = q;
          if (NFLD == 2 && q > NG && q < IA) w = (q <= NG + 2) ? (q + 2) : (q - 2);
          double s = (double)par_x[q];
          double *d = u + LINE(G - 1 - i, j) + (long)f * NZ;
          double *c = u + LINE(G + i, j) + (long)(p + w) * NZ;
          for (int k = 0; k < NZ; k++) d[k] = s * c[k];
        }
      }
    }
  }
#endif
  if (!full) {
#pragma omp parallel for schedule(static)
    for (long l = 0; l < (long)NX * NR; l++) {
      for (int f = 0; f < NF; f++) {
        double s = (double)par_z[f % NQ];
        double *c = u + l * NF * NZ + (long)f * NZ;
        for (int k = 0; k < G; k++) c[G - 1 - k] = s * c[G + k];
      }
    }
  }
}

/* Closed-form symmetric 4x4 / 3x3 cofactor inverse returning det(g_active) */
static inline V invmat_sym(const V g[NA][NA], V I[NA][NA]) {
#ifdef DIM3
  V s0 = g[0][0] * g[1][1] - g[0][1] * g[0][1];
  V s1 = g[0][0] * g[1][2] - g[0][1] * g[0][2];
  V s2 = g[0][0] * g[1][3] - g[0][1] * g[0][3];
  V s3 = g[0][1] * g[1][2] - g[0][2] * g[1][1];
  V s4 = g[0][1] * g[1][3] - g[0][3] * g[1][1];
  V s5 = g[0][2] * g[1][3] - g[0][3] * g[1][2];
  V c5 = g[2][2] * g[3][3] - g[2][3] * g[2][3];
  V c4 = g[1][2] * g[3][3] - g[1][3] * g[2][3];
  V c3 = g[1][2] * g[2][3] - g[1][3] * g[2][2];
  V c2 = g[0][2] * g[3][3] - g[0][3] * g[2][3];
  V c1 = g[0][2] * g[2][3] - g[0][3] * g[2][2];
  V c0 = g[0][2] * g[1][3] - g[0][3] * g[1][2];
  V det = s0 * c5 - s1 * c4 + s2 * c3 + s3 * c2 - s4 * c1 + s5 * c0;
  V id = 1.0 / det;
  I[0][0] = ( g[1][1] * c5 - g[1][2] * c4 + g[1][3] * c3) * id;
  I[0][1] = I[1][0] = (-g[0][1] * c5 + g[0][2] * c4 - g[0][3] * c3) * id;
  I[0][2] = I[2][0] = ( g[0][1] * c4 - g[1][1] * c2 + g[1][3] * c0) * id;
  I[0][3] = I[3][0] = (-g[0][1] * c3 + g[1][1] * c1 - g[1][2] * c0) * id;
  I[1][1] = ( g[0][0] * c5 - g[0][2] * c2 + g[0][3] * c1) * id;
  I[1][2] = I[2][1] = (-g[0][0] * c4 + g[0][1] * c2 - g[0][3] * c0) * id;
  I[1][3] = I[3][1] = ( g[0][0] * c3 - g[0][1] * c1 + g[0][2] * c0) * id;
  I[2][2] = ( g[3][3] * s0 - g[1][3] * s2 + g[0][3] * s4) * id;
  I[2][3] = I[3][2] = (-g[2][3] * s0 + g[1][3] * s1 - g[0][3] * s3) * id;
  I[3][3] = ( g[2][2] * s0 - g[1][2] * s1 + g[0][2] * s3) * id;
  return det;
#else
  V A = g[1][1] * g[2][2] - g[1][2] * g[1][2];
  V B = g[0][2] * g[1][2] - g[0][1] * g[2][2];
  V C = g[0][1] * g[1][2] - g[0][2] * g[1][1];
  V det = g[0][0] * A + g[0][1] * B + g[0][2] * C;
  V id = 1.0 / det;
  I[0][0] = A * id;
  I[0][1] = I[1][0] = B * id;
  I[0][2] = I[2][0] = C * id;
  I[1][1] = (g[0][0] * g[2][2] - g[0][2] * g[0][2]) * id;
  I[1][2] = I[2][1] = (g[0][1] * g[0][2] - g[0][0] * g[1][2]) * id;
  I[2][2] = (g[0][0] * g[1][1] - g[0][1] * g[0][1]) * id;
  return det;
#endif
}

static inline V ld(const double *a) { V v; memcpy(&v, a, VBYTES); return v; }

typedef struct {
  V acc[NQ], C[NA], Lz, E, Etx, Elevel, Gem, Etx_lv, Ham, Mom[NA], J0[NFLD];
} Out;

static void point(const V *q, const V *p,
                  const V d1[NA][NQ], const V d1p[NA][NQ], const V d2[NA][NA][NQ],
                  int kz, double rho, int want, Out *o) {
  const V z0 = (V){0.0, 0.0, 0.0, 0.0};
  const double ir = 1.0 / rho;
  V om = ld(Om2 + kz), lp = ld(Lp + kz), lpp = ld(Lpp + kz);
  V t0 = ld(tb + kz), t1 = ld(tb1 + kz), t2 = ld(tb2 + kz);
  V g[NA][NA], I[NA][NA], d[NA][NA][NA];
  for (int a = 0; a < NA; a++) {
    for (int b = a; b < NA; b++) {
      int m = KK[a][b];
      g[a][b] = g[b][a] = q[m];
      d[0][a][b] = d[0][b][a] = p[m];
      for (int c = 1; c < NA; c++) d[c][a][b] = d[c][b][a] = d1[c][m];
    }
  }
  V det_act = invmat_sym(g, I);
  V gs = q[NG - 1], Is = 1.0 / gs, ds[NA], be[NA], Gss[NA];
  ds[0] = p[NG - 1];
  for (int c = 1; c < NA; c++) ds[c] = d1[c][NG - 1];
  for (int a = 0; a < NA; a++) {
    be[a] = (g[a][2] - (a == 2 ? gs : z0)) * ir;
    Gss[a] = be[a] - 0.5 * ds[a];
  }

  V Gm[NA][NA][NA], dU[NA][NA][NA], GU[NA][NA][NA], Ga[NA];
  for (int a = 0; a < NA; a++)
    for (int b = 0; b < NA; b++)
      for (int c = b; c < NA; c++)
        Gm[a][b][c] = Gm[a][c][b] = 0.5 * (d[b][a][c] + d[c][a][b] - d[a][b][c]);
  for (int a = 0; a < NA; a++) {
    V x1_[NA][NA], x2_[NA][NA];
    for (int c = 0; c < NA; c++) {
      for (int f = 0; f < NA; f++) {
        V s1 = z0, s2 = z0;
        for (int e = 0; e < NA; e++) {
          s1 += I[f][e] * d[e][c][a];
          s2 += I[f][e] * Gm[a][c][e];
        }
        x1_[c][f] = s1;
        x2_[c][f] = s2;
      }
    }
    Ga[a] = NS * Is * Gss[a];
    for (int e = 0; e < NA; e++) {
      for (int f = 0; f < NA; f++) {
        V s1 = z0, s2 = z0;
        for (int c = 0; c < NA; c++) {
          s1 += I[e][c] * x1_[c][f];
          s2 += I[e][c] * x2_[c][f];
        }
        dU[a][e][f] = s1;
        GU[a][e][f] = s2;
      }
    }
    for (int c = 0; c < NA; c++) Ga[a] += x2_[c][c];
  }

  V trI = z0, dv[NA];
  for (int a = 0; a < NA; a++) dv[a] = z0;
  if (cov) {
    trI = NS * Is - I[0][0];
    for (int a = 1; a < NA; a++) trI += I[a][a];
    V M_eta[NA][NA];
    for (int e = 0; e < NA; e++) {
      for (int f = e; f < NA; f++) {
        V s = -I[0][e] * I[0][f];
        for (int b = 1; b < NA; b++) s += I[b][e] * I[b][f];
        M_eta[e][f] = M_eta[f][e] = s;
      }
    }
    for (int a = 0; a < NA; a++) {
      V s = NS * Is * Is * ds[a];
      for (int e = 0; e < NA; e++)
        for (int f = 0; f < NA; f++) s += M_eta[e][f] * d[a][e][f];
      dv[a] = -s * lp;
    }
    dv[1] += trI * lpp;
  }

  V C[NA], Gu[NA], Hc[NA], dH[NA][NA], HU[NA];
  for (int a = 0; a < NA; a++) {
    C[a] = Ga[a];
    if (cov) C[a] += trI * lp * g[a][1];
    Gu[a] = z0;
    for (int b = 0; b < NA; b++) Gu[a] += I[a][b] * Ga[b];
    Hc[a] = z0;
    for (int b = 0; b < NA; b++) dH[a][b] = z0;
  }
  if (cov) C[1] -= 5.0 * lp;

  V dth[NA];
  dth[0] = p[NG];
  for (int c = 1; c < NA; c++) dth[c] = d1[c][NG];
  dth[1] += t1;

  V th = t0 + q[NG], bth_arg = bw * th, sn = vsin(bth_arg), cs = vcos(bth_arg);
  V Ww = kw * sn + dlt;
  V al2_ = cov ? z0 : (2.0 * ld(a2z + kz));
  const double al1_ = cov ? 0.0 : (2.0 * al1);
  V kd_ = kd * ld(kdz + kz);

  if (!cov) {
    if (gp) {
      V Wq = Ww, Wt = bw * kw * cs, iO;
      LANE {
        double w_ = asinh(tan(bth_arg[l_])) / (bw * bw * kw);
        iO[l_] = exp(dlt * w_ + A00) * pow(cs[l_], -1.0 / (bw * bw));
      }
      V T_gp = -Wq * iO, Tp_gp = -iO * (Wt + Wq * Wq / Wt);
      Hc[1] = -3.0 * lp;
      dH[1][1] = -3.0 * lpp;
      for (int b = 0; b < NA; b++) {
        Hc[b] += 3.0 * g[b][1] * om * T_gp;
        for (int a = 0; a < NA; a++) {
          dH[a][b] += 3.0 * om * (d[a][b][1] * T_gp + g[b][1] * Tp_gp * dth[a]);
          if (a == 1) dH[a][b] += 6.0 * om * lp * g[b][1] * T_gp;
        }
      }
    } else {
      V pz_ = ld(pz + kz), pz1_ = ld(pz1 + kz);
      V gz_ = ld(gz + kz), gz1_ = ld(gz1 + kz);
      V hz_ = ld(hz + kz), hz1_ = ld(hz1 + kz);
      Hc[1] = pz_ * q[NG] + gz_ * g[0][1] + hz_ * (g[1][1] - 1.0);
      for (int c = 0; c < NA; c++)
        dH[c][1] = pz_ * (c ? d1[c][NG] : p[NG]) + gz_ * d[c][0][1] + hz_ * d[c][1][1];
      dH[1][1] += pz1_ * q[NG] + gz1_ * g[0][1] + hz1_ * (g[1][1] - 1.0);
    }
    for (int a = 0; a < NA; a++) C[a] += Hc[a];
  }
  for (int a = 0; a < NA; a++) {
    V sh = z0;
    for (int b = 0; b < NA; b++) sh += I[a][b] * Hc[b];
    HU[a] = sh;
  }

  V boxL = I[1][1] * lpp - Gu[1] * lp + 3.0 * I[1][1] * lp * lp;
  V CL = z0;
  for (int a = 0; a < NA; a++) CL += I[1][a] * C[a];
  CL *= lp;
  V N = 1.0 / vsqrt(-I[0][0]);
  V nC = z0;
  for (int a = 0; a < NA; a++) nC -= N * I[a][0] * C[a];

  /* Matter binding potential and Maxwell confinement Z(theta) */
  V sb = sn - s0, den = 1.0 / (cs * cs + dl2);
  V bnd = gb2 * sb * sb * den;
  V bth = bw * (2.0 * gb2 * sb * cs * den + 2.0 * gb2 * sb * sb * sn * cs * den * den);
  V Zt = z0 + 1.0, Zp = z0, iZ = z0 + 1.0;
#if EM
  V cnm1 = vpowi(cs, zn - 1);
  Zt = cnm1 * cs + ez;
  Zp = (-zn * bw) * cnm1 * sn;
  iZ = 1.0 / Zt;
#endif

  /* Trace-reversed sources S[]; physical Tphys[][] computed ONLY when want != 0 */
  V S[NG], Tphys[NA][NA], Tphys_ss = z0, lag_tot = z0;
  V Vs = kw * kw * bw * bw * cs * cs - 4.0 * Ww * Ww;
  for (int a = 0; a < NA; a++)
    for (int b = a; b < NA; b++)
      S[KK[a][b]] = 3.0 * dth[a] * dth[b] + g[a][b] * (om * Vs);
  S[NG - 1] = gs * (om * Vs);

  if (want) {
    V dth2 = z0;
    for (int a = 0; a < NA; a++)
      for (int b = 0; b < NA; b++) dth2 += I[a][b] * dth[a] * dth[b];
    lag_tot = 1.5 * dth2 + 1.5 * om * Vs;
    for (int a = 0; a < NA; a++)
      for (int b = a; b < NA; b++)
        Tphys[a][b] = Tphys[b][a] = 3.0 * dth[a] * dth[b];
  }

  V gsrc = z0, Av[NA], AU[NA], dA[NA][NA], Fd[NA][NA], FU[NA][NA], J[NA], Lz = z0, F2 = z0, A2 = z0;
  for (int a = 0; a < NA; a++) { Av[a] = AU[a] = J[a] = z0; for (int b = 0; b < NA; b++) dA[a][b] = Fd[a][b] = FU[a][b] = z0; }

#if EM
  {
    for (int b = 0; b < NA; b++) {
      int m = IA + b;
      Av[b] = q[m];
      dA[0][b] = p[m];
      for (int c = 1; c < NA; c++) dA[c][b] = d1[c][m];
    }
    Lz = NS * Is * ir * Av[2];
    for (int a = 0; a < NA; a++) {
      for (int b = 0; b < NA; b++) {
        Lz += I[a][b] * dA[a][b];
        AU[a] += I[a][b] * Av[b];
        Fd[a][b] = dA[a][b] - dA[b][a];
      }
    }
    for (int a = 0; a < NA; a++) A2 += AU[a] * Av[a];
    V F1[NA][NA];
    for (int a = 0; a < NA; a++) {
      for (int b = 0; b < NA; b++) {
        F1[a][b] = z0;
        for (int c = 0; c < NA; c++) F1[a][b] += I[a][c] * Fd[c][b];
      }
    }
    for (int a = 0; a < NA; a++) {
      for (int b = 0; b < NA; b++) {
        FU[a][b] = z0;
        for (int c = 0; c < NA; c++) FU[a][b] += F1[a][c] * I[b][c];
        F2 += FU[a][b] * Fd[a][b];
      }
    }
    V c0 = ce * Zt / om;
    for (int a = 0; a < NA; a++) {
      for (int b = a; b < NA; b++) {
        V t = z0;
        for (int c = 0; c < NA; c++) t += Fd[c][a] * F1[c][b];
        S[KK[a][b]] += c0 * (t - g[a][b] * F2 * etr);
        if (want) {
          Tphys[a][b] += c0 * (t - 0.25 * g[a][b] * F2);
          Tphys[b][a] = Tphys[a][b];
        }
      }
    }
    S[NG - 1] -= c0 * gs * F2 * etr;
    if (want) Tphys_ss -= c0 * 0.25 * gs * F2;
  }
#endif

  V Up[NFLD];
  V sqrt_mghat = z0;
  if (want) {
    V gs_pow = (NS == 2) ? (gs * gs) : gs;
    sqrt_mghat = vsqrt(-det_act * gs_pow);
  }
  V om_32 = want ? (om * vsqrt(om)) : z0;

  for (int f = 0; f < NFLD; f++) {
    int m = NG + 1 + 2 * f;
    V D_[NA][2];
    D_[0][0] = p[m]; D_[0][1] = p[m + 1];
    for (int c = 1; c < NA; c++) { D_[c][0] = d1[c][m]; D_[c][1] = d1[c][m + 1]; }
#if EM
    for (int c = 0; c < NA; c++) {
      D_[c][0] += qh[f] * Av[c] * q[m + 1];
      D_[c][1] -= qh[f] * Av[c] * q[m];
      J[c] += (2.0 * qh[f] * cpl[f] / ce) * (q[m] * D_[c][1] - q[m + 1] * D_[c][0]);
    }
#endif
    if (want) {
      /* Exact shift-included ADM Noether density:
         rho_ADM_f = Omega^3 sqrt(-ghat) (-ghat^{0b}) * 2 Im(chi_f^* D_b chi_f) */
      V j0_sum = z0;
      for (int b = 0; b < NA; b++)
        j0_sum -= I[0][b] * (q[m] * D_[b][1] - q[m + 1] * D_[b][0]);
      o->J0[f] = 2.0 * om_32 * sqrt_mghat * j0_sum;
    }
    V s = q[m] * q[m] + q[m + 1] * q[m + 1];
    V ln = vlog(s + eps);
    V iR = z0 + 1.0 / (RR[f] * RR[f]);
    V Uv = iR * (s * (1.0 - ln)) + bnd * s;
    Up[f] = iR * (-ln + eps / (s + eps)) + bnd;
    gsrc += cpl[f] * s;
    V tw = z0;
    if (want || trc != 1.0 / 3.0) {
      V kin_f = z0;
      for (int a = 0; a < NA; a++)
        for (int b = 0; b < NA; b++)
          kin_f += I[a][b] * (D_[a][0] * D_[b][0] + D_[a][1] * D_[b][1]);
      if (want) lag_tot += cpl[f] * (kin_f + om * Uv);
      if (trc != 1.0 / 3.0) tw = (3.0 * trc - 1.0) * (kin_f + om * Uv);
    }
    for (int a = 0; a < NA; a++) {
      for (int b = a; b < NA; b++) {
        V dprod = 2.0 * (D_[a][0] * D_[b][0] + D_[a][1] * D_[b][1]);
        S[KK[a][b]] += cpl[f] * (dprod + g[a][b] * (2.0 * trc * om * Uv + tw));
        if (want) {
          Tphys[a][b] += cpl[f] * dprod;
          Tphys[b][a] = Tphys[a][b];
        }
      }
    }
    S[NG - 1] += cpl[f] * gs * (2.0 * trc * om * Uv + tw);
  }
  if (want) {
    for (int a = 0; a < NA; a++)
      for (int b = 0; b < NA; b++)
        Tphys[a][b] -= g[a][b] * lag_tot;
    Tphys_ss -= gs * lag_tot;
  }

  /* Metric accelerations */
  V iI = 1.0 / I[0][0];
  for (int a = 0; a < NA; a++) {
    for (int b = a; b < NA; b++) {
      int m = KK[a][b];
      V Q = NS * Is * Is * (be[a] * be[b] - Gss[a] * Gss[b]);
      for (int e = 0; e < NA; e++)
        for (int f = 0; f < NA; f++)
          Q += dU[a][e][f] * d[f][e][b] - GU[a][e][f] * Gm[b][e][f];
      V Gz = z0;
      for (int c = 0; c < NA; c++) Gz += I[1][c] * Gm[c][a][b];
      V W;
      if (cov) {
        W = -2.0 * Gz * lp - 0.5 * (trI * lp * d[1][a][b] + g[1][b] * dv[a] + g[a][1] * dv[b]) - (boxL + CL) * g[a][b];
        if (a == 1) W += C[b] * lp;
        if (b == 1) W += C[a] * lp;
        if (a == 1 && b == 1) W += 2.0 * lpp + 3.0 * lp * lp;
      } else {
        W = 3.0 * Gz * lp - boxL * g[a][b];
        if (a == 1 && b == 1) W += 3.0 * (lp * lp - lpp);
      }
      V HG = z0;
      for (int c = 0; c < NA; c++) HG += HU[c] * Gm[c][a][b];
      V R = 2.0 * (Q + W - S[m] + HG) - dH[a][b] - dH[b][a] - (2.0 * qd) * kd_ * g[a][b] * nC;
      if (a == 0) R -= kd_ * N * C[b];
      if (b == 0) R -= kd_ * N * C[a];
      R -= al2_ * g[a][b] * CL;
      if (a == 1) R -= al1_ * lp * C[b];
      if (b == 1) R -= al1_ * lp * C[a];
      V L = NS * ir * d1[2][m];
      int nrh = (a == 2) + (b == 2);
      if (nrh == 1) L -= NS * ir * ir * q[m];
      if (nrh == 2) L -= 2.0 * NS * ir * be[2];
      L *= Is;
      for (int c = 1; c < NA; c++) {
        L += 2.0 * I[0][c] * d1p[c][m] + I[c][c] * d2[c][c][m];
        for (int e = c + 1; e < NA; e++) L += 2.0 * I[c][e] * d2[c][e][m];
      }
      o->acc[m] = (R - L) * iI;
    }
  }
  {
    int m = NG - 1;
    V Q = z0, Gz = z0;
    for (int e = 0; e < NA; e++)
      for (int f = 0; f < NA; f++) Q += I[e][f] * (0.5 * ds[e] * ds[f] + be[e] * be[f]);
    Q *= Is;
    for (int c = 0; c < NA; c++) Gz += I[1][c] * Gss[c];
    V W = cov ? (-2.0 * Gz * lp - 0.5 * trI * lp * ds[1] - (boxL + CL) * gs)
              : (3.0 * Gz * lp - boxL * gs);
    V R = 2.0 * (Q + W - S[m]) - (2.0 * qd) * kd_ * gs * nC;
    for (int c = 0; c < NA; c++) R += 2.0 * HU[c] * Gss[c];
    R -= 2.0 * Hc[2] * ir + al2_ * gs * CL;
    V L = Is * (NS * ir * d1[2][m] + 2.0 * ir * be[2]);
    for (int c = 1; c < NA; c++) {
      L += 2.0 * I[0][c] * d1p[c][m] + I[c][c] * d2[c][c][m];
      for (int e = c + 1; e < NA; e++) L += 2.0 * I[c][e] * d2[c][e][m];
    }
    o->acc[m] = (R - L) * iI;
  }

  /* Wall scalar & charged matter accelerations */
  for (int m = NG; m < IA; m++) {
    V src, r = z0, D_[NA];
    D_[0] = p[m];
    for (int c = 1; c < NA; c++) D_[c] = d1[c][m];
    if (m == NG) {
      D_[1] += t1;
      src = (-bw * cs * ((bw * bw + 4.0) * kw * kw * sn + 4.0 * kw * dlt)
             + (pin ? 0.0 : (1.0 / 3.0)) * bth * gsrc) * om - I[1][1] * t2;
#if EM
      src += (ce / 12.0) * Zp * F2 / om;
#endif
    } else {
      src = Up[(m - NG - 1) / 2] * q[m] * om;
#if EM
      int f = (m - NG - 1) / 2, im = (m - NG - 1) & 1, o_ = im ? m - 1 : m + 1;
      double sg = im ? 1.0 : -1.0;
      V t = Lz * q[o_];
      for (int a = 0; a < NA; a++) {
        V dq = a ? d1[a][o_] : p[o_];
        t += 2.0 * AU[a] * dq;
        D_[a] -= sg * qh[f] * Av[a] * q[o_];
      }
      src += sg * qh[f] * t + qh[f] * qh[f] * A2 * q[m];
#endif
    }
    for (int a = 0; a < NA; a++) r += (Gu[a] - 3.0 * lp * I[1][a]) * D_[a];
    V L = NS * ir * Is * d1[2][m];
    for (int c = 1; c < NA; c++) {
      L += 2.0 * I[0][c] * d1p[c][m] + I[c][c] * d2[c][c][m];
      for (int e = c + 1; e < NA; e++) L += 2.0 * I[c][e] * d2[c][e][m];
    }
    o->acc[m] = (src + r - L) * iI;
  }

  /* Maxwell accelerations */
#if EM
  {
    V dL[NA], dLU[NA];
    for (int a = 0; a < NA; a++) dL[a] = Zp * iZ * dth[a];
    dL[1] += lp;
    for (int a = 0; a < NA; a++) {
      dLU[a] = z0;
      for (int b = 0; b < NA; b++) dLU[a] += I[a][b] * dL[b];
    }
    for (int b = 0; b < NA; b++) {
      int m = IA + b;
      V R = NS * Is * Is * ds[b] * Av[2] * ir - om * iZ * J[b];
      if (b == 0) R -= ke * N * Lz;
      for (int a = 0; a < NA; a++) {
        V tmp[NA];
        for (int f = 0; f < NA; f++) {
          tmp[f] = z0;
          for (int e = 0; e < NA; e++) tmp[f] += I[a][e] * d[b][e][f];
        }
        for (int c = 0; c < NA; c++) {
          V t = z0;
          for (int f = 0; f < NA; f++) t += tmp[f] * I[c][f];
          R += t * dA[c][a] + Gm[a][c][b] * FU[c][a];
        }
        R += (Gu[a] - dLU[a]) * Fd[a][b];
      }
      V L = NS * ir * Is * d1[2][m];
      if (b == 2) L -= NS * ir * ir * Is * Av[2];
      for (int c = 1; c < NA; c++) {
        L += 2.0 * I[0][c] * d1p[c][m] + I[c][c] * d2[c][c][m];
        for (int e = c + 1; e < NA; e++) L += 2.0 * I[c][e] * d2[c][e][m];
      }
      o->acc[m] = (R - L) * iI;
    }
  }
#endif

  if (want) {
    for (int a = 0; a < NA; a++) o->C[a] = C[a];
    o->Lz = Lz;

    /* Bulk tidal curvature E = R^{(5)}_{t X t X} / (g_tX^2 - g_tt g_XX) */
    const int X = NA - 1;
    V acc_xx = frozen ? z0 : o->acc[KK[X][X]];
    V r_tx = 0.5 * (2.0 * d1p[X][KK[0][X]] - acc_xx - d2[X][X][KK[0][0]]);
    for (int e = 0; e < NA; e++)
      for (int f = 0; f < NA; f++)
        r_tx += I[e][f] * (Gm[e][X][0] * Gm[f][0][X] - Gm[e][X][X] * Gm[f][0][0]);
    V Txx = z0, Ttt = z0, Ttx = z0, G2 = 0.5 * lp * lp * I[1][1];
    for (int c = 0; c < NA; c++) {
      Txx -= I[1][c] * Gm[c][X][X] * lp;
      Ttt -= I[1][c] * Gm[c][0][0] * lp;
      Ttx -= I[1][c] * Gm[c][0][X] * lp;
    }
    Txx += G2 * g[X][X]; Ttt += G2 * g[0][0]; Ttx += G2 * g[0][X];
    V dn = g[0][X] * g[0][X] - g[0][0] * g[X][X];
    o->E = (r_tx - g[0][0] * Txx - g[X][X] * Ttt + 2.0 * g[0][X] * Ttx) / (om * dn);
    o->Etx = EM ? Fd[0][X] / (om * vsqrt(dn)) : z0;

    /* Slice derivatives (with d_t^2 ghat == 0 for ADM H, M_k) */
    V dd[NA][NA][NA][NA];
    for (int c = 0; c < NA; c++) {
      for (int e = 0; e < NA; e++) {
        for (int a = 0; a < NA; a++) {
          for (int b = a; b < NA; b++) {
            int m = KK[a][b];
            V val = z0;
            if (c == 0 && e == 0) val = z0;
            else if (c == 0) val = d1p[e][m];
            else if (e == 0) val = d1p[c][m];
            else if (c <= e) val = d2[c][e][m];
            else val = d2[e][c][m];
            dd[c][e][a][b] = dd[c][e][b][a] = val;
          }
        }
      }
    }
    V dbe[NA][NA];
    for (int c = 0; c < NA; c++) {
      for (int a = 0; a < NA; a++) {
        V v = (d[c][a][2] - (a == 2 ? ds[c] : z0)) * ir;
        if (c == 2) v -= be[a] * ir;
        dbe[c][a] = v;
      }
    }
    V dds[NA][NA];
    for (int c = 0; c < NA; c++) {
      for (int e = 0; e < NA; e++) {
        if (c == 0 && e == 0) dds[c][e] = z0;
        else if (c == 0) dds[c][e] = d1p[e][NG - 1];
        else if (e == 0) dds[c][e] = d1p[c][NG - 1];
        else if (c <= e) dds[c][e] = d2[c][e][NG - 1];
        else dds[c][e] = d2[e][c][NG - 1];
      }
    }
    V Gup[NA][NA][NA], Gup_ss[NA], Gup_sas[NA];
    for (int c = 0; c < NA; c++) {
      Gup_ss[c] = z0;
      for (int f = 0; f < NA; f++) Gup_ss[c] += I[c][f] * Gss[f];
      for (int a = 0; a < NA; a++) {
        for (int b = a; b < NA; b++) {
          V s = z0;
          for (int f = 0; f < NA; f++) s += I[c][f] * Gm[f][a][b];
          Gup[c][a][b] = Gup[c][b][a] = s;
        }
      }
    }
    for (int a = 0; a < NA; a++) Gup_sas[a] = 0.5 * Is * ds[a];

    /* 1) Physical 4+1D ADM Hamiltonian H and Momentum M_k */
    V Rphys[NA][NA];
    for (int a = 0; a < NA; a++) {
      for (int b = a; b < NA; b++) {
        V d2_term = z0;
        for (int c = 0; c < NA; c++)
          for (int e = 0; e < NA; e++)
            d2_term += I[c][e] * (dd[e][a][b][c] + dd[e][b][a][c] - dd[a][b][c][e] - dd[c][e][a][b]);
        V d2ss_ab = ir * d1[2][KK[a][b]];
        int nrh = (a == 2) + (b == 2);
        if (nrh == 1) d2ss_ab -= ir * ir * g[a][b];
        if (nrh == 2) d2ss_ab -= 2.0 * ir * be[2];
        d2_term += NS * Is * (dbe[a][b] + dbe[b][a] - dds[a][b] - d2ss_ab);
        d2_term *= 0.5;
        V q_term = 0.5 * NS * Is * Is * ds[a] * ds[b] - NS * Gup_sas[a] * Gup_sas[b];
        for (int d_ = 0; d_ < NA; d_++) {
          q_term -= Gu[d_] * Gm[d_][a][b];
          for (int c_ = 0; c_ < NA; c_++) q_term -= Gup[c_][a][d_] * Gup[d_][b][c_];
        }
        for (int c_ = 0; c_ < NA; c_++) {
          for (int d_ = 0; d_ < NA; d_++) {
            V t_ac = z0;
            for (int m_ = 0; m_ < NA; m_++)
              for (int n_ = 0; n_ < NA; n_++) t_ac += I[c_][m_] * I[d_][n_] * d[a][m_][n_];
            q_term += 0.5 * t_ac * d[b][c_][d_];
          }
        }
        V W_ab = 3.0 * Gup[1][a][b] * lp - (I[1][1] * (lpp + 3.0 * lp * lp) - Gu[1] * lp) * g[a][b];
        if (a == 1 && b == 1) W_ab += 3.0 * (lp * lp - lpp);
        Rphys[a][b] = Rphys[b][a] = d2_term + q_term + W_ab;
      }
    }
    V Rphys_ss;
    {
      V d2_term = z0;
      for (int c = 0; c < NA; c++) {
        for (int e = 0; e < NA; e++) {
          V d2ss_ce = ir * d1[2][KK[c][e]];
          int nrh = (c == 2) + (e == 2);
          if (nrh == 1) d2ss_ce -= ir * ir * g[c][e];
          if (nrh == 2) d2ss_ce -= 2.0 * ir * be[2];
          d2_term += I[c][e] * (dbe[e][c] + dbe[c][e] - dds[c][e] - d2ss_ce);
        }
      }
      if (NS > 1) d2_term += (NS - 1) * Is * (2.0 * ir * be[2] - 2.0 * ir * d1[2][NG - 1]);
      d2_term *= 0.5;
      V q_term = z0;
      for (int d_ = 0; d_ < NA; d_++) q_term -= Gu[d_] * Gss[d_] + 2.0 * Gup_sas[d_] * Gup_ss[d_];
      for (int c_ = 0; c_ < NA; c_++)
        for (int m_ = 0; m_ < NA; m_++) q_term += Is * I[c_][m_] * be[m_] * be[c_];
      V W_ss = 3.0 * Gup_ss[1] * lp - (I[1][1] * (lpp + 3.0 * lp * lp) - Gu[1] * lp) * gs;
      Rphys_ss = d2_term + q_term + W_ss;
    }
    V Rhat_tr = NS * Is * Rphys_ss;
    for (int a = 0; a < NA; a++)
      for (int b = 0; b < NA; b++) Rhat_tr += I[a][b] * Rphys[a][b];
    V Eab[NA][NA];
    for (int a = 0; a < NA; a++)
      for (int b = 0; b < NA; b++)
        Eab[a][b] = Rphys[a][b] - 0.5 * g[a][b] * Rhat_tr - Tphys[a][b];
    V H_sum = z0;
    for (int a = 0; a < NA; a++)
      for (int b = 0; b < NA; b++) H_sum += I[0][a] * I[0][b] * Eab[a][b];
    o->Ham = (2.0 * N * N / om) * H_sum;
    o->Mom[0] = z0;
    V sqrt_om = vsqrt(om);
    for (int k_ = 1; k_ < NA; k_++) {
      V m_sum = z0;
      for (int a = 0; a < NA; a++) m_sum += I[0][a] * Eab[a][k_];
      o->Mom[k_] = (N / sqrt_om) * m_sum;
    }

    /* 2) Physical Maxwell Gauss constraint G_EM = N Omega (div_a(Z F^{a0}) + g^{0b} J_b) */
    o->Gem = z0;
#if EM
    {
      V trG[NA];
      for (int c = 0; c < NA; c++) {
        V s = NS * Gup_sas[c];
        for (int a = 0; a < NA; a++) s += Gup[a][a][c];
        trG[c] = s;
      }
      V divF0 = z0;
      for (int a = 1; a < NA; a++) {
        V dI_a[NA][NA];
        for (int m_ = 0; m_ < NA; m_++) {
          for (int n_ = 0; n_ < NA; n_++) {
            V t = z0;
            for (int p_ = 0; p_ < NA; p_++)
              for (int q_ = 0; q_ < NA; q_++) t -= I[m_][p_] * d[a][p_][q_] * I[q_][n_];
            dI_a[m_][n_] = t;
          }
        }
        for (int c = 0; c < NA; c++) {
          for (int d_ = 0; d_ < NA; d_++) {
            V dF_acd = z0;
            if (c != d_) {
              V t1_, t2_;
              if (c == 0) t1_ = d1p[a][IA + d_];
              else t1_ = (a <= c) ? d2[a][c][IA + d_] : d2[c][a][IA + d_];
              if (d_ == 0) t2_ = d1p[a][IA + c];
              else t2_ = (a <= d_) ? d2[a][d_][IA + c] : d2[d_][a][IA + c];
              dF_acd = t1_ - t2_;
            }
            divF0 += (dI_a[a][c] * I[0][d_] + I[a][c] * dI_a[0][d_]) * Fd[c][d_]
                   + I[a][c] * I[0][d_] * dF_acd;
          }
        }
      }
      V dsF0 = z0;
      for (int d_ = 0; d_ < NA; d_++) {
        V inner = ir * Fd[2][d_];
        for (int c = 0; c < NA; c++) {
          V beU = z0;
          for (int e = 0; e < NA; e++) beU += I[c][e] * be[e];
          inner -= beU * Fd[c][d_];
        }
        dsF0 += I[0][d_] * inner;
      }
      divF0 += NS * Is * dsF0;
      for (int c = 0; c < NA; c++) {
        V dlnOZ = Zp * iZ * dth[c] + (c == 1 ? lp : z0);
        divF0 += (trG[c] + dlnOZ) * FU[c][0];
      }
      V J0_c = z0;
      for (int b = 0; b < NA; b++) J0_c += I[0][b] * J[b];
      o->Gem = (N / (om * sqrt_om)) * (Zt * divF0 + om * J0_c);
    }
#endif

    /* 3) Live level-surface pullback tidal curvature E_level on theta = const
          Explicitly guards spacelike normal (S2h > 0) and nondegenerate timelike plane (Dhat > 0). */
    {
      V sU[NA], S2h = z0;
      for (int a = 0; a < NA; a++) {
        V s = z0;
        for (int b = 0; b < NA; b++) s += I[a][b] * dth[b];
        sU[a] = s;
        S2h += s * dth[a];
      }
      V iS2h;
      LANE iS2h[l_] = (S2h[l_] > 1e-30) ? (1.0 / S2h[l_]) : NAN;
      V ut[NA], et[NA];
      for (int a = 0; a < NA; a++) {
        ut[a] = (a == 0 ? (z0 + 1.0) : z0) - sU[a] * (dth[0] * iS2h);
        et[a] = (a == X ? (z0 + 1.0) : z0) - sU[a] * (dth[X] * iS2h);
      }
      V guu = z0, gee = z0, gue = z0;
      for (int a = 0; a < NA; a++) {
        for (int b = 0; b < NA; b++) {
          guu += g[a][b] * ut[a] * ut[b];
          gee += g[a][b] * et[a] * et[b];
          gue += g[a][b] * ut[a] * et[b];
        }
      }
      V Dhat = gue * gue - guu * gee;
      V iDhat, iSqrtDhat;
      LANE {
        int ok_plane = (guu[l_] < -1e-30) && (Dhat[l_] > 1e-30) && (ut[0][l_] > 0.0);
        iDhat[l_] = ok_plane ? (1.0 / (om[l_] * Dhat[l_])) : NAN;
        iSqrtDhat[l_] = ok_plane ? (1.0 / (om[l_] * sqrt(Dhat[l_]))) : NAN;
      }
      V F_ue = z0;
#if EM
      for (int a = 0; a < NA; a++)
        for (int b = 0; b < NA; b++) F_ue += Fd[a][b] * ut[a] * et[b];
#endif
      o->Etx_lv = EM ? (F_ue * iSqrtDhat) : z0;

      V ddF[NA][NA][NA][NA];
      for (int c = 0; c < NA; c++) {
        for (int e = 0; e < NA; e++) {
          for (int a = 0; a < NA; a++) {
            for (int b = a; b < NA; b++) {
              if (c == 0 && e == 0) {
                V acc_ab = frozen ? z0 : o->acc[KK[a][b]];
                ddF[0][0][a][b] = ddF[0][0][b][a] = acc_ab;
              } else {
                ddF[c][e][a][b] = ddF[c][e][b][a] = dd[c][e][a][b];
              }
            }
          }
        }
      }
      V Tcf[NA][NA];
      for (int a = 0; a < NA; a++) {
        for (int b = 0; b < NA; b++) {
          V t = -Gup[1][a][b] * lp + G2 * g[a][b];
          if (a == 1 && b == 1) t += lpp - lp * lp;
          Tcf[a][b] = t;
        }
      }
      V R5_ueue = z0;
      for (int a = 0; a < NA; a++) {
        for (int b = 0; b < NA; b++) {
          V uab = ut[a] * et[b];
          for (int c = 0; c < NA; c++) {
            for (int d_ = 0; d_ < NA; d_++) {
              V w_abcd = uab * ut[c] * et[d_];
              V rh = 0.5 * (ddF[b][c][a][d_] + ddF[a][d_][b][c] - ddF[b][d_][a][c] - ddF[a][c][b][d_]);
              for (int e = 0; e < NA; e++)
                for (int f = 0; f < NA; f++)
                  rh += I[e][f] * (Gm[e][a][d_] * Gm[f][b][c] - Gm[e][a][c] * Gm[f][b][d_]);
              V rconf = rh - g[a][c] * Tcf[b][d_] - g[b][d_] * Tcf[a][c]
                           + g[a][d_] * Tcf[b][c] + g[b][c] * Tcf[a][d_];
              R5_ueue += w_abcd * rconf;
            }
          }
        }
      }
      V ddth[NA][NA];
      for (int a = 0; a < NA; a++) {
        for (int b = a; b < NA; b++) {
          V v;
          if (a == 0 && b == 0) v = frozen ? z0 : o->acc[NG];
          else if (a == 0) v = d1p[b][NG];
          else v = d2[a][b][NG];
          if (a == 1 && b == 1) v += t2;
          ddth[a][b] = ddth[b][a] = v;
        }
      }
      V Hess[NA][NA];
      for (int a = 0; a < NA; a++) {
        for (int b = 0; b < NA; b++) {
          V c_sum = z0;
          for (int c = 0; c < NA; c++) c_sum += Gup[c][a][b] * dth[c];
          V w_conf = -lp * ((b == 1 ? dth[a] : z0) + (a == 1 ? dth[b] : z0) - g[a][b] * sU[1]);
          Hess[a][b] = ddth[a][b] - c_sum + w_conf;
        }
      }
      V Huu = z0, Hee = z0, Hue = z0;
      for (int a = 0; a < NA; a++) {
        for (int b = 0; b < NA; b++) {
          Huu += ut[a] * ut[b] * Hess[a][b];
          Hee += et[a] * et[b] * Hess[a][b];
          Hue += ut[a] * et[b] * Hess[a][b];
        }
      }
      o->Elevel = (R5_ueue + (Huu * Hee - Hue * Hue) * iS2h) * iDhat;
    }
  }
}

#if ORD == 6
#define W1(c, s) (45.0 * ((c)[k + (s)] - (c)[k - (s)]) - 9.0 * ((c)[k + 2 * (s)] - (c)[k - 2 * (s)]) + ((c)[k + 3 * (s)] - (c)[k - 3 * (s)])) * 0.2
#define W2(c, s) (270.0 * ((c)[k + (s)] + (c)[k - (s)]) - 27.0 * ((c)[k + 2 * (s)] + (c)[k - 2 * (s)]) + 2.0 * ((c)[k + 3 * (s)] + (c)[k - 3 * (s)]) - 490.0 * (c)[k]) * (1.0 / 15.0)
#else
#define W1(c, s) (8.0 * ((c)[k + (s)] - (c)[k - (s)]) - ((c)[k + 2 * (s)] - (c)[k - 2 * (s)]))
#define W2(c, s) (16.0 * ((c)[k + (s)] + (c)[k - (s)]) - ((c)[k + 2 * (s)] + (c)[k - 2 * (s)]) - 30.0 * (c)[k])
#endif
#define HB (ORD / 2)

static void line_derivs(const double *u, int i, int j, double *D1, double *D2, double *dis) {
  const long sr = (long)NF * NZ;
  const double *b = u + LINE(i, j);
  const double cz = 1.0 / (12.0 * h[1]), cz2 = 1.0 / (12.0 * h[1] * h[1]);
  const double cr = r1[j] / (12.0 * h[2]), cr2 = r1[j] * r1[j] / (12.0 * h[2] * h[2]), cr1 = r2[j] / (12.0 * h[2]);
#ifdef DIM3
  const long sx = (long)NR * NF * NZ;
  const double cx = x1[i] / (12.0 * h[3]), cx2 = x1[i] * x1[i] / (12.0 * h[3] * h[3]), cx1 = x2[i] / (12.0 * h[3]);
#endif
  for (int f = 0; f < NF; f++) {
    const double *c = b + (long)f * NZ;
    double *dz = D1 + (long)(1 * NF + f) * NZ;
    double *dr = D1 + (long)(2 * NF + f) * NZ;
#pragma omp simd
    for (int k = HB; k < NZ - HB; k++) dz[k] = z1[k] * cz * W1(c, 1);
#pragma omp simd
    for (int k = 0; k < NZ; k++) dr[k] = cr * W1(c, sr);
#ifdef DIM3
    double *dx = D1 + (long)(3 * NF + f) * NZ;
#pragma omp simd
    for (int k = 0; k < NZ; k++) dx[k] = cx * W1(c, sx);
#endif
    if (dis) {
      double *qd_ = dis + (long)f * NZ;
      const double kz_ = ko / (64.0 * h[1]), kr_ = ko / (64.0 * h[2]);
#pragma omp simd
      for (int k = 3; k < NZ - 3; k++) {
        qd_[k] = kz_ * (c[k + 3] + c[k - 3] - 6.0 * (c[k + 2] + c[k - 2]) + 15.0 * (c[k + 1] + c[k - 1]) - 20.0 * c[k])
               + kr_ * (c[k + 3 * sr] + c[k - 3 * sr] - 6.0 * (c[k + 2 * sr] + c[k - 2 * sr]) + 15.0 * (c[k + sr] + c[k - sr]) - 20.0 * c[k]);
      }
#ifdef DIM3
      const double kx_ = ko / (64.0 * h[3]);
#pragma omp simd
      for (int k = 3; k < NZ - 3; k++) {
        qd_[k] += kx_ * (c[k + 3 * sx] + c[k - 3 * sx] - 6.0 * (c[k + 2 * sx] + c[k - 2 * sx]) + 15.0 * (c[k + sx] + c[k - sx]) - 20.0 * c[k]);
      }
#endif
    }
    if (f >= NQ) continue;
#define DD(c_, e_) (D2 + (long)(((c_) * NA + (e_)) * NQ + f) * NZ)
    double *zz = DD(1, 1), *rr = DD(2, 2), *zr = DD(1, 2);
#pragma omp simd
    for (int k = HB; k < NZ - HB; k++) zz[k] = z1[k] * z1[k] * cz2 * W2(c, 1) + z2[k] * cz * W1(c, 1);
#pragma omp simd
    for (int k = 0; k < NZ; k++) rr[k] = cr2 * W2(c, sr) + cr1 * W1(c, sr);
#pragma omp simd
    for (int k = 2; k < NZ - 2; k++) zr[k] = z1[k] * cz * (8.0 * (dr[k + 1] - dr[k - 1]) - (dr[k + 2] - dr[k - 2]));
#ifdef DIM3
    double *xx = DD(3, 3), *zx = DD(1, 3), *rx = DD(2, 3);
#pragma omp simd
    for (int k = 0; k < NZ; k++) xx[k] = cx2 * W2(c, sx) + cx1 * W1(c, sx);
#pragma omp simd
    for (int k = 2; k < NZ - 2; k++) zx[k] = z1[k] * cz * (8.0 * (dx[k + 1] - dx[k - 1]) - (dx[k + 2] - dx[k - 2]));
    const double cc = cx * cr;
#pragma omp simd
    for (int k = 0; k < NZ; k++) {
      rx[k] = cc * (64.0 * (c[k + sx + sr] - c[k + sx - sr] - c[k - sx + sr] + c[k - sx - sr])
                   - 8.0 * (c[k + sx + 2 * sr] - c[k + sx - 2 * sr] - c[k - sx + 2 * sr] + c[k - sx - 2 * sr]
                          + c[k + 2 * sx + sr] - c[k + 2 * sx - sr] - c[k - 2 * sx + sr] + c[k - 2 * sx - sr])
                   +       (c[k + 2 * sx + 2 * sr] - c[k + 2 * sx - 2 * sr] - c[k - 2 * sx + 2 * sr] + c[k - 2 * sx - 2 * sr]));
    }
#endif
  }
}

#define NBUF ((long)(NA * NF + NA * NA * NQ + NF) * NZ + 64)
static void load(const double *b, const double *D1, const double *D2, int k,
                 V *q, V *p, V d1[NA][NQ], V d1p[NA][NQ], V d2[NA][NA][NQ]) {
  for (int f = 0; f < NQ; f++) {
    q[f] = ld(b + (long)f * NZ + k);
    p[f] = ld(b + (long)(f + NQ) * NZ + k);
    for (int c = 1; c < NA; c++) {
      d1[c][f] = ld(D1 + (long)(c * NF + f) * NZ + k);
      d1p[c][f] = ld(D1 + (long)(c * NF + f + NQ) * NZ + k);
      for (int e = c; e < NA; e++) d2[c][e][f] = ld(D2 + (long)((c * NA + e) * NQ + f) * NZ + k);
    }
  }
}

static int ixlo(void) { return NX > 1 ? G : 0; }
static int ixhi(void) { return NX > 1 ? NX - G : 1; }

void rhs(double *u, double *K) {
  ghosts(u);
#pragma omp parallel
  {
    double *buf = (double *)aligned_alloc(64, (size_t)NBUF * sizeof(double) + 64);
    double *D1 = buf;
    double *D2 = buf + (long)NA * NF * NZ;
    double *dis = D2 + (long)NA * NA * NQ * NZ;
#pragma omp for collapse(2) schedule(static)
    for (int i = ixlo(); i < ixhi(); i++) {
      for (int j = G; j < NR - G; j++) {
        const double *b = u + LINE(i, j);
        double *o = K + LINE(i, j);
        line_derivs(u, i, j, D1, D2, dis);
        const int k0 = G, k1 = NZ - G;
        for (int k = k0; k < k1; k += VL) {
          int kk = (k + VL > k1) ? (k1 - VL) : k;
          V q[NQ], p[NQ], d1[NA][NQ], d1p[NA][NQ], d2[NA][NA][NQ];
          Out r;
          load(b, D1, D2, kk, q, p, d1, d1p, d2);
          point(q, p, d1, d1p, d2, kk, rc[j], 0, &r);
          for (int f = 0; f < NQ; f++) {
            V a = p[f] + ld(dis + (long)f * NZ + kk);
            V c = r.acc[f] + ld(dis + (long)(f + NQ) * NZ + kk);
            if (frozen && f <= NG) { a = a * 0.0; c = c * 0.0; }
            if (spg > 0.0) {
              double sv[VL], xx = 0.0;
#ifdef DIM3
              xx = xc[i] * xc[i];
#endif
              LANE {
                double rr_ = sqrt(xx + rc[j] * rc[j] + zc[kk + l_] * zc[kk + l_]) / spr;
                sv[l_] = (rr_ > 1.0) ? spg * (1.0 - 1.0 / (rr_ * rr_)) : 0.0;
              }
              V sp_; memcpy(&sp_, sv, VBYTES);
              c -= sp_ * p[f];
            }
            memcpy(o + (long)f * NZ + kk, &a, VBYTES);
            memcpy(o + (long)(f + NQ) * NZ + kk, &c, VBYTES);
          }
        }
      }
    }
    free(buf);
  }
}

/* Diagnostics on interior cells:
   C[NA, NX, NR, NZ], E[NX, NR, NZ],
   X[5 + NFLD, NX, NR, NZ]:
     X[0]=Lz, X[1]=Etx, X[2]=Elevel, X[3]=Gem, X[4]=Etx_lv, X[5..5+NFLD-1]=J0_adm[0..NFLD-1],
   ADM[NA, NX, NR, NZ]: ADM[0]=Ham, ADM[1..NA-1]=Mom[1..NA-1]. */
void diag_full(double *u, double *C, double *E, double *X, double *ADM) {
  ghosts(u);
  const long vol = (long)NX * NR * NZ;
#pragma omp parallel
  {
    double *buf = (double *)aligned_alloc(64, (size_t)NBUF * sizeof(double) + 64);
    double *D1 = buf;
    double *D2 = buf + (long)NA * NF * NZ;
#pragma omp for collapse(2) schedule(static)
    for (int i = ixlo(); i < ixhi(); i++) {
      for (int j = G; j < NR - G; j++) {
        const double *b = u + LINE(i, j);
        line_derivs(u, i, j, D1, D2, NULL);
        long l = (long)(i * NR + j) * NZ;
        for (int k = G; k < NZ - G; k += VL) {
          int kk = (k + VL > NZ - G) ? (NZ - G - VL) : k;
          V q[NQ], p[NQ], d1[NA][NQ], d1p[NA][NQ], d2[NA][NA][NQ];
          Out r;
          load(b, D1, D2, kk, q, p, d1, d1p, d2);
          point(q, p, d1, d1p, d2, kk, rc[j], 1, &r);
          memcpy(E + l + kk, &r.E, VBYTES);
          memcpy(X + 0 * vol + l + kk, &r.Lz, VBYTES);
          memcpy(X + 1 * vol + l + kk, &r.Etx, VBYTES);
          memcpy(X + 2 * vol + l + kk, &r.Elevel, VBYTES);
          memcpy(X + 3 * vol + l + kk, &r.Gem, VBYTES);
          memcpy(X + 4 * vol + l + kk, &r.Etx_lv, VBYTES);
          for (int f = 0; f < NFLD; f++)
            memcpy(X + (5 + f) * vol + l + kk, &r.J0[f], VBYTES);
          memcpy(ADM + 0 * vol + l + kk, &r.Ham, VBYTES);
          for (int a = 0; a < NA; a++) {
            memcpy(C + a * vol + l + kk, &r.C[a], VBYTES);
            if (a > 0) memcpy(ADM + a * vol + l + kk, &r.Mom[a], VBYTES);
          }
        }
      }
    }
    free(buf);
  }
}

void evolve(double *u, double dt, long n, double *wk) {
  double *u0 = wk, *K = wk + NTOT, *s = wk + 2 * NTOT;
  memset(K, 0, (size_t)NTOT * sizeof(double));
  static const double wa[4] = {0.5, 0.5, 1.0, 0.0};
  static const double wb[4] = {1.0 / 6.0, 1.0 / 3.0, 1.0 / 3.0, 1.0 / 6.0};
  for (long it = 0; it < n; it++) {
#pragma omp parallel for schedule(static)
    for (long q = 0; q < NTOT; q++) { u0[q] = u[q]; s[q] = 0.0; }
    for (int st = 0; st < 4; st++) {
      rhs(u, K);
#pragma omp parallel for schedule(static)
      for (long q = 0; q < NTOT; q++) {
        s[q] += wb[st] * K[q];
        u[q] = u0[q] + dt * (st < 3 ? wa[st] * K[q] : s[q]);
      }
    }
  }
  ghosts(u);
}

/* Single-point evaluation for independent SymPy verification.
   out layout: [0..NQ-1]=acc, [NQ..NQ+NA-1]=C, [NQ+NA]=Lz, [NQ+NA+1]=E,
               [NQ+NA+2]=Etx, [NQ+NA+3]=Elevel, [NQ+NA+4]=Gem, [NQ+NA+5]=Etx_lv,
               [NQ+NA+6]=Ham, [NQ+NA+7..NQ+2*NA+5]=Mom[1..NA-1],
               [NQ+2*NA+6..NQ+2*NA+5+NFLD]=J0[0..NFLD-1]. */
void point1(const double *a, double rho, const double *q, const double *p,
            const double *d1, const double *d1p, const double *d2, double *out) {
  double *t[14] = {Om2, Lp, Lpp, tb, tb1, tb2, pz, pz1, gz, gz1, hz, hz1, a2z, kdz};
  double sv[14][VL];
  for (int i = 0; i < 14; i++) {
    memcpy(sv[i], t[i], VBYTES);
    for (int l = 0; l < VL; l++) t[i][l] = a[i];
  }
  V z0 = (V){0.0, 0.0, 0.0, 0.0};
  V Q[NQ], P_[NQ], D1[NA][NQ], D1p[NA][NQ], D2[NA][NA][NQ];
  Out r;
  for (int f = 0; f < NQ; f++) {
    Q[f] = z0 + q[f];
    P_[f] = z0 + p[f];
    int m = 0;
    for (int c = 1; c < NA; c++) {
      D1[c][f] = z0 + d1[(c - 1) * NQ + f];
      D1p[c][f] = z0 + d1p[(c - 1) * NQ + f];
      for (int e = c; e < NA; e++) D2[c][e][f] = z0 + d2[(m++) * NQ + f];
    }
  }
  point(Q, P_, D1, D1p, D2, 0, rho, 1, &r);
  int pos = 0;
  for (int f = 0; f < NQ; f++) out[pos++] = r.acc[f][0];
  for (int c = 0; c < NA; c++) out[pos++] = r.C[c][0];
  out[pos++] = r.Lz[0];
  out[pos++] = r.E[0];
  out[pos++] = r.Etx[0];
  out[pos++] = r.Elevel[0];
  out[pos++] = r.Gem[0];
  out[pos++] = r.Etx_lv[0];
  out[pos++] = r.Ham[0];
  for (int c = 1; c < NA; c++) out[pos++] = r.Mom[c][0];
  for (int f = 0; f < NFLD; f++) out[pos++] = r.J0[f][0];
  for (int i = 0; i < 14; i++) memcpy(t[i], sv[i], VBYTES);
}
"""

# ---------------------------------------------------------------------------
# Embedded 1D Transverse Continuum Kernel Integrator (RK4)
# ---------------------------------------------------------------------------
S27N_KERN_C = r"""
#include <complex.h>
#include <math.h>
typedef double complex C;

static double kw, dlt, bw, A0, sgn_s, ez_k;
static int n_em;

static void rhs_k(double m, double w, C h, C g, double *dw, C *dh, C *dg) {
  double bw2 = bw * bw;
  double th_b = 2.0 * atan(tanh(0.5 * bw2 * kw * w));
  double ch = cosh(bw2 * kw * w), th = tanh(bw2 * kw * w);
  double A = -log(ch) / bw2 - dlt * w - A0;
  double O = exp(A);
  double A1 = -(kw * th + dlt);
  double adv;
  if (n_em < 0) {
    adv = 3.0 * A1 * O;
  } else {
    double cs = cos(th_b), sn = sin(th_b);
    double cn = pow(cs, n_em);
    double Z = cn + ez_k;
    double dlnZ_dw = -n_em * bw2 * kw * cn * sn / Z;
    adv = (A1 + dlnZ_dw) * O;
  }
  *dw = sgn_s * O;
  *dh = g;
  *dg = -sgn_s * adv * g - m * m * h;
}

void side_b(double k_, double D_, double b_, double A0_, int n_, double ez_, int sgn_,
            double m, double zm, double wm, double hr, double hi, double gr, double gi, double *out) {
  kw = k_; dlt = D_; bw = b_; A0 = A0_; n_em = n_; ez_k = ez_; sgn_s = (double)sgn_;
  double t = zm, w = wm;
  C h = hr + I * hi, g = gr + I * gi;
  double ks = kw + sgn_s * dlt;
  while (t > 0.0) {
    double dt = fmin(0.004 * (1.0 + ks * t), 0.02 / m);
    if (dt > t) dt = t;
    dt = -dt;
    double w1, w2, w3, w4;
    C a1, a2, a3, a4, b1, b2, b3, b4;
    rhs_k(m, w, h, g, &w1, &a1, &b1);
    rhs_k(m, w + 0.5 * dt * w1, h + 0.5 * dt * a1, g + 0.5 * dt * b1, &w2, &a2, &b2);
    rhs_k(m, w + 0.5 * dt * w2, h + 0.5 * dt * a2, g + 0.5 * dt * b2, &w3, &a3, &b3);
    rhs_k(m, w + dt * w3, h + dt * a3, g + dt * b3, &w4, &a4, &b4);
    w += (dt / 6.0) * (w1 + 2.0 * w2 + 2.0 * w3 + w4);
    h += (dt / 6.0) * (a1 + 2.0 * a2 + 2.0 * a3 + a4);
    g += (dt / 6.0) * (b1 + 2.0 * b2 + 2.0 * b3 + b4);
    t += dt;
    double q = cabs(h);
    if (q > 1e100) { h /= q; g /= q; }
  }
  C F = -g / h;
  out[0] = creal(F);
  out[1] = cimag(F);
  out[2] = w;
}
"""

# ---------------------------------------------------------------------------
# Process-local build & active-engine registry
# ---------------------------------------------------------------------------
_BUILD_LOCK = threading.Lock()
_BUILD_DIR: Optional[Path] = None
_LIBS: Dict[str, ct.CDLL] = {}
_COMPILE_LOGS: Dict[str, str] = {}
_ACTIVE_ENGINE: Dict[str, Any] = {}


def _cleanup_build_dir() -> None:
    global _BUILD_DIR
    if _BUILD_DIR is not None and _BUILD_DIR.exists():
        shutil.rmtree(_BUILD_DIR, ignore_errors=True)
        _BUILD_DIR = None


atexit.register(_cleanup_build_dir)


def ensure_compiled() -> Dict[str, Any]:
    """Compile all four strict IEEE-754 shared libraries into a temp dir once per process."""
    global _BUILD_DIR
    with _BUILD_LOCK:
        if _LIBS:
            return {"build_dir": str(_BUILD_DIR), "compile_logs": dict(_COMPILE_LOGS)}
        _BUILD_DIR = Path(tempfile.mkdtemp(prefix="s27n_c_"))
        slab_c = _BUILD_DIR / "s27n_slab.c"
        kern_c = _BUILD_DIR / "s27n_kern.c"
        slab_c.write_text(S27N_SLAB_C, encoding="utf-8")
        kern_c.write_text(S27N_KERN_C, encoding="utf-8")

        base_flags = [
            "gcc", "-O3", "-march=native", "-fno-math-errno",
            "-Wall", "-Wextra", "-Wno-unused-function",
            "-fopenmp", "-fPIC", "-shared",
        ]
        specs = [
            ("slab2d", ["-DNFLD=1", "-DEM=1", "-DORD=6"], slab_c),
            ("slab2d4", ["-DNFLD=1", "-DEM=1", "-DORD=4"], slab_c),
            ("slab3d", ["-DDIM3", "-DNFLD=2", "-DEM=1", "-DORD=6"], slab_c),
            ("kern", [], kern_c),
        ]
        for key, defs, src in specs:
            out_so = _BUILD_DIR / f"lib_{key}.so"
            cmd = base_flags + defs + ["-o", str(out_so), str(src), "-lm"]
            proc = subprocess.run(cmd, capture_output=True, text=True, check=False)
            _COMPILE_LOGS[key] = proc.stderr.strip()
            if proc.returncode != 0 or proc.stderr.strip():
                raise RuntimeError(
                    f"Clean GCC build failed for {key}: rc={proc.returncode}, stderr={proc.stderr}"
                )
            _LIBS[key] = ct.CDLL(str(out_so))
        return {"build_dir": str(_BUILD_DIR), "compile_logs": dict(_COMPILE_LOGS)}


def _get_lib(key: str) -> ct.CDLL:
    if not _LIBS:
        ensure_compiled()
    return _LIBS[key]


def _ptr(a: np.ndarray) -> ct.c_void_p:
    return a.ctypes.data_as(ct.c_void_p)


# ---------------------------------------------------------------------------
# Exact Asymmetric Warped-Slab Background (arbitrary k, D, wall factor b)
# ---------------------------------------------------------------------------
def peak(k: float, D: float, b: float = 1.0) -> Tuple[float, float, float]:
    if k == 0.0:
        return 0.0, 0.0, 0.0
    r = -D / k
    w0 = math.atanh(r) / (k * b * b)
    th0 = math.asin(r) / b
    A0 = -math.log(math.cosh(b * b * k * w0)) / (b * b) - D * w0
    return w0, th0, A0


def _aw(w: np.ndarray, k: float, D: float, b: float = 1.0) -> np.ndarray:
    _, _, A0 = peak(k, D, b)
    u = b * b * k * w
    lch = np.abs(u) + np.log(0.5 * (1.0 + np.exp(-2.0 * np.abs(u))))
    return -lch / (b * b) - D * w - A0


def w_of_z(z: np.ndarray, k: float, D: float, b: float = 1.0) -> np.ndarray:
    z_arr = np.asarray(z, dtype=np.float64)
    if k == 0.0:
        return z_arr.copy()
    w0, _, A0 = peak(k, D, b)
    if D == 0.0 and b == 1.0:
        return np.arcsinh(k * z_arr) / k
    out = np.empty_like(z_arr)
    for sgn in (-1.0, 1.0):
        mask = (z_arr < 0.0) if sgn < 0.0 else (z_arr >= 0.0)
        if not np.any(mask):
            continue
        za = np.abs(z_arr[mask])
        zmax = float(za.max())
        if zmax == 0.0:
            out[mask] = w0
            continue
        def f(_t: float, y: np.ndarray) -> np.ndarray:
            u = b * b * k * y[0]
            au = abs(u)
            lch = au + math.log(0.5 * (1.0 + math.exp(-2.0 * au)))
            A = -lch / (b * b) - D * y[0] - A0
            return np.array([sgn * math.exp(A)], dtype=np.float64)
        sol = si.solve_ivp(f, (0.0, zmax), [w0], rtol=1e-13, atol=1e-15, dense_output=True)
        if not sol.success:
            raise RuntimeError(f"w_of_z integration failed: {sol.message}")
        out[mask] = sol.sol(za)[0]
    return out


def background(z: np.ndarray, k: float = 1.0, D: float = 0.0, b: float = 1.0) -> Tuple[np.ndarray, ...]:
    z_arr = np.asarray(z, dtype=np.float64)
    if k == 0.0:
        o = np.ones_like(z_arr)
        z0 = np.zeros_like(z_arr)
        return o, z0, z0, z0, z0, z0
    if D == 0.0 and b == 1.0:
        O2 = 1.0 / (1.0 + k * k * z_arr * z_arr)
        L1 = -k * k * z_arr * O2
        L2 = -k * k * (1.0 - k * k * z_arr * z_arr) * O2 * O2
        th = np.arctan(k * z_arr)
        t1 = k * O2
        t2 = 2.0 * k * O2 * L1
        return O2, L1, L2, th, t1, t2
    w = w_of_z(z_arr, k, D, b)
    O2 = np.exp(2.0 * _aw(w, k, D, b))
    O = np.sqrt(O2)
    u = b * b * k * w
    th = 2.0 * np.arctan(np.tanh(0.5 * u)) / b
    sn, cs = np.sin(b * th), np.cos(b * th)
    W = k * sn + D
    L1 = -W * O
    L2 = O2 * (W * W - b * b * k * k * cs * cs)
    t1 = b * k * cs * O
    t2 = t1 * (L1 - b * b * k * sn * O)
    return O2, L1, L2, th, t1, t2


def norms(k: float = 1.0, D: float = 0.0, n: int = 6, b: float = 1.0, ez: float = 0.0,
          wmax: Optional[float] = None) -> Tuple[float, float, float]:
    if k == 0.0:
        return 1.0, 1.0, 0.0
    w0, _, A0 = peak(k, D, b)
    km, kp = k - D, k + D
    lim = max(40.0 / min(km, kp), 20.0 / (b * b * k)) if wmax is None else float(wmax)

    def g_fn(w: float) -> float:
        u = b * b * k * w
        au = abs(u)
        lch = au + math.log(0.5 * (1.0 + math.exp(-2.0 * au)))
        return math.exp(2.0 * (-lch / (b * b) - D * w - A0))

    def em_fn(w: float) -> float:
        u = b * b * k * w
        au = abs(u)
        cs = 1.0 / math.cosh(min(au, 350.0)) if au < 350.0 else 0.0
        return (cs ** n) + ez

    Ng, _ = si.quad(g_fn, w0 - lim, w0 + lim, points=[0.0, w0], epsabs=1e-13, epsrel=1e-13, limit=200)
    NZ, _ = si.quad(em_fn, w0 - lim, w0 + lim, points=[0.0, w0], epsabs=1e-13, epsrel=1e-13, limit=200)
    c_g = 0.5 * (1.0 / (kp * kp) + 1.0 / (km * km))
    return float(Ng), float(NZ), float(c_g)


def norms_on_z_box(z_edge: float, k: float = 1.0, D: float = 0.0, n: int = 6, b: float = 1.0,
                   ez: float = 1e-4) -> Tuple[float, float, float]:
    w_ends = w_of_z(np.array([-z_edge, z_edge]), k, D, b)
    w0, _, A0 = peak(k, D, b)

    def g_fn(w: float) -> float:
        u = b * b * k * w
        au = abs(u)
        lch = au + math.log(0.5 * (1.0 + math.exp(-2.0 * au)))
        return math.exp(2.0 * (-lch / (b * b) - D * w - A0))

    def em_fn(w: float) -> float:
        u = b * b * k * w
        au = abs(u)
        cs = 1.0 / math.cosh(min(au, 350.0)) if au < 350.0 else 0.0
        return (cs ** n) + ez

    Ng, _ = si.quad(g_fn, float(w_ends[0]), float(w_ends[1]), points=[0.0, w0], epsabs=1e-13, epsrel=1e-13, limit=200)
    NZ, _ = si.quad(em_fn, float(w_ends[0]), float(w_ends[1]), points=[0.0, w0], epsabs=1e-13, epsrel=1e-13, limit=200)
    km, kp = k - D, k + D
    return float(Ng), float(NZ), float(0.5 * (1.0 / (kp * kp) + 1.0 / (km * km)))


# ---------------------------------------------------------------------------
# 1D Transverse Continuum Static Kernels
# ---------------------------------------------------------------------------
def continuum_side(m: float, sgn: int, k: float, D: float, n: Optional[int],
                   b: float = 1.0, ez: float = 0.0) -> complex:
    lib = _get_lib("kern")
    ks = k + sgn * D
    if n is None:
        p = 3.0
    else:
        p = 1.0 if ez > 0.0 else (1.0 + n * b * b * k / ks)
    nu = 0.5 * (p + 1.0)
    zm = max(60.0, 25.0 / m) / min(1.0, ks)
    O2 = float(background(np.array([sgn * zm]), k, D, b)[0][0])
    ze = 1.0 / (ks * math.sqrt(O2))
    x = m * ze
    h_nu = sspec.hankel1(nu, x)
    h_nm1 = sspec.hankel1(nu - 1.0, x)
    dh = nu / ze + m * (h_nm1 / h_nu - nu / x)
    w0, _, A0 = peak(k, D, b)
    wm = float(w_of_z(np.array([sgn * zm]), k, D, b)[0])
    out = (ct.c_double * 3)()
    d_ = ct.c_double
    lib.side_b(
        d_(k), d_(D), d_(b), d_(A0), ct.c_int(-1 if n is None else int(n)), d_(ez), ct.c_int(int(sgn)),
        d_(m), d_(zm), d_(wm), d_(1.0), d_(0.0), d_(float(dh.real)), d_(float(dh.imag)), out,
    )
    if abs(out[2] - w0) > 1e-5:
        raise RuntimeError(f"continuum_side endpoint mismatch: w_end={out[2]} vs w0={w0}")
    return complex(out[0], out[1])


def continuum_factors(r: np.ndarray, k: float = 1.0, D: float = 0.0, n: Optional[int] = None,
                      b: float = 1.0, ez: float = 0.0, nm: int = 170) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    r_arr = np.atleast_1d(np.asarray(r, dtype=np.float64))
    ms = np.geomspace(2e-3, 30.0 * b * b, nm)
    O20, _, _, th0, _, _ = [float(v[0]) for v in background(np.array([0.0]), k, D, b)]
    w0 = (O20 ** 1.5) if n is None else (math.sqrt(O20) * (math.cos(b * th0) ** n + ez))
    dens = np.array([
        (1.0 / (w0 * (continuum_side(float(m), 1, k, D, n, b, ez)
                      + continuum_side(float(m), -1, k, D, n, b, ez)))).imag / math.pi
        for m in ms
    ], dtype=np.float64)
    Ng, NZ, _ = norms(k, D, 6 if n is None else n, b, ez=0.0)
    N = Ng if n is None else NZ
    f = 2.0 * ms * np.abs(dens) * N * ms
    l = np.log(ms)
    mr = ms[None, :] * r_arr[:, None]
    exp_mr = np.exp(-mr)
    pot = 1.0 + si.trapezoid(f[None, :] * exp_mr, l, axis=1)
    pull = 1.0 + si.trapezoid(f[None, :] * (1.0 + mr) * exp_mr, l, axis=1)
    tide = 1.0 + si.trapezoid(f[None, :] * (1.0 + mr + 0.5 * mr * mr) * exp_mr, l, axis=1)
    return pot, pull, tide


# ---------------------------------------------------------------------------
# Compiled SlabEngine Wrapper with Automatic C-Global Resync
# ---------------------------------------------------------------------------
def cells(edge: float, L: float, h: float) -> int:
    if L > 0.0:
        return int(round(L * math.asinh(edge / L) / h))
    return int(round(edge / h))


class SlabEngine:
    """Wrapper around compiled 2D/3D Einstein-scalar-Maxwell C engine with automatic resync."""

    def __init__(
        self,
        dim: int,
        n: Sequence[int],
        h: Sequence[float],
        L: Sequence[float],
        *,
        k: float = 1.0,
        D: float = 0.0,
        b: float = 1.0,
        fullz: int = 1,
        halfx: int = 1,
        kd: float = 0.5,
        ko: float = 0.3,
        ke: float = 0.5,
        cpl: Sequence[float] = (0.02, 0.02),
        R: Sequence[float] = (1.0, 1.0),
        q: Sequence[float] = (0.0, 0.0),
        gb: float = 5.0,
        s0: Optional[float] = None,
        sA: int = 1,
        m: float = 1.0,
        gam: float = 0.0,
        old: Optional[float] = None,
        a2: Tuple[float, float] = (0.0, -2.5),
        taper: int = 1,
        lib_key: Optional[str] = None,
        **opts: float,
    ) -> None:
        ensure_compiled()
        self.dim = int(dim)
        self.lib_key = lib_key or ("slab3d" if dim == 3 else "slab2d")
        self.lib = _get_lib(self.lib_key)
        self.k = float(k)
        self.D = float(D)
        self.b = float(b)
        self.fullz = int(fullz)
        self.halfx = int(halfx)
        self.kd = float(kd)
        self.ko = float(ko)
        self.ke = float(ke)
        self.gb = float(gb)
        self.s0 = (-D / k if k else 0.0) if s0 is None else float(s0)
        self.sA = int(sA)
        self.n_in = tuple(int(v) for v in n)
        self.h_in = tuple(float(v) for v in h)
        self.L_in = tuple(float(v) for v in L)
        self.cpl_in = tuple(float(v) for v in cpl)
        self.R_in = tuple(float(v) for v in R)
        self.q_in = tuple(float(v) for v in q)
        self.m_pin = float(m)
        self.gam = float(gam)
        self.old = None if old is None else float(old)
        self.a2_cfg = (float(a2[0]), float(a2[1]))
        self.taper = int(taper)
        self._opts: Dict[str, float] = {"bw": self.b, "A00": peak(self.k, self.D, self.b)[2]}
        for ok, ov in opts.items():
            self._opts[ok] = float(ov)

        self._sync_to_c()

        info = (ct.c_int * 7)()
        self.lib.info(info)
        self.NZ, self.NR, self.NX, self.NF, self.NQ, self.NG, self.IA = [int(v) for v in info]
        self.NA = 4 if dim == 3 else 3
        self.NFLD = (self.IA - self.NG - 1) // 2
        self.z = np.empty(self.NZ, dtype=np.float64)
        self.r = np.empty(self.NR, dtype=np.float64)
        self.x = np.empty(self.NX, dtype=np.float64)
        self.lib.coords(_ptr(self.z), _ptr(self.r), _ptr(self.x))

        bg = background(self.z, self.k, self.D, self.b)
        O2, L1, L2, th, t1, t2 = bg
        self.bg = bg
        if self.k:
            c_pin = (3.0 + self.m_pin) if self.old is None else ((self.old * self.old) / (self.k * self.k))
            hz_fac = 1.5 if self.old is None else 0.0
            pz = -c_pin * t1
            pz1 = -c_pin * t2
            gz = -self.gam * t1 / self.k
            gz1 = -self.gam * t2 / self.k
        else:
            hz_fac = 0.0
            pz = pz1 = gz = gz1 = np.zeros_like(self.z)
        hz = hz_fac * L1
        hz1 = hz_fac * L2
        a2z = np.full_like(self.z, self.a2_cfg[0]) + self.a2_cfg[1] * O2
        kdz = O2.copy() if self.taper else np.ones_like(self.z)
        self.bg_all = [
            np.ascontiguousarray(v, dtype=np.float64)
            for v in (O2, L1, L2, th, t1, t2, pz, pz1, gz, gz1, hz, hz1, a2z, kdz)
        ]
        self.lib.set_bg(*[_ptr(v) for v in self.bg_all])

        ax = ("t", "z", "r", "x") if dim == 3 else ("t", "z", "r")
        nm = [ax[a] + ax[b_] for a in range(len(ax)) for b_ in range(a, len(ax))] + ["ss", "th"]
        for f in range(self.NFLD):
            nm += [f"re{f}", f"im{f}"]
        if self.NQ > self.IA:
            nm += ["A" + a for a in ax]
        self.names = nm
        self.I = {name: idx for idx, name in enumerate(nm)}
        self.shape = (self.NX, self.NR, self.NF, self.NZ)
        self.wk: Optional[np.ndarray] = None

    def _sync_to_c(self) -> None:
        hs = np.ascontiguousarray(list(self.h_in) + [0.0], dtype=np.float64)
        Ls = np.ascontiguousarray(list(self.L_in) + [0.0], dtype=np.float64)
        cp = np.ascontiguousarray(list(self.cpl_in) + [0.0, 0.0], dtype=np.float64)
        rr = np.ascontiguousarray(list(self.R_in) + [1.0, 1.0], dtype=np.float64)
        qq = np.ascontiguousarray(list(self.q_in) + [0.0, 0.0], dtype=np.float64)
        nx_arg = self.n_in[2] if self.dim == 3 else 1
        self.lib.setup.restype = ct.c_long
        self.ntot = int(self.lib.setup(
            ct.c_int(self.n_in[0]), ct.c_int(self.n_in[1]), ct.c_int(nx_arg),
            _ptr(hs), _ptr(Ls), ct.c_int(self.fullz), ct.c_int(self.halfx),
            ct.c_double(self.k), ct.c_double(self.D), ct.c_double(self.kd),
            ct.c_double(self.ko), ct.c_double(self.ke),
            _ptr(cp), _ptr(rr), _ptr(qq),
            ct.c_double(self.gb), ct.c_double(self.s0), ct.c_int(self.sA),
        ))
        for ok, ov in self._opts.items():
            self.lib.setopt(ok.encode("utf-8"), ct.c_double(float(ov)))
        if hasattr(self, "bg_all"):
            self.lib.set_bg(*[_ptr(v) for v in self.bg_all])
        _ACTIVE_ENGINE[self.lib_key] = self

    def _ensure_active(self) -> None:
        if _ACTIVE_ENGINE.get(self.lib_key) is not self:
            self._sync_to_c()

    def opt(self, **kw: float) -> None:
        self._ensure_active()
        for ok, ov in kw.items():
            self._opts[ok] = float(ov)
            self.lib.setopt(ok.encode("utf-8"), ct.c_double(float(ov)))

    def flat(self) -> np.ndarray:
        u = np.zeros(self.shape, dtype=np.float64)
        u[:, :, self.I["tt"]] = -1.0
        for name in ("zz", "rr", "ss") + (("xx",) if self.dim == 3 else ()):
            u[:, :, self.I[name]] = 1.0
        return u

    def rhs(self, u: np.ndarray) -> np.ndarray:
        self._ensure_active()
        K = np.zeros_like(u)
        self.lib.rhs(_ptr(u), _ptr(K))
        return K

    def diag(self, u: np.ndarray) -> Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
        """Returns (C[NA,...], E[...], X[5+NFLD,...], ADM[NA,...]).
           X[0]=Lz, X[1]=Etx, X[2]=Elevel, X[3]=Gem, X[4]=Etx_lv, X[5..5+NFLD-1]=J0_adm[0..NFLD-1];
           ADM[0]=Ham, ADM[1..NA-1]=Mom[1..NA-1]."""
        self._ensure_active()
        C = np.zeros((self.NA, self.NX, self.NR, self.NZ), dtype=np.float64)
        E = np.zeros((self.NX, self.NR, self.NZ), dtype=np.float64)
        X = np.zeros((5 + self.NFLD, self.NX, self.NR, self.NZ), dtype=np.float64)
        ADM = np.zeros((self.NA, self.NX, self.NR, self.NZ), dtype=np.float64)
        self.lib.diag_full(_ptr(u), _ptr(C), _ptr(E), _ptr(X), _ptr(ADM))
        return C, E, X, ADM

    def evolve(self, u: np.ndarray, dt: float, n: int) -> None:
        self._ensure_active()
        if self.wk is None or self.wk.size != 3 * self.ntot:
            self.wk = np.empty(3 * self.ntot, dtype=np.float64)
        self.lib.evolve(_ptr(u), ct.c_double(float(dt)), ct.c_long(int(n)), _ptr(self.wk))

    def point1(
        self, bg14: np.ndarray, rho: float, q: np.ndarray, p: np.ndarray,
        d1: np.ndarray, d1p: np.ndarray, d2: np.ndarray,
    ) -> np.ndarray:
        self._ensure_active()
        out = np.zeros(self.NQ + 2 * self.NA + 6 + self.NFLD, dtype=np.float64)
        arrs = [np.ascontiguousarray(v, dtype=np.float64) for v in (bg14, q, p, d1, d1p, d2)]
        self.lib.point1(
            _ptr(arrs[0]), ct.c_double(float(rho)),
            _ptr(arrs[1]), _ptr(arrs[2]), _ptr(arrs[3]), _ptr(arrs[4]), _ptr(arrs[5]),
            _ptr(out),
        )
        return out


# ---------------------------------------------------------------------------
# Spline, Fail-Closed Level-Surface Interpolation, and 2D Charged Lump Solver
# ---------------------------------------------------------------------------
def dspl(v: np.ndarray, x: np.ndarray, axis: int = -1, even: int = 0) -> np.ndarray:
    vm = np.moveaxis(v, axis, -1)
    if even:
        xe = np.r_[-x[5::-1], x]
        ve = np.concatenate([vm[..., 5::-1], vm], axis=-1)
        d = sint.make_interp_spline(xe, ve, 5, axis=-1)(xe, 1)
        return np.moveaxis(d[..., 6:], -1, axis)
    d = sint.make_interp_spline(x, vm, 5, axis=-1)(x, 1)
    return np.moveaxis(d, -1, axis)


def level(
    S: SlabEngine, dth: np.ndarray, fields: Sequence[np.ndarray], thv: float,
    validate: bool = True,
) -> List[np.ndarray]:
    """Evaluate fields[..., NZ] on live level surface theta = thv via validated 7-point polynomial root."""
    th = S.bg[3] + dth
    idx0 = np.argmin(np.abs(th[..., G_GHOST:-G_GHOST] - thv), axis=-1) + G_GHOST
    sh = idx0.shape
    offs = np.arange(-3, 4)
    idx = idx0[..., None] + offs
    T = np.take_along_axis(th, idx, axis=-1) - thv
    t = np.arange(-3.0, 4.0)
    V = np.vander(t, 7, increasing=True)
    c = np.linalg.solve(V, T.reshape(-1, 7).T)
    x = np.zeros(c.shape[1], dtype=np.float64)
    for _ in range(30):
        pval = sum(c[n] * (x ** n) for n in range(7))
        dval = sum(n * c[n] * (x ** (n - 1)) for n in range(1, 7))
        if validate and (not np.all(np.isfinite(dval)) or float(np.min(np.abs(dval))) < 1e-12):
            raise RuntimeError("Level-surface root finder encountered vanishing/non-finite derivative")
        x = x - pval / dval
    if validate:
        p_final = sum(c[n] * (x ** n) for n in range(7))
        if (not np.all(np.isfinite(x))) or float(np.max(np.abs(p_final))) > 1e-10 or float(np.max(np.abs(x))) > 2.5:
            raise RuntimeError(
                f"Level-surface root failed validation: max|p|={float(np.max(np.abs(p_final))):.2e}, "
                f"max|x|={float(np.max(np.abs(x))):.2f}"
            )
    out = []
    for fld in fields:
        a = np.take_along_axis(np.broadcast_to(fld, th.shape), idx, axis=-1).reshape(-1, 7).T
        cf = np.linalg.solve(V, a)
        out.append(sum(cf[n] * (x ** n) for n in range(7)).reshape(sh))
    return out


def tide_on_level(S: SlabEngine, dth: np.ndarray, E: np.ndarray, thv: float, z: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
    A2 = (S.bg[1] ** 2) / S.bg[0]
    e_sub, zs = level(S, dth, [E - A2, np.broadcast_to(z, dth.shape)], thv)
    b = background(zs, S.k, S.D, S.b)
    return e_sub + (b[1] ** 2) / b[0], zs


class Lump2D:
    """Stationary 2D (r, z) gravitating charged bound lump solved by fail-closed sparse Newton."""

    def __init__(
        self,
        h: Tuple[float, float] = (0.16, 0.2),
        edge: Tuple[float, float] = (60.0, 90.0),
        L: Tuple[float, float] = (2.0, 5.0),
        k: float = 1.0,
        D: float = 0.0,
        b: float = 1.0,
        cpl: float = 0.02,
        q: float = 0.0,
        R: float = 1.0,
        gb: float = 5.0,
        s0: Optional[float] = None,
        zcut: float = 3.5,
        rcut: float = 5.5,
        Q: Optional[float] = None,
        m: float = 1.0,
        **opt: float,
    ) -> None:
        self.nz = 2 * cells(edge[0], L[0], h[0])
        self.nr = cells(edge[1], L[1], h[1])
        kw = dict(
            k=k, D=D, b=b, m=m, kd=0.0, ko=0.0, ke=0.0,
            cpl=(cpl,), R=(R,), gb=gb, s0=s0, q=(q, 0.0), **opt,
        )
        self.S = SlabEngine(2, (self.nz, self.nr), h, L, lib_key="slab2d", **kw)
        self.S4 = SlabEngine(2, (self.nz, self.nr), h, L, lib_key="slab2d4", **kw)
        self.k, self.D, self.b, self.R, self.gb = float(k), float(D), float(b), float(R), float(gb)
        self.cpl, self.q, self.h, self.L = float(cpl), float(q), tuple(h), tuple(L)
        self.edge, self.s0 = tuple(edge), s0
        self.s0v = (-D / k if k else 0.0) if s0 is None else float(s0)
        self.zn = int(opt.get("zn", 6))
        self.ez = float(opt.get("ez", 1e-4))
        I = self.S.I
        self.F = [I[name] for name in ("tt", "zz", "zr", "rr", "ss", "th", "re0", "At")]
        self.nm = ["tt", "zz", "zr", "rr", "ss", "th", "f", "At"]
        self.z = self.S.z[G_GHOST:-G_GHOST]
        self.r = self.S.r[G_GHOST:-G_GHOST]
        self.zp = 0.0
        self.thp = peak(k, D, b)[1]
        self.th0 = self.S.bg[3][G_GHOST:-G_GHOST]
        self.zb = self.zp if (s0 is None) else float(np.interp(s0, np.sin(b * self.th0), self.z))
        z_rel = self.z[None, :] - self.zb
        r_col = self.r[:, None]
        g2 = gb * gb
        l2 = 1.0
        for _ in range(60):
            w2 = 3.0 / (R * R) + 1.0 / l2
            l2 = 1.0 / math.sqrt(1.0 / (l2 * R * R) + max(g2 - w2, 0.0) * k * k * b * b)
        self.w = math.sqrt(3.0 / (R * R) + 1.0 / l2)
        self.u = self.S.flat()
        self.on = (np.abs(z_rel) < (zcut if k else rcut * R)) & (r_col < rcut * R)
        f = np.exp(-r_col * r_col / (2.0 * R * R) - z_rel * z_rel / (2.0 * l2))
        f[~self.on] = 0.0
        self.set(6, f)
        self.zcol = int(np.argmin(np.abs(self.z - self.zb)))
        self.O2 = self.S.bg[0][G_GHOST:-G_GHOST]
        sz = (np.arange(self.nz) + 0.5 - self.nz / 2.0) * h[0]
        sr = (np.arange(self.nr) + 0.5) * h[1]
        self.dz_cell = (np.cosh(sz / L[0]) * h[0]) if L[0] > 0.0 else np.full(self.nz, h[0])
        self.dr_cell = (np.cosh(sr / L[1]) * h[1]) if L[1] > 0.0 else np.full(self.nr, h[1])
        self.wt = (self.r * self.r * self.dr_cell)[:, None] * self.dz_cell[None, :] * (4.0 * math.pi)
        self.Q0 = Q

    def set(self, i: int, v: np.ndarray) -> None:
        self.u[0, G_GHOST:-G_GHOST, self.F[i], G_GHOST:-G_GHOST] = v

    def get(self, i: int, u: Optional[np.ndarray] = None) -> np.ndarray:
        arr = self.u if u is None else u
        return arr[0, G_GHOST:-G_GHOST, self.F[i], G_GHOST:-G_GHOST]

    def charge(self, u: Optional[np.ndarray] = None, w: Optional[float] = None) -> float:
        """Exact stationary zero-shift ADM Noether charge Q (matches C J0_adm when shift = 0)."""
        u_ = self.u if u is None else u
        w_ = self.w if w is None else w
        tt, zz, zr, rr, ss, _th, f, a = [self.get(i, u_) for i in range(8)]
        det_sp = np.maximum((zz * rr - zr * zr) * (ss * ss), 1e-30)
        return float((self.wt * (self.O2 ** 1.5) * np.sqrt(det_sp / np.maximum(-tt, 1e-30))
                      * 2.0 * (w_ - self.q * a) * f * f).sum())

    def res(self, u: np.ndarray, w: float, S: Optional[SlabEngine] = None) -> np.ndarray:
        S_ = S or self.S
        qi = self.S.NQ + self.S.I["im0"]
        f = u[0, G_GHOST:-G_GHOST, self.F[6], G_GHOST:-G_GHOST]
        u[0, G_GHOST:-G_GHOST, qi, G_GHOST:-G_GHOST] = w * f
        A = S_.rhs(u)[0, G_GHOST:-G_GHOST, self.S.NQ:, G_GHOST:-G_GHOST]
        r = np.stack([A[:, i] for i in self.F], axis=0)
        r[6] += (w * w) * f
        r[6][~self.on] = 0.0
        return r

    def relax(self, tau: float = 6.0) -> float:
        dt = 0.12 * (min(self.h) ** 2)
        c = (0, self.zcol)
        a = np.zeros_like(self.get(6))
        w2 = self.w * self.w
        for _ in range(int(tau / dt)):
            a = self.S.rhs(self.u)[0, G_GHOST:-G_GHOST, self.S.NQ + self.F[6], G_GHOST:-G_GHOST] * self.on
            f = self.get(6)
            w2 = -float(a[c]) / float(f[c])
            f += dt * (a + w2 * f)
            f /= float(f[c])
        self.w = math.sqrt(max(w2, 1e-12))
        return float(np.abs(a + w2 * self.get(6)).max())

    def _factor(self, act: Sequence[int]) -> Tuple[np.ndarray, Callable[[np.ndarray], np.ndarray]]:
        n = len(act)
        nn = self.nr * self.nz
        idx = np.arange(n * nn).reshape(n, self.nr, self.nz)
        J, Z = np.meshgrid(np.arange(self.nr), np.arange(self.nz), indexing="ij")
        near = lambda a, c: c + 5 * np.round((a - c) / 5.0).astype(int)
        rows, cols, vals = [], [], []
        e = 1e-6
        S4 = self.S4
        for m_i, f_i in enumerate(act):
            F_idx = self.F[f_i]
            for cr in range(5):
                for cz in range(5):
                    up = self.u.copy()
                    um = self.u.copy()
                    mask = np.zeros((self.nr, self.nz), dtype=bool)
                    mask[cr::5, cz::5] = True
                    if f_i == 6:
                        mask &= self.on
                    up[0, G_GHOST:-G_GHOST, F_idx, G_GHOST:-G_GHOST][mask] += e
                    um[0, G_GHOST:-G_GHOST, F_idx, G_GHOST:-G_GHOST][mask] -= e
                    d = (self.res(up, self.w, S4)[act] - self.res(um, self.w, S4)[act]) / (2.0 * e)
                    jc, zc = near(J, cr), near(Z, cz)
                    ok = (jc >= 0) & (jc < self.nr) & (zc >= 0) & (zc < self.nz)
                    if f_i == 6:
                        ok &= self.on[np.clip(jc, 0, self.nr - 1), np.clip(zc, 0, self.nz - 1)]
                    for q_i in range(n):
                        v = d[q_i]
                        t = ok & (np.abs(v) > 1e-13)
                        rows.append(idx[q_i][t])
                        cols.append(idx[m_i][jc[t], zc[t]])
                        vals.append(v[t])
        fi = act.index(6)
        off = idx[fi][~self.on]
        rows.append(off)
        cols.append(off)
        vals.append(np.ones(len(off), dtype=np.float64))
        N = n * nn
        A = sp.csc_matrix(
            (np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))),
            shape=(N, N),
        )
        sc = 1.0 / np.maximum(np.abs(A).max(axis=1).toarray().ravel(), 1e-300)
        lu = spla.splu(
            sp.csc_matrix(sp.diags(sc) @ A),
            permc_spec="MMD_AT_PLUS_A",
            options=dict(SymmetricMode=True, DiagPivotThresh=0.01),
        )
        return idx, lambda b_vec: lu.solve(sc * b_vec)

    def newton(
        self,
        act: Optional[List[int]] = None,
        tol: float = 1e-10,
        maxit: int = 30,
        fail_closed: bool = True,
    ) -> float:
        act_list = act if act is not None else (list(range(8)) if self.q else list(range(7)))
        if self.Q0 is None:
            self.Q0 = self.charge()
        old = 1e99
        sol = None
        idx = None
        err = 1e99
        for it in range(maxit):
            r = self.res(self.u, self.w)[act_list]
            c = self.charge() - self.Q0
            err = float(max(np.abs(r).max(), abs(c) / self.Q0))
            if not math.isfinite(err):
                break
            if err <= tol and it > 0:
                break
            if sol is None or err > 0.3 * old:
                idx, sol = self._factor(act_list)
            old = err
            dw = 1e-6
            x1 = sol(-r.ravel())
            dr_dw = (self.res(self.u, self.w + dw)[act_list] - self.res(self.u, self.w - dw)[act_list]) / (2.0 * dw)
            x2 = sol(-dr_dw.ravel())

            def add(x_vec: np.ndarray, scale: float) -> np.ndarray:
                u_new = self.u.copy()
                for m_i, f_i in enumerate(act_list):
                    u_new[0, G_GHOST:-G_GHOST, self.F[f_i], G_GHOST:-G_GHOST] += scale * x_vec[idx[m_i]]
                return u_new

            e = 1e-4
            q1 = (self.charge(add(x1, e)) - self.charge(add(x1, -e))) / (2.0 * e)
            q2 = (self.charge(add(x2, e), self.w + e) - self.charge(add(x2, -e), self.w - e)) / (2.0 * e)
            d_w = -(c + q1) / q2
            self.u = add(x1 + d_w * x2, 1.0)
            self.w += float(d_w)

        r_final = self.res(self.u, self.w)[act_list]
        c_final = self.charge() - self.Q0
        err = float(max(np.abs(r_final).max(), abs(c_final) / self.Q0))
        if fail_closed and (not math.isfinite(err) or err > tol):
            raise RuntimeError(f"Lump2D Newton did not converge: post-update err={err:.3e} > tol={tol:.1e}")
        return err

    def energy(self) -> Tuple[float, float, float, float]:
        f, a, th = self.get(6), self.get(7), self.th0
        dz = lambda v: dspl(v, self.z, 1)
        dr = lambda v: dspl(v, self.r, 0, 1)
        O2 = self.O2
        q2 = f * f
        sb = np.sin(self.b * th) - self.s0v
        U = q2 * (1.0 - np.log(q2 + EPS_LOG)) / (self.R ** 2) + (self.gb ** 2) * (sb * sb) / (np.cos(self.b * th) ** 2 + 0.01) * q2
        e_m = (O2 ** 1.5) * (((self.w - self.q * a) ** 2) * q2 + dr(f) ** 2 + dz(f) ** 2 + O2 * U)
        e_em = 0.5 * np.sqrt(O2) * (np.cos(self.b * th) ** self.zn + self.ez) * (dr(a) ** 2 + dz(a) ** 2)
        M_tot = float(self.cpl * (self.wt * (e_m + e_em)).sum())
        share = float((self.wt * e_em).sum() * self.cpl / M_tot) if M_tot > 0.0 else 0.0
        z_rms = float(math.sqrt(float((self.wt * e_m * ((self.z - self.zb) ** 2)).sum() / (self.wt * e_m).sum())))
        r_rms = float(math.sqrt(float((self.wt * e_m * (self.r[:, None] ** 2)).sum() / (self.wt * e_m).sum())))
        return M_tot, share, z_rms, r_rms


def radial_profile(L: Lump2D) -> Dict[str, Any]:
    S = L.S
    I = S.I
    C, E, X, ADM = S.diag(L.u)
    u = L.u[0, G_GHOST:-G_GHOST]
    e_bulk, zs = tide_on_level(S, u[:, I["th"]], E[0, G_GHOST:-G_GHOST], L.thp, S.z)
    tt, rr, at, e_lv = level(
        S, u[:, I["th"]],
        [u[:, I["tt"]], u[:, I["rr"]], u[:, I["At"]], X[2, 0, G_GHOST:-G_GHOST]],
        L.thp,
    )
    O2 = background(zs, S.k, S.D, S.b)[0]
    r = L.r
    m_r = np.r_[-r[2::-1], r]
    ev = lambda v: np.r_[v[2::-1], v]
    s_tt = sint.CubicSpline(m_r, ev(O2 * tt))
    g_pull = -0.5 * s_tt(r, 1) / (O2 * rr)
    Q_adm_c = float((L.wt * X[5, 0, G_GHOST:-G_GHOST, G_GHOST:-G_GHOST]).sum())
    return {
        "r": r, "E1": e_bulk, "E1_level": e_lv, "g": g_pull,
        "at": at, "tt": O2 * tt, "rr": O2 * rr, "z": zs,
        "Q_adm_c": Q_adm_c,
        "max_C": float(np.abs(C[:, 0, G_GHOST:-G_GHOST, G_GHOST:-G_GHOST]).max()),
        "max_ADM_H": float(np.abs(ADM[0, 0, G_GHOST:-G_GHOST, G_GHOST:-G_GHOST]).max()),
        "max_ADM_M": float(np.abs(ADM[1:, 0, G_GHOST:-G_GHOST, G_GHOST:-G_GHOST]).max()),
        "max_Gem": float(np.abs(X[3, 0, G_GHOST:-G_GHOST, G_GHOST:-G_GHOST]).max()),
    }


def lump_splines(L: Lump2D) -> List[sint.BSpline]:
    n = 6
    r = np.r_[-L.r[n - 1::-1], L.r]
    out = []
    for i in range(8):
        v = L.get(i).copy()
        if i == 0:
            v = v + 1.0
        elif i in (1, 3, 4):
            v = v - 1.0
        sgn = -1.0 if i == 2 else 1.0
        if i == 6:
            v = np.log(np.maximum(v, 1e-30))
            ext = np.concatenate([v[n - 1::-1], v], axis=0)
            m = np.abs(r) < 5.0
            out.append(sint.make_interp_spline(r[m], ext[m], 5, axis=0))
        else:
            out.append(sint.make_interp_spline(r, np.concatenate([sgn * v[n - 1::-1], v], axis=0), 5, axis=0))
    return out


def fair_pull_force(
    L: Lump2D,
    ds: Sequence[float] = (4.0, 5.0, 6.0, 8.0, 10.0, 14.0),
    nx: int = 121,
    nq: int = 61,
) -> Dict[str, Any]:
    """First-order fair-pull action force on a bound test lump in L's field; computes FIN(d) directly."""
    T = Lump2D(h=L.h, edge=L.edge, k=L.k, D=L.D, b=L.b, cpl=1e-9, q=L.q, gb=L.gb, s0=L.s0, L=L.L, ez=L.ez, zn=L.zn)
    T.relax()
    T.newton(act=[6], tol=1e-10)
    T.Q0 = L.Q0
    err_T = T.newton(tol=1e-10, maxit=20)

    k, D, b = L.k, L.D, L.b
    z = L.z
    O2 = L.O2
    th = L.th0
    sn, cs = np.sin(b * th), np.cos(b * th)
    sb = sn - T.s0v
    dl2 = 0.01
    den = 1.0 / (cs * cs + dl2)
    G2 = L.gb ** 2
    Gf = G2 * sb * sb * den
    Gt = b * 2.0 * G2 * sb * cs * (cs * cs + dl2 + sb * sn) * (den ** 2)

    sp_L = lump_splines(L)
    sp_T = lump_splines(T)
    cut = 4.95
    xs, wx = np.polynomial.legendre.leggauss(nx)
    qs, wq = np.polynomial.legendre.leggauss(nq)
    s_g = cut * xs
    ws = cut * wx
    q_g = 0.5 * cut * (qs + 1.0)
    wqv = 0.5 * cut * wq * (2.0 * math.pi) * q_g
    S_g, Q_g = np.meshgrid(s_g, q_g, indexing="ij")
    Rl = np.sqrt(S_g * S_g + Q_g * Q_g)
    on = (Rl < cut)[..., None]
    c_r = np.minimum(Rl, cut)
    f = np.exp(sp_T[6](c_r)) * on
    fr = f * sp_T[6](c_r, 1)
    a2 = sp_T[7](Rl)
    fz = dspl(f, z)
    wl = T.w - T.q * a2
    n1, n2 = S_g / Rl, Q_g / Rl
    q2 = f * f
    U = (q2 * (1.0 - np.log(q2 + EPS_LOG)) / (T.R ** 2) + Gf * q2) * on
    Lag = (O2 ** -1) * (-wl * wl * q2 + fr * fr + fz * fz) + U
    Ttt = 2.0 * wl * wl * q2 + O2 * Lag
    Tzz = 2.0 * fz * fz - O2 * Lag
    Tzr = 2.0 * fz * fr
    Trr = 2.0 * fr * fr - O2 * Lag
    Tss = -O2 * Lag
    vol = (ws[:, None] * wqv[None, :])[..., None] * L.dz_cell * (O2 ** 2.5)

    def act(d_sep: float) -> Tuple[float, float]:
        Xc = S_g + d_sep
        R1 = np.sqrt(Xc * Xc + Q_g * Q_g)
        m1, m2 = Xc / R1, Q_g / R1
        htt, hzz, hzr, hrr, hss, dth_ = [sp_L[i](R1) for i in range(6)]
        a1 = sp_L[7](R1)
        ca = (n1 * m1 + n2 * m2)[..., None]
        t_con = (Ttt * htt + Tzz * hzz + 2.0 * Tzr * hzr * ca
                 + 3.0 * Tss * hss + Tss * (hrr - hss) + (Trr - Tss) * hss
                 + (Trr - Tss) * (hrr - hss) * ca * ca)
        sg = float((vol * (0.5 / O2 * t_con - Gt * q2 * dth_)).sum())
        se = float(-(vol / O2 * 2.0 * T.q * wl * q2 * a1).sum())
        return sg, se

    N_g, N_Z, _ = norms(k, D, L.zn, b, ez=0.0)
    Mc = float((vol / O2 * Ttt).sum())
    Qe = T.charge()
    MT, sh_T, _zr_T, _rr_T = T.energy()
    MT /= T.cpl
    ML, sh_L, _, _ = L.energy()
    mL = ML / (8.0 * math.pi * N_g)
    R_prof = radial_profile(L)
    rows = []
    for d_sep in ds:
        e_d = 0.05
        p_g, p_e = act(d_sep + e_d)
        m_g, m_e = act(d_sep - e_d)
        Fg = (p_g - m_g) / (2.0 * e_d) * MT / Mc
        Fe = (p_e - m_e) / (2.0 * e_d)
        g_pt = float(np.interp(d_sep, R_prof["r"], R_prof["g"]))
        Kg = -Fg / MT * (d_sep * d_sep) / mL
        Ke = Fe / (T.q * T.q * Qe * Qe / (4.0 * math.pi * N_Z * d_sep * d_sep)) if T.q else 0.0
        fin_ratio = (-Fg / MT) / g_pt
        em_zero = math.sqrt(Kg / Ke) if (T.q and Ke > 0.0) else None
        rows.append({
            "d": float(d_sep), "Kg_over_4d": float(Kg), "Ke_over_4d": float(Ke),
            "lump_over_point": float(fin_ratio), "em_zero_force": em_zero,
        })
    em_built = float(T.q * Qe * math.sqrt(L.cpl / (32.0 * math.pi * math.pi * N_g * N_Z)) / mL) if T.q else 0.0
    return {
        "q": float(L.q), "h": list(L.h), "edge": list(L.edge),
        "test_lump_newton_err": float(err_T),
        "test_lump_w": float(T.w),
        "test_lump_M_matter": Mc,
        "test_lump_M_all": float(MT),
        "test_lump_field_share": float(sh_T),
        "source_m_energy": float(mL),
        "source_field_share": float(sh_L),
        "em_built": em_built,
        "rows": rows,
    }


def extract_lump_profile(
    L: Lump2D,
    fin_d: Sequence[float],
    fin_ratio: Sequence[float],
    fin_source_label: str = "",
) -> Dict[str, Any]:
    R_prof = radial_profile(L)
    N_g, N_Z, _ = norms(L.k, L.D, L.zn, L.b, ez=0.0)
    Q_ch = L.charge()
    e_val = float(L.q * Q_ch * math.sqrt(L.cpl / (32.0 * math.pi * math.pi * N_g * N_Z))) if L.q else 0.0
    r = R_prof["r"]
    from_g = R_prof["g"] * r * r
    ri = np.array([10.0, 14.0, 20.0], dtype=np.float64)
    K_grav = (4.0 * continuum_factors(ri, L.k, L.D, None, L.b)[1] - 1.0) / 3.0
    ML, field_share, z_rms, r_rms = L.energy()
    m_est = ML / (8.0 * math.pi * N_g)
    for _ in range(30):
        m_est = float(np.mean(np.interp(ri, r, from_g) / K_grav / (1.0 - (4.0 * m_est + e_val * e_val / m_est) / ri)))
    prof = {
        "q": float(L.q), "Q": float(Q_ch), "Q_adm_c": float(R_prof["Q_adm_c"]),
        "w": float(L.w), "D": float(L.D), "b": float(L.b),
        "cpl": float(L.cpl), "h": list(L.h), "edge": list(L.edge),
        "nz": int(L.nz), "nr": int(L.nr),
        "N_g": float(N_g), "N_Z": float(N_Z),
        "m": float(m_est), "m_energy": float(ML / (8.0 * math.pi * N_g)),
        "e": float(e_val), "e_over_m": float(e_val / m_est),
        "field_share": float(field_share), "z_rms": float(z_rms), "r_rms": float(r_rms),
        "fin_source": fin_source_label,
        "fin_d": [float(v) for v in fin_d],
        "fin_ratio": [float(v) for v in fin_ratio],
        "r": R_prof["r"].tolist(),
        "E1": R_prof["E1"].tolist(),
        "E1_level": R_prof["E1_level"].tolist(),
        "g": R_prof["g"].tolist(),
        "at": R_prof["at"].tolist(),
        "tt": R_prof["tt"].tolist(),
        "z_level": R_prof["z"].tolist(),
        "max_C": R_prof["max_C"],
        "max_ADM_H": R_prof["max_ADM_H"],
        "max_ADM_M": R_prof["max_ADM_M"],
        "max_Gem": R_prof["max_Gem"],
    }
    prof["profile_sha256"] = sha256_obj(prof)
    return prof


# ---------------------------------------------------------------------------
# Zero-Fit Charged 1PN EIH + Midpoint Tide Predictor
# ---------------------------------------------------------------------------
class LawCharged:
    """Zero-fit 1PN charged EIH + midpoint tide predictor using isolated-lump profiles & computed FIN."""

    def __init__(self, prof: Dict[str, Any], sg: int) -> None:
        self.prof = prof
        r = np.asarray(prof["r"], dtype=np.float64)
        g_arr = np.asarray(prof["g"], dtype=np.float64)
        E1_arr = np.asarray(prof["E1"], dtype=np.float64)
        tt_arr = np.asarray(prof["tt"], dtype=np.float64)
        at_arr = np.asarray(prof["at"], dtype=np.float64)
        fin_d = np.asarray(prof["fin_d"], dtype=np.float64)
        fin_ratio = np.asarray(prof["fin_ratio"], dtype=np.float64)

        self.m = float(prof["m"])
        self.e = float(prof["e"])
        self.sg = int(sg)
        self.lam = (self.e * self.e) / (self.m * self.m)
        kg = g_arr * r * r / self.m / (1.0 - (4.0 * self.m + self.e * self.e / self.m) / r) * np.interp(r, fin_d, fin_ratio)
        self.Kg = sint.CubicSpline(r[3:], kg[3:])
        if prof["q"] != 0.0:
            c_em = float(prof["q"]) * float(prof["Q"]) / (4.0 * math.pi * float(prof["N_Z"]))
            at_sp = sint.CubicSpline(r, at_arr)
            ke = -at_sp(r, 1) * r * r / c_em / (1.0 - 2.0 * self.m / r)
            self.Ke = sint.CubicSpline(r[3:], ke[3:])
            self.at = at_sp
            self.c_em = c_em
        else:
            self.Ke = lambda d: 0.0
            self.at = None
            self.c_em = 0.0
        self.E1 = sint.CubicSpline(r, E1_arr)
        self.h = sint.CubicSpline(r, 1.0 + tt_arr)
        sl = self.sg * self.lam
        self.alpha = -1.875 + 0.375 * sl

    def acc(self, a: float, v: float, f: Optional[float] = None, pn_order: int = 1) -> float:
        d = 2.0 * a
        sl = self.sg * self.lam
        m = self.m
        kg = float(self.Kg(d))
        ke = float(self.Ke(d)) if self.prof["q"] != 0.0 else 0.0
        lead = (kg - sl * ke) if (f is None) else (f * kg)
        if pn_order == 0:
            return -(m / (d * d)) * lead
        return -(m / (d * d)) * (
            lead * (1.0 - 1.5 * v * v - (7.0 - sl) * m / d)
            - (7.0 - sl) * v * v
            - (2.0 * m / d) * (1.0 + self.lam - 2.0 * sl)
        )

    def run(
        self, a0: float, T: float, dt: float = 0.05, f: Optional[float] = None,
        pn_order: int = 1,
    ) -> Dict[str, np.ndarray]:
        a, v, tau = float(a0), 0.0, 0.0
        rows = [(0.0, a, v, tau)]
        nsteps = int(round(T / dt))

        def rhs_ode(aa: float, vv: float) -> Tuple[float, float, float]:
            return vv, self.acc(aa, vv, f=f, pn_order=pn_order), math.sqrt(max(1.0 - 2.0 * float(self.h(aa)), 1e-12))

        for i in range(nsteps):
            k1 = rhs_ode(a, v)
            k2 = rhs_ode(a + 0.5 * dt * k1[0], v + 0.5 * dt * k1[1])
            k3 = rhs_ode(a + 0.5 * dt * k2[0], v + 0.5 * dt * k2[1])
            k4 = rhs_ode(a + dt * k3[0], v + dt * k3[1])
            a += (dt / 6.0) * (k1[0] + 2.0 * k2[0] + 2.0 * k3[0] + k4[0])
            v += (dt / 6.0) * (k1[1] + 2.0 * k2[1] + 2.0 * k3[1] + k4[1])
            tau += (dt / 6.0) * (k1[2] + 2.0 * k2[2] + 2.0 * k3[2] + k4[2])
            rows.append(((i + 1) * dt, a, v, tau))
        t_arr, a_arr, v_arr, tau_arr = np.asarray(rows, dtype=np.float64).T
        if pn_order == 0:
            E_arr = 2.0 * self.E1(a_arr)
        else:
            E_arr = 2.0 * self.E1(a_arr) * (1.0 + self.alpha * self.m / a_arr - 1.5 * v_arr * v_arr)
        fld_arr = (2.0 * self.at(a_arr, 1)) if (self.sg < 0 and self.at is not None) else np.zeros_like(a_arr)
        return {"t": t_arr, "a": a_arr, "v": v_arr, "tau": tau_arr, "E": E_arr, "field": fld_arr}


# ---------------------------------------------------------------------------
# 3D Separable Elliptic Initial-Data Solver + Pair3D Preparation
# ---------------------------------------------------------------------------
def _op1_6th(
    c: np.ndarray, hh: float, Ls: float, two: int,
    adv: Optional[np.ndarray] = None, pot: Optional[np.ndarray] = None, par: int = 1,
) -> np.ndarray:
    n = len(c) - 2 * G_GHOST
    s0 = (n / 2.0) if two else 0.0
    s = (np.arange(n) + 0.5 - s0) * hh
    if Ls > 0.0:
        a = 1.0 / np.cosh(s / Ls)
        q_c = -np.sinh(s / Ls) / (Ls * (np.cosh(s / Ls) ** 3))
    else:
        a = np.ones(n, dtype=np.float64)
        q_c = np.zeros(n, dtype=np.float64)
    A = np.zeros((n, n), dtype=np.float64)
    stencil = (
        (-3, -1.0 / 60.0, 1.0 / 90.0),
        (-2, 3.0 / 20.0, -3.0 / 20.0),
        (-1, -3.0 / 4.0, 3.0 / 2.0),
        (0, 0.0, -49.0 / 18.0),
        (1, 3.0 / 4.0, 3.0 / 2.0),
        (2, -3.0 / 20.0, -3.0 / 20.0),
        (3, 1.0 / 60.0, 1.0 / 90.0),
    )
    for d_off, w1, w2 in stencil:
        for i in range(n):
            j = i + d_off
            m_s = 1.0
            if j < 0 and not two:
                j = -j - 1
                m_s = float(par)
            if 0 <= j < n:
                adv_i = adv[i] * a[i] if adv is not None else 0.0
                A[i, j] += m_s * (a[i] * a[i] * w2 / (hh * hh) + (q_c[i] + adv_i) * w1 / hh)
    return (A + np.diag(pot)) if pot is not None else A


class SeparableInverse3D:
    def __init__(self, *ops: np.ndarray) -> None:
        self.e = [np.linalg.eig(op) for op in ops]
        self.inv_v = [np.linalg.inv(v) for _, v in self.e]
        ls = [w for w, _ in self.e]
        self.denom = 1.0 / (ls[0][:, None, None] + ls[1][None, :, None] + ls[2][None, None, :])

    def solve(self, rhs_3d: np.ndarray) -> np.ndarray:
        a = rhs_3d.astype(np.complex128)
        for ax in range(3):
            a = np.moveaxis(np.tensordot(self.inv_v[ax], a, axes=(1, ax)), 0, ax)
        a *= self.denom
        for ax in range(3):
            a = np.moveaxis(np.tensordot(self.e[ax][1], a, axes=(1, ax)), 0, ax)
        return a.real


# 6th-order even extrapolation from uniform stretched-grid cell centers h/2, 3h/2, 5h/2 -> 0
E3_EXTRAP = np.array([150.0, -25.0, 3.0], dtype=np.float64) / 128.0


class Pair3D:
    """Two-lump 3D initial-data builder & exact ADM shift-included observable extractor."""

    def __init__(
        self,
        S: SlabEngine,
        L: Lump2D,
        a0: float,
        sg: int,
        *,
        x_shift: float = 0.0,
        cut: float = 4.95,
    ) -> None:
        self.S = S
        self.L = L
        self.a0 = float(a0)
        self.sg = int(sg)
        self.x_shift = float(x_shift)
        sp_L = lump_splines(L)
        u = S.flat()
        I = S.I
        self.u = u
        self.I = I
        self.own: List[Tuple[np.ndarray, np.ndarray]] = []
        zi = slice(G_GHOST, -G_GHOST)
        P_get = lambda name: u[:, :, I[name], zi]
        centers = ((0, a0 + x_shift, 1), (1, -a0 + x_shift, sg))
        for idx_f, x0, sq in centers:
            X = S.x[:, None] - x0
            R = S.r[None, :]
            r = np.sqrt(X * X + R * R)
            if float(r[G_GHOST:-G_GHOST, G_GHOST:-G_GHOST].max()) >= float(L.r[-1]):
                raise RuntimeError(f"3D pair grid extends past 2D lump radius {L.r[-1]:.2f}")
            c_r = np.minimum(r, L.r[-1])
            vals = [sp_L[i](np.minimum(c_r, cut) if i == 6 else c_r) for i in range(8)]
            vals[6] = np.exp(vals[6])
            vals[6][r > cut] = 0.0
            vals[6][vals[6] < 1e-9] = 0.0
            n1 = (X / np.maximum(r, 1e-30))[..., None]
            n2 = (R / np.maximum(r, 1e-30))[..., None]
            htt, hzz, hzr, hrr, hss, th_, f_, a_ = vals
            P_get("tt")[...] += htt
            P_get("zz")[...] += hzz
            P_get("zr")[...] += hzr * n2
            P_get("zx")[...] += hzr * n1
            P_get("xx")[...] += hss + (hrr - hss) * n1 * n1
            P_get("rx")[...] += (hrr - hss) * n1 * n2
            P_get("rr")[...] += hss + (hrr - hss) * n2 * n2
            P_get("ss")[...] += hss
            P_get("th")[...] += th_
            P_get(f"re{idx_f}")[...] = f_
            P_get("At")[...] += sq * a_
            self.own.append((np.sqrt(np.maximum(1.0 - htt, 1e-12)), a_))

        # Exact analytical coordinate volume element: 2*pi*rho*dr*dx*dz (without Omega^3, which is in C J0_adm!)
        nx_int = S.NX - 2 * G_GHOST
        nr_int = S.NR - 2 * G_GHOST
        nz_int = S.NZ - 2 * G_GHOST
        sx = (np.arange(nx_int) + 0.5 - (0.0 if S.halfx else nx_int / 2.0)) * S.h_in[2]
        sr = (np.arange(nr_int) + 0.5) * S.h_in[1]
        sz = (np.arange(nz_int) + 0.5 - nz_int / 2.0) * S.h_in[0]
        dx_c = (np.cosh(sx / S.L_in[2]) * S.h_in[2]) if S.L_in[2] > 0.0 else np.full(nx_int, S.h_in[2])
        dr_c = (np.cosh(sr / S.L_in[1]) * S.h_in[1]) if S.L_in[1] > 0.0 else np.full(nr_int, S.h_in[1])
        dz_c = (np.cosh(sz / S.L_in[0]) * S.h_in[0]) if S.L_in[0] > 0.0 else np.full(nz_int, S.h_in[0])
        self.s_x_int = sx
        self.vol3_coord = (2.0 * math.pi) * dz_c[None, None, :] * (S.r[zi] * dr_c)[None, :, None] * dx_c[:, None, None]
        self.q = (L.q, sg * L.q)
        self.phase()

    def phase(self) -> None:
        u, S, I, L = self.u, self.S, self.I, self.L
        zi = slice(G_GHOST, -G_GHOST)
        N = np.sqrt(np.maximum(-u[:, :, I["tt"], zi], 1e-12))
        A = u[:, :, I["At"], zi]
        for i in (0, 1):
            Ni, ai = self.own[i]
            w_loc = self.q[i] * A + (N / Ni) * (L.w - L.q * ai)
            u[:, :, S.NQ + I[f"im{i}"], zi] = w_loc * u[:, :, I[f"re{i}"], zi]
            u[:, :, S.NQ + I[f"re{i}"], zi] = 0.0

    def dens_from_X(self, X_diag: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
        """Exact shift-included ADM Noether charge density per species from C diag_full()."""
        b = slice(G_GHOST, -G_GHOST)
        return self.vol3_coord * X_diag[5, b, b, b], self.vol3_coord * X_diag[6, b, b, b]

    def gauge(self) -> np.ndarray:
        S, u, I = self.S, self.u, self.I
        b = slice(G_GHOST, -G_GHOST)
        for name in ("tz", "tr", "tx"):
            u[:, :, S.NQ + I[name]] = 0.0
        S.rhs(u)
        C, _, _, _ = S.diag(u)
        N2 = -u[b, b, I["tt"], b]
        for a_idx, name in ((1, "tz"), (2, "tr"), (3, "tx")):
            u[b, b, S.NQ + I[name], b] = C[a_idx, b, b, b] * N2
        return N2

    def prepare(self, nit: int = 4, eta: Tuple[float, float] = (1.0, 1.0)) -> List[Dict[str, float]]:
        S, u, I, L = self.S, self.u, self.I, self.L
        b = slice(G_GHOST, -G_GHOST)
        O2, L1, _L2, th, t1, _t2 = [arr[b] for arr in S.bg]
        k, D, b_w = S.k, S.D, S.b
        W = k * np.sin(b_w * th) + D
        Z = np.cos(b_w * th) ** L.zn + L.ez
        dZ = (-L.zn * b_w * (np.cos(b_w * th) ** (L.zn - 1)) * np.sin(b_w * th) / Z) * t1

        two_x = 0 if S.halfx else 1
        Ax = _op1_6th(S.x, S.h_in[2], S.L_in[2], two_x)
        Ar = _op1_6th(S.r, S.h_in[1], S.L_in[1], 0, 1.0 / S.r[b])
        Az = _op1_6th(S.z, S.h_in[0], S.L_in[0], 1, 2.0 * L1, ((b_w * k * np.cos(b_w * th)) ** 2 - 4.0 * W * W) * O2)
        P_ham = SeparableInverse3D(Ax, Ar, Az)
        PA_em = None
        if L.q != 0.0:
            Ax_em = _op1_6th(S.x, S.h_in[2], S.L_in[2], two_x, par=self.sg)
            Az_em = _op1_6th(S.z, S.h_in[0], S.L_in[0], 1, L1 + dZ, None)
            PA_em = SeparableInverse3D(Ax_em, Ar, Az_em)

        near = ((S.x[b] - self.x_shift)[:, None, None] ** 2 + S.r[b][None, :, None] ** 2 + S.z[b][None, None, :] ** 2) < 144.0
        rms = lambda arr: float(np.sqrt(np.mean(arr[..., near] ** 2)))
        Q_target = L.charge()
        tot_psi = np.ones((S.NX - 2 * G_GHOST, S.NR - 2 * G_GHOST, S.NZ - 2 * G_GHOST), dtype=np.float64)
        hist: List[Dict[str, float]] = []

        saved_kd, saved_ko, saved_ke = S.kd, S.ko, S.ke
        for it in range(nit + 1):
            self.phase()
            _, _, X_q, _ = S.diag(u)
            d0, d1 = self.dens_from_X(X_q)
            q_now = float((d0 + d1).sum()) * (1.0 if S.halfx else 0.5)
            scale_c = math.sqrt(Q_target / q_now)
            for i_f in (0, 1):
                u[:, :, I[f"re{i_f}"]] *= scale_c
            self.phase()
            N2 = self.gauge()

            C, _E, X, ADM = S.diag(u)
            Ham_int = ADM[0, b, b, b]
            Mom_int = ADM[1:, b, b, b]
            Gem_int = X[3, b, b, b]
            C_int = C[:, b, b, b]
            Lz_int = X[0, b, b, b]

            S.opt(kd=0.0, ko=0.0, ke=0.0)
            K0 = S.rhs(u)
            dl = 1e-3
            Cp, _, Xp, _ = S.diag(u + dl * K0)
            Cm, _, Xm, _ = S.diag(u - dl * K0)
            S.opt(kd=saved_kd, ko=saved_ko, ke=saved_ke)
            dC = (Cp - Cm) / (2.0 * dl)
            dC0 = dC[0, b, b, b]
            dG_int = ((Xp[0] - Xm[0]) / (2.0 * dl))[b, b, b]

            hist.append({
                "pass": it,
                "charge_rel_err": float(q_now / Q_target - 1.0),
                "rms_C": float(np.sqrt(np.mean((C_int[:, near] ** 2).sum(axis=0)))),
                "rms_ADM_H": rms(Ham_int),
                "rms_ADM_M": float(np.sqrt(np.mean((Mom_int[:, near] ** 2).sum(axis=0)))),
                "rms_Gem": rms(Gem_int),
                "rms_dC0": rms(dC0),
                "rms_dG": rms(dG_int),
                "rms_Lz": rms(Lz_int),
                "max_psi_dev": float(np.abs(tot_psi - 1.0).max()),
            })
            if it == nit:
                break
            f_psi = 1.0 + P_ham.solve(eta[0] * dC0 / N2 / 6.0)
            tot_psi = tot_psi * f_psi
            for name in ("zz", "zr", "zx", "rr", "rx", "xx", "ss"):
                u[b, b, I[name], b] *= f_psi * f_psi
            u[b, b, I["tt"], b] /= (f_psi ** 4)
            if PA_em is not None:
                u[b, b, I["At"], b] += PA_em.solve(eta[1] * dG_int)
        return hist


def _lagrange_weights(nodes: np.ndarray, target: float) -> np.ndarray:
    t = nodes - target
    V = np.vander(t, len(nodes), increasing=True)
    rhs = np.zeros(len(nodes), dtype=np.float64)
    rhs[0] = 1.0
    return np.linalg.solve(V.T, rhs)


def measure_pair(pair: Pair3D) -> Dict[str, float]:
    """Measure midpoint observables on live warp-peak level surface theta = theta_peak:
       - Exact ADM shift-included Noether charges Q_0, Q_1, Q_tot and centroids X_rel, Z_cm
       - Exact observable parity for F_em (0 identically for odd like charges in halfx; symmetric
         6-point stretched-coordinate Lagrange stencil in fullx for ALL observables!)
       - Exact level-following proper clock lapse_level = sqrt(-O2*(g_tt + 2 g_tz zdot + g_zz zdot^2))
         using exact pointwise zdot = -d_t theta / d_z theta!"""
    S, L, u, I = pair.S, pair.L, pair.u, pair.I
    b = slice(G_GHOST, -G_GHOST)
    C, E, X, ADM = S.diag(u)
    if S.halfx:
        sl_x = slice(G_GHOST, G_GHOST + 3)
        extrap_even = lambda arr: float(E3_EXTRAP @ arr @ E3_EXTRAP)
        # For odd function in x (e.g. like-charge F_tx), midpoint x = 0 vanishes identically by reflection!
        extrap_fem = (lambda arr: 0.0) if (pair.sg > 0) else extrap_even
    else:
        # Exact symmetric 6-point Lagrange interpolation in UNIFORM stretched coordinate s_x around s_shift!
        # When x_shift = 0, this selects [-5h/2, -3h/2, -h/2, +h/2, +3h/2, +5h/2], matching E3_EXTRAP identically!
        s_target = S.L_in[2] * math.asinh(pair.x_shift / S.L_in[2]) if S.L_in[2] > 0.0 else pair.x_shift
        sx = pair.s_x_int
        # Find 6 nearest consecutive cells symmetric around s_target
        pos_r = int(np.searchsorted(sx, s_target))
        i0 = max(0, min(len(sx) - 6, pos_r - 3))
        w_x = _lagrange_weights(sx[i0:i0 + 6], s_target)
        sl_x = slice(G_GHOST + i0, G_GHOST + i0 + 6)
        extrap_even = lambda arr: float(w_x @ arr @ E3_EXTRAP)
        extrap_fem = extrap_even

    sl_r = slice(G_GHOST, G_GHOST + 3)
    dth = u[sl_x, sl_r, I["th"]]
    # Pointwise d_z theta on z lines (6th-order in z on interior, using S.z)
    th_full = S.bg[3] + dth
    th_dot = u[sl_x, sl_r, S.NQ + I["th"]]
    # Evaluate d_z theta using 6th-order uniform-s derivative + z1 factor
    sz_all = (np.arange(S.NZ) - G_GHOST + 0.5 - (S.NZ - 2 * G_GHOST) / 2.0) * S.h_in[0]
    z1_all = (1.0 / np.cosh(sz_all / S.L_in[0])) if S.L_in[0] > 0.0 else np.ones(S.NZ)
    dz_th = np.zeros_like(th_full)
    c6 = 1.0 / (60.0 * S.h_in[0])
    dz_th[..., 3:-3] = z1_all[3:-3] * c6 * (
        45.0 * (th_full[..., 4:-2] - th_full[..., 2:-4])
        - 9.0 * (th_full[..., 5:-1] - th_full[..., 1:-5])
        + (th_full[..., 6:] - th_full[..., :-6])
    )

    e_bulk, zs = tide_on_level(S, dth, E[sl_x, sl_r], L.thp, S.z)
    tt, tz, zz, F_em, e_lv, F_em_lv, th_t_lv, th_z_lv = level(
        S, dth,
        [u[sl_x, sl_r, I["tt"]], u[sl_x, sl_r, I["tz"]], u[sl_x, sl_r, I["zz"]],
         X[1, sl_x, sl_r], X[2, sl_x, sl_r], X[4, sl_x, sl_r], th_dot, dz_th],
        L.thp,
    )
    O2s = background(zs, S.k, S.D, S.b)[0]
    g_tt_0 = extrap_even(O2s * tt)
    g_tz_0 = extrap_even(O2s * tz)
    g_zz_0 = extrap_even(O2s * zz)
    zdot_0 = -extrap_even(th_t_lv) / extrap_even(th_z_lv)
    lapse = math.sqrt(max(-g_tt_0, 1e-15))
    ds2_lv = -(g_tt_0 + 2.0 * g_tz_0 * zdot_0 + g_zz_0 * zdot_0 * zdot_0)
    if ds2_lv <= 0.0:
        raise RuntimeError(f"Level-following midpoint worldline became non-timelike: -ds^2/dt^2={ds2_lv}")
    lapse_level = math.sqrt(ds2_lv)

    # Exact shift-included ADM Noether charges per species from C diag_full()
    d0, d1 = pair.dens_from_X(X)
    x_rel_grid = (S.x[b] - pair.x_shift)[:, None, None]
    if S.halfx:
        # In halfx = 1, species 0 sits in x > 0 (and tail of species 1 spills into x > 0);
        # by exact reflection symmetry, Q_0_full = Q_1_full = int_{x>0} (d0 + d1) dV!
        Q_0 = float((d0 + d1).sum())
        Q_1 = Q_0
        Q_tot = Q_0
        X_cm = float(((d0 - d1) * x_rel_grid).sum() / Q_tot)
        Z_cm = float(((d0 + d1) * S.z[b]).sum() / Q_tot)
    else:
        Q_0 = float(d0.sum())
        Q_1 = float(d1.sum())
        Q_tot = 0.5 * (Q_0 + Q_1)
        x0_cm = float((d0 * x_rel_grid).sum() / Q_0)
        x1_cm = float((d1 * x_rel_grid).sum() / Q_1)
        X_cm = 0.5 * (x0_cm - x1_cm)
        Z_cm = float(((d0 + d1) * S.z[b]).sum() / (Q_0 + Q_1))

    near = ((S.x[b] - pair.x_shift)[:, None, None] ** 2 + S.r[b][None, :, None] ** 2 + S.z[b][None, None, :] ** 2) < 144.0
    q_rms = lambda arr: float(np.sqrt(np.mean(arr[near] ** 2)))
    O2_z = S.bg[0][b][None, None, :]
    return {
        "E_bulk": extrap_even(e_bulk),
        "E_level": extrap_even(e_lv),
        "F_em": extrap_fem(F_em),
        "F_em_level": extrap_fem(F_em_lv),
        "lapse": lapse,
        "lapse_level": lapse_level,
        "zdot_level": float(zdot_0),
        "X_rel": X_cm,
        "Z_cm": Z_cm,
        "Q": Q_tot,
        "Q_0": Q_0,
        "Q_1": Q_1,
        "C_rms": float(np.sqrt(np.mean((C[:, b, b, b][:, near] ** 2).sum(axis=0)))),
        "ADM_H_rms": q_rms(ADM[0, b, b, b]),
        "ADM_H_conf_rms": q_rms(ADM[0, b, b, b] * O2_z),
        "ADM_M_rms": float(np.sqrt(np.mean((ADM[1:, b, b, b][:, near] ** 2).sum(axis=0)))),
        "Gauss_rms": q_rms(X[3, b, b, b]),
        "Lorenz_rms": q_rms(X[0, b, b, b]),
        "zs": extrap_even(zs),
    }


def fit_pair_force(
    hist: List[Dict[str, float]],
    prof: Dict[str, Any],
    sg: int,
    a0: float,
    tmin: float = 8.0,
) -> Dict[str, Any]:
    """Fail-closed least-squares fit on saved common tau_level grid + unscaled forward discrepancy."""
    t_arr = np.array([row["t"] for row in hist], dtype=np.float64)
    tau_arr = np.array([row["tau"] for row in hist], dtype=np.float64)
    tau_lv_arr = np.array([row.get("tau_level", row["tau"]) for row in hist], dtype=np.float64)
    E_arr = np.array([row["E_bulk"] for row in hist], dtype=np.float64)
    E_lv_arr = np.array([row["E_level"] for row in hist], dtype=np.float64)
    F_arr = np.array([row["F_em"] for row in hist], dtype=np.float64)
    F_lv_arr = np.array([row.get("F_em_level", row["F_em"]) for row in hist], dtype=np.float64)
    X_arr = np.array([row["X_rel"] for row in hist], dtype=np.float64)
    Q_arr = np.array([row["Q"] for row in hist], dtype=np.float64)
    Q0_arr = np.array([row.get("Q_0", row["Q"]) for row in hist], dtype=np.float64)
    Q1_arr = np.array([row.get("Q_1", row["Q"]) for row in hist], dtype=np.float64)

    law = LawCharged(prof, sg)
    T_end = float(t_arr[-1])
    pred_1pn = law.run(a0, T_end + 1.0, dt=0.05, pn_order=1)
    pred_0pn = law.run(a0, T_end + 1.0, dt=0.05, pn_order=0)

    d2 = 2.0 * a0
    sl = sg * law.lam
    ke_d2 = float(law.Ke(d2)) if prof["q"] != 0.0 else 0.0
    f_pred = 1.0 - sl * ke_d2 / float(law.Kg(d2))
    mask = tau_lv_arr >= tmin
    ip = lambda P_d, key, clk: np.interp(clk, P_d["tau"], P_d[key])

    E_pred_on_grid = ip(pred_1pn, "E", tau_lv_arr)
    E_0pn_on_grid = ip(pred_0pn, "E", tau_lv_arr)
    F_pred_on_grid = ip(pred_1pn, "field", tau_lv_arr)
    for idx_r, row in enumerate(hist):
        row["E_pred"] = float(E_pred_on_grid[idx_r])
        row["E_pred_0pn"] = float(E_0pn_on_grid[idx_r])
        row["F_pred"] = float(F_pred_on_grid[idx_r])

    def resid(p: np.ndarray) -> np.ndarray:
        R_try = law.run(a0, T_end + 1.0, dt=0.25, f=float(p[0]), pn_order=1)
        return E_arr[mask] / (p[1] * ip(R_try, "E", tau_lv_arr)[mask]) - 1.0

    sol = sopt.least_squares(resid, [f_pred, 1.0], x_scale=[1.0, 0.01])
    if not sol.success:
        raise RuntimeError(f"Bulk tide least_squares failed: {sol.message}")
    f_fit, e0_fit = float(sol.x[0]), float(sol.x[1])

    def resid_lv(p: np.ndarray) -> np.ndarray:
        R_try = law.run(a0, T_end + 1.0, dt=0.25, f=float(p[0]), pn_order=1)
        return E_lv_arr[mask] / (p[1] * ip(R_try, "E", tau_lv_arr)[mask]) - 1.0

    sol_lv = sopt.least_squares(resid_lv, [f_pred, 1.0], x_scale=[1.0, 0.01])
    if not sol_lv.success:
        raise RuntimeError(f"Level-pullback tide least_squares failed: {sol_lv.message}")
    f_fit_lv, e0_fit_lv = float(sol_lv.x[0]), float(sol_lv.x[1])

    out: Dict[str, Any] = {
        "q": float(prof["q"]),
        "sign": int(sg),
        "a0": float(a0),
        "d": float(d2),
        "e_over_m": float(law.e / law.m),
        "m": float(law.m),
        "T": T_end,
        "f_fit": f_fit,
        "f_fit_level": f_fit_lv,
        "f_pred": float(f_pred),
        "f_err": float(f_fit - f_pred),
        "E0_fit": e0_fit,
        "E0_fit_level": e0_fit_lv,
        "E_t0_over_pred": float(E_arr[0] / (e0_fit * pred_1pn["E"][0])),
        "E_level_vs_bulk_max_rel": float(np.max(np.abs(E_lv_arr / E_arr - 1.0))),
        "tau_level_vs_coord_max_abs": float(np.max(np.abs(tau_lv_arr - tau_arr))),
        "tide_end_over_start": float(E_arr[-6:].mean() / E_arr[mask][0]),
        "tide_end_over_start_pred": float(E_pred_on_grid[-6:].mean() / E_pred_on_grid[mask][0]),
        "rms_fit": float(np.sqrt(np.mean(sol.fun ** 2))),
        "worst_rel_vs_pred": float(np.max(np.abs(E_arr[mask] / (e0_fit * E_pred_on_grid[mask]) - 1.0))),
        "worst_rel_vs_pred_unscaled": float(np.max(np.abs(E_arr[mask] / E_pred_on_grid[mask] - 1.0))),
        "worst_rel_vs_0pn": float(np.max(np.abs(E_arr[mask] / (e0_fit * E_0pn_on_grid[mask]) - 1.0))),
        "shift_meas": float(X_arr[0] - X_arr[-1]),
        "shift_pred": float(a0 - np.interp(T_end, pred_1pn["t"], pred_1pn["a"])),
        "Q_ratio": float(Q_arr[-1] / Q_arr[0]),
        "Q0_ratio": float(Q0_arr[-1] / Q0_arr[0]),
        "Q1_ratio": float(Q1_arr[-1] / Q1_arr[0]),
        "F_em_max_abs": float(np.max(np.abs(F_arr))),
        "F_em_level_max_abs": float(np.max(np.abs(F_lv_arr))),
        "C_end": float(hist[-1]["C_rms"]),
        "C_max": float(max(r["C_rms"] for r in hist)),
        "ADM_H_end": float(hist[-1]["ADM_H_rms"]),
        "ADM_H_max": float(max(r["ADM_H_rms"] for r in hist)),
        "ADM_M_end": float(hist[-1]["ADM_M_rms"]),
        "ADM_M_max": float(max(r["ADM_M_rms"] for r in hist)),
        "Gauss_end": float(hist[-1]["Gauss_rms"]),
        "Gauss_max": float(max(r["Gauss_rms"] for r in hist)),
        "Lorenz_end": float(hist[-1]["Lorenz_rms"]),
        "Lorenz_max": float(max(r["Lorenz_rms"] for r in hist)),
    }
    if sg < 0 and prof["q"] != 0.0:
        ratio_f = F_arr[mask] / F_pred_on_grid[mask]
        out.update({
            "field_growth": float(F_arr[-6:].mean() / F_arr[mask][0]),
            "field_growth_level": float(F_lv_arr[-6:].mean() / F_lv_arr[mask][0]),
            "field_growth_pred": float(F_pred_on_grid[-6:].mean() / F_pred_on_grid[mask][0]),
            "field_abs_over_pred": float(ratio_f[0]),
            "field_drift": float(ratio_f[-6:].mean() / ratio_f[0]),
            "F_em_level_vs_bulk_max_rel": float(np.max(np.abs(F_lv_arr / F_arr - 1.0))),
        })
    return out
