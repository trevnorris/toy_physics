#!/usr/bin/env python3
"""
Sprint 25 Neutral (S25N / N2):
Live Two-Body 4+1D Generalized Harmonic (GH) Gravitational Infall,
5D 1PN Verification, Explicit 1/r^3 Scaling, Unequal-Mass Sharing,
Gauge & Registry Invariance, MUST-FAIL Controls, & Independent Dust/LTB Cross-Checks.

Physics & Design (zero AST Assert, zero _scratch reads, zero fitted parameters):
  - S25N-G1 (4D Cartesian Compiled Verification & 5D 1PN Derivation):
      1. Unreduced 4D Cartesian exact-SymPy manufactured-tensor check of ALL
         SO(3) hidden first/second derivatives, 5D GH RHS (d_t P_ab, d_t pi_chi),
         GH constraint C_a, and 4+1D ADM Hamiltonian (H) & momentum (M_i)
         constraints — directly exercising BOTH the compiled off/near-axis
         Q-ball C binary (including its production stretched-coordinate
         compute_stencil() chain rule & mixed derivatives at 4th order) AND
         the compiled on-axis (rho = 0) dust C++ binary.
      2. SymPy derivation of the 5D (d = 4 spatial) 1PN EIH Lagrangian
         (L/m = v^2 + u + v^4/4 + 11/2 u v^2 - u^2), initial proper-volume
         energy shift mu' = mu(1 + eps/16) (cross-checked directly against the
         initialized Q-ball energy integral), exact ODE, and harmonic midpoint
         tidal scalar E = -(6 mu'/a^4)(1 - 5/4 mu/a^2 - 2 v^2), giving
         early-time I = 1 + (19/32) eps and S = 1 + (31/32) eps.
  - S25N-G2 (Primary Long-Time Live 4+1D Q-Ball Infall — >12 Light Crossings):
      Two distinct complex scalar Q-balls (mu = 0.04, R = 1, a0 = 4, eps = 0.0025)
      in asymptotically flat 4+1D harmonic-gauge GH gravity (q_T = 1/3, stretched
      causal domain x_max > T + a0). Tests 3-grid convergence (h = 0.20, 0.15,
      0.10) of midpoint tidal invariant A(tau) = sqrt(6 mu / |E|) on proper-time
      windows tau in [20, 98] (plus post-transient window stability across
      tau_0 = 16, 20, 30), GH C_rel, ADM H_rel & M_rel; h -> 0 Richardson match
      to 5D 1PN; deep infall to T = 185 (A: 16.03 -> <6.0, linear fit on
      tau in [20, 150] with late-time constraint convergence h = 0.20 -> 0.15);
      half- vs full-grid symmetry; sub-cell registry shift (0.37 cells);
      outer-boundary padding; log-floor; and constraint-damping insensitivity.
  - S25N-G3 (Mass eps-Scaling, Separation Sweep, Unequal-Mass, Initial-Lapse Gauge):
      Bare-theory qualification: Q-ball preparations fix kappa_5 A_f^2 = mu_f/(3 R_f^2),
      so varying mu_f or R_f scales the canonical logarithmic potential
      V_f(Phi) = (A_f^2/R_f^2) U_hat(|Phi|^2/A_f^2) across normalized lump models
      (unlike G5 dust, which varies density inside one fixed dust action).
      1. 3-mass eps-scaling (mu = 0.02, 0.04, 0.08 at a0 = 4; h = 0.20, 0.15
         h^4-extrapolated) matching (I - 1)/eps and (S - 1)/eps against 5D 1PN.
      2. Explicit separation sweep (a0 = 3.5, 4.0, 5.0 at mu = 0.04, h = 0.15):
         directly measures raw tidal slope power p_A ~ 2.00, direct centroid
         slope power p_cent ~ 2.00, and initial tidal power |E(0)| ~ a0^-4.00
         (jointly confirming 1/r^3 mutual acceleration).
      3. Unequal-mass infall (mu1 = 0.06, R1 = 1.0 vs mu2 = 0.02, R2 = 1.25;
         3:1 mass ratio, 4.7x compactness ratio): checks reciprocal 1:3 shift
         sharing AND expected Newtonian relative-acceleration normalization
         matching mu1 + mu2 (scoped to harmonic-coordinate centroids; constrains
         lambda_1*lambda_2 = 1 for this pair without independently ruling out
         reciprocal composition factors lambda_1 = 1/lambda_2 != 1).
      4. Alternate initial-lapse gauge (alpha(0) = 1, d_t g_0i(0) = -2 d_i ln psi,
         harmonic evolution on the same initial geometry) matching (I, S) within
         grid error and pre-reflection constraint convergence.
  - S25N-G4 (Decisive MUST-FAIL Controls Through Exact Same Compiled Engine):
      Frozen metric (exact static curvature -> |S| < 1e-10), wrong 4D matter
      trace q_T = 1/2 (I ~ sqrt(4/3), S ~ sqrt(3/4), C_rel > 0.10, proving I*S
      must not be gated), unsolved flat-space d_t chi initial data, shared-field
      direct tail attraction (causal across full r <= 25 quadrature ball:
      XI = 30.0 -> x_max = 100.2 > 60 + 25, KO = 0), off-shell 4D
      damping instability (q_d = 1/2 vs 1/3), and fabricated 3+1D 1/r^2 infall
      scored through BOTH trajectory a^2 and 3+1D tidal curvature E_3D ~ -4 G/a^3.
  - S25N-G5 (Independent Compact (1-r^2)_+^6 (C^5) Irrotational Dust Cross-Checks):
      Independent shrinking-domain (zero outer boundary input) 4+1D Einstein-dust
      C++ engine inside one fixed dust action verifying:
      1. Exact finite-time 4+1D LTB spherical collapse (N = 16, 24, 32) across
         5 shells + MUST-FAIL dropping SO(3) angular terms.
      2. Exact finite-size axial geodesic release L''(0) (N = 16, 24, 32, 40),
         sub-cell registry shift (off = 0.37), alternate initial-lapse (alpha=1)
         convergence across N = 24, 32, 40, and weak-limit separation-difference
         power (d = 2.5, 3.0, 4.0 -> acceleration power 3.00, tidal power 4.00).
      3. Two-epoch leading-order local Ricci response Delta R_uu (tau = 0.10 -> 0.20):
         live metric converges toward Delta R_pred in BOTH lapse gauges while
         frozen alpha = psi^-2 metric matches the analytically derived static-slice
         acceleration L''_frozen(0) = 2[psi_z/psi^2] - 4 int(psi_z^2/psi^3) yet
         fails Delta R_uu (< 1e-6).

Explicit scope qualification:
  S25N validates live 4+1D flat-bulk two-body free fall (1/r^3 + 5D 1PN) in our
  local causal GH effective gravity engine with conserved minimal-coupling matter.
  Warped-brane 3+1D 1/r^2 crossover (N3a) and live draining mouths (N3b / E06-2)
  as well as microscopic gravity emergence remain open for subsequent stages.
"""
from __future__ import annotations

import concurrent.futures as cf
import json
import math
import os
import subprocess
import sys
import tempfile
import time
from pathlib import Path

import numpy as np
import scipy.integrate as spi
import scipy.interpolate as spinterp
import sympy as sp

TIER1_DIR = Path(__file__).resolve().parent
RESULTS_DIR = TIER1_DIR / "results"


def _pool_workers() -> int:
    try:
        n_avail = len(os.sched_getaffinity(0))
    except AttributeError:
        n_avail = os.cpu_count() or 1
    return max(1, min(6, n_avail))


def _to_jsonable(obj):
    if isinstance(obj, dict):
        return {str(k): _to_jsonable(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [_to_jsonable(v) for v in obj]
    if isinstance(obj, np.bool_):
        return bool(obj)
    if isinstance(obj, np.integer):
        return int(obj)
    if isinstance(obj, np.floating):
        return float(obj)
    if isinstance(obj, np.ndarray):
        return obj.tolist()
    return obj


# ===========================================================================
# Embedded C Engine A: 4+1D SO(3)-Symmetric Q-Ball GH Solver + Exact ADM Diag
# ===========================================================================
QBALL_C_SRC = r"""
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#ifndef NFLD
#define NFLD 2
#endif
#define NF (14 + 4 * NFLD)
#define NG 3
#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

static int nx, nr, NX, NR, half_grid;
static double h_grid, dt_step, Lc, kap_d, q_damp, q_trace, ko_eps, x_shift_cells;
static double mu_val[2], X0_val[2], RR_val[2], cpl_val[2], log_floor;
static int frozen_g, nosolve_init, flat_g, lapse1_init, seed_pert;
static double *xc, *a1, *a2, *rc, *b1, *b2;

static const int odr[14] = {0,0,1,0,1,0,0, 0,0,1,0,1,0,0};
static const int odx[14] = {0,1,0,0,1,0,0, 0,1,0,0,1,0,0};
static const int IA[7]   = {0,0,0,1,1,2,3};
static const int IB[7]   = {0,1,2,1,2,2,3};

#define ID(i, j) (((long)(i) * NR + (j)) * NF)

static inline double U_hat(double s) {
  double e = log_floor;
  return -((s + e) * log(s + e) - (s + e)) + (e * log(e) - e);
}
static inline double dU_hat(double s) {
  return -log(s + log_floor);
}

static void fill_ghosts(double *u) {
  for (int i = 0; i < NX; i++) {
    for (int j = 0; j < NG; j++) {
      double *dst = u + ID(i, NG - 1 - j);
      const double *src = u + ID(i, NG + j);
      for (int k = 0; k < NF; k++) {
        dst[k] = (k < 14 && odr[k]) ? -src[k] : src[k];
      }
    }
  }
  if (half_grid) {
    for (int i = 0; i < NG; i++) {
      for (int j = 0; j < NR; j++) {
        double *dst = u + ID(NG - 1 - i, j);
        const double *src = u + ID(NG + i, j);
        for (int k = 0; k < NF; k++) {
          if (k < 14) {
            dst[k] = odx[k] ? -src[k] : src[k];
          } else if (NFLD == 2) {
            dst[k] = (k < 18) ? src[k + 4] : src[k - 4];
          } else {
            dst[k] = src[k];
          }
        }
      }
    }
  }
}

static inline void compute_stencil(
    const double *u, int i, int j,
    double *fx, double *fr, double *fxx, double *fxr, double *frr, double *dis) {
  const long sx = (long)NR * NF;
  const int sr = NF;
  const double c1 = 1.0 / (12.0 * h_grid);
  const double c2 = 1.0 / (12.0 * h_grid * h_grid);
  const double A1 = a1[i], A2 = a2[i], B1 = b1[j], B2 = b2[j];
  const double kd = ko_eps / (64.0 * h_grid);
  for (int k = 0; k < NF; k++) {
    double c   = u[k];
    double xp  = u[k + sx],     xm  = u[k - sx];
    double xp2 = u[k + 2 * sx], xm2 = u[k - 2 * sx];
    double rp  = u[k + sr],     rm  = u[k - sr];
    double rp2 = u[k + 2 * sr], rm2 = u[k - 2 * sr];
    double dx = (8.0 * (xp - xm) - (xp2 - xm2)) * c1;
    double dr = (8.0 * (rp - rm) - (rp2 - rm2)) * c1;
    fx[k]  = A1 * dx;
    fr[k]  = B1 * dr;
    fxx[k] = A1 * A1 * (16.0 * (xp + xm) - (xp2 + xm2) - 30.0 * c) * c2 + A2 * dx;
    frr[k] = B1 * B1 * (16.0 * (rp + rm) - (rp2 + rm2) - 30.0 * c) * c2 + B2 * dr;
    fxr[k] = A1 * B1 * c1 * c1 * (
        64.0 * (u[k + sx + sr] - u[k + sx - sr] - u[k - sx + sr] + u[k - sx - sr])
        - 8.0 * (u[k + sx + 2 * sr] - u[k + sx - 2 * sr] - u[k - sx + 2 * sr] + u[k - sx - 2 * sr]
                 + u[k + 2 * sx + sr] - u[k + 2 * sx - sr] - u[k - 2 * sx + sr] + u[k - 2 * sx - sr])
        + (u[k + 2 * sx + 2 * sr] - u[k + 2 * sx - 2 * sr] - u[k - 2 * sx + 2 * sr] + u[k - 2 * sx - 2 * sr]));
    if (dis) {
      dis[k] = kd * (
          u[k + 3 * sx] + u[k - 3 * sx] - 6.0 * (xp2 + xm2) + 15.0 * (xp + xm) - 20.0 * c
          + u[k + 3 * sr] + u[k - 3 * sr] - 6.0 * (rp2 + rm2) + 15.0 * (rp + rm) - 20.0 * c);
    }
  }
}

/* Exact 5D GH point algebra exploiting exact block structure (0,1,2) x (3) x (4) */
static void gh_point(
    const double *u, const double *fx, const double *fr,
    const double *fxx, const double *fxr, const double *frr,
    double rho, double *out, double *Cout, double *tid_out) {
  double g[5][5];
  double I[5][5];
  double d[5][5][5];
  memset(g, 0, sizeof(g));
  memset(I, 0, sizeof(I));
  memset(d, 0, sizeof(d));
  for (int k = 0; k < 7; k++) {
    int a = IA[k], b = IB[k];
    g[a][b] = g[b][a] = u[k];
    d[0][a][b] = d[0][b][a] = u[7 + k];
    d[1][a][b] = d[1][b][a] = fx[k];
    d[2][a][b] = d[2][b][a] = fr[k];
  }
  g[4][4] = g[3][3];
  for (int c = 0; c < 3; c++) d[c][4][4] = d[c][3][3];
  double ir = 1.0 / rho;
  double Bdiff = (u[5] - u[6]) * ir;
  for (int m = 3; m < 5; m++) {
    d[m][2][m] = d[m][m][2] = Bdiff;
    d[m][0][m] = d[m][m][0] = u[2] * ir;
    d[m][1][m] = d[m][m][1] = u[4] * ir;
  }
  {
    double a0 = g[0][0], b0 = g[0][1], c0 = g[0][2];
    double e0 = g[1][1], f0 = g[1][2], i0 = g[2][2];
    double A = e0 * i0 - f0 * f0;
    double Bb = c0 * f0 - b0 * i0;
    double Cc = b0 * f0 - c0 * e0;
    double idet = 1.0 / (a0 * A + b0 * Bb + c0 * Cc);
    I[0][0] = A * idet;
    I[0][1] = I[1][0] = Bb * idet;
    I[0][2] = I[2][0] = Cc * idet;
    I[1][1] = (a0 * i0 - c0 * c0) * idet;
    I[1][2] = I[2][1] = (b0 * c0 - a0 * f0) * idet;
    I[2][2] = (a0 * e0 - b0 * b0) * idet;
    I[3][3] = I[4][4] = 1.0 / g[3][3];
  }

  /* Christoffel first kind Gm[a][b][c] = Gamma_{a b c} = 0.5*(d_b g_ac + d_c g_ab - d_a g_bc) */
  double Gm[5][5][5];
  double C[5] = {0.0, 0.0, 0.0, 0.0, 0.0};
  for (int a = 0; a < 5; a++) {
    for (int b = 0; b < 5; b++) {
      for (int c = 0; c < 5; c++) {
        Gm[a][b][c] = 0.5 * (d[b][a][c] + d[c][a][b] - d[a][b][c]);
      }
    }
  }
  for (int a = 0; a < 3; a++) {
    double s = 0.0;
    for (int b = 0; b < 3; b++)
      for (int c = 0; c < 3; c++)
        s += I[b][c] * Gm[a][b][c];
    s += 2.0 * I[3][3] * Gm[a][3][3];
    C[a] = s;
  }

  /* Exploiting block structure: I[c][d] nonzero only for (c,d)<3 or c=d=3 or c=d=4.
     Compute q2[k] = I^{cd} I^{ef} (d_e g_{ca} d_f g_{db} - Gm_{ace} Gm_{bdf}) */
  double q2[7];
  double I33 = I[3][3], I33sq = I33 * I33;
  /* Precompute 3x3 raised arrays dU3[a][d][f] = sum_{c,e<3} I[d][c] I[f][e] d[e][c][a]
     and GU3[a][d][f] = sum_{c,e<3} I[d][c] I[f][e] Gm[a][c][e] for a=0,1,2 */
  double dU3[3][3][3], GU3[3][3][3];
  for (int a = 0; a < 3; a++) {
    double t1[3][3], t2[3][3];
    for (int c = 0; c < 3; c++) {
      for (int f = 0; f < 3; f++) {
        double s1 = 0.0, s2 = 0.0;
        for (int e = 0; e < 3; e++) {
          s1 += I[f][e] * d[e][c][a];
          s2 += I[f][e] * Gm[a][c][e];
        }
        t1[c][f] = s1;
        t2[c][f] = s2;
      }
    }
    for (int dd = 0; dd < 3; dd++) {
      for (int f = 0; f < 3; f++) {
        double s1 = 0.0, s2 = 0.0;
        for (int c = 0; c < 3; c++) {
          s1 += I[dd][c] * t1[c][f];
          s2 += I[dd][c] * t2[c][f];
        }
        dU3[a][dd][f] = s1;
        GU3[a][dd][f] = s2;
      }
    }
  }
  for (int k = 0; k < 6; k++) {
    int a = IA[k], b = IB[k];
    double s = 0.0;
    /* (c,d)<3, (e,f)<3 */
    for (int dd = 0; dd < 3; dd++)
      for (int f = 0; f < 3; f++)
        s += dU3[a][dd][f] * d[f][dd][b] - GU3[a][dd][f] * Gm[b][dd][f];
    /* (c=d=m in {3,4}), (e,f)<3: factor 2 for m=3,4 since symmetric */
    double s_m3 = 0.0;
    for (int e = 0; e < 3; e++) {
      for (int f = 0; f < 3; f++) {
        s_m3 += I[e][f] * (d[e][3][a] * d[f][3][b] - Gm[a][3][e] * Gm[b][3][f]);
      }
    }
    /* (c,d)<3, (e=f=m in {3,4}): factor 2 for m=3,4 */
    double s_e3 = 0.0;
    for (int c = 0; c < 3; c++) {
      for (int dd = 0; dd < 3; dd++) {
        s_e3 += I[c][dd] * (d[3][c][a] * d[3][dd][b] - Gm[a][c][3] * Gm[b][dd][3]);
      }
    }
    /* (c=d in {3,4}), (e=f in {3,4}): 4 combinations, by symmetry m=3,4:
       only m=e=3 and m=e=4 have nonzero d[3][3][a] or Gm[a][3][3]! Wait: check m=3, e=4:
       d[4][3][a] = 0 for a<3, Gm[a][3][4] = 0 for a<3! So only m=e=3 and m=e=4 (factor 2) */
    double s_33 = d[3][3][a] * d[3][3][b] - Gm[a][3][3] * Gm[b][3][3];
    q2[k] = s + 2.0 * I33 * (s_m3 + s_e3) + 2.0 * I33sq * s_33;
  }
  {
    /* k = 6: a = b = 3 */
    double s_0 = 0.0;
    for (int c = 0; c < 3; c++)
      for (int dd = 0; dd < 3; dd++)
        for (int e = 0; e < 3; e++)
          for (int f = 0; f < 3; f++)
            s_0 += I[c][dd] * I[e][f] * (d[e][c][3] * d[f][dd][3] - Gm[3][c][e] * Gm[3][dd][f]);
    /* Wait: d[e][c][3] = 0 for c,e<3, Gm[3][c][e] = 0 for c,e<3! So s_0 = 0 identically! */
    (void)s_0;
    /* c=d=m in {3,4}, (e,f)<3: only m=3 nonzero (d[e][4][3]=0, Gm[3][4][e]=0) */
    double s_m = 0.0;
    for (int e = 0; e < 3; e++)
      for (int f = 0; f < 3; f++)
        s_m += I[e][f] * (d[e][3][3] * d[f][3][3] - Gm[3][3][e] * Gm[3][3][f]);
    /* (c,d)<3, e=f=m in {3,4}: only m=3 nonzero */
    double s_e = 0.0;
    for (int c = 0; c < 3; c++)
      for (int dd = 0; dd < 3; dd++)
        s_e += I[c][dd] * (d[3][c][3] * d[3][dd][3] - Gm[3][c][3] * Gm[3][dd][3]);
    /* m,n in {3,4}: d[n][m][3]=0 and Gm[3][m][n]=0 identically! */
    q2[6] = I33 * (s_m + s_e);
  }

  double N = 1.0 / sqrt(-I[0][0]);
  double nC = -N * (I[0][0] * C[0] + I[1][0] * C[1] + I[2][0] * C[2]);
  double Cu[3];
  for (int a = 0; a < 3; a++) {
    Cu[a] = I[a][0] * C[0] + I[a][1] * C[1] + I[a][2] * C[2];
  }

  /* Matter source S_ab = kappa_5 (T_ab - q_trace g_ab T) */
  double S[7] = {0, 0, 0, 0, 0, 0, 0};
  for (int f = 0; f < NFLD; f++) {
    const double *cv = u + 14 + 4 * f;
    const double *cx = fx + 14 + 4 * f;
    const double *cr = fr + 14 + 4 * f;
    double Dmat[3][2] = {{cv[2], cv[3]}, {cx[0], cx[1]}, {cr[0], cr[1]}};
    double sv = cv[0] * cv[0] + cv[1] * cv[1];
    double iR2 = 1.0 / (RR_val[f] * RR_val[f]);
    double Uv = U_hat(sv) * iR2;
    double kin = 0.0;
    if (fabs(q_trace - 1.0 / 3.0) > 1e-15) {
      for (int p = 0; p < 3; p++)
        for (int q = 0; q < 3; q++)
          kin += I[p][q] * (Dmat[p][0] * Dmat[q][0] + Dmat[p][1] * Dmat[q][1]);
    }
    for (int k = 0; k < 7; k++) {
      int a = IA[k], b = IB[k];
      double t = (a < 3 && b < 3) ? 2.0 * (Dmat[a][0] * Dmat[b][0] + Dmat[a][1] * Dmat[b][1]) : 0.0;
      double val = t + 2.0 * q_trace * u[k] * Uv;
      if (fabs(q_trace - 1.0 / 3.0) > 1e-15) {
        val += u[k] * (3.0 * q_trace - 1.0) * (kin + Uv);
      }
      S[k] += cpl_val[f] * val;
    }
  }

  for (int k = 0; k < 7; k++) {
    int a = IA[k], b = IB[k];
    double na = (a == 0) ? -N : 0.0;
    double nb = (b == 0) ? -N : 0.0;
    double R = 2.0 * q2[k] - 2.0 * S[k] + kap_d * (na * C[b] + nb * C[a] - 2.0 * q_damp * u[k] * nC);
    double cart = 2.0 * ir * fr[k];
    if (k == 2 || k == 4) cart -= 2.0 * ir * ir * u[k];
    if (k == 5) cart -= 4.0 * ir * Bdiff;
    if (k == 6) cart += 2.0 * ir * Bdiff;
    out[k] = (R - 2.0 * (I[0][1] * fx[7 + k] + I[0][2] * fr[7 + k])
              - I[1][1] * fxx[k] - 2.0 * I[1][2] * fxr[k] - I[2][2] * frr[k]
              - I33 * cart) / I[0][0];
  }
  for (int f = 0; f < NFLD; f++) {
    double sv = u[14 + 4 * f] * u[14 + 4 * f] + u[15 + 4 * f] * u[15 + 4 * f];
    double dUv = dU_hat(sv) / (RR_val[f] * RR_val[f]);
    for (int m = 0; m < 2; m++) {
      int k = 14 + 4 * f + m;
      out[7 + 2 * f + m] = (
          dUv * u[k] + Cu[0] * u[k + 2] + Cu[1] * fx[k] + Cu[2] * fr[k]
          - 2.0 * (I[0][1] * fx[k + 2] + I[0][2] * fr[k + 2])
          - I[1][1] * fxx[k] - 2.0 * I[1][2] * fxr[k] - I[2][2] * frr[k]
          - I33 * 2.0 * ir * fr[k]) / I[0][0];
    }
  }
  if (Cout) {
    Cout[0] = C[0]; Cout[1] = C[1]; Cout[2] = C[2];
  }
  if (tid_out) {
    double d2g11 = frozen_g ? 0.0 : out[3];
    double r = 0.5 * (2.0 * fx[7 + 1] - d2g11 - fxx[0]);
    for (int e = 0; e < 3; e++)
      for (int f = 0; f < 3; f++)
        r += I[e][f] * (Gm[e][1][0] * Gm[f][0][1] - Gm[e][1][1] * Gm[f][0][0]);
    *tid_out = r / (g[0][1] * g[0][1] - g[0][0] * g[1][1]);
  }
}

/* Exact 4+1D ADM Hamiltonian H and Momentum M_x, M_rho at (x, rho, 0, 0) */
static void adm_constraints_point(
    const double *u, const double *fx, const double *fr,
    const double *fxx, const double *fxr, const double *frr,
    double rho, double *H_out, double *Mx_out, double *Mr_out,
    double *rho_src_out, double *mom_src_out) {
  /* Spatial indices 0=x, 1=rho, 2=s1, 3=s2 corresponding to 5D indices 1,2,3,4 */
  double gam[4][4], gami[4][4];
  double dg[4][4][4];       /* dg[m][i][j] = d_m gamma_{ij} */
  double ddg[4][4][4][4];   /* ddg[m][n][i][j] = d_m d_n gamma_{ij} */
  double Psp[4][4], dPsp[4][4][4]; /* P_{ij} and d_m P_{ij} */
  double beta[4], dbeta[4][4], ddbeta[4][4][4]; /* beta_i = g_{0i} */
  memset(gam, 0, sizeof(gam));
  memset(gami, 0, sizeof(gami));
  memset(dg, 0, sizeof(dg));
  memset(ddg, 0, sizeof(ddg));
  memset(Psp, 0, sizeof(Psp));
  memset(dPsp, 0, sizeof(dPsp));
  memset(beta, 0, sizeof(beta));
  memset(dbeta, 0, sizeof(dbeta));
  memset(ddbeta, 0, sizeof(ddbeta));

  double ir = 1.0 / rho;
  double ir2 = ir * ir;

  /* Fill gamma, d_0=x, d_1=rho derivs */
  gam[0][0] = u[3]; gam[0][1] = gam[1][0] = u[4]; gam[1][1] = u[5]; gam[2][2] = gam[3][3] = u[6];
  double det2 = gam[0][0] * gam[1][1] - gam[0][1] * gam[0][1];
  gami[0][0] = gam[1][1] / det2;
  gami[0][1] = gami[1][0] = -gam[0][1] / det2;
  gami[1][1] = gam[0][0] / det2;
  gami[2][2] = gami[3][3] = 1.0 / gam[2][2];

  /* d_0 (x) and d_1 (rho) of gamma */
  dg[0][0][0] = fx[3]; dg[0][0][1] = dg[0][1][0] = fx[4]; dg[0][1][1] = fx[5]; dg[0][2][2] = dg[0][3][3] = fx[6];
  dg[1][0][0] = fr[3]; dg[1][0][1] = dg[1][1][0] = fr[4]; dg[1][1][1] = fr[5]; dg[1][2][2] = dg[1][3][3] = fr[6];
  /* Hidden first derivs of gamma: d_s gamma_{0 s} = gamma_{01}/rho, d_s gamma_{1 s} = (gamma_{11}-gamma_{22})/rho */
  double Bdiff = (u[5] - u[6]) * ir;
  for (int s = 2; s < 4; s++) {
    dg[s][0][s] = dg[s][s][0] = u[4] * ir;
    dg[s][1][s] = dg[s][s][1] = Bdiff;
  }

  /* Second derivs of gamma: (0,0), (0,1)=(1,0), (1,1) */
  ddg[0][0][0][0] = fxx[3]; ddg[0][0][0][1] = ddg[0][0][1][0] = fxx[4]; ddg[0][0][1][1] = fxx[5]; ddg[0][0][2][2] = ddg[0][0][3][3] = fxx[6];
  ddg[0][1][0][0] = ddg[1][0][0][0] = fxr[3];
  ddg[0][1][0][1] = ddg[0][1][1][0] = ddg[1][0][0][1] = ddg[1][0][1][0] = fxr[4];
  ddg[0][1][1][1] = ddg[1][0][1][1] = fxr[5];
  ddg[0][1][2][2] = ddg[1][0][2][2] = ddg[0][1][3][3] = ddg[1][0][3][3] = fxr[6];
  ddg[1][1][0][0] = frr[3]; ddg[1][1][0][1] = ddg[1][1][1][0] = frr[4]; ddg[1][1][1][1] = frr[5]; ddg[1][1][2][2] = ddg[1][1][3][3] = frr[6];
  /* Hidden second derivs of gamma */
  double Y_t = (u[5] - u[6]) * ir2;
  for (int s = 2; s < 4; s++) {
    int sp = (s == 2) ? 3 : 2;
    /* d_0 d_s */
    ddg[0][s][0][s] = ddg[0][s][s][0] = ddg[s][0][0][s] = ddg[s][0][s][0] = fx[4] * ir;
    ddg[0][s][1][s] = ddg[0][s][s][1] = ddg[s][0][1][s] = ddg[s][0][s][1] = (fx[5] - fx[6]) * ir;
    /* d_1 d_s */
    double d1s_0s = fr[4] * ir - u[4] * ir2;
    double d1s_1s = (fr[5] - fr[6]) * ir - Y_t;
    ddg[1][s][0][s] = ddg[1][s][s][0] = ddg[s][1][0][s] = ddg[s][1][s][0] = d1s_0s;
    ddg[1][s][1][s] = ddg[1][s][s][1] = ddg[s][1][1][s] = ddg[s][1][s][1] = d1s_1s;
    /* d_s d_s */
    ddg[s][s][0][0] = fr[3] * ir;
    ddg[s][s][0][1] = ddg[s][s][1][0] = fr[4] * ir - u[4] * ir2;
    ddg[s][s][1][1] = fr[5] * ir - 2.0 * Y_t;
    ddg[s][s][s][s] = fr[6] * ir + 2.0 * Y_t;
    ddg[s][s][sp][sp] = fr[6] * ir;
  }
  /* d_2 d_3 gamma_{23} = Y_t */
  ddg[2][3][2][3] = ddg[2][3][3][2] = ddg[3][2][2][3] = ddg[3][2][3][2] = Y_t;

  /* Spatial Christoffel symbols Gam4[k][i][j] and Gam4_low[l][i][j] */
  double Gam4l[4][4][4], Gam4[4][4][4];
  for (int l = 0; l < 4; l++)
    for (int i = 0; i < 4; i++)
      for (int j = 0; j < 4; j++)
        Gam4l[l][i][j] = 0.5 * (dg[i][l][j] + dg[j][l][i] - dg[l][i][j]);
  for (int k = 0; k < 4; k++)
    for (int i = 0; i < 4; i++)
      for (int j = 0; j < 4; j++) {
        double s = 0.0;
        for (int l = 0; l < 4; l++) s += gami[k][l] * Gam4l[l][i][j];
        Gam4[k][i][j] = s;
      }

  /* 4D Spatial Ricci scalar R4 = gami^{ik} gami^{jl} R^{(4)}_{ijkl} */
  double R4 = 0.0;
  for (int i = 0; i < 4; i++) {
    for (int j = 0; j < 4; j++) {
      for (int k = 0; k < 4; k++) {
        if (gami[i][k] == 0.0) continue;
        for (int l = 0; l < 4; l++) {
          if (gami[j][l] == 0.0) continue;
          double Rijkl = 0.5 * (ddg[j][k][i][l] + ddg[i][l][j][k] - ddg[j][l][i][k] - ddg[i][k][j][l]);
          for (int m = 0; m < 4; m++) {
            Rijkl += Gam4l[m][i][l] * Gam4[m][j][k] - Gam4l[m][i][k] * Gam4[m][j][l];
          }
          R4 += gami[i][k] * gami[j][l] * Rijkl;
        }
      }
    }
  }

  /* Shift beta_i = g_{0i}, its 1st & 2nd spatial derivs, and P_{ij} = d_t gamma_{ij} + its 1st spatial derivs */
  beta[0] = u[1]; beta[1] = u[2];
  dbeta[0][0] = fx[1]; dbeta[0][1] = fx[2];
  dbeta[1][0] = fr[1]; dbeta[1][1] = fr[2];
  for (int s = 2; s < 4; s++) dbeta[s][s] = u[2] * ir;

  ddbeta[0][0][0] = fxx[1]; ddbeta[0][0][1] = fxx[2];
  ddbeta[0][1][0] = ddbeta[1][0][0] = fxr[1];
  ddbeta[0][1][1] = ddbeta[1][0][1] = fxr[2];
  ddbeta[1][1][0] = frr[1]; ddbeta[1][1][1] = frr[2];
  for (int s = 2; s < 4; s++) {
    ddbeta[0][s][s] = ddbeta[s][0][s] = fx[2] * ir;
    ddbeta[1][s][s] = ddbeta[s][1][s] = fr[2] * ir - u[2] * ir2;
    ddbeta[s][s][0] = fr[1] * ir;
    ddbeta[s][s][1] = fr[2] * ir - u[2] * ir2;
  }

  Psp[0][0] = u[10]; Psp[0][1] = Psp[1][0] = u[11]; Psp[1][1] = u[12]; Psp[2][2] = Psp[3][3] = u[13];
  dPsp[0][0][0] = fx[10]; dPsp[0][0][1] = dPsp[0][1][0] = fx[11]; dPsp[0][1][1] = fx[12]; dPsp[0][2][2] = dPsp[0][3][3] = fx[13];
  dPsp[1][0][0] = fr[10]; dPsp[1][0][1] = dPsp[1][1][0] = fr[11]; dPsp[1][1][1] = fr[12]; dPsp[1][2][2] = dPsp[1][3][3] = fr[13];
  double PBdiff = (u[12] - u[13]) * ir;
  for (int s = 2; s < 4; s++) {
    dPsp[s][0][s] = dPsp[s][s][0] = u[11] * ir;
    dPsp[s][1][s] = dPsp[s][s][1] = PBdiff;
  }

  /* Lapse alpha and its spatial gradient d_m alpha */
  double beta_up[4] = {0, 0, 0, 0};
  for (int i = 0; i < 4; i++)
    for (int j = 0; j < 4; j++)
      beta_up[i] += gami[i][j] * beta[j];
  double b2 = 0.0;
  for (int i = 0; i < 4; i++) b2 += beta[i] * beta_up[i];
  double alp2 = -u[0] + b2;
  double alp = sqrt(alp2);
  double dg00[4] = {fx[0], fr[0], 0.0, 0.0};
  double dalp[4] = {0, 0, 0, 0};
  for (int m = 0; m < 4; m++) {
    double db2 = 0.0;
    for (int i = 0; i < 4; i++) {
      db2 += 2.0 * beta_up[i] * dbeta[m][i];
      for (int j = 0; j < 4; j++) db2 -= beta_up[i] * beta_up[j] * dg[m][i][j];
    }
    dalp[m] = (-dg00[m] + db2) / (2.0 * alp);
  }

  /* Extrinsic curvature K_{ij} = -(1/(2 alpha))*(P_{ij} - d_i beta_j - d_j beta_i + 2 Gam4^k_{ij} beta_k) */
  double Klow[4][4], Kup[4][4];
  for (int i = 0; i < 4; i++) {
    for (int j = 0; j < 4; j++) {
      double gb = 0.0;
      for (int k = 0; k < 4; k++) gb += Gam4[k][i][j] * beta[k];
      Klow[i][j] = -0.5 / alp * (Psp[i][j] - dbeta[i][j] - dbeta[j][i] + 2.0 * gb);
    }
  }
  double trK = 0.0;
  for (int i = 0; i < 4; i++) {
    for (int j = 0; j < 4; j++) {
      double s = 0.0;
      for (int k = 0; k < 4; k++) s += gami[i][k] * Klow[k][j];
      Kup[i][j] = s;
    }
    trK += Kup[i][i];
  }
  double K2 = 0.0;
  for (int i = 0; i < 4; i++)
    for (int j = 0; j < 4; j++)
      K2 += Kup[i][j] * Kup[j][i];

  /* Derivative d_m Gam4^k_{ij} = gami^{kl} (d_m Gam4l_{lij} - dg_{m l r} Gam4^r_{ij}) */
  double dGam4[4][4][4][4];
  for (int m = 0; m < 4; m++) {
    for (int i = 0; i < 4; i++) {
      for (int j = 0; j < 4; j++) {
        double tmp[4];
        for (int l = 0; l < 4; l++) {
          double dmGl = 0.5 * (ddg[m][i][l][j] + ddg[m][j][l][i] - ddg[m][l][i][j]);
          double sub = 0.0;
          for (int r = 0; r < 4; r++) sub += dg[m][l][r] * Gam4[r][i][j];
          tmp[l] = dmGl - sub;
        }
        for (int k = 0; k < 4; k++) {
          double s = 0.0;
          for (int l = 0; l < 4; l++) s += gami[k][l] * tmp[l];
          dGam4[m][k][i][j] = s;
        }
      }
    }
  }

  /* d_m K_{ij} */
  double dKlow[4][4][4];
  for (int m = 0; m < 4; m++) {
    for (int i = 0; i < 4; i++) {
      for (int j = 0; j < 4; j++) {
        double dgb = 0.0;
        for (int k = 0; k < 4; k++) {
          dgb += dGam4[m][k][i][j] * beta[k] + Gam4[k][i][j] * dbeta[m][k];
        }
        double num = dPsp[m][i][j] - ddbeta[m][i][j] - ddbeta[m][j][i] + 2.0 * dgb;
        dKlow[m][i][j] = (-dalp[m] / alp) * Klow[i][j] - (0.5 / alp) * num;
      }
    }
  }

  /* Covariant derivative D_m K_{ij} and Momentum constraint M_i = gami^{mj}(D_m K_{ji} - D_i K_{mj}) */
  double Mvec[4] = {0, 0, 0, 0};
  for (int i = 0; i < 4; i++) {
    double s = 0.0;
    for (int m = 0; m < 4; m++) {
      for (int j = 0; j < 4; j++) {
        if (gami[m][j] == 0.0) continue;
        double DmKji = dKlow[m][j][i];
        double DiKmj = dKlow[i][m][j];
        for (int r = 0; r < 4; r++) {
          DmKji -= Gam4[r][m][j] * Klow[r][i] + Gam4[r][m][i] * Klow[j][r];
          DiKmj -= Gam4[r][i][m] * Klow[r][j] + Gam4[r][i][j] * Klow[m][r];
        }
        s += gami[m][j] * (DmKji - DiKmj);
      }
    }
    Mvec[i] = s;
  }

  /* ADM matter energy density kappa_5 rho_ADM and momentum density kappa_5 j_i = -kappa_5 T_{ni} */
  /* Since cpl_val[f] = 8 pi G A_f^2 = mu_f / (3 R_f^2) and chi is scaled by A_f,
     kappa_5 rho_ADM = sum_f cpl_val[f] * (|n^a d_a chi_f|^2 + gamma^{ij} d_i chi_f^* d_j chi_f + U_f)
     kappa_5 j_i     = -2 sum_f cpl_val[f] * Re( (n^a d_a chi_f)^* d_i chi_f )
     where n^a = (1/alpha, -beta^i/alpha). */
  double k5_rho = 0.0;
  double k5_j[2] = {0.0, 0.0};
  for (int f = 0; f < NFLD; f++) {
    const double *cv = u + 14 + 4 * f;
    const double *cx = fx + 14 + 4 * f;
    const double *cr = fr + 14 + 4 * f;
    double sv = cv[0] * cv[0] + cv[1] * cv[1];
    double Uv = U_hat(sv) / (RR_val[f] * RR_val[f]);
    double kin = 0.0, grad2 = 0.0, jx = 0.0, jr = 0.0;
    for (int m = 0; m < 2; m++) {
      double dx = cx[m], dr = cr[m];
      double nd = (cv[2 + m] - beta_up[0] * dx - beta_up[1] * dr) / alp;
      kin += nd * nd;
      grad2 += gami[0][0] * dx * dx + 2.0 * gami[0][1] * dx * dr + gami[1][1] * dr * dr;
      jx += -2.0 * nd * dx;
      jr += -2.0 * nd * dr;
    }
    k5_rho += cpl_val[f] * (kin + grad2 + Uv);
    k5_j[0] += cpl_val[f] * jx;
    k5_j[1] += cpl_val[f] * jr;
  }

  *H_out = R4 + trK * trK - K2 - 2.0 * k5_rho;
  *Mx_out = Mvec[0] - k5_j[0];
  *Mr_out = Mvec[1] - k5_j[1];
  *rho_src_out = 2.0 * k5_rho;
  *mom_src_out = hypot(k5_j[0], k5_j[1]);
}

static void eval_rhs(double *u, double *K) {
  fill_ghosts(u);
  for (int i = NG; i < NX - NG; i++) {
    for (int j = NG; j < NR - NG; j++) {
      const double *p = u + ID(i, j);
      double *o = K + ID(i, j);
      double fx[NF], fr[NF], fxx[NF], fxr[NF], frr[NF], dis[NF], out[7 + 2 * NFLD];
      compute_stencil(p, i, j, fx, fr, fxx, fxr, frr, dis);
      gh_point(p, fx, fr, fxx, fxr, frr, rc[j], out, NULL, NULL);
      for (int k = 0; k < 7; k++) {
        o[k]     = frozen_g ? 0.0 : (p[7 + k] + dis[k]);
        o[7 + k] = frozen_g ? 0.0 : (out[k]   + dis[7 + k]);
      }
      for (int f = 0; f < NFLD; f++) {
        for (int m = 0; m < 2; m++) {
          int k = 14 + 4 * f + m;
          o[k]     = p[k + 2] + dis[k];
          o[k + 2] = out[7 + 2 * f + m] + dis[k + 2];
        }
      }
    }
  }
}

static double psi_single(int f, double r2) {
  double R2 = RR_val[f] * RR_val[f];
  double s = r2 / R2;
  double e = exp(-s);
  double term1 = (s < 1e-8) ? (1.0 - 0.5 * s + s * s / 6.0) / R2 : (-expm1(-s) / r2);
  return mu_val[f] * (0.25 * term1 - e / (18.0 * R2));
}
static double dpsi_dr2_single(int f, double r2) {
  double R2 = RR_val[f] * RR_val[f];
  double s = r2 / R2;
  double e = exp(-s);
  double term1 = (s < 1e-3)
      ? (-0.5 + s / 3.0 - s * s / 8.0 + s * s * s / 30.0) / (R2 * R2)
      : ((e * s + expm1(-s)) / (r2 * r2));
  return mu_val[f] * (0.25 * term1 + e / (18.0 * R2 * R2));
}

static void init_fields(double *u) {
  for (int i = 0; i < NX; i++) {
    for (int j = 0; j < NR; j++) {
      double *p = u + ID(i, j);
      double x = xc[i], r = rc[j];
      memset(p, 0, NF * sizeof(double));
      double psi = 1.0, px = 0.0, pr = 0.0;
      if (!flat_g && !seed_pert) {
        for (int l = 0; l < 2; l++) {
          int gidx = half_grid ? 0 : ((NFLD == 2 && l == 1) ? 1 : 0);
          double w = (l && !half_grid && NFLD == 1 && mu_val[0] > 0.0) ? (mu_val[1] / mu_val[0]) : 1.0;
          double y = x - X0_val[l];
          double r2 = y * y + r * r;
          psi += w * psi_single(gidx, r2);
          double q = 2.0 * w * dpsi_dr2_single(gidx, r2);
          px += q * y;
          pr += q * r;
        }
      }
      p[0] = -pow(psi, -4.0);
      p[3] = p[5] = p[6] = psi * psi;
      double al = 1.0 / (psi * psi);
      if (lapse1_init && !flat_g && !seed_pert) {
        al = 1.0;
        p[0] = -1.0;
        p[8] = -2.0 * px / psi;
        p[9] = -2.0 * pr / psi;
      }
      if (seed_pert) {
        /* Off-shell long-wave constraint-violating vacuum seed for q_d = 1/3 vs 1/2 test */
        double r2 = x * x + r * r;
        p[7] = 1e-4 * exp(-r2 / 25.0);
        continue;
      }
      for (int f = 0; f < NFLD; f++) {
        double chi = 0.0, gx = 0.0, gr = 0.0;
        double R2 = RR_val[f] * RR_val[f];
        for (int l = 0; l < 2; l++) {
          if (NFLD == 2 && l != f) continue;
          double y = x - X0_val[l];
          double e = exp(-(y * y + r * r) / (2.0 * R2));
          chi += e;
          gx -= (y / R2) * e;
          gr -= (r / R2) * e;
        }
        double s = chi * chi;
        double g2 = gx * gx + gr * gr;
        double Uv = U_hat(s) / R2;
        double rf = 4.0 / R2 * s + g2 + Uv;
        double pi2 = nosolve_init ? (4.0 / R2 * s) : (rf * pow(psi, -3.0) - g2 / (psi * psi) - Uv);
        p[14 + 4 * f] = chi;
        p[17 + 4 * f] = al * sqrt(pi2 > 0.0 ? pi2 : 0.0);
      }
    }
  }
}

static inline double even0(double f1, double f2, double f3) {
  return (150.0 * f1 - 25.0 * f2 + 3.0 * f3) / 128.0;
}

static inline double lagrange4_at0(const double *xs, const double *ys) {
  double val = 0.0;
  for (int a = 0; a < 4; a++) {
    double L = 1.0;
    for (int b = 0; b < 4; b++) {
      if (b != a) L *= (0.0 - xs[b]) / (xs[a] - xs[b]);
    }
    val += ys[a] * L;
  }
  return val;
}

static void record_diag(double *u, double t, double *tau, double dt_since, double *aprev, int do_adm, FILE *fo) {
  fill_ghosts(u);
  double Ec = 0.0, ac = 0.0;
  if (!half_grid && fabs(x_shift_cells) > 1e-12) {
    int ic = NG + 1;
    while (ic < NX - NG - 3 && xc[ic + 1] <= 0.0) ic++;
    double xs4[4], E4[4], al4[4];
    for (int a = 0; a < 4; a++) {
      int ii = ic - 1 + a;
      xs4[a] = xc[ii];
      double e3[3], l3[3];
      for (int b = 0; b < 3; b++) {
        int jj = NG + b;
        double fx[NF], fr[NF], fxx[NF], fxr[NF], frr[NF], out[7 + 2 * NFLD];
        const double *p = u + ID(ii, jj);
        compute_stencil(p, ii, jj, fx, fr, fxx, fxr, frr, NULL);
        gh_point(p, fx, fr, fxx, fxr, frr, rc[jj], out, NULL, &e3[b]);
        l3[b] = sqrt(-p[0]);
      }
      E4[a] = even0(e3[0], e3[1], e3[2]);
      al4[a] = even0(l3[0], l3[1], l3[2]);
    }
    Ec = lagrange4_at0(xs4, E4);
    ac = lagrange4_at0(xs4, al4);
  } else {
    double E_arr[3], al_arr[3];
    int i0 = half_grid ? NG : (NX / 2);
    for (int a = 0; a < 3; a++) {
      double e3[3], l3[3];
      for (int b = 0; b < 3; b++) {
        int ii = i0 + a, jj = NG + b;
        double fx[NF], fr[NF], fxx[NF], fxr[NF], frr[NF], out[7 + 2 * NFLD];
        const double *p = u + ID(ii, jj);
        compute_stencil(p, ii, jj, fx, fr, fxx, fxr, frr, NULL);
        gh_point(p, fx, fr, fxx, fxr, frr, rc[jj], out, NULL, &e3[b]);
        l3[b] = sqrt(-p[0]);
      }
      E_arr[a] = even0(e3[0], e3[1], e3[2]);
      al_arr[a] = even0(l3[0], l3[1], l3[2]);
    }
    Ec = even0(E_arr[0], E_arr[1], E_arr[2]);
    ac = even0(al_arr[0], al_arr[1], al_arr[2]);
  }
  if (*aprev >= 0.0) *tau += 0.5 * (*aprev + ac) * dt_since;
  *aprev = ac;

  double M[2] = {0, 0}, Xc[2] = {0, 0};
  double c2 = 0.0, d2 = 0.0;
  double h2 = 0.0, m2 = 0.0, rsrc2 = 0.0, msrc2 = 0.0;
  for (int i = NG; i < NX - NG; i++) {
    for (int j = NG; j < NR - NG; j++) {
      const double *p = u + ID(i, j);
      double r = hypot(xc[i], rc[j]);
      if (r > 25.0) continue;
      double fx[NF], fr[NF], fxx[NF], fxr[NF], frr[NF], out[7 + 2 * NFLD], C[3];
      compute_stencil(p, i, j, fx, fr, fxx, fxr, frr, NULL);
      gh_point(p, fx, fr, fxx, fxr, frr, rc[j], out, C, NULL);
      double w = 4.0 * M_PI * rc[j] * rc[j] * h_grid * h_grid / (a1[i] * b1[j]);
      c2 += w * (C[0] * C[0] + C[1] * C[1] + C[2] * C[2]);
      for (int k = 0; k < 7; k++) {
        d2 += w * (fx[k] * fx[k] + fr[k] * fr[k]) * (k == 6 ? 2.0 : 1.0);
      }
      if (do_adm) {
        double Hv, Mxv, Mrv, rsv, msv;
        adm_constraints_point(p, fx, fr, fxx, fxr, frr, rc[j], &Hv, &Mxv, &Mrv, &rsv, &msv);
        h2 += w * Hv * Hv;
        m2 += w * (Mxv * Mxv + Mrv * Mrv);
        rsrc2 += w * rsv * rsv;
        msrc2 += w * msv * msv;
      }
      double gg = p[3] * p[5] - p[4] * p[4];
      double sg = sqrt(gg) * p[6];
      double bx = (p[5] * p[1] - p[4] * p[2]) / gg;
      double br = (p[3] * p[2] - p[4] * p[1]) / gg;
      double N2 = -(p[0] - (p[1] * bx + p[2] * br));
      for (int f = 0; f < NFLD; f++) {
        const double *cv = p + 14 + 4 * f;
        double kin = 0.0, gd = 0.0;
        for (int m = 0; m < 2; m++) {
          double dx = fx[14 + 4 * f + m], dr = fr[14 + 4 * f + m];
          double nd = cv[2 + m] - bx * dx - br * dr;
          kin += nd * nd / N2;
          gd += (p[5] * dx * dx - 2.0 * p[4] * dx * dr + p[3] * dr * dr) / gg;
        }
        double ev = kin + gd + U_hat(cv[0] * cv[0] + cv[1] * cv[1]) / (RR_val[f] * RR_val[f]);
        if (half_grid || NFLD == 2) {
          M[f] += w * sg * ev;
          Xc[f] += w * sg * ev * xc[i];
        } else {
          int q = (xc[i] > 0.0) ? 0 : 1;
          M[q] += w * sg * ev;
          Xc[q] += w * sg * ev * xc[i];
        }
      }
    }
  }
  double C_rel = sqrt(c2 / (d2 + 1e-300));
  double C_l2  = sqrt(c2);
  double H_rel = do_adm ? sqrt(h2 / (rsrc2 + 1e-300)) : -1.0;
  double M_rel = do_adm ? sqrt(m2 / (rsrc2 + 1e-300)) : -1.0;
  fprintf(fo, "%.6f %.10f %.15e %.12f %.12f %.12f %.10e %.10e %.8e %.8e %.8e %.8e\n",
          t, *tau, Ec, ac,
          (M[0] > 0.0) ? (Xc[0] / M[0]) : 0.0,
          (M[1] > 0.0) ? (Xc[1] / M[1]) : 0.0,
          M[0], M[1], C_rel, H_rel, M_rel, C_l2);
}

/* Single-point diagnostic mode for unreduced 4D Cartesian verification in S25N-G1 */
static int run_point_check(const char *infile) {
  FILE *fi = fopen(infile, "r");
  if (!fi) return 2;
  double u[NF], fx[NF], fr[NF], fxx[NF], fxr[NF], frr[NF];
  double rho;
  if (fscanf(fi, "%lf %lf %lf %lf %lf %lf %lf",
             &rho, &kap_d, &q_damp, &q_trace, &RR_val[0], &RR_val[1], &log_floor) != 7) return 3;
  if (fscanf(fi, "%lf %lf", &cpl_val[0], &cpl_val[1]) != 2) return 4;
  for (int k = 0; k < NF; k++) if (fscanf(fi, "%lf", &u[k]) != 1) return 5;
  for (int k = 0; k < NF; k++) if (fscanf(fi, "%lf", &fx[k]) != 1) return 6;
  for (int k = 0; k < NF; k++) if (fscanf(fi, "%lf", &fr[k]) != 1) return 7;
  for (int k = 0; k < NF; k++) if (fscanf(fi, "%lf", &fxx[k]) != 1) return 8;
  for (int k = 0; k < NF; k++) if (fscanf(fi, "%lf", &fxr[k]) != 1) return 9;
  for (int k = 0; k < NF; k++) if (fscanf(fi, "%lf", &frr[k]) != 1) return 10;
  fclose(fi);
  double out[7 + 2 * NFLD], C[3], tid, Hv, Mxv, Mrv, rsv, msv;
  gh_point(u, fx, fr, fxx, fxr, frr, rho, out, C, &tid);
  adm_constraints_point(u, fx, fr, fxx, fxr, frr, rho, &Hv, &Mxv, &Mrv, &rsv, &msv);
  for (int k = 0; k < 7 + 2 * NFLD; k++) printf("%.17g ", out[k]);
  printf("%.17g %.17g %.17g %.17g %.17g %.17g %.17g\n", C[0], C[1], C[2], tid, Hv, Mxv, Mrv);
  return 0;
}

/* Production stretched-grid stencil + point + ADM check on a 7x7 patch around (xi0, eta0) */
static int run_stencil_check(const char *infile) {
  FILE *fi = fopen(infile, "r");
  if (!fi) return 2;
  double xi0, eta0;
  if (fscanf(fi, "%lf %lf %lf %lf %lf %lf %lf %lf %lf %lf",
             &xi0, &eta0, &h_grid, &Lc, &kap_d, &q_damp, &q_trace,
             &RR_val[0], &RR_val[1], &log_floor) != 10) return 3;
  if (fscanf(fi, "%lf %lf", &cpl_val[0], &cpl_val[1]) != 2) return 4;
  ko_eps = 0.0; frozen_g = 0;
  NX = 7; NR = 7;
  xc = (double *)malloc(7 * sizeof(double));
  a1 = (double *)malloc(7 * sizeof(double));
  a2 = (double *)malloc(7 * sizeof(double));
  rc = (double *)malloc(7 * sizeof(double));
  b1 = (double *)malloc(7 * sizeof(double));
  b2 = (double *)malloc(7 * sizeof(double));
  for (int m = 0; m < 7; m++) {
    double zx = xi0 + (m - 3) * h_grid;
    double cx = cosh(zx / Lc), sx = sinh(zx / Lc);
    xc[m] = Lc * sx; a1[m] = 1.0 / cx; a2[m] = -sx / (Lc * cx * cx * cx);
    double zr = eta0 + (m - 3) * h_grid;
    double cr = cosh(zr / Lc), sr = sinh(zr / Lc);
    rc[m] = Lc * sr; b1[m] = 1.0 / cr; b2[m] = -sr / (Lc * cr * cr * cr);
  }
  double *u = (double *)malloc((size_t)49 * NF * sizeof(double));
  for (int i = 0; i < 7; i++) {
    for (int j = 0; j < 7; j++) {
      double *p = u + ID(i, j);
      for (int k = 0; k < NF; k++) {
        if (fscanf(fi, "%lf", &p[k]) != 1) { fclose(fi); return 5; }
      }
    }
  }
  fclose(fi);
  const double *pc = u + ID(3, 3);
  double fx[NF], fr[NF], fxx[NF], fxr[NF], frr[NF], out[7 + 2 * NFLD], C[3], tid, Hv, Mxv, Mrv, rsv, msv;
  compute_stencil(pc, 3, 3, fx, fr, fxx, fxr, frr, NULL);
  gh_point(pc, fx, fr, fxx, fxr, frr, rc[3], out, C, &tid);
  adm_constraints_point(pc, fx, fr, fxx, fxr, frr, rc[3], &Hv, &Mxv, &Mrv, &rsv, &msv);
  for (int k = 0; k < 7 + 2 * NFLD; k++) printf("%.17g ", out[k]);
  printf("%.17g %.17g %.17g %.17g %.17g %.17g %.17g\n", C[0], C[1], C[2], tid, Hv, Mxv, Mrv);
  free(u); free(xc); free(a1); free(a2); free(rc); free(b1); free(b2);
  return 0;
}

int main(int argc, char **argv) {
  if (argc == 3 && strcmp(argv[1], "--point-check") == 0) {
    return run_point_check(argv[2]);
  }
  if (argc == 3 && strcmp(argv[1], "--stencil-check") == 0) {
    return run_stencil_check(argv[2]);
  }
  if (argc < 10) return 1;
  FILE *fo = fopen(argv[1], "w");
  if (!fo) return 2;
  h_grid = atof(argv[2]);
  double T_end = atof(argv[3]);
  mu_val[0] = atof(argv[4]); X0_val[0] = atof(argv[5]); RR_val[0] = atof(argv[6]);
  mu_val[1] = atof(argv[7]); X0_val[1] = atof(argv[8]); RR_val[1] = atof(argv[9]);

#define GETEV(nm, df) (getenv(nm) ? atof(getenv(nm)) : (df))
  half_grid    = (int)GETEV("HALF", 1);
  x_shift_cells = half_grid ? 0.0 : GETEV("XSHIFT", 0.0);
  Lc           = GETEV("LC", 10.0);
  double XI    = GETEV("XI", 31.0);
  kap_d        = GETEV("KAP", 0.0);
  q_damp       = GETEV("QD", 1.0 / 3.0);
  q_trace      = GETEV("QT", 1.0 / 3.0);
  ko_eps       = GETEV("KO", 0.1);
  log_floor    = GETEV("LOGFLOOR", 1e-12);
  frozen_g     = (int)GETEV("FROZEN", 0);
  nosolve_init = (int)GETEV("NOSOLVE", 0);
  flat_g       = (int)GETEV("FLATG", 0);
  lapse1_init  = (int)GETEV("LAPSE1", 0);
  seed_pert    = (int)GETEV("SEEDPERT", 0);
  double cfl   = GETEV("CFL", 0.4);
  double ev    = GETEV("EVERY", 0.25);
  int adm_ev   = (int)GETEV("ADMEV", 8);

  for (int f = 0; f < 2; f++) cpl_val[f] = mu_val[f] / (3.0 * RR_val[f] * RR_val[f]);
  nr = (int)llround(XI / h_grid);
  nx = half_grid ? nr : 2 * nr;
  NX = nx + 2 * NG;
  NR = nr + 2 * NG;
  xc = (double *)malloc((size_t)NX * sizeof(double));
  a1 = (double *)malloc((size_t)NX * sizeof(double));
  a2 = (double *)malloc((size_t)NX * sizeof(double));
  rc = (double *)malloc((size_t)NR * sizeof(double));
  b1 = (double *)malloc((size_t)NR * sizeof(double));
  b2 = (double *)malloc((size_t)NR * sizeof(double));
  for (int i = 0; i < NX; i++) {
    double z = (i - NG + 0.5 - (half_grid ? 0 : nr) + x_shift_cells) * h_grid;
    double ch = cosh(z / Lc), sh = sinh(z / Lc);
    xc[i] = Lc * sh; a1[i] = 1.0 / ch; a2[i] = -sh / (Lc * ch * ch * ch);
  }
  for (int j = 0; j < NR; j++) {
    double z = (j - NG + 0.5) * h_grid;
    double ch = cosh(z / Lc), sh = sinh(z / Lc);
    rc[j] = Lc * sh; b1[j] = 1.0 / ch; b2[j] = -sh / (Lc * ch * ch * ch);
  }

  size_t ntot = (size_t)NX * (size_t)NR * (size_t)NF;
  double *u  = (double *)malloc(ntot * sizeof(double));
  double *u0 = (double *)malloc(ntot * sizeof(double));
  double *K  = (double *)calloc(ntot, sizeof(double));
  double *ac = (double *)malloc(ntot * sizeof(double));
  init_fields(u);

  dt_step = cfl * h_grid;
  long ns = (long)ceil(T_end / dt_step - 1e-9);
  int nd = (int)llround(ev / dt_step);
  if (nd < 1) nd = 1;
  double tau = 0.0, aprev = -1.0;
  fprintf(fo, "# h=%g nx=%d nr=%d edge=%.2f dt=%g mu=%g,%g x0=%g,%g R=%g,%g kap=%g qd=%g qt=%g half=%d nfld=%d\n",
          h_grid, nx, nr, xc[NX - 1], dt_step, mu_val[0], mu_val[1], X0_val[0], X0_val[1],
          RR_val[0], RR_val[1], kap_d, q_damp, q_trace, half_grid, NFLD);

  int diag_count = 0;
  long last_diag_it = 0;
  static const double wa[4] = {0.5, 0.5, 1.0, 0.0};
  static const double wb[4] = {1.0 / 6.0, 1.0 / 3.0, 1.0 / 3.0, 1.0 / 6.0};
  for (long it = 0;; it++) {
    if (it % nd == 0 || it == ns) {
      int do_adm = (diag_count % adm_ev == 0) || (it == 0) || (it == ns);
      record_diag(u, it * dt_step, &tau, (it == 0 ? 0.0 : (it - last_diag_it) * dt_step), &aprev, do_adm, fo);
      last_diag_it = it;
      diag_count++;
      if (!isfinite(u[ID(NX / 2, NG + 2)])) {
        fprintf(fo, "# nan\n");
        break;
      }
    }
    if (it >= ns) break;
    memcpy(u0, u, ntot * sizeof(double));
    memset(ac, 0, ntot * sizeof(double));
    for (int st = 0; st < 4; st++) {
      eval_rhs(u, K);
      for (size_t q = 0; q < ntot; q++) {
        ac[q] += wb[st] * K[q];
        u[q] = u0[q] + dt_step * (st < 3 ? wa[st] * K[q] : ac[q]);
      }
    }
  }
  fclose(fo);
  free(u); free(u0); free(K); free(ac);
  free(xc); free(a1); free(a2); free(rc); free(b1); free(b2);
  return 0;
}
"""


# ===========================================================================
# Embedded C++ Engine B: Shrinking-Domain 4+1D Compact (1-r^2)_+^6 (C^5) Dust GH Solver
# ===========================================================================
DUST_CPP_SRC = r"""
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>

using namespace std;

static constexpr int B1[7] = {0, 0, 0, 1, 1, 2, 3};
static constexpr int B2[7] = {0, 1, 2, 1, 2, 2, 3};
static constexpr int CLK = 14, LBL = 15, MA = 16, MB = 17, NFD = 18;

struct Cell {
  double a[NFD];
  double &operator[](int k) { return a[k]; }
  const double &operator[](int k) const { return a[k]; }
};
struct AuxF {
  double v[2], W, det, rate;
};
using Mat5 = double[5][5];

static int nr_d, nz_d;
static double h_d, dt_d, alpha_pow, qd_d, kd_d, qt_d;
static int freeze_d, drop_ang;

static inline int at_d(int i, int j) { return nr_d * (i + nz_d) + j; }

static inline Cell d1_d(const Cell *w, int st) {
  Cell x;
  for (int k = 0; k < NFD; k++) {
    x[k] = (8.0 * (w[st][k] - w[-st][k]) + w[-2 * st][k] - w[2 * st][k]) / (12.0 * h_d);
  }
  return x;
}
static inline double d2_d(const Cell *w, int st, int k) {
  return (16.0 * (w[st][k] + w[-st][k] - 2.0 * w[0][k])
          - (w[-2 * st][k] + w[2 * st][k] - 2.0 * w[0][k])) / (12.0 * h_d * h_d);
}
static inline double grad_k(const Cell *w, int st, int k) {
  return (8.0 * (w[st][k] - w[-st][k]) + w[-2 * st][k] - w[2 * st][k]) / (12.0 * h_d);
}
static inline void fill_sym(const Cell &w, int off, Mat5 m) {
  for (int l = 0; l < 7; l++) m[B1[l]][B2[l]] = m[B2[l]][B1[l]] = w[l + off];
  m[4][4] = m[3][3];
}
static inline void inv_metric(const Cell &w, Mat5 G) {
  double a = w[0], b = w[1], c = w[2], d = w[3], e = w[4], f = w[5], v = w[6];
  double det = a * (d * f - e * e) - b * (b * f - c * e) + c * (b * e - c * d);
  G[0][0] = (d * f - e * e) / det;
  G[0][1] = G[1][0] = (c * e - b * f) / det;
  G[0][2] = G[2][0] = (b * e - c * d) / det;
  G[1][1] = (a * f - c * c) / det;
  G[1][2] = G[2][1] = (b * c - a * e) / det;
  G[2][2] = (a * d - b * b) / det;
  G[3][3] = G[4][4] = 1.0 / v;
}
static inline void mirror_axis(vector<Cell> &u, int iz) {
  for (int i = -iz; i <= iz; i++) {
    for (int j = 1; j <= 2; j++) {
      Cell &p = u[at_d(i, -j)];
      p = u[at_d(i, j)];
      p[2] = -p[2]; p[4] = -p[4]; p[9] = -p[9]; p[11] = -p[11];
    }
  }
}
static inline AuxF fluid_state(const Cell &w, double pz, double pr) {
  double det2 = w[3] * w[5] - w[4] * w[4];
  double uz = (w[5] * pz - w[4] * pr) / det2;
  double ur = (w[3] * pr - w[4] * pz) / det2;
  double bz = (w[5] * w[1] - w[4] * w[2]) / det2;
  double br = (w[3] * w[2] - w[4] * w[1]) / det2;
  double alp = sqrt(-w[0] + bz * w[1] + br * w[2]);
  double W = sqrt(1.0 + uz * pz + ur * pr);
  return {{-bz - alp * uz / W, -br - alp * ur / W}, W, sqrt(det2) * w[6], bz * pz + br * pr + alp * W};
}
static inline double div_flux(const Cell *w, const AuxF *ay, int k, int j) {
  double tot = 0.0;
  for (int a = 0; a < 2; a++) {
    int st = (a == 0) ? nr_d : 1;
    auto f = [&](int m) { return w[m * st][k] * ay[m * st].v[a]; };
    double g = (8.0 * (f(1) - f(-1)) + f(-2) - f(2)) / (12.0 * h_d);
    tot += g;
    if (a == 1 && !drop_ang) {
      tot += (j == 0) ? (2.0 * g) : (2.0 * f(0) / (j * h_d));
    }
  }
  return tot;
}

static void eval_rates(vector<Cell> &u, vector<Cell> &rhs, vector<AuxF> &aux, int iz, int ir, double &Cmax) {
  mirror_axis(u, iz + 2);
  for (int i = -iz - 2; i <= iz + 2; i++) {
    for (int j = 0; j <= ir + 2; j++) {
      int p = at_d(i, j);
      const Cell *w = &u[p];
      aux[p] = fluid_state(*w, grad_k(w, nr_d, CLK), grad_k(w, 1, CLK));
      if (j == 1 || j == 2) {
        aux[at_d(i, -j)] = aux[p];
        aux[at_d(i, -j)].v[1] *= -1.0;
      }
    }
  }
  for (int i = -iz; i <= iz; i++) {
    for (int j = 0; j <= ir; j++) {
      int p = at_d(i, j);
      const Cell *w = &u[p];
      const Cell &s = *w;
      Cell &y = rhs[p];
      const AuxF &a = aux[p];
      Cell dz = d1_d(w, nr_d), dr = d1_d(w, 1);
      y[CLK] = a.rate;
      y[LBL] = -a.v[0] * dz[LBL] - a.v[1] * dr[LBL];
      y[MA]  = -div_flux(w, &a, MA, j);
      y[MB]  = -div_flux(w, &a, MB, j);
      if (freeze_d) {
        for (int q = 0; q < 14; q++) y[q] = 0.0;
        continue;
      }
      Mat5 g = {}, G = {}, dg[5] = {}, L[5] = {}, X[5] = {}, Y[5] = {};
      fill_sym(s, 0, g);
      inv_metric(s, G);
      fill_sym(s, 7, dg[0]);
      fill_sym(dz, 0, dg[1]);
      fill_sym(dr, 0, dg[2]);
      double r = j * h_d;
      if (!drop_ang) {
        for (int m = 3; m <= 4; m++) {
          for (int b = 0; b < 2; b++) {
            dg[m][m][b] = dg[m][b][m] = (j ? s[2 + 2 * b] / r : dr[2 + 2 * b]);
          }
          dg[m][m][2] = dg[m][2][m] = (j ? (s[5] - s[6]) / r : 0.0);
        }
      }
      double C[5] = {};
      double U[5] = {-a.rate, -dz[CLK], -dr[CLK], 0.0, 0.0};
      double Nv[5] = {-1.0 / sqrt(-G[0][0]), 0.0, 0.0, 0.0, 0.0};
      double rho = (s[MA] + s[MB]) / (a.W * a.det);
      for (int l = 0; l < 5; l++)
        for (int m = 0; m < 5; m++)
          for (int q = 0; q < 5; q++) {
            L[l][m][q] = 0.5 * (dg[m][l][q] + dg[q][l][m] - dg[l][m][q]);
            C[l] += G[m][q] * L[l][m][q];
          }
      for (int l = 0; l < 5; l++)
        for (int m = 0; m < 5; m++) if (G[l][m] != 0.0)
          for (int d = 0; d < 5; d++)
            for (int e = 0; e < 5; e++) if (G[d][e] != 0.0) {
              double b = G[l][m] * G[d][e];
              for (int q = 0; q < 5; q++) {
                X[l][d][q] += b * dg[m][e][q];
                Y[q][d][l] += b * L[q][e][m];
              }
            }
      double nc = 0.0;
      for (int l = 0; l < 5; l++) {
        nc += Nv[0] * G[0][l] * C[l];
        Cmax = max(Cmax, fabs(C[l]));
      }
      for (int q = 0; q < 7; q++) {
        int l = B1[q], m = B2[q];
        y[q] = s[q + 7];
        double S = 0.5 * kd_d * (Nv[l] * C[m] + Nv[m] * C[l] - 2.0 * qd_d * g[l][m] * nc)
                   - rho * (U[l] * U[m] + qt_d * g[l][m]);
        for (int d = 0; d < 5; d++)
          for (int f = 0; f < 5; f++) {
            S += 0.5 * (X[f][d][l] * dg[f][d][m] + X[f][d][m] * dg[f][d][l]) - Y[l][d][f] * L[m][d][f];
          }
        double cross = 0.0;
        if (G[1][2] != 0.0) {
          cross = (8.0 * (grad_k(w + nr_d, 1, q) - grad_k(w - nr_d, 1, q))
                   + grad_k(w - 2 * nr_d, 1, q) - grad_k(w + 2 * nr_d, 1, q)) / (12.0 * h_d);
        }
        double rr = d2_d(w, 1, q);
        double lap = G[1][1] * d2_d(w, nr_d, q) + G[2][2] * rr
                     + 2.0 * (G[0][1] * dz[7 + q] + G[0][2] * dr[7 + q] + G[1][2] * cross);
        double extra = 0.0;
        if (!drop_ang) {
          if (j) {
            extra = 2.0 * dr[q] / r;
            if (q == 2 || q == 4) extra -= 2.0 * s[q] / (r * r);
            if (q == 5) extra -= 4.0 * (s[5] - s[6]) / (r * r);
            if (q == 6) extra += 2.0 * (s[5] - s[6]) / (r * r);
          } else {
            extra = (q == 5 ? 2.0 * d2_d(w, 1, 6) : (q == 6 ? d2_d(w, 1, 5) + rr : 2.0 * rr));
          }
        }
        y[q + 7] = (2.0 * S - lap - G[3][3] * extra) / G[0][0];
      }
      if (j == 0) {
        y[2] = y[4] = y[9] = y[11] = 0.0;
        y[6] = y[5];
        y[13] = y[12];
      }
    }
  }
}

static int run_dust_axis_check(const char *infile) {
  FILE *fi = fopen(infile, "r");
  if (!fi) return 2;
  int iz_in, ir_in;
  if (fscanf(fi, "%d %d %lf %lf %lf %lf", &iz_in, &ir_in, &h_d, &kd_d, &qd_d, &qt_d) != 6) return 3;
  freeze_d = 0; drop_ang = 0;
  nz_d = iz_in + 3; nr_d = ir_in + 9;
  vector<Cell> u((size_t)(2 * nz_d + 1) * nr_d);
  vector<Cell> rhs(u.size());
  vector<AuxF> aux(u.size());
  for (int i = -iz_in; i <= iz_in; i++) {
    for (int j = 0; j <= ir_in; j++) {
      Cell &s = u[at_d(i, j)];
      for (int q = 0; q < NFD; q++) {
        if (fscanf(fi, "%lf", &s[q]) != 1) { fclose(fi); return 4; }
      }
    }
  }
  fclose(fi);
  double Cmax = 0.0;
  eval_rates(u, rhs, aux, 0, 0, Cmax);
  const Cell &y0 = rhs[at_d(0, 0)];
  for (int q = 0; q < 14; q++) printf("%.17g%c", y0[q], (q == 13 ? '\n' : ' '));
  return 0;
}

int main(int argc, char **argv) {
  if (argc == 3 && strcmp(argv[1], "--axis-check") == 0) {
    return run_dust_axis_check(argv[2]);
  }
  if (argc != 14) return 1;
  const char *out_bin = argv[1];
  int res = atoi(argv[2]);
  h_d = 1.0 / res;
  double T_end = atof(argv[3]);
  double sep = atof(argv[4]);
  double wA = atof(argv[5]), wB = atof(argv[6]);
  alpha_pow = atof(argv[7]);
  qt_d = atof(argv[8]);
  freeze_d = atoi(argv[9]);
  double off = h_d * atof(argv[10]);
  double cfl = atof(argv[11]);
  kd_d = atof(argv[12]);
  drop_ang = atoi(argv[13]);
  qd_d = 1.0 / 3.0;

  int nt = (int)ceil(T_end / (cfl * h_d));
  dt_d = T_end / nt;
  int zfin = (int)ceil((sep * 0.5 + 1.4) / h_d) + 1;
  int rfin = (int)ceil(1.4 / h_d);
  int reach = 16;
  int iz = zfin + reach * nt + 4;
  int ir = rfin + reach * nt + 4;
  nz_d = iz + 3;
  nr_d = ir + 9;

  vector<Cell> u((size_t)(2 * nz_d + 1) * nr_d);
  vector<Cell> w(u.size()), k(u.size()), sum(u.size());
  vector<AuxF> aux(u.size());
  double cent[2] = {off - sep * 0.5, off + sep * 0.5};
  double cw[2] = {wA, wB};

  for (int i = -iz; i <= iz; i++) {
    for (int j = 0; j <= ir; j++) {
      Cell &s = u[at_d(i, j)];
      for (int q = 0; q < NFD; q++) s[q] = 0.0;
      double psi = 1.0, pz = 0.0, pr = 0.0, rho[2] = {0.0, 0.0};
      for (int l = 0; l < 2; l++) {
        double z = i * h_d - cent[l], r = j * h_d;
        double x = z * z + r * r, b = max(0.0, 1.0 - x);
        psi += cw[l] * (x > 1e-8 ? (1.0 - pow(b, 8)) / x : (8.0 - 28.0 * x + 56.0 * x * x));
        double dd = cw[l] * (x > 1e-6 ? (8.0 * x * pow(b, 7) - 1.0 + pow(b, 8)) / (x * x)
                                      : (-28.0 + 112.0 * x - 210.0 * x * x));
        pz += 2.0 * z * dd;
        pr += 2.0 * r * dd;
        rho[l] = 672.0 * cw[l] * pow(b, 6);
      }
      double alp = pow(psi, -alpha_pow);
      s[0] = -alp * alp;
      s[3] = s[5] = s[6] = psi * psi;
      s[8] = (alpha_pow - 2.0) * alp * alp * pz / psi;
      s[9] = (alpha_pow - 2.0) * alp * alp * pr / psi;
      s[CLK] = 0.0;
      s[LBL] = i * h_d;
      s[MA] = rho[0] * psi;
      s[MB] = rho[1] * psi;
    }
  }

  FILE *fb = fopen(out_bin, "wb");
  if (!fb) return 2;
  double Cmax_all = 0.0;
  for (int t = 0; t <= nt; t++) {
    mirror_axis(u, iz);
    for (int i = -zfin; i <= zfin; i++) {
      for (int j = 0; j <= 2; j++) {
        const Cell &s = u[at_d(i, j)];
        if (!isfinite(s[0])) { fclose(fb); return 3; }
        fwrite(s.a, sizeof(double), NFD, fb);
      }
    }
    if (t == nt) break;
    double ch = 0.0;
    for (int st = 0; st < 4; st++) {
      auto &src = (st == 0) ? u : w;
      iz -= reach / 4;
      ir -= reach / 4;
      eval_rates(src, k, aux, iz, ir, ch);
      for (int i = -iz; i <= iz; i++) {
        for (int j = 0; j <= ir; j++) {
          int p = at_d(i, j);
          for (int b = 0; b < NFD; b++) {
            if (st == 0) sum[p][b] = k[p][b];
            else sum[p][b] += (st == 3 ? 1.0 : 2.0) * k[p][b];
            if (st != 3) w[p][b] = u[p][b] + (st < 2 ? 0.5 : 1.0) * dt_d * k[p][b];
            else u[p][b] += dt_d * sum[p][b] / 6.0;
          }
        }
      }
    }
    Cmax_all = max(Cmax_all, ch);
  }
  fclose(fb);
  printf("%.17g\n", Cmax_all);
  return 0;
}
"""


# ===========================================================================
# Helpers: Build Embedded C/C++ Binaries in Temp Dir (Zero Repo/Scratch I/O)
# ===========================================================================
def build_engines(tmp_dir: Path) -> dict[str, Path]:
    bins: dict[str, Path] = {}
    qball_src = tmp_dir / "s25n_qball.c"
    qball_src.write_text(QBALL_C_SRC)
    for nfld in (2, 1):
        out_bin = tmp_dir / f"s25n_qball_f{nfld}"
        res = subprocess.run(
            ["gcc", "-O3", "-march=native", f"-DNFLD={nfld}", str(qball_src), "-lm", "-o", str(out_bin)],
            capture_output=True,
            text=True,
            check=False,
        )
        if res.returncode != 0:
            raise RuntimeError(f"gcc failed for NFLD={nfld}: {res.stderr}")
        bins[f"qball_f{nfld}"] = out_bin

    dust_src = tmp_dir / "s25n_dust.cpp"
    dust_src.write_text(DUST_CPP_SRC)
    dust_bin = tmp_dir / "s25n_dust"
    res = subprocess.run(
        ["g++", "-O3", "-march=native", "-std=c++17", str(dust_src), "-lm", "-o", str(dust_bin)],
        capture_output=True,
        text=True,
        check=False,
    )
    if res.returncode != 0:
        raise RuntimeError(f"g++ failed for dust engine: {res.stderr}")
    bins["dust"] = dust_bin
    return bins


def run_qball_case(
    bin_path: Path,
    out_path: Path,
    h: float,
    T: float,
    mu1: float,
    x1: float,
    R1: float,
    mu2: float,
    x2: float,
    R2: float,
    env_extra: dict[str, str] | None = None,
) -> np.ndarray:
    env = os.environ.copy()
    if env_extra:
        env.update(env_extra)
    cmd = [
        str(bin_path), str(out_path),
        f"{h:.10g}", f"{T:.10g}",
        f"{mu1:.10g}", f"{x1:.10g}", f"{R1:.10g}",
        f"{mu2:.10g}", f"{x2:.10g}", f"{R2:.10g}",
    ]
    res = subprocess.run(cmd, env=env, capture_output=True, text=True, check=False)
    if res.returncode != 0:
        raise RuntimeError(f"qball run failed ({res.returncode}): {res.stderr}")
    rows = []
    for line in out_path.read_text().splitlines():
        if line and not line.startswith("#"):
            rows.append([float(x) for x in line.split()])
    return np.asarray(rows, dtype=float)


# ===========================================================================
# S25N-G1: First-Principles 5D 1PN Derivation & Unreduced 4D Cartesian Check
# ===========================================================================
def derive_5d_1pn_theory_sympy():
    """Derive 5D (d=4 spatial) 1PN EIH Lagrangian, EOM, and midpoint harmonic tidal E."""
    # 1. Exact 5D NRG / Kol-Smolkin (arXiv:0712.4116) worldline + exchange derivation:
    #    In d = 4 spatial dims (c_d = 1/(d-2) = 1/2):
    #    - Worldline -m sqrt(e^{2phi}(1 - A.v)^2 - e^{-2 c_d phi} v^2) gives
    #      L_a = (1/2) m v^2 + (1/8) m v^4 - m phi + m A.v - (1/2) m phi^2 - m (c_d + 1/2) phi v^2.
    #    - Scalar exchange (phi) has kinetic coeff (d-1)/(d-2) = 3/2; vector exchange (A_i) has 1/2
    #      => vector/scalar coupling ratio = -2(d-1)/(d-2) = -3.
    #    - Retardation Green function in d=4: Delta_4((1/2) ln r) = 1/r^2
    #      => d_i d_j ((1/2) ln r) = (delta_{ij} - 2 n_i n_j)/(2 r^2).
    #    - Equal masses head-on: v1 = +v, v2 = -v, v1.v2 = -v^2, (v1.n)(v2.n) = -v^2.
    d_sp = sp.Integer(4)
    c_d = sp.Rational(1, d_sp - 2)  # 1/2
    coeff_v2_src = (c_d + sp.Rational(1, 2)) * 2            # (c_d + 1/2)(v1^2 + v2^2) = 2 v^2
    coeff_vec = -2 * (d_sp - 1) / (d_sp - 2) * (-1)         # -3 * (v1.v2) = +3 v^2
    coeff_ret = sp.Rational(1, 2) * (-1 - 2 * (-1))         # (1/2)*(-v^2 + 2 v^2) = +1/2 v^2
    c_uv2 = sp.simplify(coeff_v2_src + coeff_vec + coeff_ret)  # 11/2

    a, v, mp = sp.symbols("a v mp", positive=True)
    u = mp / (8 * a**2)
    L_eih = v**2 + u + sp.Rational(1, 4) * v**4 + c_uv2 * u * v**2 - u**2
    acc_expr = sp.simplify((sp.diff(L_eih, a) - v * sp.diff(L_eih, v, a)) / sp.diff(L_eih, v, 2))

    # 2. First-principles 5D harmonic-gauge 1PN metric & midpoint tidal scalar E = R_{0x0x}/(-g_00 g_xx)
    x, t_s, mu_s, lam, vv = sp.symbols("x t_s mu_s lam vv", real=True)
    af = sp.Function("af")(t_s)
    vf = sp.diff(af, t_s)
    af_dd = sp.diff(af, t_s, 2)
    U_1 = mu_s / (2 * (x - af) ** 2)
    U_2 = mu_s / (2 * (x + af) ** 2)
    U_tot = U_1 + U_2
    U_other = mu_s / (8 * af**2)
    X_ret = (mu_s / 2) * (sp.log(af - x) + sp.log(af + x))
    phi0 = -U_tot
    phi1 = (U_other - vf**2) * U_tot - sp.Rational(1, 2) * sp.diff(X_ret, t_s, 2)
    g00 = -1 - 2 * phi0 - 2 * phi1 - 2 * phi0**2
    gxx = 1 - phi0
    g0x = -3 * (mu_s * vf / (2 * (x - af) ** 2) - mu_s * vf / (2 * (x + af) ** 2))
    R0x0x = sp.diff(g0x, t_s, x) - sp.Rational(1, 2) * sp.diff(gxx, t_s, 2) - sp.Rational(1, 2) * sp.diff(g00, x, 2)
    R_mid = sp.simplify(R0x0x.subs(x, 0).subs(af_dd, -mu_s / (8 * af**3)))
    denom = sp.simplify((-g00 * gxx).subs(x, 0).subs(af_dd, -mu_s / (8 * af**3)))
    E_ser = sp.series(
        (R_mid / denom).subs(vf**2, vv).subs({mu_s: lam * mu_s, vv: lam * vv}),
        lam, 0, 3,
    ).removeO().subs(lam, 1)
    E_ratio = sp.expand(sp.simplify(E_ser / (-6 * mu_s / af**4)))
    c_u = -sp.simplify(E_ratio.coeff(mu_s) * af**2)   # 5/4
    c_v = -sp.simplify(E_ratio.coeff(vv))             # 2

    # 3. Symbolic derivation of initial conformal-flat mass matching & early-time I, S expansions:
    #    On the initial slice gamma_ij = psi^2 delta_ij, proper 4-volume is sqrt(gamma) = psi^4 and
    #    ADM energy density is rho_1 = rho_tilde_1 / psi^3, so proper local energy of lump 1 is
    #      E_loc,1 = int psi * rho_tilde_1 d^4x = E_iso,1 + psi_2(x_1) * int rho_tilde_1 d^4x.
    #    At separation r0 = 2 a0, psi_2(x_1) = mu / (4 * (2 a0)^2) = eps / 16 => mu' = mu*(1 + eps/16).
    #    Meanwhile on the conformal-flat release slice itself, psi_mid = 1 + eps/2, giving
    #      E(0) = -6 mu / (a0^4 psi_mid^3) => A(0)/a0^2 = psi_mid^(3/2) = 1 + (3/4) eps + O(eps^2),
    #    which relaxes post-transient to the harmonic 1PN intercept 1 + (19/32) eps.
    eps_s, X_s = sp.symbols("eps_s X_s")
    psi2_at_lump1 = eps_s / (4 * sp.Integer(2) ** 2)   # mu/(4*(2 a0)^2) = eps/16
    mu_match_slope = sp.simplify(sp.diff(1 + psi2_at_lump1, eps_s))  # 1/16
    A_release_slope = sp.simplify(sp.diff(sp.series((1 + eps_s / 2) ** sp.Rational(3, 2), eps_s, 0, 2).removeO(), eps_s))  # 3/4

    a2_r = 1 - X_s * (1 + mu_match_slope * eps_s - (2 + c_uv2) * sp.Rational(1, 8) * eps_s + 2 * eps_s)
    v2_r = X_s * eps_s / 8
    A_r = sp.series(
        a2_r * (1 - sp.Rational(1, 2) * mu_match_slope * eps_s) * (1 + (c_u / 2) * eps_s / a2_r + (c_v / 2) * v2_r),
        eps_s, 0, 2,
    ).removeO()
    A_lin = sp.expand(sp.series(A_r, X_s, 0, 2).removeO())
    I_slope_eps = sp.simplify(sp.diff(A_lin.subs(X_s, 0), eps_s))        # 19/32
    S_slope_eps = sp.simplify(sp.diff(-sp.diff(A_lin, X_s), eps_s))      # 31/32

    acc_fn = sp.lambdify((a, v, mp), acc_expr, "math")
    return {
        "c_uv2": float(c_uv2),
        "c_u": float(c_u),
        "c_v": float(c_v),
        "mu_match_slope": float(mu_match_slope),
        "A_release_slope": float(A_release_slope),
        "I_slope_eps": float(I_slope_eps),
        "S_slope_eps": float(S_slope_eps),
        "c_uv2_exact": str(c_uv2),
        "c_u_exact": str(c_u),
        "c_v_exact": str(c_v),
        "mu_match_exact": str(mu_match_slope),
        "A_release_exact": str(A_release_slope),
        "I_slope_exact": str(I_slope_eps),
        "S_slope_exact": str(S_slope_eps),
        "acc_fn": acc_fn,
    }


def integrate_1pn_theory(theory: dict, mu: float, a0: float, tau0: float, tau1: float, dt: float = 0.01):
    """Integrate the SymPy-derived 5D 1PN ODE and evaluate fitted (I, S, centroid) on proper-time [tau0, tau1]."""
    mr = mu * (1.0 + theory["mu_match_slope"] * mu / (a0 * a0))
    acc_fn = theory["acc_fn"]
    c_u = theory["c_u"]
    c_v = theory["c_v"]

    def rhs(y):
        av, vv = y[0], y[1]
        return np.array([vv, acc_fn(av, vv, mr), math.exp(-mu / (av * av))])

    # Integrate far enough in coordinate time t to cover proper time tau1
    t_cap = tau1 * (1.0 + 3.0 * mu / (a0 * a0)) + 1.0
    nsteps = int(round(t_cap / dt))
    y = np.array([a0, 0.0, 0.0], dtype=float)
    ts = np.empty(nsteps + 1)
    taus = np.empty(nsteps + 1)
    as_arr = np.empty(nsteps + 1)
    As_arr = np.empty(nsteps + 1)
    ts[0], taus[0], as_arr[0] = 0.0, 0.0, a0
    As_arr[0] = a0 * a0 * math.sqrt(mu / mr) * (1.0 + 0.5 * c_u * mu / (a0 * a0))
    for i in range(nsteps):
        k1 = rhs(y)
        k2 = rhs(y + 0.5 * dt * k1)
        k3 = rhs(y + 0.5 * dt * k2)
        k4 = rhs(y + dt * k3)
        y = y + (dt / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4)
        ts[i + 1] = (i + 1) * dt
        as_arr[i + 1] = y[0]
        taus[i + 1] = y[2]
        As_arr[i + 1] = y[0] * y[0] * math.sqrt(mu / mr) * (1.0 + 0.5 * c_u * mu / (y[0] ** 2) + 0.5 * c_v * y[1] ** 2)

    mask = (taus >= tau0) & (taus <= tau1)
    p = np.polyfit(taus[mask] ** 2, As_arr[mask], 1)
    q = np.polyfit(ts[mask] ** 2, as_arr[mask] ** 2, 1)
    I_th = float(p[1] / (a0 * a0))
    S_th = float(-8.0 * a0 * a0 * p[0] / mu)
    cent_th = float(-8.0 * q[0] * q[1] / mu)
    return {"I": I_th, "S": S_th, "centroid": cent_th}


def run_g1_cartesian_and_theory(bins: dict[str, Path], tmp_dir: Path):
    """Unreduced 4D Cartesian compiled verification of SO(3) Q-ball & dust binaries + 5D 1PN closure."""
    qball_bin = bins["qball_f2"]
    dust_bin = bins["dust"]
    theory = derive_5d_1pn_theory_sympy()

    # Construct a smooth, generic, off-diagonal SO(3)-symmetric 4+1D metric & 2 complex scalars
    # in FULL 4D Cartesian coordinates (x, y1, y2, y3), and compute exact 5D GH RHS, C_a, tidal,
    # and ADM (H, M_x, M_rho) directly via unreduced 4D Cartesian derivatives!
    def eval_fields_4d(x, y1, y2, y3):
        r2 = y1 * y1 + y2 * y2 + y3 * y3
        e1 = math.exp(-0.35 * (x - 0.3) ** 2 - 0.25 * r2)
        e2 = math.exp(-0.28 * (x + 0.4) ** 2 - 0.30 * r2)
        # 5x5 metric g_{ab}
        g = np.zeros((5, 5), dtype=float)
        g[0, 0] = -1.05 + 0.14 * e1 + 0.06 * x * e2
        g[0, 1] = g[1, 0] = 0.09 * math.sin(0.7 * x) * e1
        V0 = 0.08 * math.cos(0.5 * x) * e2
        V1 = 0.07 * math.sin(0.6 * x + 0.2) * e1
        g[1, 1] = 1.12 + 0.11 * e2 - 0.05 * e1
        B = 1.08 + 0.09 * e1 + 0.04 * e2
        Y = 0.12 * e1 - 0.07 * e2
        ys = [y1, y2, y3]
        for i in range(3):
            g[0, 2 + i] = g[2 + i, 0] = ys[i] * V0
            g[1, 2 + i] = g[2 + i, 1] = ys[i] * V1
            for j in range(3):
                g[2 + i, 2 + j] = (B if i == j else 0.0) + Y * ys[i] * ys[j]
        # 5x5 time derivative P_{ab} = d_t g_{ab}
        P = np.zeros((5, 5), dtype=float)
        P[0, 0] = 0.05 * e2 - 0.03 * x * e1
        P[0, 1] = P[1, 0] = -0.04 * e1
        PV0 = 0.06 * e1
        PV1 = -0.05 * e2
        P[1, 1] = 0.07 * e1 + 0.02 * e2
        PB = -0.06 * e2
        PY = 0.09 * e1
        for i in range(3):
            P[0, 2 + i] = P[2 + i, 0] = ys[i] * PV0
            P[1, 2 + i] = P[2 + i, 1] = ys[i] * PV1
            for j in range(3):
                P[2 + i, 2 + j] = (PB if i == j else 0.0) + PY * ys[i] * ys[j]
        # Two complex scalars chi_f = (re, im) and d_t chi_f = (pi_re, pi_im)
        chi = np.array([
            [0.65 * e1, 0.21 * math.sin(0.4 * x) * e1, -0.30 * e2, 0.52 * e1],
            [0.55 * e2, -0.18 * e2, 0.25 * e1, 0.44 * e2],
        ], dtype=float)
        return g, P, chi

    # Build exact SymPy 4D Cartesian derivative evaluator for zero-roundoff reference check
    sx, sy1, sy2, sy3 = sp.symbols("sx sy1 sy2 sy3", real=True)
    s_coords = (sx, sy1, sy2, sy3)
    sr2 = sy1**2 + sy2**2 + sy3**2
    se1 = sp.exp(-sp.Rational(35, 100) * (sx - sp.Rational(3, 10)) ** 2 - sp.Rational(25, 100) * sr2)
    se2 = sp.exp(-sp.Rational(28, 100) * (sx + sp.Rational(4, 10)) ** 2 - sp.Rational(30, 100) * sr2)
    sV0 = sp.Rational(8, 100) * sp.cos(sp.Rational(5, 10) * sx) * se2
    sV1 = sp.Rational(7, 100) * sp.sin(sp.Rational(6, 10) * sx + sp.Rational(2, 10)) * se1
    sB  = sp.Rational(108, 100) + sp.Rational(9, 100) * se1 + sp.Rational(4, 100) * se2
    sY  = sp.Rational(12, 100) * se1 - sp.Rational(7, 100) * se2
    sys_v = (sy1, sy2, sy3)
    sg_mat = [[sp.Integer(0) for _ in range(5)] for _ in range(5)]
    sg_mat[0][0] = -sp.Rational(105, 100) + sp.Rational(14, 100) * se1 + sp.Rational(6, 100) * sx * se2
    sg_mat[0][1] = sg_mat[1][0] = sp.Rational(9, 100) * sp.sin(sp.Rational(7, 10) * sx) * se1
    sg_mat[1][1] = sp.Rational(112, 100) + sp.Rational(11, 100) * se2 - sp.Rational(5, 100) * se1
    for i in range(3):
        sg_mat[0][2 + i] = sg_mat[2 + i][0] = sys_v[i] * sV0
        sg_mat[1][2 + i] = sg_mat[2 + i][1] = sys_v[i] * sV1
        for j in range(3):
            sg_mat[2 + i][2 + j] = (sB if i == j else 0) + sY * sys_v[i] * sys_v[j]
    sPV0 = sp.Rational(6, 100) * se1
    sPV1 = -sp.Rational(5, 100) * se2
    sPB  = -sp.Rational(6, 100) * se2
    sPY  = sp.Rational(9, 100) * se1
    sP_mat = [[sp.Integer(0) for _ in range(5)] for _ in range(5)]
    sP_mat[0][0] = sp.Rational(5, 100) * se2 - sp.Rational(3, 100) * sx * se1
    sP_mat[0][1] = sP_mat[1][0] = -sp.Rational(4, 100) * se1
    sP_mat[1][1] = sp.Rational(7, 100) * se1 + sp.Rational(2, 100) * se2
    for i in range(3):
        sP_mat[0][2 + i] = sP_mat[2 + i][0] = sys_v[i] * sPV0
        sP_mat[1][2 + i] = sP_mat[2 + i][1] = sys_v[i] * sPV1
        for j in range(3):
            sP_mat[2 + i][2 + j] = (sPB if i == j else 0) + sPY * sys_v[i] * sys_v[j]
    schi_mat = [
        [sp.Rational(65, 100) * se1, sp.Rational(21, 100) * sp.sin(sp.Rational(4, 10) * sx) * se1, -sp.Rational(30, 100) * se2, sp.Rational(52, 100) * se1],
        [sp.Rational(55, 100) * se2, -sp.Rational(18, 100) * se2, sp.Rational(25, 100) * se1, sp.Rational(44, 100) * se2],
    ]
    sg_M = sp.Matrix(sg_mat)
    sP_M = sp.Matrix(sP_mat)
    schi_M = sp.Matrix(schi_mat)
    exact_g_fn = sp.lambdify(s_coords, sg_M, "numpy")
    exact_P_fn = sp.lambdify(s_coords, sP_M, "numpy")
    exact_c_fn = sp.lambdify(s_coords, schi_M, "numpy")
    exact_dg_fns = [sp.lambdify(s_coords, sg_M.diff(c), "numpy") for c in s_coords]
    exact_dP_fns = [sp.lambdify(s_coords, sP_M.diff(c), "numpy") for c in s_coords]
    exact_dc_fns = [sp.lambdify(s_coords, schi_M.diff(c), "numpy") for c in s_coords]
    exact_ddg_fns = [[sp.lambdify(s_coords, sg_M.diff(c1, c2), "numpy") for c2 in s_coords] for c1 in s_coords]
    exact_ddc_fns = [[sp.lambdify(s_coords, schi_M.diff(c1, c2), "numpy") for c2 in s_coords] for c1 in s_coords]

    def unreduced_4d_eval(x0, rho0, kap, qd, qt, R0, R1, cpl0, cpl1, logf, h_fd):
        # h_fd is None -> exact analytical 4D Cartesian derivatives; else 4th-order centered 4D FD
        coords = np.array([x0, rho0, 0.0, 0.0])

        if h_fd is None:
            g0 = np.array(exact_g_fn(*coords), dtype=float)
            P0 = np.array(exact_P_fn(*coords), dtype=float)
            chi0 = np.array(exact_c_fn(*coords), dtype=float)
            dg_sp = np.array([exact_dg_fns[m](*coords) for m in range(4)], dtype=float)
            dP_sp = np.array([exact_dP_fns[m](*coords) for m in range(4)], dtype=float)
            dchi_sp = np.array([exact_dc_fns[m](*coords) for m in range(4)], dtype=float)
            ddg_sp = np.array([[exact_ddg_fns[m][n](*coords) for n in range(4)] for m in range(4)], dtype=float)
            ddchi_sp = np.array([[exact_ddc_fns[m][n](*coords) for n in range(4)] for m in range(4)], dtype=float)
        else:
            def sample(dc):
                c = coords + dc
                return eval_fields_4d(c[0], c[1], c[2], c[3])

            g0, P0, chi0 = sample(np.zeros(4))
            dg_sp = np.zeros((4, 5, 5))
            dP_sp = np.zeros((4, 5, 5))
            dchi_sp = np.zeros((4, 2, 4))
            ddg_sp = np.zeros((4, 4, 5, 5))
            ddchi_sp = np.zeros((4, 4, 2, 4))
            e_vec = np.eye(4) * h_fd

            for m in range(4):
                gp1, Pp1, cp1 = sample(e_vec[m])
                gm1, Pm1, cm1 = sample(-e_vec[m])
                gp2, Pp2, cp2 = sample(2.0 * e_vec[m])
                gm2, Pm2, cm2 = sample(-2.0 * e_vec[m])
                dg_sp[m] = (8.0 * (gp1 - gm1) - (gp2 - gm2)) / (12.0 * h_fd)
                dP_sp[m] = (8.0 * (Pp1 - Pm1) - (Pp2 - Pm2)) / (12.0 * h_fd)
                dchi_sp[m] = (8.0 * (cp1 - cm1) - (cp2 - cm2)) / (12.0 * h_fd)
                ddg_sp[m, m] = (16.0 * (gp1 + gm1) - (gp2 + gm2) - 30.0 * g0) / (12.0 * h_fd * h_fd)
                ddchi_sp[m, m] = (16.0 * (cp1 + cm1) - (cp2 + cm2) - 30.0 * chi0) / (12.0 * h_fd * h_fd)
                for n in range(m + 1, 4):
                    w1 = (1.0, -1.0, 2.0, -2.0)
                    c1 = (8.0, -8.0, -1.0, 1.0)
                    acc_g = np.zeros((5, 5))
                    acc_c = np.zeros((2, 4))
                    for dm_i, cm_i in zip(w1, c1):
                        for dn_i, cn_i in zip(w1, c1):
                            g_mn, _, c_mn = sample(dm_i * e_vec[m] + dn_i * e_vec[n])
                            acc_g += (cm_i * cn_i) * g_mn
                            acc_c += (cm_i * cn_i) * c_mn
                    ddg_sp[m, n] = ddg_sp[n, m] = acc_g / (144.0 * h_fd * h_fd)
                    ddchi_sp[m, n] = ddchi_sp[n, m] = acc_c / (144.0 * h_fd * h_fd)

        # Full 5D metric inverse & Christoffel
        gi = np.linalg.inv(g0)
        d5 = np.zeros((5, 5, 5))
        d5[0] = P0
        d5[1:] = dg_sp
        Gm = 0.5 * (np.einsum("bac->abc", d5) + np.einsum("cab->abc", d5) - d5)
        C5 = np.einsum("bc,abc->a", gi, Gm)
        q2_full = np.einsum("cd,ef,eca,fdb->ab", gi, gi, d5, d5) - np.einsum("cd,ef,ace,bdf->ab", gi, gi, Gm, Gm)
        N_alp = 1.0 / math.sqrt(-gi[0, 0])
        n_cov = np.array([-N_alp, 0.0, 0.0, 0.0, 0.0])
        n_up = gi @ n_cov
        nC = float(n_up @ C5)
        Cu = gi @ C5

        # Full 5D scalar stress-energy
        RR = [R0, R1]
        cpls = [cpl0, cpl1]
        S_mat = np.zeros((5, 5))
        for f in range(2):
            Df = np.zeros((5, 2))
            Df[0] = chi0[f, 2:4]
            Df[1:, 0] = dchi_sp[:, f, 0]
            Df[1:, 1] = dchi_sp[:, f, 1]
            sv = float(chi0[f, 0] ** 2 + chi0[f, 1] ** 2)
            Uv = (-((sv + logf) * math.log(sv + logf) - (sv + logf)) + (logf * math.log(logf) - logf)) / (RR[f] ** 2)
            kin = float(np.einsum("pq,pm,qm->", gi, Df, Df))
            Tab = 2.0 * np.einsum("am,bm->ab", Df, Df) - g0 * (kin + Uv)
            Ttr = float(np.einsum("ab,ab->", gi, Tab))
            S_mat += cpls[f] * (Tab - qt * g0 * Ttr)

        R_rhs = 2.0 * q2_full - 2.0 * S_mat + kap * (
            np.outer(n_cov, C5) + np.outer(C5, n_cov) - 2.0 * qd * g0 * nC
        )
        dP_full = (
            R_rhs
            - 2.0 * np.einsum("i,iab->ab", gi[0, 1:], dP_sp)
            - np.einsum("ij,ijab->ab", gi[1:, 1:], ddg_sp)
        ) / gi[0, 0]

        dpi_full = np.zeros((2, 2))
        for f in range(2):
            sv = float(chi0[f, 0] ** 2 + chi0[f, 1] ** 2)
            dUv = -math.log(sv + logf) / (RR[f] ** 2)
            for m in range(2):
                dpi_full[f, m] = (
                    dUv * chi0[f, m]
                    + Cu[0] * chi0[f, 2 + m]
                    + float(Cu[1:] @ dchi_sp[:, f, m])
                    - 2.0 * float(gi[0, 1:] @ dchi_sp[:, f, 2 + m])
                    - float(np.einsum("ij,ij->", gi[1:, 1:], ddchi_sp[:, :, f, m]))
                ) / gi[0, 0]

        # Tidal curvature R_{0101}/(-g_00 g_11)
        R0101 = 0.5 * (2.0 * dP_sp[0, 0, 1] - dP_full[1, 1] - ddg_sp[0, 0, 0, 0]) + float(
            np.einsum("ef,e,f->", gi, Gm[:, 1, 0], Gm[:, 0, 1]) - np.einsum("ef,e,f->", gi, Gm[:, 1, 1], Gm[:, 0, 0])
        )
        tid = R0101 / (g0[0, 1] ** 2 - g0[0, 0] * g0[1, 1])

        # Unreduced 4D ADM Hamiltonian H and Momentum M_i
        gam = g0[1:, 1:]
        gami = np.linalg.inv(gam)
        dg4 = dg_sp[:, 1:, 1:]
        ddg4 = ddg_sp[:, :, 1:, 1:]
        Gam4l = 0.5 * (np.einsum("ilj->lij", dg4) + np.einsum("jli->lij", dg4) - dg4)
        Gam4 = np.einsum("kl,lij->kij", gami, Gam4l)
        Rijkl = (
            0.5 * (np.einsum("jkil->ijkl", ddg4) + np.einsum("iljk->ijkl", ddg4)
                   - np.einsum("jlik->ijkl", ddg4) - np.einsum("ikjl->ijkl", ddg4))
            + np.einsum("mil,mjk->ijkl", Gam4l, Gam4)
            - np.einsum("mik,mjl->ijkl", Gam4l, Gam4)
        )
        R4 = float(np.einsum("ik,jl,ijkl->", gami, gami, Rijkl))

        beta = g0[0, 1:]
        beta_up = gami @ beta
        alp = math.sqrt(-g0[0, 0] + float(beta @ beta_up))
        dbeta = dg_sp[:, 0, 1:]
        ddbeta = ddg_sp[:, :, 0, 1:]
        P4 = P0[1:, 1:]
        dP4 = dP_sp[:, 1:, 1:]
        Klow = -0.5 / alp * (P4 - dbeta - dbeta.T + 2.0 * np.einsum("kij,k->ij", Gam4, beta))
        Kup = gami @ Klow
        trK = float(np.trace(Kup))
        K2 = float(np.einsum("ij,ji->", Kup, Kup))

        dalp = (-dg_sp[:, 0, 0] + 2.0 * np.einsum("i,mi->m", beta_up, dbeta) - np.einsum("i,j,mij->m", beta_up, beta_up, dg4)) / (2.0 * alp)
        dGam4l = 0.5 * (np.einsum("milj->mlij", ddg4) + np.einsum("mjli->mlij", ddg4) - np.einsum("mlij->mlij", ddg4))
        dGam4 = np.einsum("kl,mlij->mkij", gami, dGam4l - np.einsum("mlr,rij->mlij", dg4, Gam4))
        dKlow = (
            np.einsum("m,ij->mij", -dalp / alp, Klow)
            - (0.5 / alp) * (dP4 - ddbeta - np.einsum("mji->mij", ddbeta)
                             + 2.0 * (np.einsum("mkij,k->mij", dGam4, beta) + np.einsum("kij,mk->mij", Gam4, dbeta)))
        )
        Mvec = np.zeros(4)
        for i_idx in range(4):
            s_val = 0.0
            for m_idx in range(4):
                for j_idx in range(4):
                    DmKji = dKlow[m_idx, j_idx, i_idx] - float(Gam4[:, m_idx, j_idx] @ Klow[:, i_idx] + Gam4[:, m_idx, i_idx] @ Klow[j_idx, :])
                    DiKmj = dKlow[i_idx, m_idx, j_idx] - float(Gam4[:, i_idx, m_idx] @ Klow[:, j_idx] + Gam4[:, i_idx, j_idx] @ Klow[m_idx, :])
                    s_val += gami[m_idx, j_idx] * (DmKji - DiKmj)
            Mvec[i_idx] = s_val

        # ADM matter sources
        k5_rho = 0.0
        k5_j = np.zeros(4)
        for f in range(2):
            sv = float(chi0[f, 0] ** 2 + chi0[f, 1] ** 2)
            Uv = (-((sv + logf) * math.log(sv + logf) - (sv + logf)) + (logf * math.log(logf) - logf)) / (RR[f] ** 2)
            kin = 0.0
            grad2 = 0.0
            jf = np.zeros(4)
            for m in range(2):
                d_sp = dchi_sp[:, f, m]
                nd = (chi0[f, 2 + m] - float(beta_up @ d_sp)) / alp
                kin += nd * nd
                grad2 += float(d_sp @ gami @ d_sp)
                jf += -2.0 * nd * d_sp
            k5_rho += cpls[f] * (kin + grad2 + Uv)
            k5_j += cpls[f] * jf

        H_adm = R4 + trK * trK - K2 - 2.0 * k5_rho
        M_adm = Mvec - k5_j

        # Pack the 7+4+3+1+3 = 18 outputs matching C --point-check
        ia = [0, 0, 0, 1, 1, 2, 3]
        ib = [0, 1, 2, 1, 2, 2, 3]
        vec_out = [float(dP_full[a, b]) for a, b in zip(ia, ib)]
        vec_out += [float(dpi_full[0, 0]), float(dpi_full[0, 1]), float(dpi_full[1, 0]), float(dpi_full[1, 1])]
        vec_out += [float(C5[0]), float(C5[1]), float(C5[2]), float(tid), float(H_adm), float(M_adm[0]), float(M_adm[1])]
        # Also pack 2D (x, rho) derivatives for passing directly to C --point-check
        def pack_2d(g_m, P_m, c_m):
            arr = [float(g_m[a, b]) for a, b in zip(ia, ib)] + [float(P_m[a, b]) for a, b in zip(ia, ib)]
            arr += [float(c_m[0, k]) for k in range(4)] + [float(c_m[1, k]) for k in range(4)]
            return np.array(arr, dtype=float)

        u_2d = pack_2d(g0, P0, chi0)
        fx_2d = pack_2d(dg_sp[0], dP_sp[0], dchi_sp[0])
        fr_2d = pack_2d(dg_sp[1], dP_sp[1], dchi_sp[1])
        fxx_2d = pack_2d(ddg_sp[0, 0], np.zeros((5, 5)), ddchi_sp[0, 0])
        fxr_2d = pack_2d(ddg_sp[0, 1], np.zeros((5, 5)), ddchi_sp[0, 1])
        frr_2d = pack_2d(ddg_sp[1, 1], np.zeros((5, 5)), ddchi_sp[1, 1])
        return np.array(vec_out), (u_2d, fx_2d, fr_2d, fxx_2d, fxr_2d, frr_2d)

    # Compare C SO(3)-reduced point routine against unreduced 4D Cartesian at off-axis (rho=0.73)
    # and near-axis (rho=0.05 -> testing 1/rho and 1/rho^2 terms under extreme cancellation!)
    # for both q_T = 1/3 and q_T = 1/2!
    pt_results = {}
    for label, x0, rho0, qt in (
        ("off_axis_qt13", 0.37, 0.73, 1.0 / 3.0),
        ("near_axis_qt13", -0.22, 0.05, 1.0 / 3.0),
        ("off_axis_qt12", 0.37, 0.73, 0.5),
    ):
        ref_vec, (u_2d, fx_2d, fr_2d, fxx_2d, fxr_2d, frr_2d) = unreduced_4d_eval(
            x0, rho0, 0.45, 1.0 / 3.0, qt, 1.1, 1.3, 0.03, 0.02, 1e-12, None
        )
        pt_file = tmp_dir / f"pt_{label}.txt"
        lines = [f"{rho0:.17g} 0.45 {1.0/3.0:.17g} {qt:.17g} 1.1 1.3 1e-12", "0.03 0.02"]
        for arr in (u_2d, fx_2d, fr_2d, fxx_2d, fxr_2d, frr_2d):
            lines.append(" ".join(f"{v:.17g}" for v in arr))
        pt_file.write_text("\n".join(lines) + "\n")
        res = subprocess.run([str(qball_bin), "--point-check", str(pt_file)], capture_output=True, text=True, check=False)
        if res.returncode != 0:
            raise RuntimeError(f"point-check failed: {res.stderr}")
        c_vec = np.array([float(v) for v in res.stdout.strip().split()])
        diffs = np.abs(c_vec - ref_vec)
        pt_results[label] = {
            "max_err_gh_rhs": float(np.max(diffs[:11])),
            "max_err_C_and_tid": float(np.max(diffs[11:15])),
            "max_err_adm_H_M": float(np.max(diffs[15:18])),
            "max_err_all": float(np.max(diffs)),
        }

    # Production stretched-grid stencil + GH + ADM FD4 convergence through compiled s25n_qball --stencil-check
    ia_idx = [0, 0, 0, 1, 1, 2, 3]
    ib_idx = [0, 1, 2, 1, 2, 2, 3]

    def run_compiled_qball_stencil(h_st):
        Lc_t = 10.0
        xi0 = Lc_t * math.asinh(0.37 / Lc_t)
        eta0 = Lc_t * math.asinh(0.73 / Lc_t)
        st_file = tmp_dir / f"st_fd_{h_st}.txt"
        lines = [
            f"{xi0:.17g} {eta0:.17g} {h_st:.17g} {Lc_t:.17g} 0.45 {1.0/3.0:.17g} {1.0/3.0:.17g} 1.1 1.3 1e-12",
            "0.03 0.02",
        ]
        for i_m in range(7):
            xv = Lc_t * math.sinh((xi0 + (i_m - 3) * h_st) / Lc_t)
            for j_m in range(7):
                rv = Lc_t * math.sinh((eta0 + (j_m - 3) * h_st) / Lc_t)
                g_m, P_m, c_m = eval_fields_4d(xv, rv, 0.0, 0.0)
                vals = [float(g_m[a, b]) for a, b in zip(ia_idx, ib_idx)] + [float(P_m[a, b]) for a, b in zip(ia_idx, ib_idx)]
                vals += [float(c_m[0, k]) for k in range(4)] + [float(c_m[1, k]) for k in range(4)]
                lines.append(" ".join(f"{v:.17g}" for v in vals))
        st_file.write_text("\n".join(lines) + "\n")
        res = subprocess.run([str(qball_bin), "--stencil-check", str(st_file)], capture_output=True, text=True, check=False)
        if res.returncode != 0:
            raise RuntimeError(f"compiled --stencil-check failed: {res.stderr}")
        return np.array([float(v) for v in res.stdout.strip().split()])

    ref_ex, _ = unreduced_4d_eval(0.37, 0.73, 0.45, 1.0 / 3.0, 1.0 / 3.0, 1.1, 1.3, 0.03, 0.02, 1e-12, None)
    c_st_04 = run_compiled_qball_stencil(0.04)
    c_st_02 = run_compiled_qball_stencil(0.02)
    qball_st_err_04 = float(np.max(np.abs(c_st_04 - ref_ex)))
    qball_st_err_02 = float(np.max(np.abs(c_st_02 - ref_ex)))
    compiled_qball_fd4_ratio = float(qball_st_err_04 / max(qball_st_err_02, 1e-30))

    # Compiled C++ ON-AXIS (rho = 0) GH RHS check through s25n_dust --axis-check vs exact 4D Cartesian at (0.37, 0, 0, 0)
    # Zero matter (cpl = 0, MA = MB = 0) tests pure vacuum 5D GH + damping + on-axis SO(3) hidden derivatives!
    ref_ax_vac, _ = unreduced_4d_eval(0.37, 0.0, 0.45, 1.0 / 3.0, 1.0 / 3.0, 1.1, 1.3, 0.0, 0.0, 1e-12, None)
    ref_ax_dP = ref_ax_vac[:7]

    def run_compiled_dust_on_axis(h_ax_val):
        iz_t, ir_t = 4, 6
        ax_file = tmp_dir / f"dust_ax_{h_ax_val}.txt"
        lines = [f"{iz_t} {ir_t} {h_ax_val:.17g} 0.45 {1.0/3.0:.17g} {1.0/3.0:.17g}"]
        for i_g in range(-iz_t, iz_t + 1):
            for j_g in range(0, ir_t + 1):
                g_m, P_m, _ = eval_fields_4d(0.37 + i_g * h_ax_val, j_g * h_ax_val, 0.0, 0.0)
                vals = [float(g_m[a, b]) for a, b in zip(ia_idx, ib_idx)] + [float(P_m[a, b]) for a, b in zip(ia_idx, ib_idx)]
                vals += [0.0, 0.37 + i_g * h_ax_val, 0.0, 0.0]
                lines.append(" ".join(f"{v:.17g}" for v in vals))
        ax_file.write_text("\n".join(lines) + "\n")
        res = subprocess.run([str(dust_bin), "--axis-check", str(ax_file)], capture_output=True, text=True, check=False)
        if res.returncode != 0:
            raise RuntimeError(f"compiled dust --axis-check failed: {res.stderr}")
        out14 = np.array([float(v) for v in res.stdout.strip().split()])
        return out14[7:14]

    dust_ax_04 = run_compiled_dust_on_axis(0.04)
    dust_ax_02 = run_compiled_dust_on_axis(0.02)
    dust_ax_err_04 = float(np.max(np.abs(dust_ax_04 - ref_ax_dP)))
    dust_ax_err_02 = float(np.max(np.abs(dust_ax_02 - ref_ax_dP)))
    dust_ax_fd4_ratio = float(dust_ax_err_04 / max(dust_ax_err_02, 1e-30))

    checks = {
        "unreduced_4d_cartesian_matches_SO3_off_and_near_axis": (
            pt_results["off_axis_qt13"]["max_err_all"] < 1e-13
            and pt_results["near_axis_qt13"]["max_err_all"] < 1e-12
            and pt_results["off_axis_qt12"]["max_err_all"] < 1e-13
        ),
        "compiled_on_axis_dust_GH_RHS_matches_4d_cartesian_4th_order": (
            dust_ax_err_02 < 1e-7 and 15.0 < dust_ax_fd4_ratio < 17.0
        ),
        "compiled_qball_production_stencil_fd4": qball_st_err_02 < 1e-7 and 15.0 < compiled_qball_fd4_ratio < 17.0,
        "sympy_5d_1pn_exact_rationals": (
            theory["c_uv2_exact"] == "11/2"
            and theory["c_u_exact"] == "5/4"
            and theory["c_v_exact"] == "2"
            and theory["mu_match_exact"] == "1/16"
            and theory["A_release_exact"] == "3/4"
            and theory["I_slope_exact"] == "19/32"
            and theory["S_slope_exact"] == "31/32"
        ),
    }

    return {
        "point_checks": pt_results,
        "compiled_qball_production_stencil_check": {
            "err_h004": qball_st_err_04,
            "err_h002": qball_st_err_02,
            "fd4_ratio": compiled_qball_fd4_ratio,
        },
        "compiled_on_axis_dust_check": {
            "err_h004": dust_ax_err_04,
            "err_h002": dust_ax_err_02,
            "fd4_ratio": dust_ax_fd4_ratio,
        },
        "sympy_5d_1pn": {k: v for k, v in theory.items() if k != "acc_fn"},
        "checks": checks,
        "PASS": all(checks.values()),
    }, theory


# ===========================================================================
# Q-Ball Analysis Helpers (Proper-Time tau Fitting Windows)
# ===========================================================================
def analyze_equal_qball(data: np.ndarray, mu: float, a0: float, tau0: float, tau1: float):
    t = data[:, 0]
    tau = data[:, 1]
    E_tid = data[:, 2]
    X1 = data[:, 4]
    E1_init = float(data[0, 6])
    C_rel = data[:, 8]
    H_rel = data[:, 9]
    M_rel = data[:, 10]
    A_arr = np.sqrt(6.0 * mu / np.maximum(np.abs(E_tid), 1e-300))

    m = (tau >= tau0) & (tau <= tau1)
    p = np.polyfit(tau[m] ** 2, A_arr[m], 1)
    q = np.polyfit(t[m] ** 2, X1[m] ** 2, 1)
    I_val = float(p[1] / (a0 * a0))
    S_val = float(-8.0 * a0 * a0 * p[0] / mu)
    cent_val = float(-8.0 * q[0] * q[1] / mu)
    raw_slope = float(-p[0])       # = mu * S / (8 a0^2)
    raw_cent_slope = float(-q[0])  # direct centroid -d(X1^2)/dt^2 ~ mu / (8 a0^2)
    fit_resid_rms = float(np.sqrt(np.mean((A_arr[m] - np.polyval(p, tau[m] ** 2)) ** 2)))
    fit_rel_resid = float(fit_resid_rms / max(abs(A_arr[m][0] - A_arr[m][-1]), 1e-12))

    m_end = tau <= tau1 + 1e-9
    adm_mask = m_end & (H_rel >= 0.0)
    return {
        "I": I_val,
        "S": S_val,
        "centroid_ratio": cent_val,
        "raw_dA_dtau2": raw_slope,
        "raw_dX2_dt2": raw_cent_slope,
        "abs_E_t0": float(abs(E_tid[0])),
        "E1_init": E1_init,
        "A_start": float(A_arr[0]),
        "A_end_window": float(A_arr[m][-1]),
        "A_end_run": float(A_arr[-1]),
        "fit_rel_resid": fit_rel_resid,
        "C_rel_t0": float(C_rel[0]),
        "C_rel_max": float(np.max(C_rel[m_end])),
        "C_rel_end": float(C_rel[m_end][-1]),
        "H_rel_t0": float(H_rel[adm_mask][0]) if np.any(adm_mask) else -1.0,
        "H_rel_max": float(np.max(H_rel[adm_mask])) if np.any(adm_mask) else -1.0,
        "M_rel_max": float(np.max(M_rel[adm_mask])) if np.any(adm_mask) else -1.0,
    }


def richardson_h4(vals: list[float], hs: list[float]) -> float:
    M = np.array([[1.0, h**4] for h in hs], dtype=float)
    return float(np.linalg.lstsq(M, np.array(vals, dtype=float), rcond=None)[0][0])


def analyze_unequal_qball(data: np.ndarray, mu1: float, mu2: float, r0_init: float, t0: float, t1: float):
    t = data[:, 0]
    X1 = data[:, 4]
    X2 = data[:, 5]
    m = (t >= t0) & (t <= t1)
    K = mu1 + mu2
    c1 = float(np.polyfit(t[m] ** 2, X1[m], 2)[1])
    c2 = float(np.polyfit(t[m] ** 2, X2[m], 2)[1])
    p = np.polyfit(t[m] ** 2, (X1[m] - X2[m]) ** 2, 1)
    com = (mu1 * X1 + mu2 * X2) / K
    com_drift = float(com[m][-1] - com[0])
    adm_mask = (t <= t1 + 1e-9) & (data[:, 9] >= 0.0)
    return {
        "shift_share": float(-c1 / c2),
        "expected_share": float(mu2 / mu1),
        "rel_slope": float(-p[0] * (r0_init ** 2) / K),
        "com_drift": com_drift,
        "C_rel_end": float(data[t <= t1 + 1e-9, 8][-1]),
        "H_rel_max": float(np.max(data[adm_mask, 9])) if np.any(adm_mask) else -1.0,
    }


# ===========================================================================
# S25N-G2: Primary Long-Time Live 4+1D Q-Ball Infall & Convergence
# ===========================================================================
def run_g2_primary_infall(bins: dict[str, Path], tmp_dir: Path, theory: dict):
    mu, a0, R = 0.04, 4.0, 1.0
    tau0, tau1 = 20.0, 98.0
    th_ref = integrate_1pn_theory(theory, mu, a0, tau0, tau1)

    q2 = bins["qball_f2"]
    specs = (
        ("h010", 0.10, 100.0, 31.0, {"HALF": "1"}),
        ("h015_long", 0.15, 185.0, 37.0, {"HALF": "1"}),
        ("h020_long", 0.20, 185.0, 37.0, {"HALF": "1"}),
        ("h020", 0.20, 100.0, 31.0, {"HALF": "1"}),
        ("h020_fullgrid", 0.20, 100.0, 31.0, {"HALF": "0"}),
        ("h020_shift037", 0.20, 100.0, 31.0, {"HALF": "0", "XSHIFT": "0.37"}),
        ("h020_pad_xi35", 0.20, 100.0, 35.0, {"HALF": "1"}),
        ("h020_floor1e10", 0.20, 100.0, 31.0, {"HALF": "1", "LOGFLOOR": "1e-10"}),
        ("h020_damp_kap02", 0.20, 100.0, 31.0, {"HALF": "1", "KAP": "0.2", "QD": f"{1.0/3.0:.17g}"}),
    )

    def _run_one(spec):
        tag, h, T_end, xi, extra = spec
        env = {"XI": f"{xi:.6g}", "EVERY": "0.25", "ADMEV": "20"}
        env.update(extra)
        out_f = tmp_dir / f"g2_{tag}.dat"
        t_s = time.perf_counter()
        arr = run_qball_case(q2, out_f, h, T_end, mu, a0, R, mu, -a0, R, env)
        el = time.perf_counter() - t_s
        res = analyze_equal_qball(arr, mu, a0, tau0, tau1)
        res["h"] = h
        res["T_end"] = T_end
        res["elapsed_s"] = round(el, 2)
        return tag, res, arr

    runs = {}
    raw_arrs = {}
    with cf.ThreadPoolExecutor(max_workers=_pool_workers()) as ex:
        for tag, res, arr in ex.map(_run_one, specs):
            runs[tag] = res
            if tag in ("h020", "h020_fullgrid", "h015_long", "h020_long", "h010"):
                raw_arrs[tag] = arr
    runs["h020_fullgrid"]["max_abs_diff_vs_half"] = float(
        np.max(np.abs(raw_arrs["h020_fullgrid"][:, :4] - raw_arrs["h020"][:, :4]))
    )

    # Direct numerical verification of initial proper-volume local energy shift (E_two - E_iso)/E_iso == eps/16
    arr_iso = run_qball_case(
        q2, tmp_dir / "g2_iso_t0.dat", 0.20, 0.0, mu, a0, R, 0.0, -a0, R,
        {"HALF": "0", "XI": "31.0", "EVERY": "0.25", "ADMEV": "1"},
    )
    E1_iso = float(arr_iso[0, 6])
    E1_two = float(raw_arrs["h020_fullgrid"][0, 6])
    eps_ref = mu / (a0 * a0)
    init_energy_shift_meas = (E1_two - E1_iso) / E1_iso
    init_energy_shift_pred = theory["mu_match_slope"] * eps_ref

    hs = [0.20, 0.15, 0.10]
    I_ext = richardson_h4([runs["h020"]["I"], runs["h015_long"]["I"], runs["h010"]["I"]], hs)
    S_ext = richardson_h4([runs["h020"]["S"], runs["h015_long"]["S"], runs["h010"]["S"]], hs)
    C_drop = runs["h020"]["C_rel_end"] / max(runs["h010"]["C_rel_end"], 1e-30)
    H_drop = runs["h020"]["H_rel_max"] / max(runs["h010"]["H_rel_max"], 1e-30)
    M_drop = runs["h020"]["M_rel_max"] / max(runs["h010"]["M_rel_max"], 1e-30)

    # Post-transient proper-time window stability on h = 0.10 (tau0 = 16, 20, 30)
    win_checks = {}
    for w_tau0 in (16.0, 20.0, 30.0):
        w_fit = analyze_equal_qball(raw_arrs["h010"], mu, a0, w_tau0, 98.0)
        win_checks[f"tau0_{int(w_tau0)}"] = {"I": w_fit["I"], "S": w_fit["S"]}
    win_dI = max(abs(win_checks["tau0_16"]["I"] - win_checks["tau0_20"]["I"]),
                 abs(win_checks["tau0_30"]["I"] - win_checks["tau0_20"]["I"]))
    win_dS = max(abs(win_checks["tau0_16"]["S"] - win_checks["tau0_20"]["S"]),
                 abs(win_checks["tau0_30"]["S"] - win_checks["tau0_20"]["S"]))

    # Deep infall linear adherence on tau in [20, 150] AND genuine late-interval [100, 150] & terminal (>150) convergence
    long_fit_15 = analyze_equal_qball(raw_arrs["h015_long"], mu, a0, 20.0, 150.0)
    long_fit_20 = analyze_equal_qball(raw_arrs["h020_long"], mu, a0, 20.0, 150.0)

    def interval_constraints(arr, tau_lo, tau_hi=None):
        tau_v = arr[:, 1]
        m_c = (tau_v >= tau_lo) if tau_hi is None else ((tau_v >= tau_lo) & (tau_v <= tau_hi))
        m_h = m_c & (arr[:, 9] >= 0.0)
        return {
            "C_rel_max": float(np.max(arr[m_c, 8])),
            "C_rel_end": float(arr[m_c, 8][-1]),
            "H_rel_max": float(np.max(arr[m_h, 9])),
            "H_rel_end": float(arr[m_h, 9][-1]),
        }

    late_15 = interval_constraints(raw_arrs["h015_long"], 100.0, 150.0)
    late_20 = interval_constraints(raw_arrs["h020_long"], 100.0, 150.0)
    term_15 = interval_constraints(raw_arrs["h015_long"], 150.0, None)
    term_20 = interval_constraints(raw_arrs["h020_long"], 150.0, None)
    late_C_drop = late_20["C_rel_max"] / max(late_15["C_rel_max"], 1e-30)
    late_H_drop = late_20["H_rel_max"] / max(late_15["H_rel_max"], 1e-30)
    term_C_drop = term_20["C_rel_end"] / max(term_15["C_rel_end"], 1e-30)
    term_H_drop = term_20["H_rel_end"] / max(term_15["H_rel_end"], 1e-30)

    invariance = {
        "half_vs_full_max_diff": runs["h020_fullgrid"]["max_abs_diff_vs_half"],
        "shift037_dI": abs(runs["h020_shift037"]["I"] - runs["h020"]["I"]),
        "shift037_dS": abs(runs["h020_shift037"]["S"] - runs["h020"]["S"]),
        "padding_dI": abs(runs["h020_pad_xi35"]["I"] - runs["h020"]["I"]),
        "padding_dS": abs(runs["h020_pad_xi35"]["S"] - runs["h020"]["S"]),
        "logfloor_dI": abs(runs["h020_floor1e10"]["I"] - runs["h020"]["I"]),
        "logfloor_dS": abs(runs["h020_floor1e10"]["S"] - runs["h020"]["S"]),
        "damping_dI": abs(runs["h020_damp_kap02"]["I"] - runs["h020"]["I"]),
        "damping_dS": abs(runs["h020_damp_kap02"]["S"] - runs["h020"]["S"]),
        "post_transient_window_dI": win_dI,
        "post_transient_window_dS": win_dS,
    }

    checks = {
        "constraints_GH_and_ADM_converge_8x": C_drop >= 8.0 and H_drop >= 8.0 and M_drop >= 8.0,
        "newtonian_infall_within_1pct_at_h015_and_h010": (
            abs(runs["h015_long"]["I"] - 1.0) < 0.01
            and abs(runs["h015_long"]["S"] - 1.0) < 0.01
            and abs(runs["h010"]["I"] - 1.0) < 0.01
            and abs(runs["h010"]["S"] - 1.0) < 0.01
        ),
        "post_newtonian_5d_1pn_and_mass_matching": (
            abs(I_ext - th_ref["I"]) < 3e-4
            and abs(S_ext - th_ref["S"]) < 1e-3
            and abs(init_energy_shift_meas - init_energy_shift_pred) < 1e-5
            and win_dI < 1e-4 and win_dS < 5e-4
        ),
        "deep_infall_macroscopic_drop_linearity_and_late_constraints": (
            runs["h015_long"]["A_end_run"] < 6.0
            and abs(long_fit_15["S"] - 1.0) < 0.015
            and long_fit_15["fit_rel_resid"] < 0.01
            and late_15["C_rel_max"] < 1e-3
            and term_15["C_rel_max"] < 1e-3
            and late_C_drop > 2.0 and late_H_drop > 2.0
            and term_C_drop > 2.0 and term_H_drop > 2.0
        ),
        "symmetry_registry_padding_floor_and_damping_invariance": (
            invariance["half_vs_full_max_diff"] < 1e-10
            and invariance["shift037_dI"] < 1e-4 and invariance["shift037_dS"] < 5e-4
            and invariance["padding_dI"] < 1e-5 and invariance["padding_dS"] < 1e-4
            and invariance["logfloor_dI"] < 1e-4 and invariance["logfloor_dS"] < 2e-4
            and invariance["damping_dI"] < 2e-4 and invariance["damping_dS"] < 5e-4
        ),
    }

    return {
        "theory_1pn": th_ref,
        "init_mass_matching": {
            "E1_isolated": E1_iso,
            "E1_two_body": E1_two,
            "rel_shift_measured": init_energy_shift_meas,
            "rel_shift_predicted_eps_over_16": init_energy_shift_pred,
            "release_A0_over_a0sq_minus_1": runs["h010"]["A_start"] / (a0 * a0) - 1.0,
            "release_predicted_3eps_over_4": theory["A_release_slope"] * eps_ref,
        },
        "post_transient_windows_h010": win_checks,
        "runs": runs,
        "deep_infall_tau20_150": {
            "h015": long_fit_15,
            "h020": long_fit_20,
            "late_interval_100_150": {
                "h015": late_15, "h020": late_20,
                "C_drop_020_to_015": late_C_drop, "H_drop_020_to_015": late_H_drop,
            },
            "terminal_interval_gt150": {
                "h015": term_15, "h020": term_20,
                "C_drop_020_to_015": term_C_drop, "H_drop_020_to_015": term_H_drop,
            },
        },
        "extrapolated_h0": {
            "I": I_ext,
            "S": S_ext,
            "I_err_vs_1pn": abs(I_ext - th_ref["I"]),
            "S_err_vs_1pn": abs(S_ext - th_ref["S"]),
        },
        "constraint_convergence_h020_to_h010": {"C_drop": C_drop, "H_drop": H_drop, "M_drop": M_drop},
        "invariance": invariance,
        "checks": checks,
        "PASS": all(checks.values()),
    }


# ===========================================================================
# S25N-G3: Mass eps-Scaling, Explicit Separation a0 Sweep, WEP, Second Gauge
# ===========================================================================
def run_g3_scaling_wep_gauge(bins: dict[str, Path], tmp_dir: Path, theory: dict, g2_data: dict):
    q2 = bins["qball_f2"]
    R = 1.0

    # Run ALL 10 independent G3 Q-ball evolutions in parallel (longest first)
    g3_specs = [
        ("unequal_h0.15", 0.15, 100.0, 0.06, 4.0, 1.0, 0.02, -4.0, 1.25, {"HALF": "0", "XI": "31.0", "EVERY": "0.25", "ADMEV": "25"}),
        ("a0_5p0",        0.15, 154.0, 0.04, 5.0, R,   0.04, -5.0, R,    {"HALF": "1", "XI": "35.5", "EVERY": "0.25", "ADMEV": "20"}),
        ("mu002_h0.15",   0.15, 140.0, 0.02, 4.0, R,   0.02, -4.0, R,    {"HALF": "1", "XI": "34.0", "EVERY": "0.25", "ADMEV": "20"}),
        ("lapse1_h0.15",  0.15, 100.0, 0.04, 4.0, R,   0.04, -4.0, R,    {"HALF": "1", "XI": "31.0", "LAPSE1": "1", "EVERY": "0.25", "ADMEV": "20"}),
        ("a0_3p5",        0.15,  76.0, 0.04, 3.5, R,   0.04, -3.5, R,    {"HALF": "1", "XI": "29.0", "EVERY": "0.25", "ADMEV": "20"}),
        ("mu008_h0.15",   0.15,  70.0, 0.08, 4.0, R,   0.08, -4.0, R,    {"HALF": "1", "XI": "28.0", "EVERY": "0.25", "ADMEV": "20"}),
        ("unequal_h0.20", 0.20, 100.0, 0.06, 4.0, 1.0, 0.02, -4.0, 1.25, {"HALF": "0", "XI": "31.0", "EVERY": "0.25", "ADMEV": "25"}),
        ("mu002_h0.20",   0.20, 140.0, 0.02, 4.0, R,   0.02, -4.0, R,    {"HALF": "1", "XI": "34.0", "EVERY": "0.25", "ADMEV": "20"}),
        ("lapse1_h0.20",  0.20, 100.0, 0.04, 4.0, R,   0.04, -4.0, R,    {"HALF": "1", "XI": "31.0", "LAPSE1": "1", "EVERY": "0.25", "ADMEV": "20"}),
        ("mu008_h0.20",   0.20,  70.0, 0.08, 4.0, R,   0.08, -4.0, R,    {"HALF": "1", "XI": "28.0", "EVERY": "0.25", "ADMEV": "20"}),
    ]

    def _run_g3(sp_row):
        tag, h, T_v, m1, x1, r1, m2, x2, r2, env = sp_row
        return tag, run_qball_case(q2, tmp_dir / f"g3_{tag}.dat", h, T_v, m1, x1, r1, m2, x2, r2, env)

    g3_raw = {}
    with cf.ThreadPoolExecutor(max_workers=_pool_workers()) as ex:
        for tag, arr in ex.map(_run_g3, g3_specs):
            g3_raw[tag] = arr

    # 1. Mass eps-scaling at a0 = 4: mu = 0.02 (eps=0.00125), 0.04 (0.0025, from G2), 0.08 (0.005)
    eps_rows = {}
    for label, mu_v, t0, t1 in (
        ("mu002", 0.02, 28.0, 138.0),
        ("mu008", 0.08, 14.0, 69.0),
    ):
        sub = {
            f"h{h:.2f}": analyze_equal_qball(g3_raw[f"{label}_h{h:.2f}"], mu_v, 4.0, t0, t1)
            for h in (0.20, 0.15)
        }
        I_ex = richardson_h4([sub["h0.20"]["I"], sub["h0.15"]["I"]], [0.20, 0.15])
        S_ex = richardson_h4([sub["h0.20"]["S"], sub["h0.15"]["S"]], [0.20, 0.15])
        th = integrate_1pn_theory(theory, mu_v, 4.0, t0, t1)
        eps_v = mu_v / 16.0
        eps_rows[label] = {
            "mu": mu_v, "eps": eps_v,
            "I_h0": I_ex, "S_h0": S_ex,
            "I_1pn": th["I"], "S_1pn": th["S"],
            "dI_over_eps": (I_ex - 1.0) / eps_v, "dI_1pn_over_eps": (th["I"] - 1.0) / eps_v,
            "dS_over_eps": (S_ex - 1.0) / eps_v, "dS_1pn_over_eps": (th["S"] - 1.0) / eps_v,
            "runs": sub,
        }
    # Add mu = 0.04 from G2 (extrapolated from h = 0.20, 0.15 for apples-to-apples 2-grid comparison)
    I_04 = richardson_h4([g2_data["runs"]["h020"]["I"], g2_data["runs"]["h015_long"]["I"]], [0.20, 0.15])
    S_04 = richardson_h4([g2_data["runs"]["h020"]["S"], g2_data["runs"]["h015_long"]["S"]], [0.20, 0.15])
    th_04 = g2_data["theory_1pn"]
    eps_rows["mu004"] = {
        "mu": 0.04, "eps": 0.0025,
        "I_h0": I_04, "S_h0": S_04,
        "I_1pn": th_04["I"], "S_1pn": th_04["S"],
        "dI_over_eps": (I_04 - 1.0) / 0.0025, "dI_1pn_over_eps": (th_04["I"] - 1.0) / 0.0025,
        "dS_over_eps": (S_04 - 1.0) / 0.0025, "dS_1pn_over_eps": (th_04["S"] - 1.0) / 0.0025,
    }

    # 2. Explicit separation sweep (a0 = 3.5, 4.0, 5.0 at fixed mu = 0.04, h = 0.15)
    #    Independently measures:
    #      (a) raw tidal slope exponent p_A ~ 2.00 (without adding +1),
    #      (b) direct centroid slope exponent p_cent ~ 2.00 (independent of tidal inversion),
    #      (c) initial tidal scaling |E(0)| ~ a0^-4.00 (directly verifying |E| ~ 6 mu/a^4).
    sep_rows = {}
    sep_rows["a0_4p0"] = {
        "a0": 4.0,
        "I": g2_data["runs"]["h015_long"]["I"],
        "S": g2_data["runs"]["h015_long"]["S"],
        "raw_dA_dtau2": g2_data["runs"]["h015_long"]["raw_dA_dtau2"],
        "raw_dX2_dt2": g2_data["runs"]["h015_long"]["raw_dX2_dt2"],
        "abs_E_t0": g2_data["runs"]["h015_long"]["abs_E_t0"],
        "C_rel_end": g2_data["runs"]["h015_long"]["C_rel_end"],
    }
    for tag, a0_v, tau0_v, tau1_v in (("a0_3p5", 3.5, 16.0, 74.0), ("a0_5p0", 5.0, 30.0, 151.0)):
        res = analyze_equal_qball(g3_raw[tag], 0.04, a0_v, tau0_v, tau1_v)
        sep_rows[tag] = {
            "a0": a0_v, "I": res["I"], "S": res["S"],
            "raw_dA_dtau2": res["raw_dA_dtau2"],
            "raw_dX2_dt2": res["raw_dX2_dt2"],
            "abs_E_t0": res["abs_E_t0"],
            "C_rel_end": res["C_rel_end"],
            "H_rel_max": res["H_rel_max"],
        }
    a0_vec = np.array([3.5, 4.0, 5.0])
    slp_vec = np.array([sep_rows["a0_3p5"]["raw_dA_dtau2"], sep_rows["a0_4p0"]["raw_dA_dtau2"], sep_rows["a0_5p0"]["raw_dA_dtau2"]])
    cent_vec = np.array([sep_rows["a0_3p5"]["raw_dX2_dt2"], sep_rows["a0_4p0"]["raw_dX2_dt2"], sep_rows["a0_5p0"]["raw_dX2_dt2"]])
    E0_vec = np.array([sep_rows["a0_3p5"]["abs_E_t0"], sep_rows["a0_4p0"]["abs_E_t0"], sep_rows["a0_5p0"]["abs_E_t0"]])
    p_A_fit = float(-np.polyfit(np.log(a0_vec), np.log(slp_vec), 1)[0])
    p_cent_fit = float(-np.polyfit(np.log(a0_vec), np.log(cent_vec), 1)[0])
    p_E0_fit = float(-np.polyfit(np.log(a0_vec), np.log(E0_vec), 1)[0])
    p_force_implied = p_A_fit + 1.0  # conditional on |E| ~ a0^-4 (verified by p_E0_fit) and centroid p_cent_fit

    # 3. Unequal-mass infall: mu1 = 0.06, R1 = 1.0 vs mu2 = 0.02, R2 = 1.25 (3:1 mass, 4.7x compactness ratio)
    unequal_runs = {
        f"h{h:.2f}": analyze_unequal_qball(g3_raw[f"unequal_h{h:.2f}"], 0.06, 0.02, 8.0, 20.0, 98.5)
        for h in (0.20, 0.15)
    }
    share_h0 = richardson_h4([unequal_runs["h0.20"]["shift_share"], unequal_runs["h0.15"]["shift_share"]], [0.20, 0.15])
    rel_slope_h0 = richardson_h4([unequal_runs["h0.20"]["rel_slope"], unequal_runs["h0.15"]["rel_slope"]], [0.20, 0.15])
    exp_share = unequal_runs["h0.15"]["expected_share"]

    # 4. Alternate initial-lapse gauge: alpha(0) = 1, d_t g_0i(0) = -2 d_i ln psi (harmonic evolution)
    gauge_runs = {}
    for h, ref_tag in ((0.20, "h020"), (0.15, "h015_long")):
        arr = g3_raw[f"lapse1_h{h:.2f}"]
        res = analyze_equal_qball(arr, 0.04, 4.0, 20.0, 98.0)
        pre_mask = arr[:, 1] <= 55.0
        res["C_rel_pre55"] = float(np.max(arr[pre_mask, 8]))
        res["dI_vs_harm"] = abs(res["I"] - g2_data["runs"][ref_tag]["I"])
        res["dS_vs_harm"] = abs(res["S"] - g2_data["runs"][ref_tag]["S"])
        gauge_runs[f"h{h:.2f}"] = res

    checks = {
        "eps_scaling_I_proportional_to_eps": all(
            abs(eps_rows[k]["dI_over_eps"] - eps_rows[k]["dI_1pn_over_eps"]) < 0.08
            for k in ("mu002", "mu004", "mu008")
        ),
        "eps_scaling_S_matches_1pn": all(
            abs(eps_rows[k]["dS_over_eps"] - eps_rows[k]["dS_1pn_over_eps"]) < 0.25
            for k in ("mu002", "mu004", "mu008")
        ),
        "explicit_separation_sweep_confirms_1_over_r3": (
            abs(p_A_fit - 2.0) < 0.03
            and abs(p_cent_fit - 2.0) < 0.05
            and abs(p_E0_fit - 4.0) < 0.03
            and all(abs(sep_rows[k]["S"] - 1.0) < 0.015 for k in ("a0_3p5", "a0_4p0", "a0_5p0"))
            and all(abs(sep_rows[k]["I"] - 1.0) < 0.01 for k in ("a0_3p5", "a0_4p0", "a0_5p0"))
        ),
        "unequal_mass_reciprocal_sharing_and_newtonian_normalization": (
            abs(unequal_runs["h0.15"]["shift_share"] - exp_share) < 0.01 * exp_share
            and abs(share_h0 - exp_share) < 0.005 * exp_share
            and abs(rel_slope_h0 - 1.0) < 0.015
            and abs(unequal_runs["h0.15"]["com_drift"]) < 0.01
        ),
        "alternate_initial_lapse_gauge_invariant": (
            gauge_runs["h0.20"]["dI_vs_harm"] < 5e-4
            and gauge_runs["h0.20"]["dS_vs_harm"] < 5e-4
            and gauge_runs["h0.15"]["dI_vs_harm"] < 2e-4
            and gauge_runs["h0.15"]["dS_vs_harm"] < 2e-4
            and gauge_runs["h0.15"]["C_rel_pre55"] < 0.5 * gauge_runs["h0.20"]["C_rel_pre55"]
        ),
    }

    return {
        "bare_theory_note": (
            "Q-ball preparations fix kappa_5 A_f^2 = mu_f/(3 R_f^2), so varying mu_f or R_f "
            "rescales the physical canonical potential V_f(Phi) = (A_f^2/R_f^2) U_hat(|Phi|^2/A_f^2) "
            "across normalized lump models rather than within a single fixed scalar potential."
        ),
        "eps_scaling": eps_rows,
        "separation_sweep": {
            "rows": sep_rows,
            "p_A_fit": p_A_fit,
            "p_cent_fit": p_cent_fit,
            "p_E0_fit": p_E0_fit,
            "p_force_implied": p_force_implied,
        },
        "unequal_mass_infall": {
            "runs": unequal_runs,
            "share_h0": share_h0,
            "rel_slope_h0": rel_slope_h0,
            "scope_note": (
                "Harmonic-coordinate energy-weighted centroids (exact at 0PN; coordinate-dependent at 1PN). "
                "Verifies reciprocal sharing and expected Newtonian relative acceleration for this unequal-mass, "
                "distinct-radius pair (constraining lambda_1*lambda_2 = 1; does not rule out reciprocal composition factors)."
            ),
        },
        "alternate_initial_lapse": {
            "runs": gauge_runs,
            "scope_note": "Unit lapse alpha(0) = 1 is an alternate initial slicing condition evolved under harmonic gauge.",
        },
        "checks": checks,
        "PASS": all(checks.values()),
    }


# ===========================================================================
# S25N-G4: Decisive MUST-FAIL Controls Through Exact Same Compiled Engine
# ===========================================================================
def run_g4_must_fail_controls(bins: dict[str, Path], tmp_dir: Path, g2_data: dict):
    q2 = bins["qball_f2"]
    q1 = bins["qball_f1"]
    mu, a0, R = 0.04, 4.0, 1.0
    tau0, tau1 = 20.0, 98.0

    g4_specs = [
        ("frozen",     q2, 0.20, 100.0, mu, a0, R, mu, -a0, R, {"HALF": "1", "XI": "31.0", "FROZEN": "1", "EVERY": "0.25", "ADMEV": "20"}),
        ("qt_half",    q2, 0.20, 100.0, mu, a0, R, mu, -a0, R, {"HALF": "1", "XI": "31.0", "QT": "0.5", "EVERY": "0.25", "ADMEV": "20"}),
        ("nosolve",    q2, 0.20, 100.0, mu, a0, R, mu, -a0, R, {"HALF": "1", "XI": "31.0", "NOSOLVE": "1", "EVERY": "0.25", "ADMEV": "20"}),
        ("shared_f1",  q1, 0.20,  60.0, mu, 3.2, R, mu, -3.2, R, {"HALF": "1", "XI": "30.0", "FLATG": "1", "FROZEN": "1", "NOSOLVE": "1", "KO": "0.0", "EVERY": "0.5", "ADMEV": "20"}),
        ("distinct_f2",q2, 0.20,  60.0, mu, 3.2, R, mu, -3.2, R, {"HALF": "1", "XI": "30.0", "FLATG": "1", "FROZEN": "1", "NOSOLVE": "1", "KO": "0.0", "EVERY": "0.5", "ADMEV": "20"}),
        ("damp_q13",   q2, 0.25,  30.0, 0.0, 0.0, 1.0, 0.0, 0.0, 1.0, {"HALF": "1", "XI": "27.5", "SEEDPERT": "1", "KAP": "1.5", "QD": f"{1.0/3.0:.17g}", "EVERY": "0.5", "ADMEV": "100"}),
        ("damp_q12",   q2, 0.25,  30.0, 0.0, 0.0, 1.0, 0.0, 0.0, 1.0, {"HALF": "1", "XI": "27.5", "SEEDPERT": "1", "KAP": "1.5", "QD": "0.5", "EVERY": "0.5", "ADMEV": "100"}),
    ]

    def _run_g4(sp_row):
        tag, bpath, h, T_v, m1, x1, r1, m2, x2, r2, env = sp_row
        return tag, run_qball_case(bpath, tmp_dir / f"g4_{tag}.dat", h, T_v, m1, x1, r1, m2, x2, r2, env)

    g4_raw = {}
    with cf.ThreadPoolExecutor(max_workers=_pool_workers()) as ex:
        for tag, arr in ex.map(_run_g4, g4_specs):
            g4_raw[tag] = arr

    res_frz = analyze_equal_qball(g4_raw["frozen"], mu, a0, tau0, tau1)
    res_qt = analyze_equal_qball(g4_raw["qt_half"], mu, a0, tau0, tau1)
    res_qt["product_I_times_S"] = res_qt["I"] * res_qt["S"]
    res_nos = analyze_equal_qball(g4_raw["nosolve"], mu, a0, tau0, tau1)
    drift_shared_f1 = float(g4_raw["shared_f1"][-1, 4] - g4_raw["shared_f1"][0, 4])
    drift_distinct_f2 = float(g4_raw["distinct_f2"][-1, 4] - g4_raw["distinct_f2"][0, 4])
    c_ratio_q13 = float(g4_raw["damp_q13"][-1, 11] / max(g4_raw["damp_q13"][0, 11], 1e-30))
    c_ratio_q12 = float(g4_raw["damp_q12"][-1, 11] / max(g4_raw["damp_q12"][0, 11], 1e-30))

    # 6. Fabricated 3+1D 1/r^2 infall scored through BOTH trajectory a^2 AND 3+1D midpoint tidal E_3D = -4 G_eff / a^3
    fab_traj_slopes = []
    fab_tidal_slopes = []
    for a0_v, t_lo, t_hi in ((3.5, 16.0, 74.0), (4.0, 20.0, 98.0), (5.0, 30.0, 151.0)):
        G_eff = mu / 8.0
        dt_f = 0.05
        n_f = int(round(t_hi / dt_f))
        y = np.array([a0_v, 0.0])
        ts_f = np.linspace(0.0, n_f * dt_f, n_f + 1)
        as_f = np.empty(n_f + 1)
        as_f[0] = a0_v
        for idx in range(n_f):
            def f_3d(yv):
                return np.array([yv[1], -G_eff / (4.0 * yv[0] * yv[0])])
            k1 = f_3d(y); k2 = f_3d(y + 0.5 * dt_f * k1); k3 = f_3d(y + 0.5 * dt_f * k2); k4 = f_3d(y + dt_f * k3)
            y = y + (dt_f / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4)
            as_f[idx + 1] = y[0]
        m_f = (ts_f >= t_lo) & (ts_f <= t_hi)
        p_traj = np.polyfit(ts_f[m_f] ** 2, as_f[m_f] ** 2, 1)
        fab_traj_slopes.append(float(-p_traj[0]))
        # 3+1D midpoint tidal curvature E_3D = -4 G_eff / a^3 fed through the exact 4+1D scorer A = sqrt(6 mu / |E|)
        E_3d = 4.0 * G_eff / (as_f[m_f] ** 3)
        A_from_E3d = np.sqrt(6.0 * mu / E_3d)
        p_tid = np.polyfit(ts_f[m_f] ** 2, A_from_E3d, 1)
        fab_tidal_slopes.append(float(-p_tid[0]))
    fab_p_A_traj = float(-np.polyfit(np.log(np.array([3.5, 4.0, 5.0])), np.log(np.array(fab_traj_slopes)), 1)[0])
    fab_p_A_tidal = float(-np.polyfit(np.log(np.array([3.5, 4.0, 5.0])), np.log(np.array(fab_tidal_slopes)), 1)[0])

    checks = {
        "frozen_metric_MUST_FAIL_exact_static_curvature": (
            abs(res_frz["S"]) < 1e-10
            and abs(res_frz["A_end_run"] - res_frz["A_start"]) < 1e-10
        ),
        "wrong_4d_trace_qT_half_MUST_FAIL": (
            abs(res_qt["I"] - math.sqrt(4.0 / 3.0)) < 0.02
            and abs(res_qt["S"] - math.sqrt(3.0 / 4.0)) < 0.02
            and res_qt["C_rel_end"] > 0.10
        ),
        "unsolved_init_MUST_FAIL_constraint_and_1pn": (
            res_nos["I"] < 0.999
            and res_nos["H_rel_t0"] > 20.0 * g2_data["runs"]["h020"]["H_rel_t0"]
        ),
        "shared_field_tail_trap_MUST_FAIL_vs_two_fields": (
            drift_shared_f1 < -0.10
            and abs(drift_distinct_f2) < 2e-3
            and abs(drift_shared_f1) > 100.0 * abs(drift_distinct_f2)
        ),
        "damping_q12_offshell_MUST_FAIL_vs_q13": (
            c_ratio_q13 < 0.25
            and c_ratio_q12 > 2.0
            and (c_ratio_q12 / max(c_ratio_q13, 1e-30)) > 10.0
        ),
        "fabricated_1_over_r2_scorer_MUST_FAIL": (
            abs(fab_p_A_traj - 1.0) < 0.08
            and abs(fab_p_A_tidal - 1.5) < 0.08
            and abs(fab_p_A_tidal - 2.0) > 0.4
        ),
    }

    return {
        "frozen_metric": res_frz,
        "wrong_qT_half": res_qt,
        "unsolved_init": res_nos,
        "shared_field_trap": {
            "drift_shared_f1": drift_shared_f1,
            "drift_distinct_f2": drift_distinct_f2,
            "contrast_ratio": abs(drift_shared_f1) / max(abs(drift_distinct_f2), 1e-30),
        },
        "offshell_damping": {
            "C_l2_ratio_q13": c_ratio_q13,
            "C_l2_ratio_q12": c_ratio_q12,
            "q12_over_q13_ratio": c_ratio_q12 / max(c_ratio_q13, 1e-30),
        },
        "fabricated_1_over_r2": {
            "p_A_traj": fab_p_A_traj,
            "p_A_from_3d_tidal": fab_p_A_tidal,
            "traj_slopes": fab_traj_slopes,
            "tidal_slopes": fab_tidal_slopes,
        },
        "checks": checks,
        "PASS": all(checks.values()),
    }


# ===========================================================================
# S25N-G5: Independent Compact (1-r^2)_+^6 (C^5) Dust Collapse, L''(0), & Live Ricci Gate
# ===========================================================================
def _dust_shape(z: float, d: float, wA: float, wB: float):
    f, p = 1.0, 0.0
    for delta, w in ((z + 0.5 * d, wA), (z - 0.5 * d, wB)):
        x = delta * delta
        y = max(1.0 - x, 0.0)
        if x < 1.0:
            f += w * sum(y**k for k in range(8))
            p += 2.0 * delta * w * (-sum(k * (y ** (k - 1)) for k in range(1, 8)))
        else:
            f += w / x
            p += 2.0 * delta * w * (-1.0 / (x * x))
    return f, p


def _dust_exact_targets(d: float, wA: float, wB: float):
    l, r = -0.5 * d, 0.5 * d
    psi = lambda z: _dust_shape(z, d, wA, wB)[0]
    dp = lambda z: _dust_shape(z, d, wA, wB)[1]
    pts = [l + 1.0, r - 1.0] if d > 2.0 else []
    L0 = spi.quad(psi, l, r, points=pts, epsabs=1e-15, epsrel=1e-13)[0]
    g2 = spi.quad(lambda z: (dp(z) ** 2) / (psi(z) ** 3), l, r, points=pts, epsabs=1e-15, epsrel=1e-13)[0]
    bdry = 2.0 * (dp(r) / (psi(r) ** 2) - dp(l) / (psi(l) ** 2))
    Ldd_live = bdry + g2
    # Analytically derived frozen static-metric (ds^2 = -psi^-4 dt^2 + psi^2 dz^2) release target:
    # constant-tau slice has t(z, tau) = tau * psi(z)^2 + O(tau^3), contributing -4 int(psi_z^2/psi^3) dz
    Ldd_frozen = bdry - 4.0 * g2
    a_newt = -4.0 * (wA + wB) / (d**3)
    return L0, Ldd_live, Ldd_frozen, a_newt


def _dust_axis_ricci(u: np.ndarray, x: np.ndarray, t: np.ndarray, idx: int):
    """Independent metric-only Ricci, ADM constraints, and midpoint tide along the axis."""
    n = len(x)
    dx = x[1] - x[0]
    dt = t[1] - t[0]

    def D1(m, dim):
        step = dt if dim == 0 else dx
        return (
            np.roll(m, -3, dim) - 9.0 * np.roll(m, -2, dim) + 45.0 * np.roll(m, -1, dim)
            - 45.0 * np.roll(m, 1, dim) + 9.0 * np.roll(m, 2, dim) - np.roll(m, 3, dim)
        ) / (60.0 * step)

    def D2(m, dim):
        step = dt if dim == 0 else dx
        return (
            2.0 * (np.roll(m, 3, dim) + np.roll(m, -3, dim))
            - 27.0 * (np.roll(m, 2, dim) + np.roll(m, -2, dim))
            + 270.0 * (np.roll(m, 1, dim) + np.roll(m, -1, dim))
            - 490.0 * m
        ) / (180.0 * step * step)

    m = u[idx - 3 : idx + 4, :, :, :7]
    p = m[:, :, 0]
    s = (8.0 * m[:, :, 1] - m[:, :, 2]) / (6.0 * dx)
    rr = (16.0 * (m[:, :, 1] - p) - (m[:, :, 2] - p)) / (6.0 * dx * dx)
    I3 = np.eye(3)

    def mat(pv):
        g = np.zeros((n, 5, 5))
        g[:, 0, 0] = pv[:, 0]
        g[:, 1, 0] = g[:, 0, 1] = pv[:, 1]
        g[:, 1, 1] = pv[:, 3]
        g[:, 2:, 2:] = I3 * pv[:, 5, None, None]
        return g

    g = mat(p[3])
    G = np.linalg.inv(g)
    H = np.zeros((n, 5, 5, 5))
    T = np.zeros((n, 5, 5, 5, 5))
    for a in (0, 1):
        H[:, a] = mat(D1(p, a)[3])
        T[:, a, a] = mat(D2(p, a)[3])
        for j in range(2, 5):
            H[:, j, a, j] = H[:, j, j, a] = s[3, :, 2 + 2 * a]
            T[:, j, j, a, a] = rr[3, :, 3 * a]
            T[:, j, j, 0, 1] = T[:, j, j, 1, 0] = rr[3, :, 1]
            for b in (0, 1):
                v = D1(s, b)[3, :, 2 + 2 * a]
                T[:, b, j, a, j] = T[:, j, b, a, j] = T[:, b, j, j, a] = T[:, j, b, j, a] = v
    T[:, 0, 1] = T[:, 1, 0] = mat(D1(D1(p, 0), 1)[3])
    for j in range(2, 5):
        for k in range(2, 5):
            T[:, j, j, k, k] = rr[3, :, 5 if k == j else 6]
            if k != j:
                T[:, j, k, j, k] = T[:, j, k, k, j] = 0.5 * (rr[3, :, 5] - rr[3, :, 6])

    L = 0.5 * (H.swapaxes(1, 2) + H.transpose(0, 2, 3, 1) - H)
    U = np.einsum("nea,nabc->nebc", G, L)
    R = 0.5 * (
        np.einsum("nbcad->nabcd", T) + np.einsum("nadbc->nabcd", T)
        - np.einsum("nbdac->nabcd", T) - np.einsum("nacbd->nabcd", T)
    ) + np.einsum("nead,nebc->nabcd", L, U) - np.einsum("neac,nebd->nabcd", L, U)
    Ric = np.einsum("nac,nabcd->nbd", G, R)
    Rsc = np.einsum("nab,nab->n", Ric, G)
    normal = -G[:, 0, :] / np.sqrt(-G[:, 0, 0])[:, None]
    grad = np.zeros_like(normal)
    for k in (0, 1):
        grad[:, k] = D1(u[idx - 3 : idx + 4, :, 0, 14], k)[3]
    vel = -np.einsum("nab,nb->na", G, grad)
    R_uu = np.einsum("nab,na,nb->n", Ric, vel, vel)
    W = np.einsum("na,na->n", grad, normal)
    rho = u[idx, :, 0, 16:].sum(axis=-1) / (np.sqrt(g[:, 1, 1] * (g[:, 2, 2] ** 3)) * W)
    err = Ric - 0.5 * g * Rsc[:, None, None] - rho[:, None, None] * grad[:, :, None] * grad[:, None, :]
    ham = 2.0 * np.einsum("nab,na,nb->n", err, normal, normal)
    tidal = R[:, 0, 1, 0, 1] / (g[:, 0, 1] ** 2 - g[:, 0, 0] * g[:, 1, 1])
    return np.column_stack([R_uu, rho, ham, tidal])


def run_dust_case(
    dust_bin: Path, tmp_dir: Path, tag: str,
    N: int, T_end: float, d: float, wA: float, wB: float,
    alpha_p: float = 2.0, qt: float = 1.0 / 3.0, freeze: int = 0,
    off: float = 0.0, cfl: float = 0.4, kd: float = 1.0, drop_ang: int = 0,
):
    bin_file = tmp_dir / f"dust_{tag}.bin"
    cmd = [
        str(dust_bin), str(bin_file), str(N), f"{T_end:.10g}", f"{d:.10g}",
        f"{wA:.10g}", f"{wB:.10g}", f"{alpha_p:.10g}", f"{qt:.17g}",
        str(freeze), f"{off:.10g}", f"{cfl:.10g}", f"{kd:.10g}", str(drop_ang),
    ]
    res = subprocess.run(cmd, capture_output=True, text=True, check=False)
    if res.returncode != 0:
        raise RuntimeError(f"dust run {tag} failed ({res.returncode}): {res.stderr}")
    Cmax = float(res.stdout.strip())
    nt = int(math.ceil(T_end / (cfl / N)))
    t_arr = np.linspace(0.0, T_end, nt + 1)
    u = np.fromfile(bin_file, dtype=np.float64).reshape(nt + 1, -1, 3, 18)
    zfin = u.shape[1] // 2
    x = np.arange(-zfin, zfin + 1, dtype=float) / N
    bin_file.unlink(missing_ok=True)
    return u, x, t_arr, Cmax


def run_g5_dust_crosschecks(bins: dict[str, Path], tmp_dir: Path):
    dust_bin = bins["dust"]

    # 1. Exact finite-time 4+1D LTB spherical dust collapse (w = 5e-4, N = 16, 24, 32 + drop_ang control)
    labels = np.array([0.25, 0.50, 0.75, 1.00, 1.25])
    w_sph = 5e-4
    E0_arr, R0_arr = [], []
    for a_lbl in labels:
        psi0, dpsi0 = _dust_shape(float(a_lbl), 0.0, w_sph, 0.0)
        E0_arr.append((1.0 + a_lbl * dpsi0 / psi0) ** 2 - 1.0)
        R0_arr.append(a_lbl * psi0)
    E0_arr = np.array(E0_arr)
    R0_arr = np.array(R0_arr)
    tau_sph = 0.24
    Y_exact = np.sqrt(R0_arr**2 + E0_arr * tau_sph * tau_sph)

    def _run_sph(sp_row):
        tag, N, d_ang = sp_row
        u, x, t_arr, Cmax = run_dust_case(dust_bin, tmp_dir, tag, N, 0.30, 0.0, w_sph, 0.0, drop_ang=d_ang)
        rows = []
        for row in u[:, :, 0]:
            y_lbl = row[:, 15]
            vals = np.column_stack([row[:, 14], x * np.sqrt(row[:, 5])])
            rows.append(spinterp.make_interp_spline(y_lbl, vals, k=5)(labels))
        rows = np.array(rows)
        Y_meas = np.array([spinterp.make_interp_spline(z[:, 0], z[:, 1], k=5)(tau_sph) for z in rows.transpose(1, 0, 2)])
        rel_contract_err = float(np.max(np.abs((Y_meas - Y_exact) / (Y_exact - R0_arr))))
        return tag, {"N": N, "max_rel_contraction_err": rel_contract_err, "Cmax": Cmax}

    sph_results = {}
    with cf.ThreadPoolExecutor(max_workers=_pool_workers()) as ex:
        for tag, res in ex.map(_run_sph, (("S32", 32, 0), ("S24", 24, 0), ("S24_drop_ang_bad", 24, 1), ("S16", 16, 0))):
            sph_results[tag] = res

    # 2. Exact finite-size two-body release L''(0) & two-epoch leading-order Ricci response Delta R_uu
    def measure_pair(tag, N, d, wA, wB, alpha_p=2.0, freeze=0, off=0.0):
        u, x, t_arr, Cmax = run_dust_case(dust_bin, tmp_dir, tag, N, 0.30, d, wA, wB, alpha_p=alpha_p, freeze=freeze, off=off)
        # Geodesic length L(tau)
        spls = [spinterp.RectBivariateSpline(t_arr, x, u[:, :, 0, k], kx=5, ky=5, s=0) for k in (0, 1, 3, 14, 15)]

        def length_at(tau_v):
            ti = np.full_like(x, tau_v)
            for _ in range(5):
                ti -= (spls[3].ev(ti, x) - tau_v) / spls[3].ev(ti, x, dx=1)
            tz = -spls[3].ev(ti, x, dy=1) / spls[3].ev(ti, x, dx=1)
            integrand = np.sqrt(spls[2].ev(ti, x) + 2.0 * tz * spls[1].ev(ti, x) + tz * tz * spls[0].ev(ti, x))
            tgs = spls[4].ev(ti, x) - off / N
            lo, hi = spinterp.make_interp_spline(tgs, x, k=5)(np.array([-0.5 * d, 0.5 * d]))
            return float(spinterp.make_interp_spline(x, integrand - 1.0, k=5).integrate(lo, hi) + (hi - lo))

        L0_meas = length_at(0.0)
        z_t = np.array([0.08, 0.16, 0.24])
        a_u = np.array([2.0 * (length_at(float(tv)) - L0_meas) / (tv * tv) for tv in z_t])
        a0_fit = float(a_u @ np.array([1.5, -0.6, 0.1]))
        L0_ex, Ldd_ex, Ldd_frz_ex, a_newt = _dust_exact_targets(d, wA, wB)

        # Two-epoch local Ricci Delta R_uu (tau = 0.10 -> 0.20) on central tag -d/2, plus midpoint tide at tau=0.16
        # Note: dR_pred = (1/2) R_uu''(0) (tau2^2 - tau1^2) is the leading-order proper-time expansion (O(tau^4) neglected).
        zs = []
        mids = []
        for st in range(3, len(t_arr) - 3):
            ax = _dust_axis_ricci(u, x, t_arr, st)
            y_lbl = u[st, :, 0, 15] - off / N
            zs.append(spinterp.make_interp_spline(y_lbl, np.column_stack([u[st, :, 0, 14], ax]), k=5)(-0.5 * d))
            mids.append(spinterp.make_interp_spline(y_lbl, np.column_stack([u[st, :, 0, 14], ax[:, 3]]), k=5)(0.0))
        zs = np.array(zs)
        mids = np.array(mids)
        tt = np.array([0.10, 0.20])
        yy = spinterp.make_interp_spline(zs[:, 0], zs[:, 1:3], k=3)(tt)
        rho0 = 672.0 * wA / (_dust_shape(-0.5 * d, d, wA, wB)[0] ** 3)
        dR_pred = 0.5 * ((2.0 * rho0 / 3.0) ** 2) * (tt[1] ** 2 - tt[0] ** 2)
        dR_meas = float(yy[1, 0] - yy[0, 0])
        drho_meas = float(yy[1, 1] - yy[0, 1])
        tide_mid = float(spinterp.make_interp_spline(mids[:, 0], mids[:, 1], k=3)(0.16))
        return {
            "N": N, "d": d, "wA": wA, "alpha_p": alpha_p, "freeze": freeze, "off": off,
            "a0_fit": a0_fit, "Ldd_exact": Ldd_ex, "Ldd_frozen_exact": Ldd_frz_ex, "a_newt": a_newt,
            "rel_err_vs_Ldd_exact": abs(a0_fit - Ldd_ex) / abs(Ldd_ex),
            "rel_err_vs_Ldd_frozen": abs(a0_fit - Ldd_frz_ex) / abs(Ldd_frz_ex),
            "ratio_vs_newt": a0_fit / a_newt,
            "delta_Ruu_ratio": dR_meas / dR_pred,
            "delta_rho_ratio": (2.0 * drho_meas / 3.0) / dR_pred,
            "midpoint_tide_tau016": tide_mid,
            "Cmax": Cmax,
        }

    pair_specs = (
        ("R40_a2",        40, 3.0, 1e-4, 1e-4, 2.0, 0, 0.0),
        ("R40_a0_lapse1", 40, 3.0, 1e-4, 1e-4, 0.0, 0, 0.0),
        ("R32_a2",        32, 3.0, 1e-4, 1e-4, 2.0, 0, 0.0),
        ("R32_a0_lapse1", 32, 3.0, 1e-4, 1e-4, 0.0, 0, 0.0),
        ("R24_a2",        24, 3.0, 1e-4, 1e-4, 2.0, 0, 0.0),
        ("R24_a0_lapse1", 24, 3.0, 1e-4, 1e-4, 0.0, 0, 0.0),
        ("R24_shift037",  24, 3.0, 1e-4, 1e-4, 2.0, 0, 0.37),
        ("R24_frozen_bad",24, 3.0, 1e-4, 1e-4, 2.0, 1, 0.0),
        ("R16_a2",        16, 3.0, 1e-4, 1e-4, 2.0, 0, 0.0),
        ("D25",           24, 2.5, 2.5e-5, 2.5e-5, 2.0, 0, 0.0),
        ("D30",           24, 3.0, 2.5e-5, 2.5e-5, 2.0, 0, 0.0),
        ("D40",           24, 4.0, 2.5e-5, 2.5e-5, 2.0, 0, 0.0),
    )

    def _run_pair(sp_row):
        tag, N, dv, wa, wb, ap, frz, off_v = sp_row
        return tag, measure_pair(tag, N, dv, wa, wb, alpha_p=ap, freeze=frz, off=off_v)

    all_pairs = {}
    with cf.ThreadPoolExecutor(max_workers=_pool_workers()) as ex:
        for tag, res in ex.map(_run_pair, pair_specs):
            all_pairs[tag] = res
    pair_results = {
        k: all_pairs[k]
        for k in ("R16_a2", "R24_a2", "R32_a2", "R40_a2", "R24_a0_lapse1", "R32_a0_lapse1", "R40_a0_lapse1", "R24_shift037", "R24_frozen_bad")
    }
    sep_dust = {k: all_pairs[k] for k in ("D25", "D30", "D40")}

    # Order of convergence from N = 32 -> 40, gauge convergence across N = 24, 32, 40, and sub-cell registry invariance
    e32 = pair_results["R32_a2"]["rel_err_vs_Ldd_exact"]
    e40 = pair_results["R40_a2"]["rel_err_vs_Ldd_exact"]
    dust_conv_order = float(math.log(e32 / e40) / math.log(40.0 / 32.0))
    gauge_Ldd_rel_diff = abs(pair_results["R40_a0_lapse1"]["a0_fit"] - pair_results["R40_a2"]["a0_fit"]) / abs(pair_results["R40_a2"]["a0_fit"])
    gauge_Ruu_diffs = {
        "N24": abs(pair_results["R24_a0_lapse1"]["delta_Ruu_ratio"] - pair_results["R24_a2"]["delta_Ruu_ratio"]),
        "N32": abs(pair_results["R32_a0_lapse1"]["delta_Ruu_ratio"] - pair_results["R32_a2"]["delta_Ruu_ratio"]),
        "N40": abs(pair_results["R40_a0_lapse1"]["delta_Ruu_ratio"] - pair_results["R40_a2"]["delta_Ruu_ratio"]),
    }
    shift_Ldd_rel_diff = abs(pair_results["R24_shift037"]["a0_fit"] - pair_results["R24_a2"]["a0_fit"]) / abs(pair_results["R24_a2"]["a0_fit"])
    shift_Ruu_diff = abs(pair_results["R24_shift037"]["delta_Ruu_ratio"] - pair_results["R24_a2"]["delta_Ruu_ratio"])

    # 3. Weak-limit separation-difference ratio (d = 2.5, 3.0, 4.0 at N = 24, w = 2.5e-5)
    R_acc = (sep_dust["D25"]["a0_fit"] - sep_dust["D30"]["a0_fit"]) / (sep_dust["D30"]["a0_fit"] - sep_dust["D40"]["a0_fit"])
    R_tid = (sep_dust["D25"]["midpoint_tide_tau016"] - sep_dust["D30"]["midpoint_tide_tau016"]) / (
        sep_dust["D30"]["midpoint_tide_tau016"] - sep_dust["D40"]["midpoint_tide_tau016"]
    )
    # Invert R_p = (2.5^-p - 3^-p) / (3^-p - 4^-p) via bisection
    def invert_power(R_target):
        lo, hi = 0.5, 8.0
        for _ in range(80):
            mid = 0.5 * (lo + hi)
            val = (2.5 ** (-mid) - 3.0 ** (-mid)) / (3.0 ** (-mid) - 4.0 ** (-mid))
            if val < R_target:
                lo = mid
            else:
                hi = mid
        return 0.5 * (lo + hi)

    p_dust_acc = invert_power(R_acc)
    p_dust_tid = invert_power(R_tid)

    checks = {
        "spherical_ltb_collapse_accurate_and_drop_ang_MUST_FAIL": (
            sph_results["S32"]["max_rel_contraction_err"] < 1e-4
            and sph_results["S24_drop_ang_bad"]["max_rel_contraction_err"] > 0.10
        ),
        "exact_Ldd_release_4th_order_gauge_and_registry_invariant": (
            pair_results["R40_a2"]["rel_err_vs_Ldd_exact"] < 0.006
            and 3.8 < dust_conv_order < 4.3
            and gauge_Ldd_rel_diff < 1e-5
            and shift_Ldd_rel_diff < 1e-5
            and shift_Ruu_diff < 1e-3
        ),
        "two_epoch_live_Ricci_gauge_convergent_and_frozen_MUST_FAIL": (
            abs(pair_results["R40_a2"]["delta_Ruu_ratio"] - 1.0)
            < abs(pair_results["R32_a2"]["delta_Ruu_ratio"] - 1.0)
            < abs(pair_results["R24_a2"]["delta_Ruu_ratio"] - 1.0)
            and abs(pair_results["R40_a0_lapse1"]["delta_Ruu_ratio"] - 1.0)
            < abs(pair_results["R32_a0_lapse1"]["delta_Ruu_ratio"] - 1.0)
            < abs(pair_results["R24_a0_lapse1"]["delta_Ruu_ratio"] - 1.0)
            and abs(pair_results["R40_a2"]["delta_Ruu_ratio"] - 1.0) < 0.05
            and abs(pair_results["R40_a0_lapse1"]["delta_Ruu_ratio"] - 1.0) < 0.05
            and gauge_Ruu_diffs["N40"] < 0.025
            and gauge_Ruu_diffs["N40"] < 0.25 * gauge_Ruu_diffs["N24"]
            and pair_results["R24_frozen_bad"]["rel_err_vs_Ldd_frozen"] < 1e-4
            and abs(pair_results["R24_frozen_bad"]["delta_Ruu_ratio"]) < 1e-6
            and abs(pair_results["R24_frozen_bad"]["delta_rho_ratio"] - 1.0) < 0.01
        ),
        "weak_dust_distance_power_confirms_3_and_4": (
            abs(p_dust_acc - 3.0) < 0.01 and abs(p_dust_tid - 4.0) < 0.02
        ),
    }

    return {
        "ricci_expansion_note": (
            "Delta R_pred = (1/2) (2 rho_0 / 3)^2 (tau_2^2 - tau_1^2) is the leading-order proper-time "
            "Taylor expansion (neglecting O(tau^4)). All dust cases use one fixed pressureless dust action."
        ),
        "spherical_collapse": sph_results,
        "pair_release": pair_results,
        "dust_Ldd_conv_order_32_to_40": dust_conv_order,
        "dust_gauge_Ldd_rel_diff_N40": gauge_Ldd_rel_diff,
        "dust_gauge_Ruu_diffs": gauge_Ruu_diffs,
        "dust_registry_shift037": {"Ldd_rel_diff": shift_Ldd_rel_diff, "Ruu_diff": shift_Ruu_diff},
        "weak_distance_power": {
            "R_acc": R_acc, "p_acc": p_dust_acc,
            "R_tid": R_tid, "p_tid": p_dust_tid,
        },
        "checks": checks,
        "PASS": all(checks.values()),
    }


# ===========================================================================
# Main Driver
# ===========================================================================
def main():
    t0 = time.perf_counter()
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix="s25n_build_") as td:
        tmp_dir = Path(td)
        bins = build_engines(tmp_dir)
        g1, theory = run_g1_cartesian_and_theory(bins, tmp_dir)
        g2 = run_g2_primary_infall(bins, tmp_dir, theory)
        g3 = run_g3_scaling_wep_gauge(bins, tmp_dir, theory, g2)
        g4 = run_g4_must_fail_controls(bins, tmp_dir, g2)
        g5 = run_g5_dust_crosschecks(bins, tmp_dir)

    elapsed = round(time.perf_counter() - t0, 2)
    all_checks = {}
    for gname, gobj in (("G1", g1), ("G2", g2), ("G3", g3), ("G4", g4), ("G5", g5)):
        for k, v in gobj["checks"].items():
            all_checks[f"{gname}_{k}"] = bool(v)

    n_pass = sum(1 for v in all_checks.values() if v)
    n_tot = len(all_checks)
    payload = {
        "sprint": "S25N",
        "title": "Live 4+1D Two-Body GH Infall (N2): Q-Ball 1PN/1r3/Gauge/Registry + Dust/LTB Cross-Checks",
        "elapsed_s": elapsed,
        "overall_PASS": all(all_checks.values()),
        "checks_passed": n_pass,
        "checks_total": n_tot,
        "summary_checks": all_checks,
        "G1_cartesian_and_1pn_theory": g1,
        "G2_primary_qball_infall": g2,
        "G3_scaling_separation_wep_gauge": g3,
        "G4_must_fail_controls": g4,
        "G5_dust_ltb_ricci_crosschecks": g5,
    }
    out_json = RESULTS_DIR / "s25n_4p1d_two_body_gh_infall.json"
    out_json.write_text(json.dumps(_to_jsonable(payload), indent=2) + "\n")

    print(f"S25N COMPLETE in {elapsed:.2f} s | PASS={payload['overall_PASS']} ({n_pass}/{n_tot} checks)")
    print(f"  G1 4D-Cart max_err={g1['point_checks']['off_axis_qt13']['max_err_all']:.3e}, qball-st={g1['compiled_qball_production_stencil_check']['err_h002']:.2e} ({g1['compiled_qball_production_stencil_check']['fd4_ratio']:.2f}x), dust-ax={g1['compiled_on_axis_dust_check']['err_h002']:.2e} ({g1['compiled_on_axis_dust_check']['fd4_ratio']:.2f}x) | PASS={g1['PASS']}")
    print(f"  G2 Q-ball h->0 I={g2['extrapolated_h0']['I']:.5f} (th {g2['theory_1pn']['I']:.5f}), S={g2['extrapolated_h0']['S']:.5f} (th {g2['theory_1pn']['S']:.5f}), shift037 dI/dS={g2['invariance']['shift037_dI']:.2e}/{g2['invariance']['shift037_dS']:.2e} | PASS={g2['PASS']}")
    print(f"  G3 p_A={g3['separation_sweep']['p_A_fit']:.4f}, p_cent={g3['separation_sweep']['p_cent_fit']:.4f}, p_E0={g3['separation_sweep']['p_E0_fit']:.4f}, unequal share/rel={g3['unequal_mass_infall']['share_h0']:.4f}/{g3['unequal_mass_infall']['rel_slope_h0']:.4f} | PASS={g3['PASS']}")
    print(f"  G4 Frozen S={g4['frozen_metric']['S']:.2e}, qT=1/2 I/S={g4['wrong_qT_half']['I']:.4f}/{g4['wrong_qT_half']['S']:.4f}, fab p_A(traj/3D-tid)={g4['fabricated_1_over_r2']['p_A_traj']:.3f}/{g4['fabricated_1_over_r2']['p_A_from_3d_tidal']:.3f}, qd={g4['offshell_damping']['q12_over_q13_ratio']:.1f}x | PASS={g4['PASS']}")
    print(f"  G5 LTB S32={g5['spherical_collapse']['S32']['max_rel_contraction_err']:.2e}, L''(0) N40={g5['pair_release']['R40_a2']['rel_err_vs_Ldd_exact']:.4%}, dRuu(a2/a0/frz)={g5['pair_release']['R40_a2']['delta_Ruu_ratio']:.4f}/{g5['pair_release']['R40_a0_lapse1']['delta_Ruu_ratio']:.4f}/{g5['pair_release']['R24_frozen_bad']['delta_Ruu_ratio']:.2e}, shift037={g5['dust_registry_shift037']['Ldd_rel_diff']:.2e} | PASS={g5['PASS']}")
    for k, v in all_checks.items():
        if not v:
            print(f"  FAIL: {k}")
    if not payload["overall_PASS"]:
        sys.exit(1)


if __name__ == "__main__":
    main()
