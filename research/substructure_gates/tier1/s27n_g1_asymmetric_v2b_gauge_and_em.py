#!/usr/bin/env python3
"""
Sprint 27 Neutral Gate 1 (S27N-G1 / N3b-G1):
Asymmetric Warped-Slab Two-Sided Gauge Verification, Confined Maxwell & Light,
2D Warp-Peak Charged Lumps, Exact Probe-54 V2B Companion Benchmarks,
and Frozen Zero-Fit 3D Charged-Pair Predictions.

Spatial discretization: 6th-order axial derivatives, 4th-order mixed derivatives,
6th-order Kreiss-Oliger dissipation. Asymmetric slab ratio D/k = -0.4746484876640777.
Zero AST Assert, zero scratch-directory reads, zero hardcoded finite-size lookup tables,
strict RFC-8259 JSON (allow_nan=False).
Outputs: research/substructure_gates/results/s27n_g1_asymmetric_v2b_gauge_and_em.json
"""
from __future__ import annotations

import json
import math
import sys
import time
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Tuple

import numpy as np
import scipy.integrate as si
import scipy.interpolate as sint
import scipy.linalg as sla
import scipy.optimize as sopt
import scipy.sparse as sp
import scipy.sparse.linalg as spla
import scipy.special as sspec
import sympy as sym

REPO_ROOT = Path(__file__).resolve().parents[3]
TIER1_DIR = REPO_ROOT / "research" / "substructure_gates" / "tier1"
UTILS_DIR = REPO_ROOT / "research" / "substructure_gates" / "utils"
RESULTS_PATH = REPO_ROOT / "research" / "substructure_gates" / "results" / "s27n_g1_asymmetric_v2b_gauge_and_em.json"

for _p in (str(TIER1_DIR), str(UTILS_DIR)):
    if _p not in sys.path:
        sys.path.insert(0, _p)

import s27n_engine as eng
import probe_3d_stage3_m_g2_colliding_asymmetric_bulks as p54
import probe_3d_stage3_m_g3_thick_wall_4d_gamma_and_screening as p56


# ===========================================================================
# Section 1: Unreduced 5D Cartesian SymPy Verification + 1PN Charged Derivation
# ===========================================================================
def run_sympy_and_engine_verification() -> Dict[str, Any]:
    t0 = time.time()
    comp = eng.ensure_compiled()
    rng = np.random.default_rng(7)

    def build_jets(dim: int, pt: Tuple[float, ...]) -> Dict[str, Any]:
        t, z, x = sym.symbols("t z x")
        ns = 3 if dim == 2 else 2
        y = sym.symbols(f"y0:{ns}")
        X_sym = [t, z, *y] + ([x] if dim == 3 else [])
        r2 = sum(a * a for a in y)
        base = [t, z, r2] + ([x] if dim == 3 else [])
        nf = 1 if dim == 2 else 2

        def rf(amp: float = 0.05) -> sym.Expr:
            expr = sym.Integer(0)
            for _ in range(4):
                c = rng.normal(size=len(base))
                arg = sum(sym.Float(ci) * b_ * (0.3 if b_ is r2 else 1.0) for ci, b_ in zip(c, base)) + float(rng.normal())
                expr += amp * float(rng.normal()) * sym.sin(arg)
            return expr

        iy = list(range(2, 2 + ns))
        ix = 2 + ns
        gh = sym.zeros(5, 5)
        A_, B_ = rf(), rf()
        gh[0, 0] = -1 + rf()
        gh[1, 1] = 1 + rf()
        gh[0, 1] = gh[1, 0] = rf()
        c0, c1 = rf(), rf()
        for a, ia in enumerate(iy):
            gh[0, ia] = gh[ia, 0] = y[a] * c0
            gh[1, ia] = gh[ia, 1] = y[a] * c1
            for b_, ib in enumerate(iy):
                gh[ia, ib] = (1 + A_ if a == b_ else 0) + y[a] * y[b_] * B_
        if dim == 3:
            gh[ix, ix] = 1 + rf()
            gh[0, ix] = gh[ix, 0] = rf()
            gh[1, ix] = gh[ix, 1] = rf()
            c2 = rf()
            for a, ia in enumerate(iy):
                gh[ia, ix] = gh[ix, ia] = y[a] * c2
        dth = rf()
        ch = [(0.4 + rf(0.2), 0.3 + rf(0.2)) for _ in range(nf)]
        AA: List[Any] = [0] * 5
        AA[0], AA[1] = rf(0.3), rf(0.3)
        c3 = rf(0.3)
        for a, ia in enumerate(iy):
            AA[ia] = y[a] * c3
        if dim == 3:
            AA[ix] = rf(0.3)
        at: Dict[Any, float] = {t: 0.0, z: pt[0], **{a: 0.0 for a in y}, y[0]: pt[1]}
        if dim == 3:
            at[x] = pt[2]

        def J_eval(expr: Any) -> Tuple[float, np.ndarray, np.ndarray]:
            if expr == 0:
                return 0.0, np.zeros(5, dtype=np.float64), np.zeros((5, 5), dtype=np.float64)
            ex = sym.sympify(expr)
            v = float(sym.N(ex.subs(at)))
            g1_ex = [sym.diff(ex, a) for a in X_sym]
            g1 = np.array([float(sym.N(e_.subs(at))) for e_ in g1_ex], dtype=np.float64)
            g2 = np.zeros((5, 5), dtype=np.float64)
            for i in range(5):
                for j in range(i, 5):
                    val = float(sym.N(sym.diff(g1_ex[i], X_sym[j]).subs(at)))
                    g2[i, j] = g2[j, i] = val
            return v, g1, g2

        act = [0, 1, 2] + ([ix] if dim == 3 else [])
        g_j = [[J_eval(gh[a, c]) for c in range(5)] for a in range(5)]
        th_j = J_eval(dth)
        ch_j = [(J_eval(a_), J_eval(b_)) for a_, b_ in ch]
        A_j = [J_eval(e) for e in AA]
        return dict(dim=dim, pt=pt, act=act, iy=iy, ix=ix, nf=nf, g_j=g_j, th_j=th_j, ch_j=ch_j, A_j=A_j)

    def eval_case(J: Dict[str, Any], D: float, bw: float = 1.0, etr_val: float = 1.0 / 6.0) -> Dict[str, float]:
        dim, pt, act, iy, ix, nf = J["dim"], J["pt"], J["act"], J["iy"], J["ix"], J["nf"]
        k, m_pin, gam, kd_base, ke = 1.0, 0.7, 0.6, 0.4, 0.3
        q_ch = (0.35, -0.6)
        cpl = (0.02,) if dim == 2 else (0.02, 0.031)
        Rl = (1.0,) if dim == 2 else (1.0, 1.3)
        gb, ez_v, ce = 5.0, 0.05, cpl[0]
        S = eng.SlabEngine(
            dim, (16, 16, 16)[:dim], (0.2, 0.2, 0.2)[:dim], (2.0, 5.0, 8.0)[:dim],
            k=k, D=D, b=bw, m=m_pin, gam=gam, kd=kd_base, ke=ke,
            q=q_ch, cpl=cpl, R=Rl, gb=gb, ez=ez_v, etr=etr_val,
        )
        red_j = []
        for i, a in enumerate(act):
            for b_ in act[i:]:
                red_j.append(J["g_j"][a][b_])
        red_j += [J["g_j"][3][3], J["th_j"]] + [c for f_ in J["ch_j"] for c in f_] + [J["A_j"][a] for a in act]
        NQ = len(red_j)
        sp_ax = act[1:]
        q_ = np.array([j[0] for j in red_j])
        p_ = np.array([j[1][0] for j in red_j])
        d1 = np.array([[j[1][c] for j in red_j] for c in sp_ax])
        d1p = np.array([[j[2][0, c] for j in red_j] for c in sp_ax])
        d2 = np.array([[j[2][c, e] for j in red_j] for i, c in enumerate(sp_ax) for e in sp_ax[i:]])
        b_vals = eng.background(np.array([pt[0]]), k, D, bw)
        t1, t2 = b_vals[4], b_vals[5]
        bg14 = np.array([
            *[v[0] for v in b_vals],
            -(3.0 + m_pin) * t1[0], -(3.0 + m_pin) * t2[0],
            -gam * t1[0] / k, -gam * t2[0] / k,
            1.5 * b_vals[1][0], 1.5 * b_vals[2][0],
            0.3 - 2.5 * t1[0] / k, 0.6,
        ], dtype=np.float64)
        a2 = bg14[12]
        kd = kd_base * bg14[13]
        out = S.point1(bg14, pt[1], q_, p_, d1, d1p, d2)
        acc = out[:NQ]

        g = np.zeros((5, 5))
        dg = np.zeros((5, 5, 5))
        dd = np.zeros((5, 5, 5, 5))
        for a in range(5):
            for c in range(5):
                v, d_, h_ = J["g_j"][a][c]
                g[a, c] = v
                dg[:, a, c] = d_
                dd[:, :, a, c] = h_.copy()
        m_i = 0
        for i, a in enumerate(act):
            for c in act[i:]:
                dd[0, 0, a, c] = dd[0, 0, c, a] = acc[m_i]
                m_i += 1
        for a in iy[1:]:
            dd[0, 0, a, a] = acc[m_i]
        th_h = J["th_j"][2].copy()
        th_h[0, 0] = acc[m_i + 1]
        m_i += 2
        fj = []
        for f_ in range(nf):
            a0, a1, a2_ = J["ch_j"][f_][0]
            b0, b1, b2_ = J["ch_j"][f_][1]
            ah = a2_.copy()
            bh = b2_.copy()
            ah[0, 0] = acc[m_i]
            bh[0, 0] = acc[m_i + 1]
            m_i += 2
            fj.append((a0 + 1j * b0, a1 + 1j * b1, ah + 1j * bh))
        Aj_h = [j[2].copy() for j in J["A_j"]]
        for i, a in enumerate(act):
            Aj_h[a][0, 0] = acc[m_i + i]
        Av = np.array([j[0] for j in J["A_j"]])
        dA = np.array([j[1] for j in J["A_j"]]).T
        ddA = np.array(Aj_h).transpose(1, 2, 0)
        O2, L1, L2, tb_v, t1_v, t2_v = [v[0] for v in b_vals]
        ez_v5 = np.eye(5)[1]

        def geom(g_: np.ndarray, dg_: np.ndarray, dd_: np.ndarray):
            I_ = np.linalg.inv(g_)
            Gl = 0.5 * (np.einsum("bac->abc", dg_) + np.einsum("cab->abc", dg_) - dg_)
            Gu = np.einsum("ad,dbc->abc", I_, Gl)
            dI = -np.einsum("ae,cef,fb->cab", I_, dg_, I_)
            dGl = 0.5 * (np.einsum("dbac->dabc", dd_) + np.einsum("dcab->dabc", dd_) - dd_)
            dGu = np.einsum("dae,ebc->dabc", dI, Gl) + np.einsum("ae,debc->dabc", I_, dGl)
            R = (np.einsum("ccab->ab", dGu) - np.einsum("bcac->ab", dGu)
                 + np.einsum("ccd,dab->ab", Gu, Gu) - np.einsum("cbd,dac->ab", Gu, Gu))
            return I_, Gl, Gu, dI, R

        G_ = O2 * g
        dG = O2 * (dg + 2.0 * L1 * np.einsum("c,ab->cab", ez_v5, g))
        ddG = O2 * (
            dd
            + 2.0 * L1 * (np.einsum("c,dab->cdab", ez_v5, dg) + np.einsum("d,cab->cdab", ez_v5, dg))
            + (4.0 * L1 ** 2 + 2.0 * L2) * np.einsum("c,d,ab->cdab", ez_v5, ez_v5, g)
        )
        I, Gl, Gu, dI, R = geom(G_, dG, ddG)
        Ih, Ghl, Ghu, dIh, _ = geom(g, dg, dd)
        theta = tb_v + J["th_j"][0]
        dT = J["th_j"][1] + t1_v * ez_v5
        ddT = th_h + t2_v * np.outer(ez_v5, ez_v5)
        sn, cs = np.sin(bw * theta), np.cos(bw * theta)
        W = k * sn + D
        s0 = -D / k
        den = cs * cs + 0.01
        Gb = gb ** 2 * (sn - s0) ** 2 / den
        Gt = bw * (2.0 * gb ** 2 * (sn - s0) * cs / den + 2.0 * gb ** 2 * (sn - s0) ** 2 * sn * cs / den ** 2)
        Z = cs ** 6 + ez_v
        Zp = -6.0 * bw * sn * cs ** 5
        F = dA - dA.T
        Fu = I @ F @ I.T
        F2 = float((F * Fu).sum())
        Vth = 1.5 * (k * k * bw * bw * cs * cs - 4.0 * W * W)
        Tphys = 3.0 * np.outer(dT, dT) - G_ * (1.5 * np.einsum("ab,a,b", I, dT, dT) + Vth)
        T_tr = 3.0 * np.outer(dT, dT) + G_ * (2.0 / 3.0) * Vth
        j_cur = np.zeros(5)
        src = 0.0
        res_sc = []
        box = lambda d_, h_: (I * h_).sum() - np.einsum("ab,cab,c", I, Gu, d_)
        for f_ in range(nf):
            c_, dc_, hc_ = fj[f_]
            Dc = dc_ - 1j * q_ch[f_] * Av * c_
            s_ = abs(c_) ** 2
            U_ = s_ * (1.0 - np.log(s_ + 1e-12)) / Rl[f_] ** 2 + Gb * s_
            Up_ = (-np.log(s_ + 1e-12) + 1e-12 / (s_ + 1e-12)) / Rl[f_] ** 2 + Gb
            T_tr += cpl[f_] * (2.0 * np.real(np.outer(Dc.conj(), Dc)) + (2.0 / 3.0) * G_ * U_)
            Tphys += cpl[f_] * (2.0 * np.real(np.outer(Dc.conj(), Dc)) - G_ * (np.real(np.einsum("ab,a,b", I, Dc.conj(), Dc)) + U_))
            src += cpl[f_] * s_
            divA = float((I * dA).sum() - np.einsum("ab,cab,c", I, Gu, Av))
            D2 = (box(dc_, hc_) - 1j * q_ch[f_] * divA * c_
                  - 2j * q_ch[f_] * np.einsum("ab,a,b", I, Av, dc_)
                  - q_ch[f_] ** 2 * np.einsum("ab,a,b", I, Av, Av) * c_)
            res_sc.append(float(abs(D2 - Up_ * c_)))
            j_cur += (cpl[f_] / ce) * 2.0 * q_ch[f_] * np.imag(np.conj(c_) * Dc)
        T_tr += ce * Z * (np.einsum("ca,db,cd->ab", F, F, I) - G_ * F2 * (1.0 / 6.0))
        Tphys += ce * Z * (np.einsum("ca,db,cd->ab", F, F, I) - 0.25 * G_ * F2)
        res_sc.append(float(abs(box(dT, ddT) + bw * cs * ((bw * bw + 4.0) * k * k * sn + 4.0 * k * D) - Gt * src / 3.0 - ce / 12.0 * Zp * F2)))

        pz, pz1, gz, gz1, hz, hz1 = bg14[6:12]
        H_g = ez_v5 * (pz * J["th_j"][0] + gz * g[0, 1] + hz * (g[1, 1] - 1.0))
        dH_g = np.outer(
            pz * J["th_j"][1] + gz * dg[:, 0, 1] + hz * dg[:, 1, 1]
            + ez_v5 * (pz1 * J["th_j"][0] + gz1 * g[0, 1] + hz1 * (g[1, 1] - 1.0)),
            ez_v5,
        )
        Cl = np.einsum("bc,abc->a", Ih, Ghl) + H_g
        dGl = 0.5 * (np.einsum("dbac->dabc", dd) + np.einsum("dcab->dabc", dd) - dd)
        dC = np.einsum("dbc,abc->da", dIh, Ghl) + np.einsum("bc,dabc->da", Ih, dGl) + dH_g
        DC = 0.5 * (dC + dC.T) - np.einsum("cab,c->ab", Ghu, Cl)
        N_lap = 1.0 / math.sqrt(-Ih[0, 0])
        nl = np.zeros(5)
        nl[0] = -N_lap
        nC = float(nl @ Ih @ Cl)
        E_ein = R - T_tr - DC - a2 * g * L1 * float(Ih[1] @ Cl) + 0.5 * kd * (np.outer(nl, Cl) + np.outer(Cl, nl) - (2.0 / 3.0) * g * nC)

        dF = ddA - ddA.transpose(0, 2, 1)
        divF = np.einsum("ac,cab->b", I, dF) - np.einsum("ac,dca,db->b", I, Gu, F) - np.einsum("ac,dcb,ad->b", I, Gu, F)
        mx = O2 * (divF + np.einsum("a,ab->b", I @ (Zp * dT), F) / Z + j_cur / Z)
        Lz_ref = float((Ih * dA).sum())
        dLz = np.einsum("cab,ab->c", dIh, dA) + np.einsum("ab,cab->c", Ih, ddA)
        M_mx = mx - ke * nl * Lz_ref + dLz
        div_ZF0 = Z * float(np.einsum("b,b", I[0], divF + np.einsum("a,ab->b", I @ (Zp * dT), F) / Z)) + float(np.einsum("b,b", I[0], j_cur))
        Gem_ref = N_lap * math.sqrt(O2) * div_ZF0

        # Independent ADM Ham & Mom via BOTH raw G^{00}/G^0_k AND explicit 4D Gauss-Codazzi / Codazzi K_{ij}!
        R_sc = float((I * R).sum())
        G_ein = R - 0.5 * G_ * R_sc - Tphys
        n_phys_u = -N_lap * math.sqrt(O2) * I[0]
        Ham_ref = 2.0 * float(n_phys_u @ G_ein @ n_phys_u)
        Mom_ref = -(n_phys_u @ G_ein)[act[1:]]

        # Explicit 4D spatial Gauss-Codazzi / Codazzi check:
        gam4 = G_[1:, 1:]
        igam4 = np.linalg.inv(gam4)
        dgam4 = dG[1:, 1:, 1:]
        ddgam4 = ddG[1:, 1:, 1:, 1:]
        Gl4 = 0.5 * (np.einsum("bac->abc", dgam4) + np.einsum("cab->abc", dgam4) - dgam4)
        Gu4 = np.einsum("ad,dbc->abc", igam4, Gl4)
        dI4 = -np.einsum("ae,cef,fb->cab", igam4, dgam4, igam4)
        dGl4 = 0.5 * (np.einsum("dbac->dabc", ddgam4) + np.einsum("dcab->dabc", ddgam4) - ddgam4)
        dGu4 = np.einsum("dae,ebc->dabc", dI4, Gl4) + np.einsum("ae,debc->dabc", igam4, dGl4)
        R4_mat = (np.einsum("ccab->ab", dGu4) - np.einsum("bcac->ab", dGu4)
                  + np.einsum("ccd,dab->ab", Gu4, Gu4) - np.einsum("cbd,dac->ab", Gu4, Gu4))
        R4_sc = float((igam4 * R4_mat).sum())
        # Shift beta_i = G_{0i}, alpha = N * sqrt(O2)
        alpha = N_lap * math.sqrt(O2)
        beta_cov = G_[0, 1:]
        beta_up = igam4 @ beta_cov
        dbeta_cov = dG[1:, 0, 1:]  # [j, i] = d_j beta_i
        # K_{ij} = (1 / (2 alpha)) (D_i beta_j + D_j beta_i - d_t gam_{ij})
        Dbeta = dbeta_cov - np.einsum("kij,k->ij", Gu4, beta_cov)
        K_ij = (Dbeta + Dbeta.T - dG[0, 1:, 1:]) / (2.0 * alpha)
        K_tr = float((igam4 * K_ij).sum())
        K2 = float(np.einsum("ik,jl,ij,kl", igam4, igam4, K_ij, K_ij))
        rho_phys = float(n_phys_u @ Tphys @ n_phys_u)
        Ham_gc = R4_sc + K_tr * K_tr - K2 - 2.0 * rho_phys
        # Codazzi M_i = D_j K^j_i - D_i K - J_i^{ADM}
        # Compute d_j K_{ik} analytically from d_j alpha, d_j(D_i beta_k), d_j d_t gam_{ik}
        d_alpha = -0.5 * (alpha ** 3) * (-dI[1:, 0, 0])  # alpha = 1/sqrt(-I[0,0]) => d_j alpha = 0.5 alpha^3 d_j I^{00}
        d_beta_cov = dG[1:, 0, 1:]
        dd_beta_cov = ddG[1:, 1:, 0, 1:]  # [m, j, i] = d_m d_j beta_i
        d_Dbeta = dd_beta_cov - np.einsum("mkij,k->mij", dGu4, beta_cov) - np.einsum("kij,mk->mij", Gu4, d_beta_cov)
        dK = ((d_Dbeta + d_Dbeta.transpose(0, 2, 1) - ddG[1:, 0, 1:, 1:]) / (2.0 * alpha)
              - np.einsum("m,ij->mij", d_alpha / alpha, K_ij))
        # D_j K_{ki} = d_j K_{ki} - Gu4^l_{jk} K_{li} - Gu4^l_{ji} K_{kl}
        DK = dK - np.einsum("ljk,li->jki", Gu4, K_ij) - np.einsum("lji,kl->jki", Gu4, K_ij)
        # Wait: index order in dK[m, i, k] = d_m K_{ik}, so DK[j, k, i] = d_j K_{ki} - ...
        divK = np.einsum("jk,jki->i", igam4, DK)
        dKtr = np.einsum("kl,ikl->i", igam4, DK)
        S_adm = -(n_phys_u @ Tphys)[1:]
        Mom_cod = (divK - dKtr - S_adm)[[a - 1 for a in act[1:]]]

        X_ax = 2 if dim == 2 else ix
        Riem = np.zeros((5, 5, 5, 5))
        for a in range(5):
            for b_ in range(5):
                for c in range(5):
                    for d_ in range(5):
                        Riem[a, b_, c, d_] = (
                            0.5 * (ddG[b_, c, a, d_] + ddG[a, d_, b_, c] - ddG[b_, d_, a, c] - ddG[a, c, b_, d_])
                            + float(np.einsum("ef,e,f", I, Gl[:, a, d_], Gl[:, b_, c]))
                            - float(np.einsum("ef,e,f", I, Gl[:, a, c], Gl[:, b_, d_]))
                        )
        dn = G_[0, X_ax] ** 2 - G_[0, 0] * G_[X_ax, X_ax]
        E_ref = float(Riem[0, X_ax, 0, X_ax] / dn)
        Etx_ref = float(F[0, X_ax] / math.sqrt(dn))
        S_norm = math.sqrt(float(dT @ I @ dT))
        m_cov = dT / S_norm
        m_up = I @ m_cov
        u_t = np.eye(5)[0] - m_up * m_cov[0]
        e_t = np.eye(5)[X_ax] - m_up * m_cov[X_ax]
        D_lv = float((u_t @ G_ @ e_t) ** 2 - (u_t @ G_ @ u_t) * (e_t @ G_ @ e_t))
        R5_ue = float(np.einsum("abcd,a,b,c,d", Riem, u_t, e_t, u_t, e_t))
        Hess = (ddT - np.einsum("cab,c->ab", Gu, dT)) / S_norm
        Elv_ref = (R5_ue + float(u_t @ Hess @ u_t) * float(e_t @ Hess @ e_t) - float(u_t @ Hess @ e_t) ** 2) / D_lv
        Etx_lv_ref = float((u_t @ F @ e_t) / math.sqrt(D_lv))
        sqrt_mG = math.sqrt(-float(np.linalg.det(G_)))
        J0_ref = []
        for f_ in range(nf):
            c_, dc_, _hc = fj[f_]
            Dc_ = dc_ - 1j * q_ch[f_] * Av * c_
            J0_ref.append(2.0 * sqrt_mG * float(np.dot(-I[0], np.imag(np.conj(c_) * Dc_))))
        J0_ref_arr = np.asarray(J0_ref, dtype=np.float64)

        pos = NQ
        C_out = out[pos:pos + len(act)]
        pos += len(act)
        Lz_out, E_out, Etx_out, Elv_out, Gem_out, Etx_lv_out, Ham_out = [float(v) for v in out[pos:pos + 7]]
        pos += 7
        Mom_out = out[pos:pos + len(act) - 1]
        pos += len(act) - 1
        J0_out = out[pos:pos + nf]
        return {
            "einstein": float(np.abs(E_ein).max()),
            "scalars": float(max(res_sc)),
            "maxwell": float(np.abs(M_mx).max()),
            "C": float(np.abs(C_out - Cl[act]).max()),
            "lorenz": float(abs(Lz_out - Lz_ref)),
            "tide_bulk": float(abs(E_out - E_ref)),
            "field_Etx": float(abs(Etx_out - Etx_ref)),
            "tide_level": float(abs(Elv_out - Elv_ref)),
            "field_Etx_level": float(abs(Etx_lv_out - Etx_lv_ref)),
            "gauss_EM": float(abs(Gem_out - Gem_ref)),
            "adm_H": float(abs(Ham_out - Ham_ref)),
            "adm_H_vs_gauss_codazzi": float(abs(Ham_out - Ham_gc)),
            "adm_M": float(np.abs(Mom_out - Mom_ref).max()),
            "adm_M_vs_codazzi": float(np.abs(Mom_out - Mom_cod).max()),
            "adm_J0_noether": float(np.abs(J0_out - J0_ref_arr).max()),
        }

    cases: List[Dict[str, Any]] = []
    max_all = 0.0
    wrong_em_trace_err = 0.0
    for dim, pt in ((2, (0.3, 0.7)), (3, (-0.8, 0.3, -1.2))):
        J = build_jets(dim, pt)
        for D, bw in ((0.0, 1.0), (eng.DV_V2B, 1.0), (eng.DV_V2B, 1.8)):
            res = eval_case(J, D, bw=bw)
            max_all = max(max_all, max(res.values()))
            cases.append({"dim": dim, "D": float(D), "b": float(bw), "pt": list(pt), **res})
        if dim == 3:
            wrong_em_trace_err = eval_case(J, eng.DV_V2B, bw=1.0, etr_val=0.25)["einstein"]

    # Exact variational derivative dU/ds - Up check (including s -> 0)
    s_sym = sym.Symbol("s", positive=True)
    eps_s = sym.Rational(1, 10 ** 12)
    U_sym = s_sym * (1 - sym.log(s_sym + eps_s))
    dU_sym = sym.simplify(sym.diff(U_sym, s_sym) - (-sym.log(s_sym + eps_s) + eps_s / (s_sym + eps_s)))
    var_deriv_exact = (dU_sym == 0)

    # Bare asymmetric V2B slab discrete equilibrium (including E_level == 0 EVERYWHERE!)
    S_bare = eng.SlabEngine(3, (64, 16, 16), (0.16, 0.27, 0.27), (2.0, 5.0, 8.0), D=eng.DV_V2B, q=(0.1844, 0.1844))
    u_bare = S_bare.flat()
    K_bare = S_bare.rhs(u_bare)
    C_b, E_b, X_b, ADM_b = S_bare.diag(u_bare)
    bi = slice(eng.G_GHOST, -eng.G_GHOST)
    bare_eq = {
        "max_rhs": float(np.abs(K_bare[bi, bi, :, bi]).max()),
        "max_C": float(np.abs(C_b[:, bi, bi, bi]).max()),
        "max_ADM_H": float(np.abs(ADM_b[0, bi, bi, bi]).max()),
        "max_Gem": float(np.abs(X_b[3, bi, bi, bi]).max()),
        "max_E_level_everywhere": float(np.abs(X_b[2, bi, bi, bi]).max()),
        "max_Etx_level_everywhere": float(np.abs(X_b[4, bi, bi, bi]).max()),
    }

    # Explicit nonlinear (t, z) diffeomorphism/slicing invariance proof of (E_level, F_em_level, d tau_level)
    # on the SO(2)-invariant axis rho = 0 & midpoint x = 0:
    # Build a smooth symbolic 5D metric + scalar theta + EM 1-form A with SO(2) axial symmetry around rho=0
    # and midpoint reflection symmetry in x, then apply a nonlinear mixing diffeomorphism
    # t = T + 0.18*Z + 0.07*T*Z + 0.05*Z^2, z = Z + 0.14*T + 0.06*T^2 - 0.04*T*Z.
    def check_diffeo_invariance() -> Dict[str, float]:
        t_, z_, x_, y0_, y1_ = sym.symbols("t_ z_ x_ y0_ y1_", real=True)
        T_, Z_ = sym.symbols("T_ Z_", real=True)
        r2_ = y0_ * y0_ + y1_ * y1_
        # Smooth axial-symmetric & x-reflection-symmetric 5D physical metric, scalar theta, EM 1-form
        G00 = -sym.Rational(11, 10) + sym.Rational(1, 10) * sym.sin(t_ + 2 * z_) - sym.Rational(1, 20) * (x_ * x_ + r2_)
        G11 = sym.Rational(12, 10) + sym.Rational(1, 10) * sym.cos(2 * t_ - z_) + sym.Rational(1, 25) * x_ * x_
        G01 = sym.Rational(3, 20) * sym.sin(t_ - z_) + sym.Rational(1, 30) * z_ * x_ * x_
        Gxx = sym.Rational(105, 100) + sym.Rational(1, 12) * sym.cos(t_ + z_) + sym.Rational(1, 20) * (x_ * x_ + r2_)
        G0x = sym.Rational(1, 15) * x_ * sym.sin(t_ + z_)
        G1x = sym.Rational(1, 18) * x_ * sym.cos(t_ - z_)
        Gyy = sym.Rational(98, 100) + sym.Rational(1, 14) * sym.sin(t_ - 2 * z_)
        G_orig = sym.Matrix([
            [G00, G01, 0, 0, G0x],
            [G01, G11, 0, 0, G1x],
            [0, 0, Gyy, 0, 0],
            [0, 0, 0, Gyy, 0],
            [G0x, G1x, 0, 0, Gxx],
        ])
        th_orig = z_ + sym.Rational(1, 7) * sym.sin(t_ + z_) + sym.Rational(1, 12) * (x_ * x_ + r2_) * sym.cos(z_)
        A_orig = [
            sym.Rational(1, 5) * x_ * sym.cos(t_ + z_),
            sym.Rational(1, 7) * x_ * sym.sin(t_ - z_),
            sym.Integer(0),
            sym.Integer(0),
            sym.Rational(1, 4) * sym.sin(t_ + 2 * z_),
        ]

        def eval_level_invariants(G_m, th_e, A_l, coords, pt_map):
            G_n = np.array([[float(sym.N(G_m[a, b].subs(pt_map))) for b in range(5)] for a in range(5)])
            dG_n = np.zeros((5, 5, 5))
            ddG_n = np.zeros((5, 5, 5, 5))
            for a in range(5):
                for b in range(a, 5):
                    g1_l = [sym.diff(G_m[a, b], c) for c in coords]
                    for c in range(5):
                        dG_n[c, a, b] = dG_n[c, b, a] = float(sym.N(g1_l[c].subs(pt_map)))
                        for d_ in range(c, 5):
                            v2 = float(sym.N(sym.diff(g1_l[c], coords[d_]).subs(pt_map)))
                            ddG_n[c, d_, a, b] = ddG_n[d_, c, a, b] = ddG_n[c, d_, b, a] = ddG_n[d_, c, b, a] = v2
            I_n = np.linalg.inv(G_n)
            Gl_n = 0.5 * (np.einsum("bac->abc", dG_n) + np.einsum("cab->abc", dG_n) - dG_n)
            Gu_n = np.einsum("ad,dbc->abc", I_n, Gl_n)
            Riem_n = np.zeros((5, 5, 5, 5))
            for a in range(5):
                for b in range(5):
                    for c in range(5):
                        for d_ in range(5):
                            Riem_n[a, b, c, d_] = (
                                0.5 * (ddG_n[b, c, a, d_] + ddG_n[a, d_, b, c] - ddG_n[b, d_, a, c] - ddG_n[a, c, b, d_])
                                + float(np.einsum("ef,e,f", I_n, Gl_n[:, a, d_], Gl_n[:, b, c]))
                                - float(np.einsum("ef,e,f", I_n, Gl_n[:, a, c], Gl_n[:, b, d_]))
                            )
            dth_l = [sym.diff(th_e, c) for c in coords]
            dth_n = np.array([float(sym.N(e_.subs(pt_map))) for e_ in dth_l])
            ddth_n = np.zeros((5, 5))
            for a in range(5):
                for b in range(a, 5):
                    ddth_n[a, b] = ddth_n[b, a] = float(sym.N(sym.diff(dth_l[a], coords[b]).subs(pt_map)))
            dA_n = np.array([[float(sym.N(sym.diff(A_l[b], coords[a]).subs(pt_map))) for b in range(5)] for a in range(5)])
            F_n = dA_n - dA_n.T
            S_n = math.sqrt(float(dth_n @ I_n @ dth_n))
            m_cov = dth_n / S_n
            m_up = I_n @ m_cov
            u_t = np.eye(5)[0] - m_up * m_cov[0]
            e_t = np.eye(5)[4] - m_up * m_cov[4]
            D_l = float((u_t @ G_n @ e_t) ** 2 - (u_t @ G_n @ u_t) * (e_t @ G_n @ e_t))
            R5_ue = float(np.einsum("abcd,a,b,c,d", Riem_n, u_t, e_t, u_t, e_t))
            Hess_n = (ddth_n - np.einsum("cab,c->ab", Gu_n, dth_n)) / S_n
            E_lv = (R5_ue + float(u_t @ Hess_n @ u_t) * float(e_t @ Hess_n @ e_t) - float(u_t @ Hess_n @ e_t) ** 2) / D_l
            F_lv = float((u_t @ F_n @ e_t) / math.sqrt(D_l))
            # Level-following proper-time element dtau/dt along x=0, rho=0, theta=const:
            zdot_n = -dth_n[0] / dth_n[1]
            dtau_dt = math.sqrt(-(G_n[0, 0] + 2.0 * G_n[0, 1] * zdot_n + G_n[1, 1] * zdot_n * zdot_n))
            return E_lv, F_lv, dtau_dt, zdot_n

        # Nonlinear (T, Z) -> (t, z) diffeomorphism mixing time and transverse slicing!
        t_of_TZ = T_ + sym.Rational(9, 50) * Z_ + sym.Rational(7, 100) * T_ * Z_ + sym.Rational(1, 20) * Z_ * Z_
        z_of_TZ = Z_ + sym.Rational(7, 50) * T_ + sym.Rational(3, 50) * T_ * T_ - sym.Rational(1, 25) * T_ * Z_
        subs_map = {t_: t_of_TZ, z_: z_of_TZ}
        J_mat = sym.Matrix([
            [sym.diff(t_of_TZ, T_), sym.diff(t_of_TZ, Z_), 0, 0, 0],
            [sym.diff(z_of_TZ, T_), sym.diff(z_of_TZ, Z_), 0, 0, 0],
            [0, 0, 1, 0, 0],
            [0, 0, 0, 1, 0],
            [0, 0, 0, 0, 1],
        ])
        G_new = J_mat.T * G_orig.subs(subs_map) * J_mat
        th_new = th_orig.subs(subs_map)
        A_new = list(J_mat.T * sym.Matrix([a_.subs(subs_map) for a_ in A_orig]))

        pt_new = {T_: sym.Rational(3, 10), Z_: sym.Rational(-1, 5), y0_: 0, y1_: 0, x_: 0}
        pt_orig = {
            t_: t_of_TZ.subs(pt_new), z_: z_of_TZ.subs(pt_new),
            y0_: 0, y1_: 0, x_: 0,
        }
        E1, F1, dtau_dt1, zd1 = eval_level_invariants(G_orig, th_orig, A_orig, [t_, z_, y0_, y1_, x_], pt_orig)
        E2, F2, dtau_dT2, zd2 = eval_level_invariants(G_new, th_new, A_new, [T_, Z_, y0_, y1_, x_], pt_new)
        # Along the level curve in (T, Z), dZ/dT = zd2, so dt/dT = dt/dT + (dt/dZ)*zd2:
        dt_dT_on_level = float(sym.N((sym.diff(t_of_TZ, T_) + sym.diff(t_of_TZ, Z_) * zd2).subs(pt_new)))
        dtau_dT_from_orig = dtau_dt1 * dt_dT_on_level
        return {
            "E_level_orig": E1, "E_level_transformed": E2,
            "E_level_abs_err": abs(E1 - E2),
            "F_em_level_orig": F1, "F_em_level_transformed": F2,
            "F_em_level_abs_err": abs(F1 - F2),
            "dtau_dT_orig_mapped": dtau_dT_from_orig, "dtau_dT_transformed": dtau_dT2,
            "dtau_abs_err": abs(dtau_dT_from_orig - dtau_dT2),
        }

    diffeo_chk = check_diffeo_invariance()

    # Pure-direction 6th-order stretched-grid axial stencil check (mixed derivatives are 4th-order)
    errs_6 = []
    hs_6 = [0.16, 0.12, 0.08]
    for hh in hs_6:
        nz_ = 2 * eng.cells(10.0, 2.0, hh)
        S6 = eng.SlabEngine(2, (nz_, 24), (hh, hh), (2.0, 5.0), k=0.0, D=0.0, kd=0.0, ko=0.0, ke=0.0, cpl=(0.0,), gb=0.0)
        u6 = S6.flat()
        z6 = S6.z[None, :]
        # Smooth Gaussian in z: d_t^2 (th) = d_z^2 (th) on flat metric
        th_p = 0.01 * np.exp(-0.5 * z6 * z6)
        u6[0, :, S6.I["th"], :] = th_p
        K6 = S6.rhs(u6)
        acc_num = K6[0, eng.G_GHOST + 5, S6.NQ + S6.I["th"], eng.G_GHOST:-eng.G_GHOST]
        z_int = S6.z[eng.G_GHOST:-eng.G_GHOST]
        acc_exact = 0.01 * (z_int * z_int - 1.0) * np.exp(-0.5 * z_int * z_int)
        errs_6.append(float(np.abs(acc_num - acc_exact).max()))
    order_6 = math.log(errs_6[0] / errs_6[2]) / math.log(hs_6[0] / hs_6[2])

    # Complete SymPy 4D Charged 1PN Einstein-Maxwell EIH & Midpoint Tide Derivation
    a_s, v_s, m_s, lam_s, sg_s, eps_pn, d_s, r_s, x_s = sym.symbols("a v m lam s eps d r x", real=True, positive=True)
    # 1) Charged 1PN Lagrangian in CM frame (m1=m2=m, q1=e, q2=sg*e, e^2=lam*m^2, r=2a, v1=+v, v2=-v)
    L_em = (
        m_s * v_s ** 2 + eps_pn * sym.Rational(1, 4) * m_s * v_s ** 4
        + (m_s ** 2 / (2 * a_s)) * (1 - sg_s * lam_s)
        + eps_pn * (m_s ** 2 / (4 * a_s)) * (14 * v_s ** 2)
        + eps_pn * (sg_s * lam_s * m_s ** 2 / (4 * a_s)) * (-2 * v_s ** 2)
        + eps_pn * (m_s ** 3 / (4 * a_s ** 2)) * (-1 - lam_s + 2 * sg_s * lam_s)
    )
    acc_sym = sym.Symbol("acc")
    p_sym = sym.diff(L_em, v_s)
    el_eq = sym.expand(sym.diff(p_sym, a_s) * v_s + sym.diff(p_sym, v_s) * acc_sym - sym.diff(L_em, a_s))
    acc0 = sym.solve(el_eq.subs(eps_pn, 0), acc_sym)[0]
    acc1_sym = sym.Symbol("acc1")
    el_1 = sym.series(el_eq.subs(acc_sym, acc0 + eps_pn * acc1_sym), eps_pn, 0, 2).removeO()
    acc1 = sym.solve(sym.diff(el_1, eps_pn), acc1_sym)[0]
    acc_exact_d = sym.simplify((acc0 + acc1).subs(a_s, d_s / 2))
    law_acc_d = -(m_s / d_s ** 2) * (
        (1 - sg_s * lam_s) * (1 - sym.Rational(3, 2) * v_s ** 2 - (7 - sg_s * lam_s) * m_s / d_s)
        - (7 - sg_s * lam_s) * v_s ** 2
        - (2 * m_s / d_s) * (1 + lam_s - 2 * sg_s * lam_s)
    )
    eih_diff_zero = (sym.simplify(acc_exact_d - law_acc_d) == 0)

    # 2) Single-body Reissner-Nordstrom in harmonic coords (R = r + m)
    f_rn = 1 - 2 * m_s / (r_s + m_s) + lam_s * m_s ** 2 / (r_s + m_s) ** 2
    h_rn = (r_s + m_s) ** 2 / (r_s ** 2 - m_s ** 2 + lam_s * m_s ** 2)
    g1_rn = sym.series((sym.diff(f_rn, r_s) / 2 / h_rn) / (m_s / r_s ** 2), m_s, 0, 2).removeO()
    g1_expected = 1 - (4 + lam_s) * m_s / r_s
    rn_g1_exact = (sym.simplify(g1_rn - g1_expected) == 0)
    at_rn = 1 / (r_s + m_s)
    ke_rn = sym.series((-sym.diff(at_rn, r_s) * r_s ** 2), m_s, 0, 2).removeO()
    rn_at_exact = (sym.simplify(ke_rn - (1 - 2 * m_s / r_s)) == 0)

    # 3) Charged 1PN midpoint tide alpha(s, lam) = -15/8 + (3/8) s lam (including exact Majumdar-Papapetrou)
    R1_rn = (-sym.diff(f_rn, r_s, 2) / 2 + sym.diff(f_rn, r_s) ** 2 / (4 * f_rn)
             + sym.diff(f_rn, r_s) * sym.diff(h_rn, r_s) / (4 * h_rn)) / (f_rn * h_rn)
    E1_rn = sym.series(-R1_rn.subs(r_s, a_s), m_s, 0, 3).removeO()  # negative sign matches E = R_{txtx}/(-gtt gxx) = -2m/a^3 + ...
    alpha_checks = {}
    for s_val in (1, -1):
        U_2 = m_s / (a_s - x_s) + m_s / (a_s + x_s)
        Phi_2 = sym.sqrt(lam_s) * m_s * (1 / (a_s - x_s) + s_val / (a_s + x_s))
        gtt_2 = -1 + 2 * U_2 * (1 - (m_s / (2 * a_s)) * (1 - s_val * lam_s)) - 2 * U_2 ** 2 - Phi_2 ** 2
        gxx_2 = 1 + 2 * U_2
        E_xxtt = (-sym.diff(gtt_2, x_s, 2) / 2 / (-gtt_2 * gxx_2)).subs(x_s, 0)
        E_tx = 2 * m_s ** 2 * (1 - s_val * lam_s) / a_s ** 4
        E_ttxx = -sym.Rational(1, 2) * m_s ** 2 * (1 - s_val * lam_s) / a_s ** 4
        E_tot = sym.series(E_xxtt + E_tx + E_ttxx, m_s, 0, 3).removeO()
        ratio = sym.series(E_tot / (2 * E1_rn), m_s, 0, 2).removeO()
        expected = 1 + (-sym.Rational(15, 8) + sym.Rational(3, 8) * s_val * lam_s) * m_s / a_s
        alpha_checks[f"s={s_val:+d}"] = {
            "derived_ratio": str(ratio),
            "exact_match": bool(sym.simplify(ratio - expected) == 0),
        }
    # Exact Majumdar-Papapetrou check (s=+1, lam=1)
    H_mp = 1 + m_s / (a_s - x_s) + m_s / (a_s + x_s)
    E_mp = sym.series((sym.diff(H_mp ** (-2), x_s, 2) / 2).subs(x_s, 0), m_s, 0, 3).removeO()
    mp_ratio = sym.series(E_mp / (2 * E1_rn.subs(lam_s, 1)), m_s, 0, 2).removeO()
    mp_exact = (sym.simplify(mp_ratio - (1 - sym.Rational(3, 2) * m_s / a_s)) == 0)

    return {
        "wall_seconds": time.time() - t0,
        "compile_clean": all(v == "" for v in comp["compile_logs"].values()),
        "compile_logs": comp["compile_logs"],
        "sympy_5d_cases": cases,
        "max_error_all_13_diagnostics": float(max_all),
        "wrong_4d_em_trace_err": float(wrong_em_trace_err),
        "variational_dU_ds_exact": bool(var_deriv_exact),
        "bare_v2b_equilibrium": bare_eq,
        "level_observer_diffeo_invariance": diffeo_chk,
        "axial_stencil_6th_order_note_mixed_4th": {"hs": hs_6, "errors": errs_6, "measured_order": float(order_6)},
        "charged_1pn_sympy": {
            "eih_acc_exact": bool(eih_diff_zero),
            "rn_harmonic_g1_exact": bool(rn_g1_exact),
            "rn_harmonic_At_exact": bool(rn_at_exact),
            "midpoint_tide_alpha": alpha_checks,
            "majumdar_papapetrou_exact": bool(mp_exact),
        },
        "passed": bool(
            max_all < 1e-12
            and wrong_em_trace_err > 1e-3
            and var_deriv_exact
            and bare_eq["max_rhs"] < 1e-13
            and bare_eq["max_E_level_everywhere"] < 1e-13
            and bare_eq["max_Etx_level_everywhere"] < 1e-13
            and diffeo_chk["E_level_abs_err"] < 1e-12
            and diffeo_chk["F_em_level_abs_err"] < 1e-12
            and diffeo_chk["dtau_abs_err"] < 1e-12
            and order_6 > 5.8
            and eih_diff_zero
            and rn_g1_exact
            and rn_at_exact
            and all(v["exact_match"] for v in alpha_checks.values())
            and mp_exact
        ),
    }


# ===========================================================================
# Section 2: Complete Two-Sided Gauge Shootout (Thick, Thin, Live 2D, & V2B BVP)
# ===========================================================================
def pencil_max_rate(p: float, h: float = 0.16, edge: float = 40.0, Lz: float = 2.0,
                    D: float = eng.DV_V2B, b: float = 1.0, **opt: Any) -> float:
    nz = 2 * eng.cells(edge, Lz, h)
    dx = min(h, 0.15)
    S = eng.SlabEngine(3, (nz, 8, 16), (h, h, dx), (Lz, 0.0, 0.0), D=D, b=b, fullz=1, cpl=(0.0, 0.0), **opt)
    I = S.I
    x = S.x
    c, s = np.cos(p * x)[:, None, None], np.sin(p * x)[:, None, None]
    i0, j0 = eng.G_GHOST + 8, eng.G_GHOST + 2
    F = [("tt",), ("tz",), ("zz",), ("xx",), ("rr", "ss"), ("th",)] + ([("tx",), ("zx",)] if p else [])
    odd = [0] * 6 + [1] * 2
    n = len(F)
    u0 = S.flat()
    e = 1e-6
    A = np.zeros((2 * n * nz, 2 * n * nz), dtype=np.float64)
    pr = [I[f[0]] for f in F]
    nrm = np.array([(s if odd[m] else c)[i0, 0, 0] for m in range(n)])
    z_idx = np.arange(nz)
    for m, f in enumerate(F):
        w = s if odd[m] else c
        for tp in (0, 1):
            for col in range(7):
                k_sel = np.arange(col, nz, 7)
                d = np.zeros(S.shape, dtype=np.float64)
                prof = np.zeros(S.NZ, dtype=np.float64)
                prof[eng.G_GHOST + k_sel] = 1.0
                for a in f:
                    d[:, :, tp * S.NQ + I[a]] = w * prof[None, None, :]
                K = (S.rhs(u0 + e * d) - S.rhs(u0 - e * d)) / (2.0 * e)
                K_pt = K[i0, j0]
                kk = col + 7 * np.round((z_idx - col) / 7.0).astype(int)
                ok = (kk >= 0) & (kk < nz)
                for q in range(n):
                    for tq in (0, 1):
                        A[(tq * n + q) * nz + z_idx[ok], (tp * n + m) * nz + kk[ok]] = (
                            K_pt[tq * S.NQ + pr[q], eng.G_GHOST + z_idx[ok]] / nrm[q]
                        )
    w_eig = np.linalg.eigvals(A)
    return float(np.max(w_eig.real))


def live_2d_gauge_test(
    h: Tuple[float, float] = (0.16, 0.27),
    edge: float = 60.0,
    T: float = 100.0,
    amp: float = 1e-8,
    L: Tuple[float, float] = (2.0, 5.0),
    every: float = 10.0,
    stop: float = 1e-2,
    **opt: Any,
) -> Dict[str, Any]:
    nz = 2 * eng.cells(edge, L[0], h[0])
    nr = eng.cells(edge, L[1], h[1])
    S = eng.SlabEngine(2, (nz, nr), h, L, cpl=(0.0,), **opt)
    u0 = S.flat()
    u = u0.copy()
    z = S.z[None, :]
    r = S.r[:, None]
    I = S.I
    g_env = np.exp(-0.5 * (z * z + r * r))
    for name, val in (
        ("tt", g_env * (1.0 + 0.3 * z)),
        ("zz", g_env * (1.0 + 0.5 * z)),
        ("tz", (z + 0.7) * g_env),
        ("rr", g_env * (1.0 + r * r)),
        ("ss", g_env),
        ("th", (z + 0.3) * g_env),
    ):
        u[0, :, I[name]] += amp * val
    dt = 0.4 * min(h)
    m_steps = max(1, int(round(every / dt)))
    n_snaps = int(round(T / (m_steps * dt)))
    ng = S.NG + 1
    bi = slice(eng.G_GHOST, -eng.G_GHOST)
    a0 = None
    series = []
    status = "completed"
    nonfinite_detected = False
    for idx in range(n_snaps + 1):
        a = float(np.abs((u - u0)[0, bi, :ng, bi]).max())
        if a0 is None:
            a0 = a
        if not math.isfinite(a):
            nonfinite_detected = True
            series.append({"t": float(idx * m_steps * dt), "ratio": None})
            status = "blew_up"
            break
        ratio_v = float(a / a0)
        series.append({"t": float(idx * m_steps * dt), "ratio": ratio_v})
        if a > stop:
            status = "blew_up"
            break
        if idx < n_snaps:
            S.evolve(u, dt, m_steps)
    finite_ratios = [row["ratio"] for row in series if row["ratio"] is not None]
    return {
        "status": status,
        "nonfinite_detected": nonfinite_detected,
        "t_end": series[-1]["t"],
        "ratio_end": series[-1]["ratio"],
        "ratio_max": max(finite_ratios) if finite_ratios else None,
        "series": series,
    }


def run_probe54_v2b_gauge_test() -> Dict[str, Any]:
    """GPT Pro's exact pinned Probe 54 V2B_ZeroEps_AsymLocked one-parameter gauge test (eta = 1, 0, -1)."""
    spec = p54.CANONICAL_CONTENDER_SPECS["V2B_ZeroEps_AsymLocked"]
    prev = None
    b = None
    m = None
    for eps_c, n_c in ([(e, spec["n_coarse"]) for e in spec["continuation_eps"]]
                       + [(0.0, spec["n_coarse"]), (0.0, spec["n_fine"])]):
        m = p54._make_v2b_model(spec["eta_b"], spec["asym_ratio"], spec["M50_cubed"], eps_c)
        b = p54._solve_coupled_jordan_bvp(m, spec["L1"], n_c, prev_sol=prev)
        prev = b["_sol"]
    if b is None or not b["summary"]["converged"]:
        raise RuntimeError("Probe 54 V2B_ZeroEps_AsymLocked continuation failed")

    par = b["summary"]
    M = float(par["M50_cubed"])
    k_sides = np.array([par["k_minus"], par["k_plus"]], dtype=np.float64)
    ke = float(par["k_eff_harmonic"])
    ev = lambda w: p54._eval_sol_on_grid(b, w)

    def data(w: np.ndarray):
        s, sp_, A, Ap = ev(w)
        K = m["K_derivs"](s, par["eq_param"])[2]
        return s, sp_, np.exp(A), Ap, -K * sp_ * sp_ / (3.0 * M), 4.0 * K * sp_ / (3.0 * M)

    # Complex-step Lie-source identity
    rng = np.random.default_rng(42713)

    def direct_lie(s_: float, sp_: float, a_: float, Ap_: float, App_: float, Fs_: float) -> float:
        g = np.diag([-a_ * a_, a_ * a_, a_ * a_, a_ * a_, 1.0])
        dg = np.zeros((5, 5, 5))
        dg[4, :4, :4] = 2.0 * Ap_ * g[:4, :4]
        gww = np.zeros((5, 5))
        gww[:4, :4] = (2.0 * App_ + 4.0 * Ap_ * Ap_) * g[:4, :4]
        X = rng.normal(size=5)
        Jm = rng.normal(size=(5, 5))
        Lm = rng.normal(size=(5, 5, 5))
        Lm = 0.5 * (Lm + Lm.swapaxes(0, 1))
        h = X[4] * dg[4] + Jm @ g + g @ Jm.T
        dh = Jm[:, 4, None, None] * dg[4] + Lm @ g + g @ Lm.swapaxes(1, 2) + Jm @ dg + dg @ Jm.T
        dh[4] += X[4] * gww
        dt_c = 1e-24
        ig = np.linalg.inv(g + 1j * dt_c * h)
        d_ = dg + 1j * dt_c * dh
        Gamma = np.einsum("ab,ij,ijb->a", ig, ig, d_ - 0.5 * d_.transpose(1, 2, 0))
        box = np.einsum("ij,ija->a", np.linalg.inv(g), Lm) + 4.0 * Ap_ * Jm[4]
        errs = []
        for eta in (-1.0, 0.0, 1.0):
            act = Gamma.imag / dt_c
            act[4] -= (1.0 + eta) * Fs_ * sp_ * X[4]
            tgt = box.copy()
            tgt[4] += eta * 4.0 * App_ * X[4]
            errs.append(float(np.max(np.abs(act - tgt))))
        return max(errs)

    lie_err = max(direct_lie(*row) for row in zip(*data(np.linspace(-16.0, 16.0, 65))))
    w_peak = float(sopt.brentq(lambda x_: float(ev(np.array([x_]))[3][0]), -12.0, 12.0))

    rows = []
    for L_box in (18.0, 24.0):
        for hh in (0.2, 0.1, 0.05, 0.025):
            w = np.linspace(-L_box, L_box, int(round(2.0 * L_box / hh)) + 1)
            _, _, a, _, App, _ = data(w)
            wt = np.full(len(w), hh)
            wt[[0, -1]] *= 0.5
            ae = a[[0, -1]]
            flux = np.exp(4.0 * ev(w[:-1] + 0.5 * hh)[2]) / hh
            diag = np.r_[0.0, flux] + np.r_[flux, 0.0]
            tach = -4.0 * App * (a ** 4) * wt
            inertia = (a * a) * wt
            trial = math.sqrt(float(tach.sum() / (inertia.sum() + np.sum(ae * ae / (2.0 * k_sides)))))

            def mineig(lam_v: float, eta_v: float = -1.0) -> float:
                d_v = diag + (lam_v ** 2) * inertia + eta_v * tach
                if lam_v > 0.0:
                    y_ = lam_v / (ae * k_sides)
                    d_v[[0, -1]] += (ae ** 3) * lam_v * sspec.kve(1, y_) / sspec.kve(2, y_)
                return float(sla.eigh_tridiagonal(d_v, -flux, eigvals_only=True, select="i", select_range=(0, 0))[0])

            root = float(sopt.brentq(mineig, 0.0, 100.0 * ke, xtol=1e-13))
            rows.append({
                "L": L_box, "h": hh,
                "constant_trial_over_keff": float(trial / ke),
                "frozen_tachyon_over_keff": float(root / ke),
                "live_F_min_at_root_over_h": float(mineig(root, 0.0) / hh),
                "anchor_min_at_zero_over_h": float(mineig(0.0, 1.0) / hh),
            })

    return {
        "k_minus": float(k_sides[0]),
        "k_plus": float(k_sides[1]),
        "k_eff": ke,
        "H_grad_red": float(par["H_grad_red"]),
        "Mpl4_geom_tot": float(par["Mpl4_geom_tot"]),
        "w_peak_A": w_peak,
        "lie_source_identity_max_err": float(lie_err),
        "rows": rows,
        "_v2b_cache": (m, b),
    }


def run_two_sided_gauge_shootout() -> Tuple[Dict[str, Any], Tuple[Any, Any]]:
    t0 = time.time()
    old = dict(old=0.0, a2=(0.0, 0.0), taper=0)
    alt_gauge = dict(m=2.0, gam=0.3, a2=(0.0, -2.0), kd=0.6, taper=1)
    gauges_def = (
        ("slab_ref", dict(cov=1, kd=0.0, old=0.0, a2=(0.0, 0.0), taper=0)),
        ("F_sigma", dict(gp=1, **old)),
        ("plain_conformal", old),
        ("pinned_const_damp", dict(taper=0)),
        ("pinned_tapered", {}),
        ("pinned_tapered_altgauge", alt_gauge),
    )
    pencil_thick: Dict[str, Any] = {}
    for label, D_val in (("V2B_ratio", eng.DV_V2B), ("symmetric", 0.0)):
        tbl = {}
        for gname, gopt in gauges_def:
            tbl[gname] = {}
            for p_val in (0.0, 0.3):
                tbl[gname][f"p={p_val}"] = {
                    f"h={hh}": pencil_max_rate(p_val, h=hh, edge=30.0, Lz=2.0, D=D_val, b=1.0, **gopt)
                    for hh in (0.2, 0.14, 0.1)
                }
        pencil_thick[label] = tbl
    # Also verify edge=40 match on V2B_ratio h=0.1 (pinned_tapered vs plain_conformal)
    pencil_edge40_check = {
        "pinned_tapered_p0_h01": pencil_max_rate(0.0, h=0.1, edge=40.0, Lz=2.0, D=eng.DV_V2B, b=1.0),
        "plain_conformal_p0_h01": pencil_max_rate(0.0, h=0.1, edge=40.0, Lz=2.0, D=eng.DV_V2B, b=1.0, **old),
    }

    pencil_thin: Dict[str, Any] = {}
    for b_val, Lz_v in ((2.0, 1.0), (3.0, 0.5)):
        tbl = {}
        hs_thin = (0.32 / (b_val * b_val), 0.20 / (b_val * b_val))
        for gname, gopt in (("plain_conformal", old), ("pinned_tapered", {})):
            tbl[gname] = {}
            for p_val in (0.0, 0.3):
                tbl[gname][f"p={p_val}"] = {
                    f"h={hh:.4f}": pencil_max_rate(p_val, h=hh, edge=30.0, Lz=Lz_v, D=eng.DV_V2B, b=b_val, **gopt)
                    for hh in hs_thin
                }
        pencil_thin[f"{int(b_val * b_val)}x_thinner"] = tbl

    # Live 2D two-sided (fullz = 1) tests with synchronized timestamps
    live2d = {
        "v2b_slab_ref": live_2d_gauge_test(D=eng.DV_V2B, cov=1, **old),
        "v2b_F_sigma": live_2d_gauge_test(D=eng.DV_V2B, gp=1, **old),
        "v2b_plain_conformal": live_2d_gauge_test(D=eng.DV_V2B, **old),
        "v2b_pinned_tapered": live_2d_gauge_test(D=eng.DV_V2B),
        "v2b_pinned_tapered_fine": live_2d_gauge_test(D=eng.DV_V2B, h=(0.12, 0.2)),
        "v2b_altgauge_coarse": live_2d_gauge_test(D=eng.DV_V2B, **alt_gauge),
        "v2b_altgauge_fine": live_2d_gauge_test(D=eng.DV_V2B, h=(0.12, 0.2), **alt_gauge),
        "v2b_pinned_const_damp": live_2d_gauge_test(D=eng.DV_V2B, taper=0),
        "symmetric_pinned_tapered": live_2d_gauge_test(D=0.0),
        "thin9x_plain_conformal": live_2d_gauge_test(h=(0.04, 0.27), L=(0.5, 5.0), T=60.0, D=eng.DV_V2B, b=3.0, **old),
        "thin9x_pinned_tapered": live_2d_gauge_test(h=(0.04, 0.27), L=(0.5, 5.0), T=60.0, D=eng.DV_V2B, b=3.0),
    }

    p54_gauge = run_probe54_v2b_gauge_test()
    v2b_cache = p54_gauge.pop("_v2b_cache")

    v2b_new_p0_max = max(pencil_thick["V2B_ratio"]["pinned_tapered"]["p=0.0"].values())
    v2b_new_p03_max = max(pencil_thick["V2B_ratio"]["pinned_tapered"]["p=0.3"].values())
    v2b_alt_p0_max = max(pencil_thick["V2B_ratio"]["pinned_tapered_altgauge"]["p=0.0"].values())
    v2b_alt_p03_max = max(pencil_thick["V2B_ratio"]["pinned_tapered_altgauge"]["p=0.3"].values())
    v2b_old_p0_h01 = pencil_thick["V2B_ratio"]["plain_conformal"]["p=0.0"]["h=0.1"]
    thin9_new_p0 = max(pencil_thin["9x_thinner"]["pinned_tapered"]["p=0.0"].values())
    thin9_old_p0 = max(pencil_thin["9x_thinner"]["plain_conformal"]["p=0.0"].values())
    p54_finest = p54_gauge["rows"][-1]

    def _ok_live(rec: Dict[str, Any], t_req: float, r_max: float = 0.2) -> bool:
        return bool(
            rec["status"] == "completed"
            and (not rec["nonfinite_detected"])
            and rec["t_end"] >= t_req - 1.0
            and rec["ratio_end"] is not None
            and rec["ratio_end"] < r_max
        )

    passed = bool(
        v2b_new_p0_max < 2e-3
        and v2b_new_p03_max < 2e-3
        and v2b_alt_p0_max < 5e-3
        and v2b_alt_p03_max < 5e-3
        and v2b_old_p0_h01 > 0.15
        and pencil_edge40_check["pinned_tapered_p0_h01"] < 2e-3
        and pencil_edge40_check["plain_conformal_p0_h01"] > 0.15
        and thin9_new_p0 < 5e-3
        and thin9_old_p0 > 0.45
        and _ok_live(live2d["v2b_pinned_tapered"], 100.0)
        and _ok_live(live2d["v2b_pinned_tapered_fine"], 100.0)
        and _ok_live(live2d["v2b_altgauge_coarse"], 100.0)
        and _ok_live(live2d["v2b_altgauge_fine"], 100.0)
        and _ok_live(live2d["v2b_pinned_const_damp"], 100.0)
        and _ok_live(live2d["symmetric_pinned_tapered"], 100.0)
        and _ok_live(live2d["thin9x_pinned_tapered"], 60.0)
        and live2d["v2b_slab_ref"]["status"] == "blew_up"
        and live2d["v2b_plain_conformal"]["status"] == "blew_up"
        and (live2d["v2b_F_sigma"]["status"] == "blew_up" or (live2d["v2b_F_sigma"]["ratio_end"] is not None and live2d["v2b_F_sigma"]["ratio_end"] > 100.0))
        and p54_gauge["lie_source_identity_max_err"] < 1e-12
        and p54_finest["frozen_tachyon_over_keff"] > 6.5
        and p54_finest["live_F_min_at_root_over_h"] > 0.0
        and p54_finest["anchor_min_at_zero_over_h"] > 0.0
    )
    return {
        "wall_seconds": time.time() - t0,
        "pencil_thick": pencil_thick,
        "pencil_edge40_check": pencil_edge40_check,
        "pencil_thin": pencil_thin,
        "live_2d_fullz": live2d,
        "probe54_v2b_one_param_gauge": p54_gauge,
        "passed": passed,
    }, v2b_cache


# ===========================================================================
# Section 3: Confined Maxwell, Gravity Kernels, Floor Sensitivity, Light, Thin-Wall
# ===========================================================================
def run_1d_em_packet(
    D: float, ell: float, *, p: float = 2.0, n: int = 6, ez: float = 1e-4,
    h: float = 0.04, Zm: float = 90.0, T: float = 80.0, conf: int = 1,
) -> Dict[str, float]:
    """1D transverse confined-Maxwell wave packet with exact face-weighted gradient energy
       E = 0.5 int dz W (|A_t|^2 + p^2 |A|^2 + |d_z A|^2), integrated by 4th-order RK4."""
    z = np.arange(-Zm + 0.5 * h, Zm, h)
    zf = np.arange(-Zm + h, Zm - 0.5 * h, h)
    W_fn = lambda x_: (lambda b_: np.sqrt(b_[0]) * ((np.cos(b_[3]) ** n + ez) if conf else 1.0))(eng.background(x_, 1.0, D))
    w, wf = W_fn(z), W_fn(zf)
    f = np.exp(-0.5 * (z / ell) ** 2)
    mask_c = np.abs(z) < 5.0
    mask_f = np.abs(zf) < 5.0

    def acc(A_: np.ndarray) -> np.ndarray:
        return np.r_[
            wf[0] * (A_[1] - A_[0]),
            wf[1:] * (A_[2:] - A_[1:-1]) - wf[:-1] * (A_[1:-1] - A_[:-2]),
            -wf[-1] * (A_[-1] - A_[-2]),
        ] / (h * h * w) - (p * p) * A_

    def energy_parts(A_: np.ndarray, V_: np.ndarray, mc: Optional[np.ndarray] = None, mf: Optional[np.ndarray] = None) -> Tuple[float, float, float]:
        kp_arr = w * (np.abs(V_) ** 2 + (p * p) * np.abs(A_) ** 2)
        gr_arr = wf * (np.abs((A_[1:] - A_[:-1]) / h) ** 2)
        e_kp = 0.5 * h * float(kp_arr[mc].sum() if mc is not None else kp_arr.sum())
        e_gr = 0.5 * h * float(gr_arr[mf].sum() if mf is not None else gr_arr.sum())
        return e_kp, e_gr, e_kp + e_gr

    A = f.astype(np.complex128)
    V = (-1j * p) * A
    e_kp0, e_gr0, E_tot_0 = energy_parts(A, V)
    E_zero = float((p * p) * h * ((w * f).sum() ** 2) / w.sum())
    keep_full_exact = float(E_zero / E_tot_0)
    keep_l2_only = float(((w * f).sum() ** 2) / (w.sum() * (w * f * f).sum()))

    dt = 0.4 * h
    nsteps = int(round(T / dt))
    for _ in range(nsteps):
        k1A, k1V = V, acc(A)
        k2A, k2V = V + 0.5 * dt * k1V, acc(A + 0.5 * dt * k1A)
        k3A, k3V = V + 0.5 * dt * k2V, acc(A + 0.5 * dt * k2A)
        k4A, k4V = V + dt * k3V, acc(A + dt * k3A)
        A = A + (dt / 6.0) * (k1A + 2.0 * k2A + 2.0 * k3A + k4A)
        V = V + (dt / 6.0) * (k1V + 2.0 * k2V + 2.0 * k3V + k4V)

    _, _, E_tot_end = energy_parts(A, V)
    _, _, E_in_end = energy_parts(A, V, mask_c, mask_f)
    return {
        "zero_mode_share_full": keep_full_exact,
        "zero_mode_share_l2_only_ref": keep_l2_only,
        "init_grad_over_kinpot": float(e_gr0 / e_kp0),
        "E_tot_init": float(E_tot_0),
        "E_tot_end": float(E_tot_end),
        "total_energy_rel_err": float(abs(E_tot_end / E_tot_0 - 1.0)),
        "energy_kept_absz_lt_5": float(E_in_end / E_tot_0),
    }


def run_confined_em_kernels_and_light() -> Dict[str, Any]:
    t0 = time.time()
    rs = np.array([3.0, 4.0, 6.0, 8.0, 10.0, 12.0, 16.0, 20.0], dtype=np.float64)
    kernels: Dict[str, Any] = {"r": rs.tolist()}
    for label, D_val in (("V2B_ratio", eng.DV_V2B), ("symmetric", 0.0)):
        P_g, F_g, T_g = eng.continuum_factors(rs, 1.0, D_val, None)
        Ng, NZ6, c_g = eng.norms(1.0, D_val, 6)
        grav_pull = (4.0 * F_g - 1.0) / 3.0
        grav_tide = (4.0 * T_g - 1.0) / 3.0
        em_by_n = {}
        for n_val in (2, 4, 6):
            _, Fe, _ = eng.continuum_factors(rs, 1.0, D_val, n_val)
            _, Fe_m, _ = eng.continuum_factors(rs * 0.97, 1.0, D_val, n_val)
            _, Fe_p, _ = eng.continuum_factors(rs * 1.03, 1.0, D_val, n_val)
            exp_loc = 2.0 - np.log(Fe_p / Fe_m) / math.log(1.03 / 0.97)
            em_by_n[f"cos^{n_val}"] = {
                "pull_over_4d": Fe.tolist(),
                "local_exponent": exp_loc.tolist(),
            }
        kernels[label] = {
            "N_g": Ng, "N_Z_cos6": NZ6, "c_g": c_g,
            "gravity_pull_over_4d": grav_pull.tolist(),
            "gravity_tide_over_4d": grav_tide.tolist(),
            "gravity_long_range_pull": (1.0 + 3.0 * c_g / (rs * rs)).tolist(),
            "em_by_profile": em_by_n,
        }

    # Explicit EM floor sensitivity (GPT Pro infinite-line warning!)
    floor_sens: Dict[str, Any] = {}
    for ez_v in (1e-4, 1e-5, 1e-6, 0.0):
        # Finite-box N_Z on z_edge = 45, 60, 90 vs exact infinite-line ez = 0
        _, NZ_inf, _ = eng.norms(1.0, eng.DV_V2B, 6, 1.0, ez=0.0)
        box_nz = {f"z={ze}": eng.norms_on_z_box(float(ze), 1.0, eng.DV_V2B, 6, 1.0, ez=ez_v)[1] for ze in (45, 60, 90)}
        pkt = run_1d_em_packet(eng.DV_V2B, 0.5, ez=ez_v, T=80.0, conf=1)
        floor_sens[f"ez={ez_v:.0e}"] = {
            "NZ_inf_ez0": NZ_inf,
            "NZ_finite_boxes": box_nz,
            "box_z45_rel_shift": float(box_nz["z=45"] / NZ_inf - 1.0),
            "box_z60_rel_shift": float(box_nz["z=60"] / NZ_inf - 1.0),
            "box_z90_rel_shift": float(box_nz["z=90"] / NZ_inf - 1.0),
            "packet_w05_T80": pkt,
        }

    # 1D confined-light packet table + unconfined Z=1 control
    packets: Dict[str, Any] = {}
    for label, D_val in (("V2B_ratio", eng.DV_V2B), ("symmetric", 0.0)):
        packets[label] = {f"ell={ell}": run_1d_em_packet(D_val, ell, ez=1e-4, T=80.0, conf=1) for ell in (0.5, 1.0, 2.0)}
    packets["V2B_unconfined_Z1_T40"] = run_1d_em_packet(eng.DV_V2B, 0.5, T=40.0, conf=0)
    packets["V2B_unconfined_Z1_T80"] = run_1d_em_packet(eng.DV_V2B, 0.5, T=80.0, conf=0)

    # Thin-wall bridge (b = 1, 2, 3, 5 -> 1x, 4x, 9x, 25x thinner walls approaching V2B k_eff!)
    km_v, kp_v = 1.0 - eng.DV_V2B, 1.0 + eng.DV_V2B
    k_eff_v = 2.0 * km_v * kp_v / (km_v + kp_v)
    N_g_thin_exact = 1.0 / k_eff_v  # int_{-inf}^inf exp(-2 k_|w|) dw = 1/(2 k_-) + 1/(2 k_+) = 1/k_eff!
    rs_thin = np.array([4.0, 8.0, 12.0], dtype=np.float64)
    # Exact RS thin-wall asymmetric gravity pull at r via Euclidean Laplace integral of thin-wall Green function
    # Thin-wall kernel: F_thin(r) = 1 + (4/3) * (2/pi) int_0^inf ... use continuum at b=1,2,3,5!
    thin_bridge = []
    for b_val in (1.0, 2.0, 3.0, 5.0):
        Ng_b, NZ_b, _ = eng.norms(1.0, eng.DV_V2B, 6, b_val, ez=0.0)
        _, Fg_b, _ = eng.continuum_factors(rs_thin, 1.0, eng.DV_V2B, None, b=b_val)
        gp_b = (4.0 * Fg_b - 1.0) / 3.0
        thin_bridge.append({
            "b": b_val,
            "thinning_factor": b_val * b_val,
            "N_g": Ng_b,
            "N_g_over_thin_exact": float(Ng_b / N_g_thin_exact),
            "N_Z_cos6": NZ_b,
            "gravity_pull_r4_r8_r12": gp_b.tolist(),
        })

    # Static confined-light deflection by a weak-coupling gravitating V2B lump vs tensor mode sum
    bs_lens = np.array([5.0, 8.0, 12.0, 16.0], dtype=np.float64)
    L_lens = eng.Lump2D(D=eng.DV_V2B, h=(0.16, 0.2), cpl=1e-4, edge=(60.0, 90.0))
    L_lens.relax()
    L_lens.newton(act=[6], tol=1e-10)
    L_lens.Q0 = 22.7
    L_lens.newton(tol=1e-11, maxit=20)
    M_l = L_lens.energy()[0]
    m_l = M_l / (8.0 * math.pi * eng.norms(1.0, eng.DV_V2B)[0])
    sp_l = eng.lump_splines(L_lens)
    w_ph = np.sqrt(L_lens.O2) * (np.cos(L_lens.th0) ** L_lens.zn) * L_lens.dz_cell
    w_ph /= w_ph.sum()
    u_g = np.linspace(0.0, math.asinh(85.0), 1601)
    x_g = np.sinh(u_g)

    def I_bend(b_imp: float) -> float:
        r_ = np.sqrt(x_g * x_g + b_imp * b_imp)
        inside = r_ < L_lens.r[-1]
        rc = np.minimum(r_, L_lens.r[-1])
        av = lambda idx: (sp_l[idx](rc) * w_ph).sum(-1)
        f_ = 0.5 * (av(0) + av(4) + (av(3) - av(4)) * (x_g / rc) ** 2) * inside
        return float(2.0 * si.trapezoid(f_ * np.cosh(u_g), u_g))

    defl_lump = np.array([-(I_bend(bv * 1.01) - I_bend(bv * 0.99)) / (0.02 * bv) * bv / (4.0 * m_l) for bv in bs_lens])
    rr_m = np.geomspace(1.0, 130.0, 160)
    P_t_sp = sint.CubicSpline(np.log(rr_m), eng.continuum_factors(rr_m, 1.0, eng.DV_V2B, None)[0])
    u_m = np.linspace(0.0, math.asinh(85.0), 801)
    x_m = np.sinh(u_m)
    I_mode = lambda bv: float(2.0 * si.trapezoid((2.0 / np.sqrt(x_m * x_m + bv * bv)) * P_t_sp(np.log(np.sqrt(x_m * x_m + bv * bv))) * np.cosh(u_m), u_m))
    defl_mode = np.array([-(I_mode(bv * 1.01) - I_mode(bv * 0.99)) / (0.02 * bv) * bv / 4.0 for bv in bs_lens])
    lensing = {
        "b_impact": bs_lens.tolist(),
        "lump_b_over_4m": defl_lump.tolist(),
        "tensor_mode_sum": defl_mode.tolist(),
        "lump_over_mode_sum": (defl_lump / defl_mode).tolist(),
    }

    p_v2b_05 = packets["V2B_ratio"]["ell=0.5"]
    p_unconf = packets["V2B_unconfined_Z1_T80"]
    all_conf_match = all(
        abs(pk["energy_kept_absz_lt_5"] - pk["zero_mode_share_full"]) < 0.01
        and pk["total_energy_rel_err"] < 1e-5
        for grp in ("V2B_ratio", "symmetric")
        for pk in packets[grp].values()
    )
    passed = bool(
        all_conf_match
        and p_v2b_05["energy_kept_absz_lt_5"] > 0.55
        and p_unconf["energy_kept_absz_lt_5"] < 0.20
        and p_unconf["total_energy_rel_err"] < 1e-5
        and abs(floor_sens["ez=1e-04"]["box_z45_rel_shift"]) < 5e-3
        and abs(thin_bridge[-1]["N_g_over_thin_exact"] - 1.0) < 0.05
        and float(np.max(np.abs(defl_lump / defl_mode - 1.0))) < 0.02
    )
    return {
        "wall_seconds": time.time() - t0,
        "kernels": kernels,
        "em_floor_sensitivity": floor_sens,
        "light_packets_1d": packets,
        "thin_wall_bridge": {"N_g_thin_exact": N_g_thin_exact, "k_eff_unit_k": k_eff_v, "rows": thin_bridge},
        "static_light_deflection": lensing,
        "passed": passed,
    }


# ===========================================================================
# Section 4: 2D Warp-Peak Charged Lumps, Fair-Pull, Lone Stability, Slosh, WEP
# ===========================================================================
def evolve_lone_2d(
    L: eng.Lump2D, T: float = 100.0, every: float = 0.5,
    kick: float = 0.0, **opt: Any,
) -> Dict[str, Any]:
    S = eng.SlabEngine(
        2, (L.nz, L.nr), L.h, L.L, k=L.k, D=L.D, b=L.b,
        kd=0.5, ko=0.3, ke=0.5, cpl=(L.cpl,), R=(L.R,), gb=L.gb, q=(L.q, 0.0),
        s0=L.s0, ez=L.ez, zn=L.zn, **opt,
    )
    u = L.u.copy()
    I = S.I
    f = u[:, :, I["re0"]].copy()
    u[:, :, S.NQ:] = 0.0
    u[:, :, I["im0"]] = 0.0
    u[:, :, S.NQ + I["im0"]] = L.w * f
    if kick != 0.0:
        ph = L.w * kick * S.z[None, None, :]
        c_p, s_p = np.cos(ph), np.sin(ph)
        u[:, :, I["re0"]] = f * c_p
        u[:, :, I["im0"]] = f * s_p
        u[:, :, S.NQ + I["re0"]] = -L.w * f * s_p
        u[:, :, S.NQ + I["im0"]] = L.w * f * c_p

    bi = slice(eng.G_GHOST, -eng.G_GHOST)
    near12 = ((L.r[:, None] ** 2) + (L.z[None, :] ** 2)) < 144.0
    near25 = (L.r[:, None] < 25.0) & (np.abs(L.z[None, :]) < 25.0)
    i8 = int(np.argmin(np.abs(L.r - 8.0)))
    j20 = int(np.argmin(np.abs(L.r - 20.0)))
    mask_z20 = np.abs(L.z) < 20.0

    def measure() -> Dict[str, float]:
        g = lambda name: u[0, bi, I[name], bi]
        p = lambda name: u[0, bi, S.NQ + I[name], bi]
        O2 = L.O2
        a = g("At")
        C, E, X, ADM = S.diag(u)
        # Exact shift-included ADM Noether charge density from C diag_full() (X[5] = J0_adm[0])
        rho = L.wt * X[5, 0, bi, bi]
        Q = float(rho.sum())
        th = u[0, :, I["th"]]
        e_b, zs = eng.tide_on_level(S, th[bi], E[0, bi], L.thp, S.z)
        tt, rr, e_lv = eng.level(S, th[bi], [u[0, bi, I["tt"]], u[0, bi, I["rr"]], X[2, 0, bi]], L.thp)
        zc = float((rho * L.z).sum() / Q)
        z_rms = float(math.sqrt(float((rho * ((L.z - zc) ** 2)).sum() / Q)))
        # Electric flux through cylinder r = 20, |z| < 20
        Ft = -p("Ar")[j20] + np.gradient(a, L.r, axis=0)[j20]
        tht = L.th0 + g("th")[j20]
        flux = float(4.0 * math.pi * (L.r[j20] ** 2) * (np.sqrt(O2) * (np.cos(L.b * tht) ** L.zn + L.ez) * Ft * L.dz_cell)[mask_z20].sum())
        return {
            "h_height": float(zc - zs[0]),
            "z_rms": z_rms,
            "Q": Q,
            "flux": flux,
            "tide8": float(e_b[i8]),
            "tide8_level": float(e_lv[i8]),
            "C_rms": float(np.sqrt(np.mean((C[:, 0, bi, bi] ** 2).sum(axis=0)[near12]))),
            "ADM_H_rms": float(np.sqrt(np.mean((ADM[0, 0, bi, bi] ** 2)[near12]))),
            "ADM_H_conf_rms_25": float(np.sqrt(np.mean(((ADM[0, 0, bi, bi] * O2[None, :]) ** 2)[near25]))),
            "ADM_M_rms": float(np.sqrt(np.mean((ADM[1:, 0, bi, bi] ** 2).sum(axis=0)[near12]))),
            "Gauss_rms": float(np.sqrt(np.mean((X[3, 0, bi, bi] ** 2)[near12]))),
            "Lorenz_max": float(np.abs(X[0, 0, bi, bi][near12]).max()),
            "zs0": float(zs[0]),
        }

    dt = 0.4 * min(L.h)
    m_steps = max(1, int(round(every / dt)))
    n_snaps = int(math.ceil(T / (m_steps * dt)))
    hist = []
    status = "completed"
    for idx in range(n_snaps + 1):
        obs = measure()
        obs["t"] = float(idx * m_steps * dt)
        hist.append(obs)
        if not math.isfinite(obs["Q"]) or not math.isfinite(obs["tide8"]):
            status = "diverged"
            break
        if idx < n_snaps:
            S.evolve(u, dt, m_steps)
    return {
        "status": status,
        "t_end": hist[-1]["t"],
        "height_drift": float(hist[-1]["h_height"] - hist[0]["h_height"]),
        "height_max_dev": float(max(abs(r["h_height"] - hist[0]["h_height"]) for r in hist)),
        "Q_ratio": float(hist[-1]["Q"] / hist[0]["Q"]),
        "flux_ratio": float(hist[-1]["flux"] / hist[0]["flux"]) if (L.q != 0.0 and abs(hist[0]["flux"]) > 1e-15) else 0.0,
        "tide8_rel_drift": float(hist[-1]["tide8"] / hist[0]["tide8"] - 1.0),
        "tide8_max_rel_dev": float(max(abs(r["tide8"] / hist[0]["tide8"] - 1.0) for r in hist)),
        "C_end": float(hist[-1]["C_rms"]),
        "C_max": float(max(r["C_rms"] for r in hist)),
        "ADM_H_end": float(hist[-1]["ADM_H_rms"]),
        "ADM_H_conf_25_end": float(hist[-1]["ADM_H_conf_rms_25"]),
        "ADM_M_end": float(hist[-1]["ADM_M_rms"]),
        "Gauss_end": float(hist[-1]["Gauss_rms"]),
        "Lorenz_max_end": float(hist[-1]["Lorenz_max"]),
        "history": hist,
    }


def run_wep_test(D: float, ds: Sequence[float] = (5.0, 6.0, 8.0, 10.0, 14.0)) -> Dict[str, Any]:
    kw = dict(D=D, h=(0.16, 0.2), edge=(60.0, 90.0))
    L = eng.Lump2D(q=0.0, cpl=1e-4, **kw)
    L.relax()
    L.newton(act=[6], tol=1e-10)
    L.Q0 = 22.7
    L.newton(tol=1e-11, maxit=20)
    z, O2, th = L.z, L.O2, L.th0
    sn, cs = np.sin(th), np.cos(th)
    sb = sn - L.s0v
    den = 1.0 / (cs * cs + 0.01)
    G2 = L.gb ** 2
    Gf = G2 * sb * sb * den
    Gt = 2.0 * G2 * sb * cs * (cs * cs + 0.01 + sb * sn) * (den ** 2)
    dz = L.dz_cell
    O = np.sqrt(O2)
    Z = cs ** L.zn + L.ez
    Zt = -L.zn * (cs ** (L.zn - 1)) * sn
    sp_L = eng.lump_splines(L)
    cut = 4.95
    gl = np.polynomial.legendre.leggauss
    xs, wx = gl(121)
    qs, wq = gl(61)
    s_g = cut * xs
    q_g = 0.5 * cut * (qs + 1.0)
    S_g, Q_g = np.meshgrid(s_g, q_g, indexing="ij")
    W_m = np.outer(cut * wx, 0.5 * cut * wq * (2.0 * math.pi) * q_g)
    u1, w1 = gl(260)
    u2, w2 = gl(150)
    c0, far = 1.2, 62.0
    smax = math.asinh(far / c0)
    sf = c0 * np.sinh(smax * u1)
    wsf = w1 * smax * c0 * np.cosh(smax * u1)
    t2 = 0.5 * smax * (u2 + 1.0)
    qf = c0 * np.sinh(t2)
    wqf = 0.5 * smax * w2 * c0 * np.cosh(t2) * (2.0 * math.pi) * qf
    Sf, Qf = np.meshgrid(sf, qf, indexing="ij")
    Wf = np.outer(wsf, wqf)
    R_prof = eng.radial_profile(L)
    N_Z = eng.norms(1.0, D, L.zn)[1]

    def proj(Sa: np.ndarray, Qa: np.ndarray, d_: float, R2: np.ndarray):
        X = Sa + d_
        R1 = np.sqrt(X * X + Qa * Qa)
        ca = ((Sa * X + Qa * Qa) / (R1 * R2))[..., None]
        return [sp_L[i](R1) for i in range(6)], ca

    out_q: Dict[str, Any] = {}
    F_neutral = None
    for q_v in (0.0, 0.1844, 0.4):
        T = eng.Lump2D(q=q_v, cpl=1e-9, **kw)
        T.relax()
        T.newton(act=[6], tol=1e-10)
        T.Q0 = 22.7
        err_T = T.newton(tol=1e-10, maxit=20)
        sp_T = eng.lump_splines(T)
        Rl = np.sqrt(S_g * S_g + Q_g * Q_g)
        c_r = np.minimum(Rl, cut)
        on = (Rl < cut)[..., None]
        f = np.exp(sp_T[6](c_r)) * on
        fr = f * sp_T[6](c_r, 1)
        a2 = sp_T[7](Rl)
        fz = eng.dspl(f, z)
        wl = T.w - T.q * a2
        q2 = f * f
        U = (q2 * (1.0 - np.log(q2 + eng.EPS_LOG)) + Gf * q2) * on
        Lag = (O2 ** -1) * (-wl * wl * q2 + fr * fr + fz * fz) + U
        Ttt = 2.0 * wl * wl * q2 + O2 * Lag
        Tzz = 2.0 * fz * fz - O2 * Lag
        Tzr = 2.0 * fz * fr
        Trr = 2.0 * fr * fr - O2 * Lag
        Tss = -O2 * Lag
        vol = W_m[..., None] * dz * (O2 ** 2.5)
        Rf = np.sqrt(Sf * Sf + Qf * Qf)
        inn = Rf < (T.r[-1] - 1.0)
        Er = sp_T[7](np.minimum(Rf, T.r[-1]), 1) * inn[..., None]
        av = sp_T[7](np.minimum(Rf, T.r[-1]))
        Ez = eng.dspl(av, z) * inn[..., None]
        vf = Wf[..., None] * dz * O
        E2 = Er * Er + Ez * Ez
        Mm = float((vol / O2 * Ttt).sum())
        Mf = float((vf * Z * 0.5 * E2).sum())

        def act_wep(d_: float) -> Tuple[float, float, float]:
            (htt, hzz, hzr, hrr, hss, dth_), ca = proj(S_g, Q_g, d_, Rl)
            t_c = (Ttt * htt + Tzz * hzz + 2.0 * Tzr * hzr * ca
                   + 3.0 * Tss * hss + Tss * (hrr - hss) + (Trr - Tss) * hss
                   + (Trr - Tss) * (hrr - hss) * ca * ca)
            m_val = float((vol * (0.5 / O2 * t_c - Gt * q2 * dth_)).sum())
            if q_v == 0.0:
                return m_val, 0.0, 0.0
            (htt, hzz, hzr, hrr, hss, dth_), ca = proj(Sf, Qf, d_, Rf)
            h_tr = -htt + hzz + hrr + 2.0 * hss
            hE = hzz * Ez * Ez + 2.0 * hzr * ca * Er * Ez + (hss + (hrr - hss) * ca * ca) * Er * Er
            f_val = float((vf * Z * ((0.25 * h_tr + 0.5 * htt) * E2 - 0.5 * hE)).sum())
            z_val = float(0.5 * (vf * Zt * dth_ * E2).sum())
            return m_val, f_val, z_val

        rows_d = []
        for d_ in ds:
            e_d = 0.05
            p_v, m_v = act_wep(d_ + e_d), act_wep(d_ - e_d)
            g_pt = float(np.interp(d_, R_prof["r"], R_prof["g"]))
            rows_d.append([-(x_ - y_) / (2.0 * e_d) / ((Mm + Mf) * g_pt) for x_, y_ in zip(p_v, m_v)])
        F_mat = np.asarray(rows_d, dtype=np.float64)
        F_tot = F_mat.sum(axis=1)
        if q_v == 0.0:
            F_neutral = F_tot
        e2_over_m = float(q_v * q_v * (T.charge() ** 2) / (4.0 * math.pi * N_Z) / (Mm + Mf))
        ds_arr = np.asarray(ds, dtype=np.float64)
        diff_vs_neut = (F_tot - F_neutral) if F_neutral is not None else np.zeros_like(F_tot)
        gr_term = -e2_over_m / ds_arr
        leftover = diff_vs_neut - gr_term
        out_q[f"q={q_v}"] = {
            "newton_err": float(err_T),
            "field_share": float(Mf / (Mm + Mf)),
            "ds": ds_arr.tolist(),
            "total_ratio": F_tot.tolist(),
            "wall_Z_term": F_mat[:, 2].tolist(),
            "charged_minus_neutral": diff_vs_neut.tolist(),
            "gr_minus_e2_over_md": gr_term.tolist(),
            "residual_after_gr": leftover.tolist(),
        }
    return out_q


def run_lumps_stability_wep_and_controls() -> Tuple[Dict[str, Any], Dict[str, Any]]:
    t0 = time.time()

    # 1) Off-peak binding check: warp peak s0 = -D/k succeeds vs sigma = 0 fails at cpl = 0.02!
    offpeak_res = {}
    for label, s0_val, cpls in (
        ("warp_peak", None, (0.001, 0.02)),
        ("sigma0_cpl0001", 0.0, (0.001,)),
        ("sigma0_cpl002", 0.0, (0.02,)),
    ):
        steps = []
        u_prev = w_prev = last_c = None
        for c_v in cpls:
            L_op = eng.Lump2D(D=eng.DV_V2B, h=(0.2, 0.25), s0=s0_val, cpl=c_v)
            if u_prev is None:
                L_op.relax()
                L_op.newton(act=[6], tol=1e-10)
            else:
                f_flat = L_op.S.flat()
                d_u = u_prev - f_flat
                k_idx = [idx for name, idx in L_op.S.I.items() if not name.startswith(("re", "im"))]
                d_u[:, :, k_idx] *= c_v / last_c
                L_op.u = f_flat + d_u
                L_op.w = w_prev
            L_op.Q0 = 22.7
            with np.errstate(all="ignore"):
                err_op = L_op.newton(tol=1e-6, maxit=14, fail_closed=False)
            ok_op = bool(math.isfinite(err_op) and err_op < 1e-6)
            rho_op = L_op.wt * (L_op.O2 ** 1.5) * (L_op.get(6) ** 2)
            z_cm = float((rho_op * L_op.z).sum() / rho_op.sum()) if ok_op else None
            steps.append({"cpl": c_v, "converged": ok_op, "residual": float(err_op) if math.isfinite(err_op) else 1e99, "z_cm": z_cm, "zb": float(L_op.zb)})
            if not ok_op:
                break
            u_prev, w_prev, last_c = L_op.u.copy(), L_op.w, c_v
        offpeak_res[label] = steps

    # 2) Solve exact domain-matched canonical 2D lumps on V2B-ratio slab for ALL G2 domains/resolutions/charges,
    #    and compute individual resolution- and charge-matched fair-pull FIN(d) for EVERY profile!
    lump_specs = [
        ("coarse_e76_q0.0000", (0.16, 0.2), (76.0, 130.0), 0.0),
        ("coarse_e76_q0.1806", (0.16, 0.2), (76.0, 130.0), 0.1806),
        ("coarse_e76_q0.1844", (0.16, 0.2), (76.0, 130.0), 0.1844),
        ("coarse_e96_q0.1844", (0.16, 0.2), (96.0, 160.0), 0.1844),
        ("fine_e76_q0.0000",   (0.12, 0.15), (76.0, 130.0), 0.0),
        ("fine_e76_q0.1844",   (0.12, 0.15), (76.0, 130.0), 0.1844),
    ]
    lumps: Dict[str, eng.Lump2D] = {}
    fp_by_profile: Dict[str, Any] = {}
    profiles: Dict[str, Any] = {}
    for pkey, hh, ee, q_v in lump_specs:
        L_i = eng.Lump2D(D=eng.DV_V2B, h=hh, edge=ee, q=q_v)
        L_i.relax()
        L_i.newton(act=[6], tol=1e-10)
        L_i.Q0 = 22.7
        err_i = L_i.newton(tol=1e-10, maxit=20)
        lumps[pkey] = L_i
        fp_i = eng.fair_pull_force(L_i, ds=(4.0, 5.0, 6.0, 8.0, 10.0, 14.0))
        fp_i["source_lump_newton_err"] = float(err_i)
        fp_by_profile[pkey] = fp_i
        fin_d_i = [row["d"] for row in fp_i["rows"]]
        fin_r_i = [row["lump_over_point"] for row in fp_i["rows"]]
        prof_i = eng.extract_lump_profile(L_i, fin_d_i, fin_r_i, fin_source_label=pkey)
        prof_i["newton_err"] = float(err_i)
        # Recompute profile_sha256 to bind newton_err as well
        prof_i.pop("profile_sha256", None)
        prof_i["profile_sha256"] = eng.sha256_obj(prof_i)
        profiles[pkey] = prof_i

    # Explicit cross-class FIN(d) transfer comparison (resolution, charge, domain)
    def _fin_max_diff(k1: str, k2: str) -> float:
        r1 = np.array(profiles[k1]["fin_ratio"], dtype=np.float64)
        r2 = np.array(profiles[k2]["fin_ratio"], dtype=np.float64)
        return float(np.max(np.abs(r1 - r2)))

    fin_transfer = {
        "coarse_vs_fine_neutral_max_abs_diff": _fin_max_diff("coarse_e76_q0.0000", "fine_e76_q0.0000"),
        "coarse_vs_fine_charged_max_abs_diff": _fin_max_diff("coarse_e76_q0.1844", "fine_e76_q0.1844"),
        "neutral_vs_charged_coarse_max_abs_diff": _fin_max_diff("coarse_e76_q0.0000", "coarse_e76_q0.1844"),
        "neutral_vs_charged_fine_max_abs_diff": _fin_max_diff("fine_e76_q0.0000", "fine_e76_q0.1844"),
        "edge76_vs_edge96_charged_max_abs_diff": _fin_max_diff("coarse_e76_q0.1844", "coarse_e96_q0.1844"),
    }
    q_adm_stationarity_max_rel = max(
        abs(p["Q_adm_c"] / p["Q"] - 1.0) for p in profiles.values()
    )

    # 3) Lone charged lump live 2D evolution (T = 100/k, coarse & fine on causal edge=(76,130), retaining full histories!)
    lone_coarse = evolve_lone_2d(lumps["coarse_e76_q0.1844"], T=100.0, every=0.5)
    lone_fine = evolve_lone_2d(lumps["fine_e76_q0.1844"], T=100.0, every=0.5)
    lone_res = {
        "coarse_h16": lone_coarse,
        "fine_h12": lone_fine,
    }

    # 4) Paired 2D MUST-FAIL controls (T = 20/k on lone charged lump)
    ctrl_2d = {}
    for cname, copt in (
        ("baseline", {}),
        ("wrong_4d_em_trace_025", dict(etr=0.25)),
        ("wrong_4d_matter_trace_050", dict(trace=0.5)),
        ("rigid_wall_pin1", dict(pin=1)),
    ):
        cr = evolve_lone_2d(lumps["coarse_e76_q0.1844"], T=20.0, every=2.5, **copt)
        ctrl_2d[cname] = {
            "status": cr["status"],
            "t_end": cr["t_end"],
            "C_max_t25_20": float(max(r["C_rms"] for r in cr["history"][1:])),
            "ADM_H_max_t25_20": float(max(r["ADM_H_rms"] for r in cr["history"][1:])),
            "Gauss_max_t25_20": float(max(r["Gauss_rms"] for r in cr["history"][1:])),
            "tide8_max_rel_dev": cr["tide8_max_rel_dev"],
        }

    # 5) Off-peak normal-kick asymmetric radiation channel (V2B vs symmetric, v = 0.05, T = 100/k)
    L_sym0 = eng.Lump2D(D=0.0, h=(0.16, 0.2), edge=(60.0, 90.0), q=0.0)
    L_sym0.relax()
    L_sym0.newton(act=[6], tol=1e-10)
    L_sym0.Q0 = 22.7
    L_sym0.newton(tol=1e-10, maxit=20)
    L_v2b0 = eng.Lump2D(D=eng.DV_V2B, h=(0.16, 0.2), edge=(60.0, 90.0), q=0.0)
    L_v2b0.relax()
    L_v2b0.newton(act=[6], tol=1e-10)
    L_v2b0.Q0 = 22.7
    L_v2b0.newton(tol=1e-10, maxit=20)

    def slosh_analyze(ev_res: Dict[str, Any]) -> Dict[str, Any]:
        h_ = ev_res["history"]
        t_a = np.array([r["t"] for r in h_], dtype=np.float64)
        z_a = np.array([r["h_height"] for r in h_], dtype=np.float64)
        e_a = np.array([r["tide8"] for r in h_], dtype=np.float64)
        ws = np.linspace(0.4, 3.0, 2601)
        wins = {}
        for t_a0, t_a1 in ((10.0, 40.0), (40.0, 70.0), (70.0, 100.0)):
            m = (t_a >= t_a0) & (t_a < t_a1)
            tw = t_a[m]
            H_w = np.hanning(int(m.sum()))
            det = lambda y: y - np.polyval(np.polyfit(tw, y, 2), tw)
            F_w = lambda y, wv: float(2.0 * abs((H_w * det(y) * np.exp(-1j * wv * tw)).sum()) / H_w.sum())
            zw = z_a[m]
            ew = e_a[m]
            phase = np.exp(-1j * np.outer(ws, tw))
            spec_z = 2.0 * np.abs(phase @ (H_w * det(zw))) / H_w.sum()
            w_pk = float(ws[int(np.argmax(spec_z))])
            wins[f"t_{int(t_a0)}_{int(t_a1)}"] = {
                "w_peak": w_pk,
                "height_amp": F_w(zw, w_pk),
                "tide8_rel_amp_w": F_w(ew, w_pk) / abs(float(ew.mean())),
                "tide8_rel_amp_2w": F_w(ew, 2.0 * w_pk) / abs(float(ew.mean())),
            }
        return {
            "status": ev_res["status"],
            "t_end": ev_res["t_end"],
            "windows": wins,
            "Q_ratio": ev_res["Q_ratio"],
            "C_end": ev_res["C_end"],
            "history": h_,
        }

    slosh_res = {
        "symmetric_kick005": slosh_analyze(evolve_lone_2d(L_sym0, T=100.0, every=0.16, kick=0.05)),
        "V2B_ratio_kick005": slosh_analyze(evolve_lone_2d(L_v2b0, T=100.0, every=0.16, kick=0.05)),
    }

    # 6) Static WEP check (V2B & symmetric, q = 0, 0.1844, 0.4)
    wep_res = {
        "V2B_ratio": run_wep_test(eng.DV_V2B),
        "symmetric": run_wep_test(0.0),
    }

    wep_v2b_d8 = abs(wep_res["V2B_ratio"]["q=0.1844"]["residual_after_gr"][2])  # d = 8
    slosh_v2b = slosh_res["V2B_ratio_kick005"]
    slosh_sym = slosh_res["symmetric_kick005"]
    slosh_v2b_w = slosh_v2b["windows"]["t_10_40"]["tide8_rel_amp_w"]
    slosh_sym_w = slosh_sym["windows"]["t_10_40"]["tide8_rel_amp_w"]
    passed = bool(
        offpeak_res["warp_peak"][-1]["converged"]
        and (not offpeak_res["sigma0_cpl002"][0]["converged"])
        and q_adm_stationarity_max_rel < 1e-13
        and lone_coarse["status"] == "completed"
        and lone_coarse["t_end"] >= 99.0
        and lone_fine["status"] == "completed"
        and lone_fine["t_end"] >= 99.0
        and abs(lone_fine["height_drift"]) < 1e-4
        and lone_fine["Q_ratio"] > 0.997
        and abs(1.0 - lone_fine["Q_ratio"]) < abs(1.0 - lone_coarse["Q_ratio"])
        and lone_fine["flux_ratio"] > 0.999
        and lone_fine["C_end"] < lone_coarse["C_end"]
        and lone_fine["ADM_H_end"] < lone_coarse["ADM_H_end"]
        and lone_fine["Gauss_end"] < lone_coarse["Gauss_end"]
        and ctrl_2d["baseline"]["status"] == "completed"
        and ctrl_2d["baseline"]["t_end"] >= 19.0
        and ctrl_2d["wrong_4d_em_trace_025"]["C_max_t25_20"] > 10.0 * ctrl_2d["baseline"]["C_max_t25_20"]
        and ctrl_2d["wrong_4d_matter_trace_050"]["C_max_t25_20"] > 100.0 * ctrl_2d["baseline"]["C_max_t25_20"]
        and ctrl_2d["rigid_wall_pin1"]["tide8_max_rel_dev"] > 0.15
        and slosh_sym["status"] == "completed"
        and slosh_sym["t_end"] >= 99.0
        and slosh_v2b["status"] == "completed"
        and slosh_v2b["t_end"] >= 99.0
        and slosh_v2b_w > 0.015
        and slosh_sym_w < 5e-4
        and wep_v2b_d8 < 1e-3
    )
    return {
        "wall_seconds": time.time() - t0,
        "offpeak_binding_test": offpeak_res,
        "q_adm_stationarity_max_rel": float(q_adm_stationarity_max_rel),
        "fair_pull_force_by_profile": fp_by_profile,
        "fair_pull_transfer_comparison": fin_transfer,
        "lone_charged_2d_T100": lone_res,
        "controls_2d_T20": ctrl_2d,
        "normal_kick_slosh_T100": slosh_res,
        "static_wep": wep_res,
        "passed": passed,
    }, profiles


# ===========================================================================
# Section 5: Exact Pinned Probe 54 V2B_ZeroEps_AsymLocked Companion Benchmarks
# ===========================================================================
def run_v2b_exact_probe54_companions(v2b_cache: Tuple[Any, Any]) -> Dict[str, Any]:
    t0 = time.time()
    mo, bb = v2b_cache

    def cs_const(n: int) -> float:
        x_ = 0.5 * (n + math.sqrt(n * n + 4.0 * n))
        return float((x_ ** n) * (1.0 + x_) * math.exp(-x_))

    def admittance(q: complex, W: float, A: float, k_s: float, b_s: float) -> complex:
        if q == 0:
            return 0.0j
        x = q * math.exp(-A) / k_s
        nu = 1.0 + b_s / k_s
        alpha = nu - int(nu)
        ratio = sspec.kve(1.0 - alpha, x) / sspec.kve(alpha, x)
        for j in range(int(nu)):
            ratio = 1.0 / (ratio + 2.0 * (alpha + j) / x)
        return math.exp(A) * W * q * ratio

    # 1) EMTail Cauchy-Schwarz bounds across L = 16, 18, 20
    emtail_rows = {}
    for L_b, h_b in ((16.0, 0.02), (18.0, 0.01), (20.0, 0.005)):
        sb = p56._build_slab_bundle(mo, bb, int(round(2.0 * L_b / h_b)) + 1, L_b)
        src = p56._build_physical_sources(mo, bb, sb)
        w, W, P, A = sb["w"], sb["W_gam"], sb["W_gam"] * sb["e2A"], sb["A"]
        n_mid = len(w) // 2
        k_s = np.array([sb["k_m"], sb["k_p"]])
        b_s = np.array([sb["b_m"], sb["b_p"]])
        Wt, At = W[[0, -1]], A[[0, -1]]
        integ = lambda u_: float(si.simpson(u_, dx=h_b))
        cumul = lambda u_: si.cumulative_simpson(u_, dx=h_b, initial=0.0)
        It = Wt / (2.0 * b_s)
        I_gam = integ(W) + float(It.sum())
        left = cumul(W) + It[0]
        right = cumul(W[::-1])[::-1] + It[1]
        a0_t = np.exp(-2.0 * At) / (4.0 * b_s * I_gam)
        dvmean = -a0_t / (b_s - k_s)
        dv2 = 2.0 * a0_t * a0_t / ((b_s - k_s) * (b_s - 2.0 * k_s))
        Bt = float(np.sum(Wt * np.exp(-2.0 * At) / (8.0 * b_s * b_s * (b_s - k_s) * I_gam)))

        def projected(S_p: Optional[np.ndarray] = None, idx: Optional[int] = None) -> Tuple[float, float, float]:
            if S_p is None:
                j = int(idx)
                Jl = -left[:j + 1] / I_gam
                Jr = right[j:] / I_gam
            else:
                S_n = S_p / integ(S_p)
                j = n_mid
                Jl = cumul(S_n)[:j + 1] - left[:j + 1] / I_gam
                Jr = right[j:] / I_gam - cumul(S_n[::-1])[::-1][j:]
            v = np.r_[cumul((Jl / P[:j + 1])[::-1])[::-1], -cumul(Jr / P[j:])[1:]]
            B_m = I_gam * (integ(Jl * Jl / P[:j + 1]) + integ(Jr * Jr / P[j:])) + Bt
            v -= (integ(W * v) + float(It @ (v[[0, -1]] + dvmean))) / I_gam
            vt = v[[0, -1]]
            D_m = I_gam * (integ(W * v * v) + float(It @ (vt * vt + 2.0 * vt * dvmean + dv2)))
            dual = I_gam * (float(v[j]) if S_p is None else integ(S_n * v))
            return float(B_m), float(D_m), float(abs(dual - B_m))

        C2, C4 = cs_const(2), cs_const(4)
        prof_res = {}
        for pname in ("Scalar_Z4_Ground", "Dirac_Ground_Bilayer", "WarpPeak_ClosureA"):
            x_s = src[pname]
            S_w = sb["e4A"] * (x_s["rho"] + (x_s["piso"] if pname == "Scalar_Z4_Ground" else 0.0))
            B_m, D_m, derr = projected(S_p=S_w)
            bnd = lambda r_: min(C2 * B_m / (r_ ** 2), C4 * D_m / (r_ ** 4))
            prof_res[pname] = {
                "B": B_m, "D": D_m, "dual_err": derr,
                "force_bound_d100": bnd(100.0),
                "force_bound_d8_over_keff": bnd(8.0 / sb["k_eff"]),
            }
        # Point-at-0 series-admittance cross-check at q = 1e-3
        B0, D0, derr0 = projected(idx=n_mid)
        cc = 0.5 * (P[:-1] + P[1:]) / h_b
        wts = W * h_b
        wts[[0, -1]] *= 0.5
        Ia = float(wts.sum() + It.sum())
        q_chk = 1e-3
        y_ad = np.array([admittance(q_chk, Wt[0], At[0], k_s[0], b_s[0]).real,
                         admittance(q_chk, Wt[1], At[1], k_s[1], b_s[1]).real])
        for ii in range(n_mid):
            y_ad += (q_chk * q_chk) * wts[[ii, -1 - ii]]
            c_i = cc[[ii, -1 - ii]]
            y_ad = c_i * y_ad / (c_i + y_ad)
        G00 = 1.0 / (float(y_ad.sum()) + q_chk * q_chk * wts[n_mid])
        emtail_rows[f"L{int(L_b)}_h{h_b}"] = {
            "I_gamma": I_gam,
            "I_g": float(sb["I_tot_fe"]),
            "nu": (1.0 + b_s / k_s).tolist(),
            "profiles": prof_res,
            "point0_B": B0, "point0_D": D0, "point0_dual_err": derr0,
            "admittance_B_minus_q2D_q1e3": float((Ia * q_chk * q_chk * G00 - 1.0) / (q_chk * q_chk)),
            "expected_B_minus_q2D_q1e3": float(B0 - q_chk * q_chk * D0),
        }

    # 2) Nonlinear 2D sextic lump + finite-size weak-source pair force reversal & self-susceptibility on exact V2B
    def build_sextic_lump(L_b: float, nw: int, R_b: float, nr: int, om: float = 0.23) -> Dict[str, Any]:
        sb = p56._build_slab_bundle(mo, bb, nw, L_b)
        w, h = sb["w"], sb["h"]
        m_ext = p56.SCALAR_M_EXT
        z4 = sb["Z4"]
        a = np.exp(sb["A"])
        b_w = a * a * z4
        sl = slice(1, -1)
        c = ((b_w * a * a)[:-1] ** 0.5) * ((b_w * a * a)[1:] ** 0.5) / (h * h)
        t_d = (c[:-1] + c[1:]) / b_w[sl]
        off = -c[1:-1] / np.sqrt(b_w[1:-2] * b_w[2:-1])
        pot = (m_ext * m_ext) * (a[sl] ** 2) / z4[sl]
        lam, q_e = sla.eigh_tridiagonal(t_d + pot, off, select="i", select_range=(0, 2))
        f_w = q_e[:, 0] / np.sqrt(b_w[sl])
        f_w /= f_w[len(f_w) // 2]
        h0 = sp.diags((off, t_d, off), (-1, 0, 1))
        rr = np.linspace(0.0, R_b, nr + 1)
        r = 0.5 * (rr[:-1] + rr[1:])
        dr = R_b / nr
        v = np.diff(rr ** 3) / 3.0
        fac = (rr * rr) / dr
        fac[-1] *= 2.0
        diag = (fac[:-1] + fac[1:]) / v
        e_r = -fac[1:-1] / np.sqrt(v[:-1] * v[1:])
        rad = sp.diags((e_r, diag, e_r), (-1, 0, 1))
        lap = sp.kronsum(h0, rad, format="csc")
        W_sc = np.sqrt(v[:, None] * b_w[sl] * 4.0 * math.pi * h).ravel()
        U_sc = np.tile(pot, nr)

        # Seed via 1D BVP
        B_w = b_w[sl] * f_w * f_w
        c2 = float(lam[0])
        c4 = float(np.average(pot * f_w * f_w, weights=B_w))
        c6 = float(np.average(pot * (f_w ** 4), weights=B_w))
        mu = c4 / math.sqrt(c6)
        w2 = 1.0 - (c2 - om * om) / (mu * mu)
        x_b = np.linspace(0.0, mu * R_b, 501)
        f0 = sspec.expit(1.35 * (2.5 - x_b))
        sol_b = si.solve_bvp(
            lambda x_, y_: np.array([y_[1], y_[0] * ((1.0 - y_[0] ** 2) ** 2 - w2)]),
            lambda l_, h_: [l_[1], h_[0]],
            x_b, 1.2 * np.array([f0, -1.35 * f0 * (1.0 - f0)]),
            S=np.diag([0.0, -2.0]), tol=1e-7, max_nodes=5000,
        )
        if not sol_b.success:
            raise RuntimeError("V2B sextic seed BVP failed")
        x = (sol_b.sol(mu * r)[0][:, None] * math.sqrt(c4 / c6) * f_w).ravel()
        err = 1e99
        for _ in range(28):
            y = x * W_sc
            L_op = lap + sp.diags(U_sc * ((1.0 - x * x) ** 2) - om * om, format="csc")
            R_v = L_op @ y
            Lp_op = L_op + sp.diags(4.0 * U_sc * x * x * (x * x - 1.0), format="csc")
            err = float(np.linalg.norm(R_v) / np.linalg.norm(y))
            if not math.isfinite(err) or err < 3e-12:
                break
            x = x - spla.spsolve(Lp_op, R_v) / W_sc
        # Fail-closed post-update residual verification
        y = x * W_sc
        L_op_final = lap + sp.diags(U_sc * ((1.0 - x * x) ** 2) - om * om, format="csc")
        R_final = L_op_final @ y
        err = float(np.linalg.norm(R_final) / np.linalg.norm(y))
        if (not math.isfinite(err)) or err > 3e-10:
            raise RuntimeError(f"V2B sextic lump Newton failed post-update check: err={err}")
        Q_l = float(2.0 * om * (y @ y))
        M_l = float(0.5 * om * Q_l + y @ (lap @ y) + np.sum(U_sc * y * y * (1.0 - x * x + (x ** 4) / 3.0)))
        qc = (2.0 * om * y * y).reshape(nr, -1)
        r99 = float(np.interp(0.99 * Q_l, np.cumsum(qc.sum(axis=1)), rr[1:]))
        dw = w[1:-1]
        mean_w = float((qc.sum(axis=0) @ dw) / Q_l)

        # Stress & charge form factors
        f_pad = np.pad(x.reshape(nr, -1), [(0, 0), (1, 1)])
        fw = (sb["d1"] @ f_pad.T).T
        fr = np.gradient(f_pad, dr, axis=0, edge_order=2)
        fr[0] = (f_pad[1] - f_pad[0]) * 0.5 / dr
        a2_ = sb["e2A"]
        wt_ = 4.0 * math.pi * v[:, None] * (a2_ * a2_)
        tm = (om * om) * f_pad * f_pad / a2_
        pt_ = (m_ext * m_ext) * f_pad * f_pad * (1.0 - f_pad * f_pad + (f_pad ** 4) / 3.0)
        lag = z4 * (tm - fr * fr / a2_ - fw * fw) - pt_
        mass_sh = float(np.sum(wt_ * (2.0 * z4 * tm - lag)))
        pref = 4.0 * math.pi * v[:, None] / mass_sh
        rho = pref * (2.0 * z4 * tm - lag)
        iso = pref * lag
        rr_t = 2.0 * pref * z4 * fr * fr / a2_
        rw_t = 2.0 * pref * z4 * fr * fw
        pw_t = pref * (lag + 2.0 * z4 * fw * fw)
        js_t = pref * sb["dZ4_ds"] * (tm - fr * fr / a2_ - fw * fw)
        chg = 4.0 * math.pi * v[:, None] * 2.0 * om * a2_ * z4 * f_pad * f_pad / Q_l
        mass_sh *= h
        fields = [arr / h for arr in (rho, iso, rr_t, rw_t, pw_t, js_t)] + [chg]
        virial = float(h * np.sum((fields[1] + fields[2] / 3.0) * sb["e4A"]))
        return dict(sb=sb, r=r, fields=fields, Q=Q_l, M=M_l, mass_alt=mass_sh, r99=r99, mean_w=mean_w, err=err, virial=virial, om=om, nw=nw, nr=nr)

    def maxwell_1d(sb: Dict[str, Any], q_c: complex, S_c: np.ndarray) -> complex:
        W_g, A_g, P_g, h_g = sb["W_gam"], sb["A"], sb["e2A"] * sb["W_gam"], sb["h"]
        y = (q_c * q_c) * sb["wt"] * W_g
        for ii, tag in ((0, "m"), (-1, "p")):
            y[ii] += admittance(q_c, W_g[ii], A_g[ii], sb["k_" + tag], sb["b_" + tag])
        r_res = 1.0 / (np.sqrt(P_g[:-1] * P_g[1:]) / h_g)
        J_c = S_c * sb["wt"]
        T_v = 0.0j
        for ii in range(len(W_g) - 1):
            d_i = 1.0 / (1.0 + y[ii] * r_res[ii])
            T_v += (J_c[ii] ** 2) * r_res[ii] * d_i
            y[ii + 1] += y[ii] * d_i
            J_c[ii + 1] += J_c[ii] * d_i
        return (T_v + (J_c[-1] ** 2) / y[-1]) * sb["I_gam_box"] * q_c * q_c

    def vertex_q(sb: Dict[str, Any], r_a: np.ndarray, fields: List[np.ndarray], q_c: complex):
        rho, iso, rr_t, rw_t, pw_t, js_t, chg = fields
        x_q = q_c * r_a
        j0 = sspec.spherical_jn(0, x_q)
        j2 = sspec.spherical_jn(2, x_q)
        pL = j0 @ iso + ((j0 - 2.0 * j2) / 3.0) @ rr_t
        pp = j2 @ rr_t
        Qw = (sspec.spherical_jn(1, x_q) / q_c) @ rw_t
        J_v = j0 @ js_t
        t_d = dict(rho=j0 @ rho, piso=pL, pp=pp, pw=j0 @ pw_t, Qw=Qw, Jsig=J_v - (q_c * q_c) * sb["em2A"] * Qw / sb["sp"])
        g4 = sb["e4A"]
        d1 = sb["d1"]
        e1 = float(np.sum(sb["wt"] * np.abs(d1 @ (g4 * Qw) - g4 * pL)))
        e2 = float(np.sum(sb["wt"] * np.abs(d1 @ (g4 * t_d["pw"]) + g4 * sb["Ap"] * (t_d["rho"] - 3.0 * pL - 2.0 * pp) + (q_c * q_c) * sb["e2A"] * Qw - g4 * J_v * sb["sp"])))
        return t_d, j0 @ chg, (e1, e2)

    def eval_vertex_table(L_b: float, nw: int, R_b: float, nr: int) -> Dict[str, Any]:
        lp = build_sextic_lump(L_b, nw, R_b, nr)
        sb = lp["sb"]
        ward = {}
        for q_w in (0.001, 0.015, 0.05):
            _, _, errs = vertex_q(sb, lp["r"], lp["fields"], complex(q_w))
            ward[f"q={q_w}"] = list(errs)
        distances = np.array([160.0, 200.0, 240.0, 320.0, 480.0, 640.0, 960.0, 1600.0, sb["l_eff"], 8.0 * sb["l_eff"]], dtype=np.float64)
        gl, wt_gl = np.polynomial.legendre.leggauss(12)
        edges = np.linspace(-24.0, math.log(0.68), 34)
        t_q = 0.5 * (edges[1:] + edges[:-1])[:, None] + 0.5 * np.diff(edges)[:, None] * gl
        q_grid = np.exp(t_q.ravel() + 1j * (math.pi / 4.0))
        wt_q = (0.5 * np.diff(edges)[:, None] * wt_gl).ravel()
        amp = np.empty((len(q_grid), 2), dtype=np.complex128)
        for ii, Q_c in enumerate(q_grid):
            j_s, chg_q, _ = vertex_q(sb, lp["r"], lp["fields"], complex(Q_c))
            sol_g = p56._solve_q_batch(sb, complex(Q_c), [j_s])[0]
            amp[ii, 0] = -(Q_c * Q_c) * p56._overlap_amp(sb, sol_g, j_s) / (4.0 * math.pi * sb["G4"])
            amp[ii, 1] = maxwell_1d(sb, complex(Q_c), chg_q)
        z_m = q_grid[:, None] * distances[None, :]
        E_m = np.exp(1j * z_m)
        A_p = amp[0].real
        B_m = (2.0 / math.pi) * wt_q[:, None] * (amp - A_p)
        F_m = A_p + np.imag(((1.0 - 1j * z_m) * E_m).T @ B_m)
        # Compute net force at fixed e_5 = 0.004347 in units of 4D asymptotic G4 M^2 / d^2
        e5_fix = 0.004347
        q4_fix = e5_fix * lp["Q"] / (math.sqrt(sb["I_gam_box"]) * lp["M"])
        lam_fix = (q4_fix * q4_fix) / (4.0 * math.pi * sb["G4"])
        rows_d = []
        for rv, (gp_v, ep_v) in zip(distances, F_m):
            qc_v = math.sqrt(4.0 * math.pi * sb["G4"] * gp_v / ep_v)
            e5c_v = qc_v * math.sqrt(sb["I_gam_box"]) * lp["M"] / lp["Q"]
            # Positive = attractive (gravity > electric), negative = repulsive (electric > gravity)
            net_over_g4 = float(gp_v - lam_fix * ep_v)
            rows_d.append({
                "d": float(rv), "Gpull": float(gp_v), "Epull": float(ep_v),
                "e5_crit": float(e5c_v), "net_force_at_e5_0004347_over_G4M2d2": net_over_g4,
            })
        return {
            "lump_summary": {k: float(lp[k]) for k in ("Q", "M", "r99", "mean_w", "err", "virial")},
            "ward_integrals": ward,
            "pole_norm_raw": A_p.tolist(),
            "rows": rows_d,
            "_lp": lp,
        }

    vtx_coarse = eval_vertex_table(14.0, 141, 70.0, 140)
    vtx_fine = eval_vertex_table(14.0, 281, 70.0, 280)
    lp_coarse = vtx_coarse.pop("_lp")
    lp_fine = vtx_fine.pop("_lp")

    # 3) First-order wall-width & photon-normalization self-susceptibility on exact V2B
    def eval_self_susc(lp: Dict[str, Any]) -> Dict[str, float]:
        sb = lp["sb"]
        w = sb["w"]
        c_mid = lp["nw"] // 2
        gl, wt_gl = np.polynomial.legendre.leggauss(16)
        intervals = [0.0, 0.001, 0.01, 0.025, 0.05, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 1.0, 1.2, 1.4, 1.6, 1.8, 2.0, 2.2, 2.4, 2.6, 2.8, 3.0]
        agg = np.zeros(7, dtype=np.float64)
        e5 = 0.004347

        def field_1d(q_r: float, S_r: np.ndarray) -> np.ndarray:
            W_g = sb["W_gam"]
            P_g = W_g * sb["e2A"]
            y = (q_r * q_r) * sb["wt"] * W_g
            for ii, tag in ((0, "m"), (-1, "p")):
                y[ii] += admittance(q_r, W_g[ii], sb["A"][ii], sb["k_" + tag], sb["b_" + tag]).real
            r_res = sb["h"] / np.sqrt(P_g[:-1] * P_g[1:])
            J_r = (S_r * sb["wt"]).copy()
            for ii in range(len(W_g) - 1):
                u_ = 1.0 / (1.0 + y[ii] * r_res[ii])
                y[ii + 1] += y[ii] * u_
                J_r[ii + 1] += J_r[ii] * u_
            a_out = np.empty_like(J_r)
            a_out[-1] = J_r[-1] / y[-1]
            for ii in reversed(range(len(W_g) - 1)):
                a_out[ii] = (a_out[ii + 1] + J_r[ii] * r_res[ii]) / (1.0 + y[ii] * r_res[ii])
            return a_out

        M_l = lp["M"]
        wts_em = sb["wt"] * sb["W_gam"] / sb["I_gam_box"]
        for a_i, b_i in zip(intervals, intervals[1:]):
            for qi, wi in zip(0.5 * (b_i + a_i + (b_i - a_i) * gl), 0.5 * (b_i - a_i) * wt_gl):
                j_s, chg_q, _ = vertex_q(sb, lp["r"], lp["fields"], complex(qi))
                sol_g = p56._solve_q_batch(sb, complex(qi), [j_s])[0]
                xi = sol_g["dsig"] / sb["sp"]
                center = sol_g["Phi"][c_mid] - sb["Ap"][c_mid] * xi[c_mid]
                cu = sint.CubicSpline(w, np.real(sol_g["Chi"] - (sb["d1"] @ xi)))
                left_w = float(cu.integrate(sb["w_L"], 0.0))
                right_w = float(cu.integrate(0.0, sb["w_R"]))
                dI = (wts_em @ sol_g["Chi"]
                      + sb["wt"] @ ((sb["dZ4_ds"] - sb["Z4"] * sb["Fp"] / (3.0 * sb["F"])) * (sb["F"] ** (-1.0 / 3.0)) * sol_g["dsig"]) / sb["I_gam_box"])
                Y_g = sol_g["Phi"] + sol_g["Psi"]
                dc = wts_em @ Y_g - Y_g[c_mid]
                U_em = field_1d(float(qi), np.real(chg_q))
                em_shift = (e5 * e5) * lp["Q"] * U_em[c_mid] / lp["om"]
                self_em = (e5 * e5) * (lp["Q"] ** 2) * float(np.sum(sb["wt"] * np.real(chg_q) * U_em)) / (2.0 * M_l)
                agg += wi * (qi * qi) / (2.0 * math.pi * math.pi) * np.real([
                    M_l * (left_w + right_w) / sb["H_face"],
                    M_l * center,
                    em_shift,
                    M_l * (right_w - left_w) / sb["H_face"],
                    self_em,
                    M_l * dI,
                    M_l * dc,
                ])
        return {
            "delta_ln_H_per_lam": float(agg[0]),
            "delta_ln_lapse_per_lam": float(agg[1]),
            "e_A0_over_om_at_e5_0004347": float(agg[2]),
            "level_asymmetry_per_lam": float(agg[3]),
            "em_self_energy_over_M": float(agg[4]),
            "delta_ln_I_gamma_per_lam": float(agg[5]),
            "Y_avg_minus_Y_center_per_lam": float(agg[6]),
        }

    self_coarse = eval_self_susc(lp_coarse)
    self_fine = eval_self_susc(lp_fine)

    # Check key physical targets on exact Probe 54 V2B wall:
    # Near (d=160) is attractive (gravity > electric, ~+34 G4 M^2/d^2),
    # mid (d=200) hovers (~0), far (d=240) is repulsive (electric > gravity, ~-24 G4 M^2/d^2)!
    em20 = emtail_rows["L20_h0.005"]
    f160 = vtx_fine["rows"][0]["net_force_at_e5_0004347_over_G4M2d2"]  # d = 160 -> attractive (> +30)
    f200 = vtx_fine["rows"][1]["net_force_at_e5_0004347_over_G4M2d2"]  # d = 200 -> near zero crossing
    f240 = vtx_fine["rows"][2]["net_force_at_e5_0004347_over_G4M2d2"]  # d = 240 -> repulsive (< -20)
    passed = bool(
        abs(em20["I_gamma"] - 12.69368857) < 1e-4
        and em20["profiles"]["Scalar_Z4_Ground"]["force_bound_d100"] < 2.2e-7
        and em20["profiles"]["Scalar_Z4_Ground"]["dual_err"] < 1e-12
        and f160 > 30.0
        and abs(f200) < 0.5
        and f240 < -20.0
        and abs(self_fine["delta_ln_H_per_lam"] / self_coarse["delta_ln_H_per_lam"] - 1.0) < 0.02
        and abs(self_fine["delta_ln_I_gamma_per_lam"] / self_coarse["delta_ln_I_gamma_per_lam"] - 1.0) < 0.02
    )
    return {
        "wall_seconds": time.time() - t0,
        "em_tail_bounds": emtail_rows,
        "nonlinear_sextic_pair_reversal": {"coarse_141_140": vtx_coarse, "fine_281_280": vtx_fine},
        "self_susceptibility": {"coarse_141_140": self_coarse, "fine_281_280": self_fine},
        "passed": passed,
    }


# ===========================================================================
# Section 6: Freeze Zero-Fit 3D Charged-Pair Predictions Before G2 Runs
# ===========================================================================
def freeze_g2_predictions(profiles: Dict[str, Any]) -> Dict[str, Any]:
    specs = [
        ("neutral_coarse",      "coarse_e76_q0.0000", 1, 4.0, 70.0),
        ("hover_coarse",        "coarse_e76_q0.1844", 1, 4.0, 70.0),
        ("opposite_coarse",     "coarse_e76_q0.1844", -1, 4.0, 56.0),
        ("crit4d_coarse",       "coarse_e76_q0.1806", 1, 4.0, 70.0),
        ("near_coarse",         "coarse_e76_q0.1844", 1, 3.0, 70.0),
        ("far_coarse",          "coarse_e96_q0.1844", 1, 5.5, 90.0),
        ("hover_pad96_coarse",  "coarse_e96_q0.1844", 1, 4.0, 70.0),
        ("neutral_fine",        "fine_e76_q0.0000",   1, 4.0, 70.0),
        ("hover_fine",          "fine_e76_q0.1844",   1, 4.0, 70.0),
        ("opposite_fine",       "fine_e76_q0.1844",   -1, 4.0, 56.0),
    ]
    preds: Dict[str, Any] = {}
    for tag, pkey, sg, a0, T_run in specs:
        prof = profiles[pkey]
        law = eng.LawCharged(prof, sg)
        P1 = law.run(a0, T_run + 1.0, dt=0.05, pn_order=1)
        P0 = law.run(a0, T_run + 1.0, dt=0.05, pn_order=0)
        d2 = 2.0 * a0
        ke_d2 = float(law.Ke(d2)) if prof["q"] != 0.0 else 0.0
        kg_d2 = float(law.Kg(d2))
        f_pred = 1.0 - (sg * law.lam) * ke_d2 / kg_d2
        preds[tag] = {
            "profile_key": pkey,
            "profile_sha256": prof["profile_sha256"],
            "q": float(prof["q"]),
            "sign": int(sg),
            "a0": float(a0),
            "d": float(d2),
            "T": float(T_run),
            "m": float(prof["m"]),
            "e": float(prof["e"]),
            "e_over_m": float(prof["e_over_m"]),
            "Kg_d": kg_d2,
            "Ke_d": ke_d2,
            "f_pred": float(f_pred),
            "E_t0_pred": float(P1["E"][0]),
            "shift_T_pred": float(a0 - np.interp(T_run, P1["t"], P1["a"])),
            "shift_T_0pn_pred": float(a0 - np.interp(T_run, P0["t"], P0["a"])),
            "tide_T_over_tau8_pred": float(np.interp(T_run, P1["t"], P1["E"]) / np.interp(8.0, P1["tau"], P1["E"])),
            "field_T_over_tau8_pred": float(np.interp(T_run, P1["t"], P1["field"]) / np.interp(8.0, P1["tau"], P1["field"])) if (sg < 0 and prof["q"] != 0.0) else 0.0,
        }
    return {"profiles": profiles, "pair_predictions": preds}


def main() -> None:
    t_start = time.time()
    print("=== Sprint 27 Neutral Gate 1 (S27N-G1) Starting ===", flush=True)

    print("\n[1/6] Running 5D Cartesian SymPy, diffeo invariance & 1PN charged verification...", flush=True)
    sec1 = run_sympy_and_engine_verification()
    print(f"  -> Section 1 passed={sec1['passed']} max_err={sec1['max_error_all_13_diagnostics']:.2e} "
          f"diffeo={sec1['level_observer_diffeo_invariance']['E_level_abs_err']:.2e} "
          f"wrong_em={sec1['wrong_4d_em_trace_err']:.2e} order6={sec1['axial_stencil_6th_order_note_mixed_4th']['measured_order']:.2f} "
          f"({sec1['wall_seconds']:.1f}s)", flush=True)

    print("\n[2/6] Running two-sided gauge shootout (thick, thin, alt-gauge, live 2D, & Probe 54 V2B)...", flush=True)
    sec2, v2b_cache = run_two_sided_gauge_shootout()
    print(f"  -> Section 2 passed={sec2['passed']} v2b_new_p0_h01={sec2['pencil_thick']['V2B_ratio']['pinned_tapered']['p=0.0']['h=0.1']:+.4f} "
          f"live2d_end={sec2['live_2d_fullz']['v2b_pinned_tapered']['ratio_end']:.3e} "
          f"alt_end={sec2['live_2d_fullz']['v2b_altgauge_coarse']['ratio_end']:.3e} "
          f"p54_frozen={sec2['probe54_v2b_one_param_gauge']['rows'][-1]['frozen_tachyon_over_keff']:.4f} "
          f"({sec2['wall_seconds']:.1f}s)", flush=True)

    print("\n[3/6] Running confined Maxwell kernels, floor sensitivity, full-energy light packets & thin-wall bridge...", flush=True)
    sec3 = run_confined_em_kernels_and_light()
    print(f"  -> Section 3 passed={sec3['passed']} pkt_v2b_05={sec3['light_packets_1d']['V2B_ratio']['ell=0.5']['energy_kept_absz_lt_5']:.4f} "
          f"(exact {sec3['light_packets_1d']['V2B_ratio']['ell=0.5']['zero_mode_share_full']:.4f}) "
          f"unconf_Z1={sec3['light_packets_1d']['V2B_unconfined_Z1_T80']['energy_kept_absz_lt_5']:.4f} "
          f"({sec3['wall_seconds']:.1f}s)", flush=True)

    print("\n[4/6] Running 2D warp-peak lumps, per-profile fair-pull FIN, lone T=100, controls, slosh & WEP...", flush=True)
    sec4, profiles = run_lumps_stability_wep_and_controls()
    print(f"  -> Section 4 passed={sec4['passed']} lone_fine_Q={sec4['lone_charged_2d_T100']['fine_h12']['Q_ratio']:.5f} "
          f"flux={sec4['lone_charged_2d_T100']['fine_h12']['flux_ratio']:.5f} "
          f"slosh_v2b={sec4['normal_kick_slosh_T100']['V2B_ratio_kick005']['windows']['t_10_40']['tide8_rel_amp_w']:.3e} "
          f"({sec4['wall_seconds']:.1f}s)", flush=True)

    print("\n[5/6] Running exact pinned Probe 54 V2B companions (EMTail, sextic reversal, self-susc)...", flush=True)
    sec5 = run_v2b_exact_probe54_companions(v2b_cache)
    r_vtx = sec5["nonlinear_sextic_pair_reversal"]["fine_281_280"]["rows"]
    print(f"  -> Section 5 passed={sec5['passed']} I_gam={sec5['em_tail_bounds']['L20_h0.005']['I_gamma']:.6f} "
          f"net(160/200/240)={r_vtx[0]['net_force_at_e5_0004347_over_G4M2d2']:+.4f}/"
          f"{r_vtx[1]['net_force_at_e5_0004347_over_G4M2d2']:+.4f}/"
          f"{r_vtx[2]['net_force_at_e5_0004347_over_G4M2d2']:+.4f} "
          f"dlnH={sec5['self_susceptibility']['fine_281_280']['delta_ln_H_per_lam']:+.4f} "
          f"({sec5['wall_seconds']:.1f}s)", flush=True)

    print("\n[6/6] Freezing zero-fit 3D charged-pair predictions for S27N-G2...", flush=True)
    sec6 = freeze_g2_predictions(profiles)
    for k_t, v_t in sec6["pair_predictions"].items():
        print(f"  {k_t:20s}: e/m={v_t['e_over_m']:.4f} d={v_t['d']:4.1f} f_pred={v_t['f_pred']:+.4f} shift={v_t['shift_T_pred']:+.4f}", flush=True)

    all_passed = bool(sec1["passed"] and sec2["passed"] and sec3["passed"] and sec4["passed"] and sec5["passed"])
    payload = {
        "gate": "S27N-G1",
        "timestamp_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "provenance": {
            "engine_sha256": eng.sha256_file(TIER1_DIR / "s27n_engine.py"),
            "driver_sha256": eng.sha256_file(Path(__file__).resolve()),
        },
        "total_wall_seconds": time.time() - t_start,
        "all_passed": all_passed,
        "G1_1_sympy_and_engine": sec1,
        "G1_2_two_sided_gauge_shootout": sec2,
        "G1_3_confined_em_kernels_and_light": sec3,
        "G1_4_lumps_stability_wep_and_controls": sec4,
        "G1_5_exact_v2b_probe54_companions": sec5,
        "G1_6_frozen_g2_predictions": sec6,
    }
    RESULTS_PATH.parent.mkdir(parents=True, exist_ok=True)
    RESULTS_PATH.write_text(json.dumps(payload, indent=2, allow_nan=False), encoding="utf-8")
    print(f"\n=== S27N-G1 DONE: all_passed={all_passed} wall={payload['total_wall_seconds']:.1f}s saved={RESULTS_PATH} ===", flush=True)
    if not all_passed:
        sys.exit(2)


if __name__ == "__main__":
    main()
