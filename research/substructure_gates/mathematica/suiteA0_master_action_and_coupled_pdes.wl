(* ============================================================================
   Suite A0 (v4, Stage C) -- Single 5D 3-Warp Master Action & Coupled PDEs
   Derives from one executable Jordan-frame 4-sector Lagrangian density
   lMaster4Sector on the full 3-warp diagonal metric
     ds_E^2 = -e^{2 a0(w)} dt^2 + e^{2 aPerp(w)} (dx^2 + dy^2)
            + e^{2 a3(w)} dz^2 + N(w)^2 dw^2
   combining gravity + slab scalar, 5-index F5 = dC4, full nonlinear 5D
   Born-Infeld EM with live radial A0(w), Aw(w), and magnetic B0, and raw 4x4
   curved 5D Dirac matter in Landau gauge A_y = B0 x with exact filled
   guiding-center lowest-Landau-level (LLL) parity-doubled pair (carrying the
   exact filled-ensemble degeneracy 2 rho_Landau = q B0/pi directly into the
   common action and BI Gauss law, pointwise j^z(w) === 0 cancellation, exact
   Aw(w) variation + radial U(1) current conservation d_w J^w === 0, and
   pointwise j^w(w) === 0 on real/normalizable stationary bound states):
     - A00: Simultaneous 4-sector 3-warp Jordan-to-Einstein Weyl transform
            (K(sig), F5 -> q5^2 F^{-5/3}/2, W_gam = Z4 F^{-1/3}, 3-warp
             BI(A0', B0), exact [D_x, D_y] = -i q B0 commutator, LLL
             transverse annihilation, exact guiding-center integral
             int (dk_y/2pi)(L_D[psi1] + L_D[psi2]) = (q B0/pi) lDiracUnit,
             exact pointwise j^z === 0 and real-bound-state j^w === 0,
             exact 3-warp diagonal spin-connection sign + Hermitian
             cancellation, and concrete unified Z4=(1-s^2/sb^2)^2 regularity).
     - A01: Simultaneous variation of one 3-warp lMaster4Sector wrt all 12
            independent fields (N, a0, aPerp, a3, sig, C4, A0, Aw, chiLb,
            chiRb, chiL, chiR), recovering ALL FIVE independent diagonal
            Einstein equations (G^0_0, G^1_1 = G^2_2, G^3_3, G^w_w) including
            the exact electric T^3_3 - T^0_0 = E_w^2/Sqrt[1-E_w^2/b^2] stress
            difference and the exact 2-warp B07 magnetic truncation at
            A0'=0, chi=0; nonlinear 3-warp BI Gauss law with filled-ensemble
            source q(q B0/pi); exact Aw(w) radial-current constraint and
            off-shell radial U(1) Noether conservation; coupled LLL Dirac
            EOMs; exact 4-sector 3-warp radial Bianchi identity; spin-2 TT
            graviton equation; and fixed-Lam5 gauge-invariant scalar breathing
            Sturm-Liouville equation (matching Giovannini PRD 64, 064023, 2001).
   Private context, strict FullSimplify === 0, camelCase identifiers.
   ============================================================================ *)

BeginPackage["umSuiteA0`"];
Begin["`Private`"];

Global`runSuiteA0[] := Module[
  {
    coords5, tC, xC, yC, zC, wC,
    aE, a0W, aPerpW, a3W, aBar, delW, nW, sig, fF, vPot, z4F, yF, c4, aY, a0Phi, aWPhi,
    b0Const, bScale, kap5, q5Const, qEm, mDirac, kY,
    gE, gEInv, gJ, gJInv, sqrtNegGJ, sqrtNegGE, aSum,
    christoffel5, ricci5, rScalar5,
    (* A00 *)
    rJ, lGravScalJ, bdyTerm, kKinExp, uEffPot, lGravScalE, weylGravScalOk,
    perms5, lF5RawJ, f5Routhian, weylF5Ok,
    fMatEmWave, lEmQuadRawJ, lEmQuadTargetE, emWaveEom, phSlOp, weylEmWaveOk,
    fMatBiFull, detBiFullJ, lBiFullRawJ, lBiFullTargetE, weylBiFullOk,
    id2, z2, sigX, sigY, sigZ, gam0, gam1, gam2, gam3, gam5,
    gam5d, eta5Mink, cliff5dOk,
    commDxDyOk, lllTransverseOk, guidingCenterHomogOk, jzCancelOk, jwRealZeroOk, spinConnHermCancelOk,
    chiL, chiR, chiLb, chiRb, tChiL, tChiR, nLllDeg,
    lDiracJ, lDiracChi, diracEqL, diracEqR, stagL, stagR, weylDiracOk,
    z4UnifiedOk, vacEnergyBookOk, a00Ok,
    (* A01 *)
    lMaster4Sector, elNw4, elA04, elAPerp4, elA34, elSig4, elC4, elA0Phi, elAw,
    elChiLb, elChiRb, elChiL, elChiR,
    c4FluxOk, gaussBiOk, uniformChargeObstructionOk, radialCurrentAwOk, diracEom4Ok,
    cov5x5MatterDiagOk, cov5x5OffDiagZeroOk, einstein3Warp5CompOk, electricT33T00Ok,
    mag2WarpTruncOk, bianchi4Ok,
    gTT, epsH, hTT, ricciTT, g12Lin, ttEqOk,
    gaugeScalarOk, giovanniniEquivOk, a01Ok,
    omPh, kPh, mGamSq, phMode
  },

  Global`umSubBanner["SUITE A0: Single 3-Warp 5D Master Action and All 5 Diagonal Einstein PDEs"];

  coords5 = {tC, xC, yC, zC, wC};

  christoffel5[gMat_] := Module[{gInv, n = 5},
    gInv = Simplify[Inverse[gMat]];
    Table[
      Simplify[1/2 Sum[
        gInv[[m, r]] (D[gMat[[r, p]], coords5[[q]]] + D[gMat[[r, q]], coords5[[p]]] - D[gMat[[p, q]], coords5[[r]]]),
        {r, 1, n}
      ]],
      {m, 1, n}, {p, 1, n}, {q, 1, n}
    ]
  ];
  ricci5[gMat_] := Module[{gam, n = 5},
    gam = christoffel5[gMat];
    Table[
      Simplify[Sum[
        D[gam[[m, p, q]], coords5[[m]]] - D[gam[[m, p, m]], coords5[[q]]] +
        Sum[gam[[m, m, r]] gam[[r, p, q]] - gam[[m, q, r]] gam[[r, p, m]], {r, 1, n}],
        {m, 1, n}
      ]],
      {p, 1, n}, {q, 1, n}
    ]
  ];
  rScalar5[gMat_] := Module[{gInv, rT},
    gInv = Simplify[Inverse[gMat]];
    rT = ricci5[gMat];
    Simplify[Sum[gInv[[p, q]] rT[[p, q]], {p, 1, 5}, {q, 1, 5}]]
  ];

  (* ==========================================================================
     A00: Simultaneous 4-Sector 3-Warp Jordan-to-Einstein Transformation
     ========================================================================== *)
  aSum = a0W[wC] + 2 aPerpW[wC] + a3W[wC];
  gE = DiagonalMatrix[{
    -Exp[2 a0W[wC]],
    Exp[2 aPerpW[wC]],
    Exp[2 aPerpW[wC]],
    Exp[2 a3W[wC]],
    nW[wC]^2
  }];
  gEInv = Simplify[Inverse[gE]];
  gJ = Simplify[fF[sig[wC]]^(-2/3) gE];
  gJInv = Simplify[Inverse[gJ]];
  sqrtNegGE = nW[wC] Exp[aSum];
  sqrtNegGJ = PowerExpand[Sqrt[-Det[gJ]]];

  (* Sector 1+2a: Raw 5D 3-warp Jordan gravity + slab scalar through all 125 Christoffels *)
  rJ = rScalar5[gJ];
  lGravScalJ = PowerExpand[Simplify[
    sqrtNegGJ ((1/(6 kap5)) fF[sig[wC]] rJ - (1/2) gJInv[[5, 5]] sig'[wC]^2 - vPot[sig[wC]]),
    Assumptions -> {fF[sig[wC]] > 0, nW[wC] > 0, kap5 > 0}
  ]];
  bdyTerm = (1/(3 kap5)) (Exp[aSum] / nW[wC]) (
    (a0W'[wC] + 2 aPerpW'[wC] + a3W'[wC]) - (4/3) (fF'[sig[wC]]/fF[sig[wC]]) sig'[wC]
  );
  kKinExp = 1/fF[sig[wC]] + (4/(9 kap5)) (fF'[sig[wC]]/fF[sig[wC]])^2;
  uEffPot = vPot[sig[wC]] fF[sig[wC]]^(-5/3);
  lGravScalE = Exp[aSum] (
    (1/(3 kap5 nW[wC])) (aPerpW'[wC]^2 + 2 a0W'[wC] aPerpW'[wC] + 2 aPerpW'[wC] a3W'[wC] + a0W'[wC] a3W'[wC])
    - (1/2) kKinExp sig'[wC]^2 / nW[wC]
    - nW[wC] uEffPot
  );
  weylGravScalOk = Global`umExactZeroQ[
    Together[Expand[lGravScalJ + D[bdyTerm, wC] - lGravScalE]],
    {fF[sig[wC]] > 0, nW[wC] > 0, kap5 > 0}
  ];

  (* Sector 2b: Raw 5-index totally antisymmetric top 5-form F_{MNPQR} = eps_{MNPQR} c4'(w) *)
  perms5 = Permutations[{1, 2, 3, 4, 5}];
  lF5RawJ = Simplify[
    -(1/(2 * 5!)) sqrtNegGJ * Sum[
      (Signature[p] c4'[wC])^2 * Product[gJInv[[p[[k]], p[[k]]]], {k, 1, 5}],
      {p, perms5}
    ],
    Assumptions -> {fF[sig[wC]] > 0, nW[wC] > 0}
  ];
  f5Routhian = Simplify[
    (lF5RawJ - D[lF5RawJ, c4'[wC]] c4'[wC]) /. c4'[wC] -> q5Const nW[wC] Exp[aSum] fF[sig[wC]]^(-5/3),
    Assumptions -> {fF[sig[wC]] > 0, nW[wC] > 0}
  ];
  weylF5Ok = (
    Global`umExactZeroQ[lF5RawJ - (1/2) fF[sig[wC]]^(5/3) Exp[-aSum] c4'[wC]^2 / nW[wC], {fF[sig[wC]] > 0, nW[wC] > 0}]
    && Global`umExactZeroQ[f5Routhian + (1/2) q5Const^2 nW[wC] Exp[aSum] fF[sig[wC]]^(-5/3), {fF[sig[wC]] > 0, nW[wC] > 0}]
  );

  (* Sector 3a: Confined 5D EM wave A_y(t,x,w) on isotropic slice a0 = aPerp = a3 = aBar *)
  fMatEmWave = {
    {0, 0, D[aY[tC, xC, wC], tC], 0, 0},
    {0, 0, D[aY[tC, xC, wC], xC], 0, 0},
    {-D[aY[tC, xC, wC], tC], -D[aY[tC, xC, wC], xC], 0, 0, -D[aY[tC, xC, wC], wC]},
    {0, 0, 0, 0, 0},
    {0, 0, D[aY[tC, xC, wC], wC], 0, 0}
  };
  lEmQuadRawJ = Simplify[
    (-(1/4) sqrtNegGJ z4F[sig[wC]] Sum[
      gJInv[[m, m]] gJInv[[n, n]] fMatEmWave[[m, n]]^2,
      {m, 1, 5}, {n, 1, 5}
    ]) /. {a0W[wC] -> aBar[wC], aPerpW[wC] -> aBar[wC], a3W[wC] -> aBar[wC]},
    Assumptions -> {fF[sig[wC]] > 0, nW[wC] > 0}
  ];
  lEmQuadTargetE = (1/2) z4F[sig[wC]] fF[sig[wC]]^(-1/3) (
    nW[wC] D[aY[tC, xC, wC], tC]^2 - nW[wC] D[aY[tC, xC, wC], xC]^2 - (Exp[2 aBar[wC]] / nW[wC]) D[aY[tC, xC, wC], wC]^2
  );
  emWaveEom = Simplify[
    (-D[D[lEmQuadRawJ, D[aY[tC, xC, wC], tC]], tC]
     - D[D[lEmQuadRawJ, D[aY[tC, xC, wC], xC]], xC]
     - D[D[lEmQuadRawJ, D[aY[tC, xC, wC], wC]], wC]) /. {
      nW[wC] -> 1, nW'[wC] -> 0,
      aY -> (phMode[#3] Exp[-I omPh #1 + I kPh #2] &)
    },
    Assumptions -> {fF[sig[wC]] > 0}
  ];
  phSlOp = Simplify[
    (emWaveEom / Exp[-I omPh tC + I kPh xC]) /. omPh^2 -> kPh^2 + mGamSq,
    Assumptions -> {fF[sig[wC]] > 0}
  ];
  weylEmWaveOk = (
    Global`umExactZeroQ[lEmQuadRawJ - lEmQuadTargetE, {fF[sig[wC]] > 0, nW[wC] > 0}]
    && Global`umExactZeroQ[
      phSlOp - (D[z4F[sig[wC]] fF[sig[wC]]^(-1/3) Exp[2 aBar[wC]] phMode'[wC], wC] + mGamSq z4F[sig[wC]] fF[sig[wC]]^(-1/3) phMode[wC]),
      {fF[sig[wC]] > 0}
    ]
  );

  (* Sector 3b: Full nonlinear 5D Born-Infeld on 3-warp metric with live radial A_0'(w) and magnetic B_z = b0Const *)
  fMatBiFull = {
    {0, 0, 0, 0, -a0Phi'[wC]},
    {0, 0, b0Const, 0, 0},
    {0, -b0Const, 0, 0, 0},
    {0, 0, 0, 0, 0},
    {a0Phi'[wC], 0, 0, 0, 0}
  };
  detBiFullJ = Factor[Simplify[
    Det[IdentityMatrix[5] + gJInv . fMatBiFull / bScale],
    Assumptions -> {fF[sig[wC]] > 0, nW[wC] > 0, bScale > 0}
  ]];
  lBiFullRawJ = Simplify[
    sqrtNegGJ z4F[sig[wC]] bScale^2 (1 - PowerExpand[Sqrt[detBiFullJ]]),
    Assumptions -> {fF[sig[wC]] > 0, nW[wC] > 0, bScale > 0}
  ];
  lBiFullTargetE = nW[wC] Exp[aSum] z4F[sig[wC]] fF[sig[wC]]^(-5/3) bScale^2 (
    1 - Sqrt[1 - fF[sig[wC]]^(4/3) Exp[-2 a0W[wC]] a0Phi'[wC]^2 / (nW[wC]^2 bScale^2)] *
        Sqrt[1 + fF[sig[wC]]^(4/3) Exp[-4 aPerpW[wC]] b0Const^2 / bScale^2]
  );
  weylBiFullOk = (
    Global`umExactZeroQ[
      Together[
        detBiFullJ - (1 - fF[sig[wC]]^(4/3) Exp[-2 a0W[wC]] a0Phi'[wC]^2 / (nW[wC]^2 bScale^2)) *
                     (1 + fF[sig[wC]]^(4/3) Exp[-4 aPerpW[wC]] b0Const^2 / bScale^2)
      ],
      {fF[sig[wC]] > 0, nW[wC] > 0, bScale > 0}
    ]
    && Global`umExactZeroQ[
      Together[PowerExpand[lBiFullRawJ - lBiFullTargetE]],
      {fF[sig[wC]] > 0, nW[wC] > 0, bScale > 0, a0W[wC] \[Element] Reals, aPerpW[wC] \[Element] Reals, a3W[wC] \[Element] Reals}
    ]
  );

  (* Sector 4: Raw 4x4 curved-space 5D Dirac with Landau-gauge A_y = b0Const x, live A_0(w),
     3-warp vierbein, filled guiding-center LLL ensemble (homogeneous density q B0/(2 pi)),
     and vectorlike (+/-Y_f) doublet canceling local longitudinal current j^z(w) === 0 pointwise *)
  sigX = {{0, 1}, {1, 0}}; sigY = {{0, -I}, {I, 0}}; sigZ = {{1, 0}, {0, -1}};
  id2 = IdentityMatrix[2]; z2 = ConstantArray[0, {2, 2}];
  gam0 = ArrayFlatten[{{id2, z2}, {z2, -id2}}];
  gam1 = ArrayFlatten[{{z2, sigX}, {-sigX, z2}}];
  gam2 = ArrayFlatten[{{z2, sigY}, {-sigY, z2}}];
  gam3 = ArrayFlatten[{{z2, sigZ}, {-sigZ, z2}}];
  gam5 = Simplify[I gam0 . gam1 . gam2 . gam3];
  gam5d = {gam0, gam1, gam2, gam3, -I gam5};
  eta5Mink = DiagonalMatrix[{-1, 1, 1, 1, 1}];
  cliff5dOk = And @@ Flatten[Table[
    Global`umExactZeroQ[gam5d[[m]] . gam5d[[n]] + gam5d[[n]] . gam5d[[m]] + 2 eta5Mink[[m, n]] IdentityMatrix[4]],
    {m, 1, 5}, {n, 1, 5}
  ]];

  Module[{psiGen, dXOp, dYOp, commVal, gLllNorm, gLllConj, uL, uR,
          psi1, psi1Bar, psi2, psi2Bar, eJ0, eJ1, eJ2, eJ3, eJw, pScale,
          dPerp1, dPerp2, rhoLandau, jz1, jz2, j01, j02, diracRawDoublet,
          eVec3, omMats, gamUp, spinSum, spinHerm},
    dXOp[f_] := D[f, xC];
    dYOp[f_] := D[f, yC] - I qEm b0Const xC f;
    commVal = Simplify[dXOp[dYOp[psiGen[xC, yC]]] - dYOp[dXOp[psiGen[xC, yC]]]];
    commDxDyOk = Global`umExactZeroQ[commVal + I qEm b0Const psiGen[xC, yC]];

    (* Normalized LLL transverse mode: int dx |g_LLL|^2 = 1; filled guiding-center average over kY
       yields exact x-independent Landau degeneracy density q B0 / (2 pi) *)
    gLllNorm = (qEm b0Const / Pi)^(1/4) Exp[I kY yC] Exp[-(qEm b0Const / 2) (xC - kY / (qEm b0Const))^2];
    gLllConj = Refine[
      Conjugate[gLllNorm],
      Assumptions -> {qEm > 0, b0Const > 0, kY \[Element] Reals, xC \[Element] Reals, yC \[Element] Reals}
    ];
    rhoLandau = Integrate[
      (1 / (2 Pi)) Simplify[gLllConj gLllNorm, Assumptions -> {qEm > 0, b0Const > 0, kY \[Element] Reals, xC \[Element] Reals, yC \[Element] Reals}],
      {kY, -Infinity, Infinity},
      Assumptions -> {qEm > 0, b0Const > 0, xC \[Element] Reals}
    ];
    guidingCenterHomogOk = Global`umExactZeroQ[rhoLandau - qEm b0Const / (2 Pi), {qEm > 0, b0Const > 0}];

    (* Parity-doubled 5D Clifford pair (Gamma^4_(+) = -I gam5 for psi1 and Gamma^4_(-) = +I gam5 for psi2):
       both satisfy {Gamma^M, Gamma^N} = -2 eta^{MN}, carry identical charge +q and identical spin-up LLL
       Gaussian annihilation, add identically in j^0, w-kinetic, and Yukawa densities, and cancel the
       longitudinal chiral magnetic current j^z_1(w) + j^z_2(w) === 0 pointwise at every w. *)
    uL = {1, 0, -1, 0} / Sqrt[2];
    uR = {1, 0, 1, 0} / Sqrt[2];
    pScale = fF[sig[wC]]^(2/3) Exp[-aSum / 2];
    psi1 = gLllNorm pScale (chiL[wC] uL + chiR[wC] uR);
    psi1Bar = gLllConj pScale (chiLb[wC] uL + chiRb[wC] uR) . gam0;
    psi2 = gLllNorm pScale (chiR[wC] uL + chiL[wC] uR);
    psi2Bar = gLllConj pScale (chiRb[wC] uL + chiLb[wC] uR) . gam0;

    eJ0 = fF[sig[wC]]^(1/3) Exp[-a0W[wC]];
    eJ1 = fF[sig[wC]]^(1/3) Exp[-aPerpW[wC]];
    eJ2 = eJ1;
    eJ3 = fF[sig[wC]]^(1/3) Exp[-a3W[wC]];
    eJw = fF[sig[wC]]^(1/3) / nW[wC];

    dPerp1 = Simplify[eJ1 gam1 . dXOp[psi1] + eJ2 gam2 . dYOp[psi1]];
    dPerp2 = Simplify[eJ1 gam1 . dXOp[psi2] + eJ2 gam2 . dYOp[psi2]];
    lllTransverseOk = (
      Global`umExactZeroQ[dPerp1, {qEm > 0, b0Const > 0, fF[sig[wC]] > 0}]
      && Global`umExactZeroQ[dPerp2, {qEm > 0, b0Const > 0, fF[sig[wC]] > 0}]
    );

    (* Verify local longitudinal current j^z_1 + j^z_2 === 0, additive charge density j^0_1 = j^0_2,
       and radial current j^w_1 + j^w_2 = -2 I |g_LLL|^2 p^2 eJw (chiLb chiR - chiRb chiL) which
       vanishes identically pointwise on the real stationary bound-state submanifold chiLb = chiL, chiRb = chiR *)
    jz1 = Simplify[eJ3 (psi1Bar . gam3 . psi1)];
    jz2 = Simplify[eJ3 (psi2Bar . gam3 . psi2)];
    j01 = Simplify[eJ0 (psi1Bar . gam0 . psi1)];
    j02 = Simplify[eJ0 (psi2Bar . gam0 . psi2)];
    jzCancelOk = (
      Global`umExactZeroQ[jz1 + jz2, {qEm > 0, b0Const > 0, fF[sig[wC]] > 0}]
      && Global`umExactZeroQ[j01 - j02, {qEm > 0, b0Const > 0, fF[sig[wC]] > 0}]
    );
    Module[{jw1, jw2, jwSum},
      jw1 = Simplify[sqrtNegGJ eJw (psi1Bar . gam5d[[5]] . psi1)];
      jw2 = Simplify[sqrtNegGJ eJw (psi2Bar . (-gam5d[[5]]) . psi2)];
      jwSum = Simplify[jw1 + jw2, Assumptions -> {qEm > 0, b0Const > 0, fF[sig[wC]] > 0, nW[wC] > 0}];
      jwRealZeroOk = (
        Global`umExactZeroQ[
          jwSum - (-2 I gLllConj gLllNorm (chiLb[wC] chiR[wC] - chiRb[wC] chiL[wC])),
          {qEm > 0, b0Const > 0, fF[sig[wC]] > 0, nW[wC] > 0}
        ]
        && Global`umExactZeroQ[jwSum /. {chiLb[wC] -> chiL[wC], chiRb[wC] -> chiR[wC]}]
      );
    ];

    (* Exact 3-warp diagonal curved spin connection Omega_a = -(1/4) omega_{a bc} gam^{bc} for D = d + Omega
       under {gam^a, gam^b} = -2 eta^{ab}, where gam5d = {gam0, gam1, gam2, gam3, -I gam5} has upper indices
       and Cartan torsion-free equation de^a + omega^a_b ^ e^b = 0 yields c_a = (E_a'/E_a)/E_w.
       Verify BOTH the exact covariant-divergence sign Gamma^a Omega_a = +(1/2) (sum c_a) Gamma^4
       AND exact Hermitian cancellation (I gam0 . Gamma^a Omega_a) + (I gam0 . Gamma^a Omega_a)^dag === 0. *)
    eVec3 = {
      fF[sig[wC]]^(-1/3) Exp[a0W[wC]],
      fF[sig[wC]]^(-1/3) Exp[aPerpW[wC]],
      fF[sig[wC]]^(-1/3) Exp[aPerpW[wC]],
      fF[sig[wC]]^(-1/3) Exp[a3W[wC]],
      fF[sig[wC]]^(-1/3) nW[wC]
    };
    Module[{realAssSpin, cSpin, mSpin, matHermOk, coeffRealOk, signDivOk},
      realAssSpin = {
        fF[sig[wC]] > 0, nW[wC] > 0,
        fF'[sig[wC]] \[Element] Reals, sig'[wC] \[Element] Reals,
        a0W[wC] \[Element] Reals, aPerpW[wC] \[Element] Reals, a3W[wC] \[Element] Reals,
        a0W'[wC] \[Element] Reals, aPerpW'[wC] \[Element] Reals, a3W'[wC] \[Element] Reals
      };
      cSpin = Table[
        Simplify[D[eVec3[[a]], wC] / (eVec3[[a]] eVec3[[5]]), Assumptions -> {fF[sig[wC]] > 0, nW[wC] > 0}],
        {a, 1, 4}
      ];
      mSpin = Table[
        Simplify[-(1/4) eta5Mink[[a, a]] (gam5d[[a]] . (gam5d[[a]] . gam5d[[5]] - gam5d[[5]] . gam5d[[a]]))],
        {a, 1, 4}
      ];
      omMats = Table[
        -(1/4) cSpin[[a]] (eta5Mink[[a, a]] (gam5d[[a]] . gam5d[[5]] - gam5d[[5]] . gam5d[[a]])),
        {a, 1, 4}
      ];
      spinSum = Simplify[Sum[gam5d[[a]] . omMats[[a]], {a, 1, 4}]];
      signDivOk = Global`umExactZeroQ[spinSum - (1/2) Total[cSpin] gam5d[[5]], realAssSpin];
      matHermOk = And @@ Table[
        Global`umExactZeroQ[(I gam0 . mSpin[[a]]) + ConjugateTranspose[I gam0 . mSpin[[a]]]],
        {a, 1, 4}
      ];
      coeffRealOk = And @@ Table[
        Global`umExactZeroQ[Refine[Im[cSpin[[a]]], Assumptions -> realAssSpin], realAssSpin],
        {a, 1, 4}
      ];
      spinHerm = Simplify[spinSum - Sum[cSpin[[a]] mSpin[[a]], {a, 1, 4}]];
      spinConnHermCancelOk = signDivOk && matHermOk && coeffRealOk && Global`umExactZeroQ[spinHerm];
    ];

    (* Exact filled-guiding-center integral int (dk_y / 2pi) (L_D[psi1] + L_D[psi2]) of the raw 4x4
       curved-space 5D Dirac density with live A_0(w), live A_w(w) via D_w = d_w - i q A_w, and B_0:
       integrating over k_y directly produces the homogeneous filled-ensemble Landau degeneracy
       nLllDeg = 2 * (q B0 / (2 pi)) = q B0 / pi with NO Gaussian division and NO species averaging. *)
    nLllDeg = qEm b0Const / Pi;
    Module[{diracSingleMode, dW1, dW1Bar, dW2, dW2Bar},
      dW1 = D[psi1, wC] - I qEm aWPhi[wC] psi1;
      dW1Bar = D[psi1Bar, wC] + I qEm aWPhi[wC] psi1Bar;
      dW2 = D[psi2, wC] - I qEm aWPhi[wC] psi2;
      dW2Bar = D[psi2Bar, wC] + I qEm aWPhi[wC] psi2Bar;
      diracSingleMode = PowerExpand[Simplify[
        sqrtNegGJ (
          eJ0 (mDirac + qEm a0Phi[wC]) (psi1Bar . gam0 . psi1 + psi2Bar . gam0 . psi2)
          + (I/2) eJw (
              psi1Bar . gam5d[[5]] . dW1 - dW1Bar . gam5d[[5]] . psi1
              - (psi2Bar . gam5d[[5]] . dW2 - dW2Bar . gam5d[[5]] . psi2)
            )
          + I (psi1Bar . dPerp1 + psi2Bar . dPerp2)
          - yF[sig[wC]] (psi1Bar . psi1 + psi2Bar . psi2)
        ),
        Assumptions -> {fF[sig[wC]] > 0, nW[wC] > 0, qEm > 0, b0Const > 0, kY \[Element] Reals, xC \[Element] Reals, yC \[Element] Reals}
      ]];
      diracRawDoublet = Integrate[
        (1 / (2 Pi)) diracSingleMode,
        {kY, -Infinity, Infinity},
        Assumptions -> {fF[sig[wC]] > 0, nW[wC] > 0, qEm > 0, b0Const > 0, xC \[Element] Reals}
      ];
    ];
    lDiracJ = diracRawDoublet;
  ];

  lDiracChi = nLllDeg (
    nW[wC] Exp[-a0W[wC]] (mDirac + qEm a0Phi[wC]) (chiLb[wC] chiL[wC] + chiRb[wC] chiR[wC])
    + (1/2) ((chiLb[wC] chiR'[wC] - chiLb'[wC] chiR[wC]) - (chiRb[wC] chiL'[wC] - chiRb'[wC] chiL[wC]))
    - I qEm aWPhi[wC] (chiLb[wC] chiR[wC] - chiRb[wC] chiL[wC])
    - nW[wC] fF[sig[wC]]^(-1/3) yF[sig[wC]] (chiLb[wC] chiR[wC] + chiRb[wC] chiL[wC])
  );
  diracEqL = Simplify[
    ((D[lDiracChi, chiRb[wC]] - D[D[lDiracChi, chiRb'[wC]], wC]) /. {
      nW[wC] -> 1, nW'[wC] -> 0, a0W[wC] -> aBar[wC], a0Phi[wC] -> 0, aWPhi[wC] -> 0,
      chiL -> (Exp[aBar[#]/2] tChiL[#] &),
      chiR -> (Exp[aBar[#]/2] tChiR[#] &)
    }) Exp[aBar[wC]/2] / nLllDeg,
    Assumptions -> {fF[sig[wC]] > 0, qEm > 0, b0Const > 0}
  ];
  diracEqR = Simplify[
    ((D[lDiracChi, chiLb[wC]] - D[D[lDiracChi, chiLb'[wC]], wC]) /. {
      nW[wC] -> 1, nW'[wC] -> 0, a0W[wC] -> aBar[wC], a0Phi[wC] -> 0, aWPhi[wC] -> 0,
      chiL -> (Exp[aBar[#]/2] tChiL[#] &),
      chiR -> (Exp[aBar[#]/2] tChiR[#] &)
    }) Exp[aBar[wC]/2] / nLllDeg,
    Assumptions -> {fF[sig[wC]] > 0, qEm > 0, b0Const > 0}
  ];
  stagL = mDirac tChiR[wC] - Exp[aBar[wC]/2] (D[Exp[aBar[wC]/2] tChiL[wC], wC] + fF[sig[wC]]^(-1/3) yF[sig[wC]] Exp[aBar[wC]/2] tChiL[wC]);
  stagR = mDirac tChiL[wC] - Exp[aBar[wC]/2] (-D[Exp[aBar[wC]/2] tChiR[wC], wC] + fF[sig[wC]]^(-1/3) yF[sig[wC]] Exp[aBar[wC]/2] tChiR[wC]);
  weylDiracOk = (
    cliff5dOk && commDxDyOk && lllTransverseOk && guidingCenterHomogOk && jzCancelOk && jwRealZeroOk && spinConnHermCancelOk
    && Global`umExactZeroQ[Together[lDiracJ - lDiracChi], {fF[sig[wC]] > 0, nW[wC] > 0, qEm > 0, b0Const > 0}]
    && Global`umExactZeroQ[diracEqL - stagL, {fF[sig[wC]] > 0}]
    && Global`umExactZeroQ[diracEqR - stagR, {fF[sig[wC]] > 0}]
  );

  (* Concrete specialization of smooth Z4(s) = (1 - s^2/sb^2)^2 directly inside lBiFullTargetE *)
  Module[{sU, sbU, z4Uni, biSpec, dBiSpecDs},
    z4Uni[s_] := (1 - s^2 / sbU^2)^2;
    biSpec = lBiFullTargetE /. {z4F -> z4Uni, sig[wC] -> sU};
    dBiSpecDs = D[biSpec, sU];
    z4UnifiedOk = (
      Global`umExactZeroQ[z4Uni[sbU], sbU > 0]
      && Global`umExactZeroQ[D[z4Uni[sU], sU] /. sU -> sbU, sbU > 0]
      && Global`umExactZeroQ[(D[z4Uni[sU], {sU, 2}] /. sU -> sbU) - 8/sbU^2, sbU > 0]
      && Global`umExactZeroQ[biSpec /. sU -> sbU, {sbU > 0, fF[sbU] > 0, nW[wC] > 0, bScale > 0}]
      && Global`umExactZeroQ[dBiSpecDs /. sU -> sbU, {sbU > 0, fF[sbU] > 0, nW[wC] > 0, bScale > 0}]
    );
  ];

  (* Explicit vacuum-energy action bookkeeping directly in lGravScalE + f5Routhian (distinct from Weinberg CC, see E01):
     Substituting V_J(sig) = V_CW(sig) + epsLift (1 - sig^2/sb^2)^2 + lamJ directly into the Weyl-transformed
     scalar + fixed-flux 5-form potential yields U_E^{tot}(sig) = (V_J + q5^2/2) F^{-5/3}
     with exterior vacuum constant U_E^{tot}(sb) = lamJ + q5^2/2 = Lam5 (negative AdS5 bulk requires Lam5 < 0). *)
  Module[{vCwAbs, epsLift, lamJ, lam5Book, sbU, lPotBook, uEtotBook, uEtotExt},
    lPotBook = Simplify[
      ((lGravScalE + f5Routhian) /. {a0W'[wC] -> 0, aPerpW'[wC] -> 0, a3W'[wC] -> 0, sig'[wC] -> 0, nW[wC] -> 1,
        vPot -> Function[s, vCwAbs[s] + epsLift (1 - s^2 / sbU^2)^2 + lamJ]}) / (-Exp[aSum]),
      Assumptions -> {fF[sig[wC]] > 0, sbU > 0}
    ];
    uEtotBook = ((vCwAbs[sig[wC]] + epsLift (1 - sig[wC]^2 / sbU^2)^2 + lamJ) + (1/2) q5Const^2) fF[sig[wC]]^(-5/3);
    uEtotExt = (lPotBook /. sig[wC] -> sbU) /. {vCwAbs[sbU] -> 0, fF[sbU] -> 1};
    vacEnergyBookOk = (
      Global`umExactZeroQ[lPotBook - uEtotBook, {fF[sig[wC]] > 0, sbU > 0}]
      && Global`umExactZeroQ[uEtotExt - (lamJ + (1/2) q5Const^2), {sbU > 0}]
      && Global`umExactZeroQ[(uEtotExt /. lamJ -> lam5Book - (1/2) q5Const^2) - lam5Book, {sbU > 0}]
    );
  ];

  a00Ok = weylGravScalOk && weylF5Ok && weylEmWaveOk && weylBiFullOk && weylDiracOk && z4UnifiedOk && vacEnergyBookOk;
  Global`umRecordTheorem[
    "A00", "SuiteA0",
    "Simultaneous 4-sector 3-warp 5D Weyl transform (gravity+scalar, F5, 3-warp BI, filled LLL doublet, V_J+q5^2/2=Lam5 bookkeeping)",
    a00Ok,
    "3-warp K(sig), int dk_y/(2pi)=qB0/pi, D_perp psi=0, jz=0, jw_real=0, spin-conn=+c*G4/2 & herm=0, Z4(sb)=0, U_E(sb)=LamJ+q5^2/2",
    "Single 3-warp Jordan-frame action transformed simultaneously across all 4 sectors with explicit V_J = V_CW + eps Z4 + LamJ bookkeeping"
  ];

  (* ==========================================================================
     A01: Simultaneous 4-Sector 3-Warp Variational System of ONE lMaster4Sector
          Varied wrt All 12 Fields (N, a0, aPerp, a3, sig, C4, A0, Aw, chiLb,
          chiRb, chiL, chiR), Recovering ALL FIVE Independent Diagonal Einstein
          Equations (G^0_0, G^1_1 = G^2_2, G^3_3, G^w_w), Filled-Ensemble BI
          Gauss Law, Exact Aw(w) Radial-Current Constraint + U(1) Conservation,
          Coupled LLL Dirac EOMs, Exact 4-Sector 3-Warp Radial Bianchi Identity,
          Spin-2 TT, and Fixed-Lam5 Gauge-Invariant Scalar SL (Giovannini 2001).
     ========================================================================== *)
  lMaster4Sector = lGravScalE + lF5RawJ + lBiFullTargetE + lDiracChi;

  Module[{ass4 = {fF[sig[wC]] > 0, bScale > 0, kap5 > 0, qEm > 0, b0Const > 0,
                  a0W[wC] \[Element] Reals, aPerpW[wC] \[Element] Reals, a3W[wC] \[Element] Reals,
                  q5Const \[Element] Reals, a0Phi'[wC] \[Element] Reals, aWPhi[wC] \[Element] Reals},
          c4PrimeOnShell = q5Const Exp[aSum] fF[sig[wC]]^(-5/3),
          dRadE, dRadB, dPiA0, elA0Target, u1RadNoether,
          l4Matter, twwMat, t00Mat, t11Mat, t33Mat,
          gAn3, rAn3, gAn3Inv, rAn3Sc, g00An, g11An, g22An, g33An, gwwAn,
          e00Diff, e11Diff, e33Diff, ewwDiff,
          t33MinusT00FlatE, g33MinusG00FlatCheck,
          sub2Warp, pShiftBi2W, shear2WCheck, t33T00MagOnlyCheck,
          bianchi4Raw, l4EomCombo, bianchi4Diff},

    (* Vary ONE 3-warp lMaster4Sector wrt all 12 fields: nW, a0W, aPerpW, a3W, sig, c4, a0Phi, aWPhi, chiLb, chiRb, chiL, chiR *)
    elNw4 = Simplify[(D[lMaster4Sector, nW[wC]] /. {nW[wC] -> 1, nW'[wC] -> 0}) / Exp[aSum], Assumptions -> ass4];
    elA04 = Simplify[((D[lMaster4Sector, a0W[wC]] - D[D[lMaster4Sector, a0W'[wC]], wC]) /. {nW[wC] -> 1, nW'[wC] -> 0}) / Exp[aSum], Assumptions -> ass4];
    elAPerp4 = Simplify[((D[lMaster4Sector, aPerpW[wC]] - D[D[lMaster4Sector, aPerpW'[wC]], wC]) /. {nW[wC] -> 1, nW'[wC] -> 0}) / Exp[aSum], Assumptions -> ass4];
    elA34 = Simplify[((D[lMaster4Sector, a3W[wC]] - D[D[lMaster4Sector, a3W'[wC]], wC]) /. {nW[wC] -> 1, nW'[wC] -> 0}) / Exp[aSum], Assumptions -> ass4];
    elSig4 = Simplify[((D[lMaster4Sector, sig[wC]] - D[D[lMaster4Sector, sig'[wC]], wC]) /. {nW[wC] -> 1, nW'[wC] -> 0}) / Exp[aSum], Assumptions -> ass4];
    elC4 = Simplify[D[D[lMaster4Sector, c4'[wC]], wC] /. {nW[wC] -> 1, nW'[wC] -> 0}, Assumptions -> ass4];
    elA0Phi = Simplify[(D[lMaster4Sector, a0Phi[wC]] - D[D[lMaster4Sector, a0Phi'[wC]], wC]) /. {nW[wC] -> 1, nW'[wC] -> 0}, Assumptions -> ass4];
    elAw = Simplify[(D[lMaster4Sector, aWPhi[wC]] - D[D[lMaster4Sector, aWPhi'[wC]], wC]) /. {nW[wC] -> 1, nW'[wC] -> 0}, Assumptions -> ass4];
    elChiLb = Simplify[(D[lMaster4Sector, chiLb[wC]] - D[D[lMaster4Sector, chiLb'[wC]], wC]) /. {nW[wC] -> 1, nW'[wC] -> 0}, Assumptions -> ass4];
    elChiRb = Simplify[(D[lMaster4Sector, chiRb[wC]] - D[D[lMaster4Sector, chiRb'[wC]], wC]) /. {nW[wC] -> 1, nW'[wC] -> 0}, Assumptions -> ass4];
    elChiL = Simplify[(D[lMaster4Sector, chiL[wC]] - D[D[lMaster4Sector, chiL'[wC]], wC]) /. {nW[wC] -> 1, nW'[wC] -> 0}, Assumptions -> ass4];
    elChiR = Simplify[(D[lMaster4Sector, chiR[wC]] - D[D[lMaster4Sector, chiR'[wC]], wC]) /. {nW[wC] -> 1, nW'[wC] -> 0}, Assumptions -> ass4];

    (* 1. Top 5-form C4 flux conservation *)
    c4FluxOk = Global`umExactZeroQ[
      elC4 /. {c4''[wC] -> D[c4PrimeOnShell, wC], c4'[wC] -> c4PrimeOnShell},
      ass4
    ];

    (* 2. Nonlinear 3-warp 5D Born-Infeld Gauss law with filled-ensemble Landau density 2 rho_Landau = q B0 / pi *)
    dRadE = Sqrt[1 - fF[sig[wC]]^(4/3) Exp[-2 a0W[wC]] a0Phi'[wC]^2 / bScale^2];
    dRadB = Sqrt[1 + fF[sig[wC]]^(4/3) Exp[-4 aPerpW[wC]] b0Const^2 / bScale^2];
    dPiA0 = z4F[sig[wC]] fF[sig[wC]]^(-1/3) Exp[-a0W[wC] + 2 aPerpW[wC] + a3W[wC]] a0Phi'[wC] (dRadB / dRadE);
    elA0Target = qEm nLllDeg Exp[-a0W[wC]] (chiLb[wC] chiL[wC] + chiRb[wC] chiR[wC]) - D[dPiA0, wC];
    gaussBiOk = Global`umExactZeroQ[Together[elA0Phi - elA0Target], ass4];

    (* 2a. Exact uniform occupied LLL sheet charge-flux obstruction:
           Integrating elA0Target = 0 yields Pi(+inf) - Pi(-inf) = (q^2 B0 / pi) int e^{-a0} (|chiL|^2 + |chiR|^2) dw > 0
           for any nonempty uniform B0 > 0 state (despite j^z === 0 and j^w = 0).
           Exact BI energy-displacement identity from lBiFullTargetE:
             X (rho_BI + Z4 b^2 F^{-5/3}) = b F^{-2/3} Pi / V3,
           with V3 = e^{2 aPerp + a3} and X = F^{2/3} e^{-a0} A0' / b.
           On the real BI branch |X| <= 1, nonzero limiting Pi forces rho_BI -> Infinity as V3 -> 0, F -> 1, Z4 -> 0,
           so charged solutions require charge neutrality, boundary physics, or 3D localization (lateral flux). *)
    Module[{v3Vol, xBi, baseBi, lBiN1, rhoBiLocal, gaussJumpSignOk, biEnergyFluxId},
      v3Vol = Exp[2 aPerpW[wC] + a3W[wC]];
      xBi = fF[sig[wC]]^(2/3) Exp[-a0W[wC]] a0Phi'[wC] / bScale;
      baseBi = z4F[sig[wC]] bScale^2 fF[sig[wC]]^(-5/3);
      lBiN1 = lBiFullTargetE /. {nW[wC] -> 1};
      rhoBiLocal = Simplify[-(D[lBiN1, a0W[wC]]) / Exp[aSum], Assumptions -> ass4];
      biEnergyFluxId = Together[xBi (rhoBiLocal + baseBi) - bScale fF[sig[wC]]^(-2/3) dPiA0 / v3Vol];
      gaussJumpSignOk = Global`umExactZeroQ[
        (elA0Target + D[dPiA0, wC]) - (qEm^2 b0Const / Pi) Exp[-a0W[wC]] (chiLb[wC] chiL[wC] + chiRb[wC] chiR[wC]),
        ass4
      ];
      uniformChargeObstructionOk = gaussJumpSignOk && Global`umExactZeroQ[biEnergyFluxId, ass4];
    ];

    (* 2b. Exact radial Aw(w) Maxwell constraint + off-shell U(1) radial current conservation d_w J^w = 0:
           Since A_w(w) drops identically out of F_{MN}, dL/dA_w = -I q nLllDeg (chiLb chiR - chiRb chiL) = 0.
           Off-shell U(1) Noether identity proves d_w(elAw) = 0 on shell, so any normalizable bound state
           (chi_{L,R}(+-inf) = 0) or real stationary preparation (chiLb = chiL, chiRb = chiR) satisfies elAw === 0. *)
    u1RadNoether = Together[D[elAw, wC] - I qEm (chiL[wC] elChiL + chiR[wC] elChiR - chiLb[wC] elChiLb - chiRb[wC] elChiRb)];
    radialCurrentAwOk = (
      Global`umExactZeroQ[Together[elAw - (-I qEm nLllDeg (chiLb[wC] chiR[wC] - chiRb[wC] chiL[wC]))], ass4]
      && Global`umExactZeroQ[u1RadNoether, ass4]
      && Global`umExactZeroQ[elAw /. {chiLb[wC] -> chiL[wC], chiRb[wC] -> chiR[wC]}]
    );

    (* 3. Coupled 3-warp LLL Dirac equations with live electrostatic A_0(w) and radial gauge A_w(w) *)
    diracEom4Ok = (
      Global`umExactZeroQ[
        Together[elChiRb - nLllDeg (Exp[-a0W[wC]] (mDirac + qEm a0Phi[wC]) chiR[wC] - (chiL'[wC] - I qEm aWPhi[wC] chiL[wC]) - fF[sig[wC]]^(-1/3) yF[sig[wC]] chiL[wC])],
        ass4
      ]
      && Global`umExactZeroQ[
        Together[elChiLb - nLllDeg (Exp[-a0W[wC]] (mDirac + qEm a0Phi[wC]) chiL[wC] + (chiR'[wC] - I qEm aWPhi[wC] chiR[wC]) - fF[sig[wC]]^(-1/3) yF[sig[wC]] chiR[wC])],
        ass4
      ]
    );

    (* 4. All FIVE independent diagonal Einstein equations from raw 3-warp 5D Christoffels vs lMaster4Sector *)
    gAn3 = gE /. {nW[wC] -> 1};
    rAn3 = ricci5[gAn3];
    gAn3Inv = Simplify[Inverse[gAn3]];
    rAn3Sc = Simplify[Sum[gAn3Inv[[p, p]] rAn3[[p, p]], {p, 1, 5}]];
    g00An = Simplify[gAn3Inv[[1, 1]] rAn3[[1, 1]] - (1/2) rAn3Sc];
    g11An = Simplify[gAn3Inv[[2, 2]] rAn3[[2, 2]] - (1/2) rAn3Sc];
    g22An = Simplify[gAn3Inv[[3, 3]] rAn3[[3, 3]] - (1/2) rAn3Sc];
    g33An = Simplify[gAn3Inv[[4, 4]] rAn3[[4, 4]] - (1/2) rAn3Sc];
    gwwAn = Simplify[gAn3Inv[[5, 5]] rAn3[[5, 5]] - (1/2) rAn3Sc];

    l4Matter = lMaster4Sector - Exp[aSum] (1/(3 kap5 nW[wC])) (
      aPerpW'[wC]^2 + 2 a0W'[wC] aPerpW'[wC] + 2 aPerpW'[wC] a3W'[wC] + a0W'[wC] a3W'[wC]
    );
    (* Exact independent Hilbert stress components T^w_w, T^0_0, T^1_1 = T^2_2, T^3_3 *)
    twwMat = Simplify[(D[l4Matter, nW[wC]] /. {nW[wC] -> 1, nW'[wC] -> 0}) / Exp[aSum], Assumptions -> ass4];
    t00Mat = Simplify[(D[l4Matter, a0W[wC]] /. {nW[wC] -> 1, nW'[wC] -> 0}) / Exp[aSum], Assumptions -> ass4];
    t11Mat = Simplify[(1/2) (D[l4Matter, aPerpW[wC]] /. {nW[wC] -> 1, nW'[wC] -> 0}) / Exp[aSum], Assumptions -> ass4];
    t33Mat = Simplify[(D[l4Matter, a3W[wC]] /. {nW[wC] -> 1, nW'[wC] -> 0}) / Exp[aSum], Assumptions -> ass4];

    ewwDiff = Together[(-3 kap5 elNw4) - (gwwAn - 3 kap5 twwMat)];
    e00Diff = Together[(-3 kap5 elA04) - (g00An - 3 kap5 t00Mat)];
    e11Diff = Together[(-(3 kap5 / 2) elAPerp4) - (g11An - 3 kap5 t11Mat)];
    e33Diff = Together[(-3 kap5 elA34) - (g33An - 3 kap5 t33Mat)];

    (* 4b. Independent unreduced 5x5 covariant metric / vierbein variation of all 4 matter sectors
           across ALL 15 symmetric components (5 diagonal + 10 off-diagonal):
           Avoids reusing reduced derivatives of l4Matter by varying g_E^{MN} + eps S^{(PQ)}
           directly in the unreduced 5x5 scalar, F5, Born-Infeld determinant, and curved 4x4 Dirac
           vierbein Lagrangians (holding raw spinors psi1, psi2 fixed; torsion-free spin-connection
           variation drops identically by antisymmetry of Gamma^[a b c]). *)
    Module[{epsM, symBasis, eDiag0, eInvDiag0, etaDiag = {-1, 1, 1, 1, 1},
            dSig5 = {0, 0, 0, 0, sig'[wC]},
            gEinOffZeroOk, tBosCov, tDirCov,
            uL5, uR5, gLll5, gLll5c, pScale5, psi1C, psi1Bc, psi2C, psi2Bc,
            gam5dM, dPsi1C, dPsi1Bc, dPsi2C, dPsi2Bc,
            diracEomRules, diagChecksCov, offDiagChecksCov, pI, qI},
      symBasis[p_, q_] := Table[
        If[m == p && n == q, 1/2, 0] + If[m == q && n == p, 1/2, 0],
        {m, 1, 5}, {n, 1, 5}
      ];
      eDiag0 = {Exp[a0W[wC]], Exp[aPerpW[wC]], Exp[aPerpW[wC]], Exp[a3W[wC]], 1};
      eInvDiag0 = 1 / eDiag0;

      (* Check all 10 off-diagonal components of the 5x5 Einstein tensor G^M_N vanish identically *)
      gEinOffZeroOk = And @@ Flatten[Table[
        Global`umExactZeroQ[gAn3Inv[[pI, pI]] rAn3[[pI, qI]]],
        {pI, 1, 5}, {qI, pI + 1, 5}
      ]];

      (* Bosonic sectors (scalar + F5 + 5x5 Born-Infeld) varied directly wrt unreduced 5x5 g_E^{MN} (pI <= qI) *)
      tBosCov = Table[
        If[qI < pI, 0,
          Module[{sPQ = symBasis[pI, qI], gInvEps, negDetInv, sqGEps, lScalEps, lF5Eps, lBiEps, dLBos},
            gInvEps = gAn3Inv + epsM sPQ;
            negDetInv = Expand[-Det[gInvEps]];
            sqGEps = 1 / Sqrt[negDetInv];
            lScalEps = sqGEps (-(1/2) kKinExp (dSig5 . gInvEps . dSig5) - uEffPot);
            lF5Eps = (1/2) Sqrt[negDetInv] fF[sig[wC]]^(5/3) c4'[wC]^2;
            lBiEps = sqGEps z4F[sig[wC]] bScale^2 fF[sig[wC]]^(-5/3) (
              1 - Sqrt[Expand[Det[IdentityMatrix[5] + fF[sig[wC]]^(2/3) (gInvEps . fMatBiFull) / bScale]]]
            );
            dLBos = PowerExpand[SeriesCoefficient[lScalEps + lF5Eps + lBiEps, {epsM, 0, 1}]];
            Simplify[(-2 / Exp[aSum]) gAn3Inv[[pI, pI]] dLBos, Assumptions -> ass4]
          ]
        ],
        {pI, 1, 5}, {qI, 1, 5}
      ];

      (* Raw 4x4 curved 5D Dirac sector varied directly wrt symmetric inverse vierbein e_a^M(eps)
         holding physical spinors psi1, psi2 fixed AND explicitly retaining the full anisotropic 3-warp
         background spin connection Omega_M (verifying directly that the background spin-connection
         contribution to delta e_a^M vanishes across all 15 components, while torsion-free delta Omega
         drops identically by total antisymmetry of Gamma^[a b c]). *)
      uL5 = {1, 0, -1, 0} / Sqrt[2];
      uR5 = {1, 0, 1, 0} / Sqrt[2];
      gLll5 = (qEm b0Const / Pi)^(1/4) Exp[I kY yC] Exp[-(qEm b0Const / 2) (xC - kY / (qEm b0Const))^2];
      gLll5c = Refine[Conjugate[gLll5], Assumptions -> {qEm > 0, b0Const > 0, kY \[Element] Reals, xC \[Element] Reals, yC \[Element] Reals}];
      pScale5 = fF[sig[wC]]^(2/3) Exp[-aSum / 2];
      psi1C = gLll5 pScale5 (chiL[wC] uL5 + chiR[wC] uR5);
      psi1Bc = gLll5c pScale5 (chiLb[wC] uL5 + chiRb[wC] uR5) . gam0;
      psi2C = gLll5 pScale5 (chiR[wC] uL5 + chiL[wC] uR5);
      psi2Bc = gLll5c pScale5 (chiRb[wC] uL5 + chiLb[wC] uR5) . gam0;
      gam5dM = {gam0, gam1, gam2, gam3, -gam5d[[5]]};

      (* Exact 3-warp Jordan-frame coordinate spin connection Omega_m = -(1/4) (E_m'/E_w) eta_mm [Gamma^m, Gamma^4] *)
      Module[{eJVec5, eJPrimeOverEw, om1Coord, om2Coord, om1BarCoord, om2BarCoord, z4x4 = ConstantArray[0, {4, 4}],
              omAdjFn},
        eJVec5 = fF[sig[wC]]^(-1/3) eDiag0;
        eJPrimeOverEw = Table[
          Simplify[D[eJVec5[[mI]], wC] / eJVec5[[5]], Assumptions -> {fF[sig[wC]] > 0}],
          {mI, 1, 4}
        ];
        om1Coord = Append[
          Table[-(1/4) eJPrimeOverEw[[mI]] etaDiag[[mI]] (gam5d[[mI]] . gam5d[[5]] - gam5d[[5]] . gam5d[[mI]]), {mI, 1, 4}],
          z4x4
        ];
        om2Coord = Append[
          Table[-(1/4) eJPrimeOverEw[[mI]] etaDiag[[mI]] (gam5dM[[mI]] . gam5dM[[5]] - gam5dM[[5]] . gam5dM[[mI]]), {mI, 1, 4}],
          z4x4
        ];
        (* Dirac adjoint of (Omega psi) is psib . (gam0 . Omega^dag . gam0); since E_m'/E_w is real, only matrix part conjugates *)
        omAdjFn[gSet_, mIdx_] := If[mIdx == 5, z4x4,
          -(1/4) eJPrimeOverEw[[mIdx]] etaDiag[[mIdx]] (gam0 . ConjugateTranspose[gSet[[mIdx]] . gSet[[5]] - gSet[[5]] . gSet[[mIdx]]] . gam0)
        ];
        om1BarCoord = Table[omAdjFn[gam5d, mI], {mI, 1, 5}];
        om2BarCoord = Table[omAdjFn[gam5dM, mI], {mI, 1, 5}];

        dPsi1C = {
          -I (mDirac + qEm a0Phi[wC]) psi1C + om1Coord[[1]] . psi1C,
          D[psi1C, xC] + om1Coord[[2]] . psi1C,
          D[psi1C, yC] - I qEm b0Const xC psi1C + om1Coord[[3]] . psi1C,
          om1Coord[[4]] . psi1C,
          D[psi1C, wC] - I qEm aWPhi[wC] psi1C
        };
        dPsi1Bc = {
          +I (mDirac + qEm a0Phi[wC]) psi1Bc + psi1Bc . om1BarCoord[[1]],
          D[psi1Bc, xC] + psi1Bc . om1BarCoord[[2]],
          D[psi1Bc, yC] + I qEm b0Const xC psi1Bc + psi1Bc . om1BarCoord[[3]],
          psi1Bc . om1BarCoord[[4]],
          D[psi1Bc, wC] + I qEm aWPhi[wC] psi1Bc
        };
        dPsi2C = {
          -I (mDirac + qEm a0Phi[wC]) psi2C + om2Coord[[1]] . psi2C,
          D[psi2C, xC] + om2Coord[[2]] . psi2C,
          D[psi2C, yC] - I qEm b0Const xC psi2C + om2Coord[[3]] . psi2C,
          om2Coord[[4]] . psi2C,
          D[psi2C, wC] - I qEm aWPhi[wC] psi2C
        };
        dPsi2Bc = {
          +I (mDirac + qEm a0Phi[wC]) psi2Bc + psi2Bc . om2BarCoord[[1]],
          D[psi2Bc, xC] + psi2Bc . om2BarCoord[[2]],
          D[psi2Bc, yC] + I qEm b0Const xC psi2Bc + psi2Bc . om2BarCoord[[3]],
          psi2Bc . om2BarCoord[[4]],
          D[psi2Bc, wC] + I qEm aWPhi[wC] psi2Bc
        };
      ];

      (* Precompute raw Hermitian kinetic bilinear B^{a}{}_M = (i/2) sum_{s=1,2} [psib_s G^a_s D_M psi_s - D_M psib_s G^a_s psi_s] *)
      Module[{kinBil, massBil, lDir0Dens, dLDir, dLDirInt, gSqLll, intG0, intG1, shiftU, degOk = True},
        gSqLll = Simplify[gLll5 gLll5c, Assumptions -> {qEm > 0, b0Const > 0, kY \[Element] Reals, xC \[Element] Reals, yC \[Element] Reals}];
        intG0 = Integrate[(1 / (2 Pi)) gSqLll, {kY, -Infinity, Infinity}, Assumptions -> {qEm > 0, b0Const > 0, xC \[Element] Reals}];
        intG1 = Integrate[(1 / (2 Pi)) (kY - qEm b0Const xC) gSqLll, {kY, -Infinity, Infinity}, Assumptions -> {qEm > 0, b0Const > 0, xC \[Element] Reals}];
        kinBil = Table[
          Simplify[
            (I/2) (
              (psi1Bc . gam5d[[aI]] . dPsi1C[[mI]] - dPsi1Bc[[mI]] . gam5d[[aI]] . psi1C)
              + (psi2Bc . gam5dM[[aI]] . dPsi2C[[mI]] - dPsi2Bc[[mI]] . gam5dM[[aI]] . psi2C)
            ),
            Assumptions -> {qEm > 0, b0Const > 0, fF[sig[wC]] > 0, kY \[Element] Reals, xC \[Element] Reals, yC \[Element] Reals}
          ],
          {aI, 1, 5}, {mI, 1, 5}
        ];
        massBil = Simplify[-yF[sig[wC]] (psi1Bc . psi1C + psi2Bc . psi2C),
          Assumptions -> {qEm > 0, b0Const > 0, fF[sig[wC]] > 0, kY \[Element] Reals, xC \[Element] Reals, yC \[Element] Reals}];
        lDir0Dens = Simplify[
          fF[sig[wC]]^(-5/3) Exp[aSum] (fF[sig[wC]]^(1/3) Sum[eInvDiag0[[aI]] kinBil[[aI, aI]], {aI, 1, 5}] + massBil),
          Assumptions -> Join[ass4, {kY \[Element] Reals, xC \[Element] Reals, yC \[Element] Reals}]
        ];
        tDirCov = Table[
          If[qI < pI, 0,
            Module[{sPQ = symBasis[pI, qI], dInvE, dDetTerm, dKinTerm, polyK},
              (* delta e_a^M = (1/2) eta_aa e^a_R S^{RM} *)
              dInvE = Table[(1/2) etaDiag[[aI]] eDiag0[[aI]] sPQ[[aI, mI]], {aI, 1, 5}, {mI, 1, 5}];
              (* delta(1/Det[eInv]) / (1/Det[eInv]) = -Tr(e . delta eInv) = -(1/2) g_{MN} S^{MN} *)
              dDetTerm = -(1/2) Sum[etaDiag[[aI]] eDiag0[[aI]]^2 sPQ[[aI, aI]], {aI, 1, 5}] lDir0Dens;
              dKinTerm = fF[sig[wC]]^(-4/3) Exp[aSum] Sum[dInvE[[aI, mI]] kinBil[[aI, mI]], {aI, 1, 5}, {mI, 1, 5}];
              dLDir = dDetTerm + dKinTerm;
              polyK = Expand[Simplify[dLDir / gSqLll, Assumptions -> Join[ass4, {kY \[Element] Reals, xC \[Element] Reals, yC \[Element] Reals}]] /. kY -> qEm b0Const xC + shiftU];
              If[Exponent[polyK, shiftU] > 1, degOk = False];
              dLDirInt = Coefficient[polyK, shiftU, 0] intG0 + Coefficient[polyK, shiftU, 1] intG1;
              Simplify[(-2 / Exp[aSum]) gAn3Inv[[pI, pI]] dLDirInt, Assumptions -> ass4]
            ]
          ],
          {pI, 1, 5}, {qI, 1, 5}
        ];
        If[!degOk, tDirCov = ConstantArray[Indeterminate, {5, 5}]];
      ];

      (* On-shell Dirac EOM substitutions (since holding unrescaled psi fixed vs rescaled chi fixed
         differs off-shell by a term proportional to the Dirac equations of motion elChiLb = elChiRb = 0) *)
      diracEomRules = {
        chiR'[wC] -> -Exp[-a0W[wC]] (mDirac + qEm a0Phi[wC]) chiL[wC] + I qEm aWPhi[wC] chiR[wC] + fF[sig[wC]]^(-1/3) yF[sig[wC]] chiR[wC],
        chiL'[wC] -> Exp[-a0W[wC]] (mDirac + qEm a0Phi[wC]) chiR[wC] + I qEm aWPhi[wC] chiL[wC] - fF[sig[wC]]^(-1/3) yF[sig[wC]] chiL[wC],
        chiRb'[wC] -> -Exp[-a0W[wC]] (mDirac + qEm a0Phi[wC]) chiLb[wC] - I qEm aWPhi[wC] chiRb[wC] + fF[sig[wC]]^(-1/3) yF[sig[wC]] chiRb[wC],
        chiLb'[wC] -> Exp[-a0W[wC]] (mDirac + qEm a0Phi[wC]) chiRb[wC] - I qEm aWPhi[wC] chiLb[wC] - fF[sig[wC]]^(-1/3) yF[sig[wC]] chiLb[wC]
      };

      diagChecksCov = {
        Global`umExactZeroQ[Together[((tBosCov[[1, 1]] + tDirCov[[1, 1]]) - t00Mat) /. diracEomRules], ass4],
        Global`umExactZeroQ[Together[((tBosCov[[2, 2]] + tDirCov[[2, 2]]) - t11Mat) /. diracEomRules], ass4],
        Global`umExactZeroQ[Together[((tBosCov[[3, 3]] + tDirCov[[3, 3]]) - t11Mat) /. diracEomRules], ass4],
        Global`umExactZeroQ[Together[((tBosCov[[4, 4]] + tDirCov[[4, 4]]) - t33Mat) /. diracEomRules], ass4],
        Global`umExactZeroQ[Together[((tBosCov[[5, 5]] + tDirCov[[5, 5]]) - twwMat) /. diracEomRules], ass4]
      };
      (* Check ALL 10 off-diagonal covariant matter stress components vanish identically
         (bosonic sectors identically off-shell; Dirac after kY-integration on real stationary Aw=0 gauge) *)
      offDiagChecksCov = Flatten[Table[
        {
          Global`umExactZeroQ[tBosCov[[pI, qI]], ass4],
          Global`umExactZeroQ[
            tDirCov[[pI, qI]] /. {chiLb -> chiL, chiRb -> chiR, aWPhi[wC] -> 0},
            ass4
          ]
        },
        {pI, 1, 5}, {qI, pI + 1, 5}
      ]];
      cov5x5MatterDiagOk = And @@ diagChecksCov;
      cov5x5OffDiagZeroOk = gEinOffZeroOk && (And @@ offDiagChecksCov);
    ];

    (* Explicitly verify the live electric longitudinal-vs-temporal stress split T^3_3 - T^0_0 = E^2 / Sqrt[1 - E^2/b^2]
       and that G^3_3 - G^0_0 = 3 kap5 (T^3_3 - T^0_0) is genuinely recovered by elA34 - elA04 *)
    t33MinusT00FlatE = Simplify[
      (t33Mat - t00Mat) /. {fF[sig[wC]] -> 1, z4F[sig[wC]] -> 1, a0W[wC] -> 0, aPerpW[wC] -> 0, a3W[wC] -> 0,
                            b0Const -> 0, chiL[wC] -> 0, chiR[wC] -> 0, chiLb[wC] -> 0, chiRb[wC] -> 0},
      Assumptions -> {bScale > 0, a0Phi'[wC] \[Element] Reals}
    ];
    g33MinusG00FlatCheck = Global`umExactZeroQ[
      (-3 kap5 (elA34 - elA04)) - ((g33An - g00An) - 3 kap5 (t33Mat - t00Mat)),
      ass4
    ];
    electricT33T00Ok = (
      Global`umExactZeroQ[t33MinusT00FlatE - a0Phi'[wC]^2 / Sqrt[1 - a0Phi'[wC]^2 / bScale^2], {bScale > 0, a0Phi'[wC] \[Element] Reals}]
      && g33MinusG00FlatCheck
    );

    (* Verify consistent 2-warp magnetic truncation (B07) when A0' = 0 and chi = 0:
       t33Mat - t00Mat === 0 identically so a0W = a3W = aBar - delW/2, aPerpW = aBar + delW/2 is exact *)
    sub2Warp = {
      a0W -> Function[w, aBar[w] - delW[w]/2],
      a3W -> Function[w, aBar[w] - delW[w]/2],
      aPerpW -> Function[w, aBar[w] + delW[w]/2],
      a0Phi'[wC] -> 0, chiL[wC] -> 0, chiR[wC] -> 0, chiLb[wC] -> 0, chiRb[wC] -> 0
    };
    t33T00MagOnlyCheck = Global`umExactZeroQ[
      Together[(t33Mat - t00Mat) /. sub2Warp],
      Join[ass4, {aBar[wC] \[Element] Reals, delW[wC] \[Element] Reals}]
    ];
    pShiftBi2W = z4F[sig[wC]] fF[sig[wC]]^(-1/3) Exp[-4 (aBar[wC] + delW[wC]/2)] b0Const^2 /
      Sqrt[1 + fF[sig[wC]]^(4/3) Exp[-4 (aBar[wC] + delW[wC]/2)] b0Const^2 / bScale^2];
    shear2WCheck = Global`umExactZeroQ[
      Together[
        (((g11An - g00An) - 3 kap5 (t11Mat - t00Mat)) /. sub2Warp) -
        (-Exp[-4 aBar[wC]] D[Exp[4 aBar[wC]] delW'[wC], wC] - 3 kap5 pShiftBi2W)
      ],
      Join[ass4, {aBar[wC] \[Element] Reals, delW[wC] \[Element] Reals}]
    ];
    mag2WarpTruncOk = t33T00MagOnlyCheck && shear2WCheck;

    einstein3Warp5CompOk = (
      Global`umExactZeroQ[g11An - g22An]
      && Global`umExactZeroQ[ewwDiff, ass4]
      && Global`umExactZeroQ[e00Diff, ass4]
      && Global`umExactZeroQ[e11Diff, ass4]
      && Global`umExactZeroQ[e33Diff, ass4]
      && cov5x5MatterDiagOk
      && cov5x5OffDiagZeroOk
      && electricT33T00Ok
      && mag2WarpTruncOk
    );

    (* 5. Exact 4-sector 3-warp gauge-covariant on-shell radial Bianchi / w-diffeomorphism Noether identity
          (uses covariant radial derivatives D_w chi = chi' - i q A_w chi, equivalently subtracting A_w d_w(elAw)) *)
    bianchi4Raw = D[Exp[aSum] twwMat, wC] - Exp[aSum] (a0W'[wC] t00Mat + 2 aPerpW'[wC] t11Mat + a3W'[wC] t33Mat);
    l4EomCombo = Exp[aSum] sig'[wC] elSig4 - c4'[wC] elC4 + a0Phi'[wC] elA0Phi
      + (chiLb'[wC] + I qEm aWPhi[wC] chiLb[wC]) elChiLb + (chiRb'[wC] + I qEm aWPhi[wC] chiRb[wC]) elChiRb
      + (chiL'[wC] - I qEm aWPhi[wC] chiL[wC]) elChiL + (chiR'[wC] - I qEm aWPhi[wC] chiR[wC]) elChiR;
    bianchi4Diff = Together[bianchi4Raw - l4EomCombo];
    bianchi4Ok = Global`umExactZeroQ[bianchi4Diff, ass4];
  ];

  (* 6. Raw 5D Christoffel derivation of spin-2 graviton equation (used in B06) *)
  gTT = {
    {-Exp[2 aE[wC]], 0, 0, 0, 0},
    {0, Exp[2 aE[wC]], epsH Exp[2 aE[wC]] hTT[tC, wC], 0, 0},
    {0, epsH Exp[2 aE[wC]] hTT[tC, wC], Exp[2 aE[wC]], 0, 0},
    {0, 0, 0, Exp[2 aE[wC]], 0},
    {0, 0, 0, 0, 1}
  };
  ricciTT = ricci5[gTT];
  g12Lin = Simplify[
    SeriesCoefficient[
      Inverse[gTT][[2, 2]] ricciTT[[2, 3]] + Inverse[gTT][[2, 3]] ricciTT[[3, 3]],
      {epsH, 0, 1}
    ]
  ];
  ttEqOk = Global`umExactZeroQ[
    g12Lin - (1/2) (Exp[-2 aE[wC]] D[hTT[tC, wC], {tC, 2}] - Exp[-4 aE[wC]] D[Exp[4 aE[wC]] D[hTT[tC, wC], wC], wC])
  ];

  (* 7. Raw 5D Christoffel derivation of fixed-Lam5 gauge-invariant scalar breathing SL
        and formal conformal equivalence to Giovannini (PRD 64, 064023, 2001) Phi-channel
        SUSY-QM factorization on domains where A'(w) != 0 *)
  Module[{epsP, psiP, phiMetP, phi0, gSc, rSc, gScInv, rScTr,
          g12Sc, phiRule, g0wSc, dPhiSol, dGww, dTww, eqPsi, mSqSc, vFun, slLhs, slTarget,
          slZeroCheck, gSFun, zSFun, dZ, aOp, adOp, gioOp, slFromG},
    gSc = DiagonalMatrix[{
      -Exp[2 aE[wC]] (1 + 2 epsP psiP[tC, xC, wC]),
      Exp[2 aE[wC]] (1 + 2 epsP psiP[tC, xC, wC]),
      Exp[2 aE[wC]] (1 + 2 epsP psiP[tC, xC, wC]),
      Exp[2 aE[wC]] (1 + 2 epsP psiP[tC, xC, wC]),
      1 + 2 epsP phiMetP[tC, xC, wC]
    }];
    rSc = ricci5[gSc];
    gScInv = Map[Normal[Series[#, {epsP, 0, 1}]] &, Inverse[gSc], {2}];
    rScTr = Simplify[Normal[Series[Sum[gScInv[[p, p]] rSc[[p, p]], {p, 1, 5}], {epsP, 0, 1}]]];

    g12Sc = Simplify[SeriesCoefficient[rSc[[1, 2]], {epsP, 0, 1}]];
    phiRule = phiMetP -> Function[{t, x, w}, -2 psiP[t, x, w]];
    g0wSc = Simplify[SeriesCoefficient[rSc[[1, 5]], {epsP, 0, 1}] /. phiRule];
    dPhiSol = -(1 / (kap5 phi0'[wC])) (D[psiP[tC, xC, wC], wC] + 2 aE'[wC] psiP[tC, xC, wC]);

    dGww = Simplify[SeriesCoefficient[gScInv[[5, 5]] rSc[[5, 5]] - (1/2) rScTr, {epsP, 0, 1}] /. phiRule];
    dTww = Simplify[(-phiMetP[tC, xC, wC] phi0'[wC]^2 + phi0'[wC] D[dPhiSol, wC] - (phi0''[wC] + 4 aE'[wC] phi0'[wC]) dPhiSol) /. phiRule];
    eqPsi = Simplify[
      ((dGww - 3 kap5 dTww) /. psiP -> Function[{t, x, w}, Exp[-I Sqrt[mSqSc] t] Exp[-2 aE[w]] vFun[w]]) /.
        aE''[wC] -> -kap5 phi0'[wC]^2
    ];
    slLhs = Simplify[-(eqPsi / (3 Exp[-I Sqrt[mSqSc] tC] phi0'[wC]^2))];
    slTarget = -D[(Exp[-2 aE[wC]] / phi0'[wC]^2) vFun'[wC], wC] + 2 kap5 Exp[-2 aE[wC]] vFun[wC] - mSqSc (Exp[-4 aE[wC]] / phi0'[wC]^2) vFun[wC];
    slZeroCheck = Simplify[
      (-D[(Exp[-2 aE[wC]] / phi0'[wC]^2) aE''[wC], wC] + 2 kap5 Exp[-2 aE[wC]] aE'[wC]) /.
        {aE''[wC] -> -kap5 phi0'[wC]^2, aE'''[wC] -> -2 kap5 phi0'[wC] phi0''[wC]}
    ];

    dZ[expr_] := Exp[aE[wC]] D[expr, wC];
    zSFun = Exp[3 aE[wC]/2] phi0'[wC] / aE'[wC];
    aOp[f_] := dZ[f] + (dZ[zSFun] / zSFun) f;
    adOp[f_] := -dZ[f] + (dZ[zSFun] / zSFun) f;
    gioOp = Simplify[
      (adOp[aOp[gSFun[wC]]] - mSqSc gSFun[wC]) /.
        {aE''[wC] -> -kap5 phi0'[wC]^2, aE'''[wC] -> -2 kap5 phi0'[wC] phi0''[wC]}
    ];
    slFromG = Simplify[
      (Exp[5 aE[wC]/2] phi0'[wC] (slTarget /. vFun -> Function[w, Exp[3 aE[w]/2] phi0'[w] gSFun[w]])) /.
        {aE''[wC] -> -kap5 phi0'[wC]^2, aE'''[wC] -> -2 kap5 phi0'[wC] phi0''[wC]}
    ];
    giovanniniEquivOk = Global`umExactZeroQ[gioOp - slFromG];

    gaugeScalarOk = (
      Global`umExactZeroQ[g12Sc /. phiRule]
      && Global`umExactZeroQ[g0wSc - 3 kap5 D[dPhiSol, tC] phi0'[wC]]
      && Global`umExactZeroQ[slLhs - slTarget]
      && Global`umExactZeroQ[slZeroCheck]
      && giovanniniEquivOk
    );
  ];

  a01Ok = c4FluxOk && gaussBiOk && uniformChargeObstructionOk && radialCurrentAwOk && diracEom4Ok && einstein3Warp5CompOk && bianchi4Ok && ttEqOk && gaugeScalarOk;
  Global`umRecordTheorem[
    "A01", "SuiteA0",
    "Simultaneous 4-sector 3-warp 12-field variation + unreduced 5x5 covariant Hilbert/vierbein stress & uniform-LLL obstruction",
    a01Ok,
    "All 5 diag + 10 off-diag Einstein/matter eqs verified via unreduced 5x5 variation (incl. background spin-conn), uniform-LLL X(rho+base)-b F^-2/3 Pi/V3=0, Bianchi=0, Giovannini SL",
    "All 4 sectors varied both from lMaster4Sector and independently via unreduced 5x5 g^{MN}/vierbein perturbations with full background spin connection (Dirac on-shell; off-diag at real Aw=0)"
  ];

  <|
    "a00Ok" -> a00Ok, "a01Ok" -> a01Ok,
    "weylGravScalOk" -> weylGravScalOk, "weylF5Ok" -> weylF5Ok,
    "weylEmWaveOk" -> weylEmWaveOk, "weylBiFullOk" -> weylBiFullOk,
    "weylDiracOk" -> weylDiracOk, "commDxDyOk" -> commDxDyOk,
    "lllTransverseOk" -> lllTransverseOk, "guidingCenterHomogOk" -> guidingCenterHomogOk,
    "jzCancelOk" -> jzCancelOk, "jwRealZeroOk" -> jwRealZeroOk, "spinConnHermCancelOk" -> spinConnHermCancelOk,
    "z4UnifiedOk" -> z4UnifiedOk, "vacEnergyBookOk" -> vacEnergyBookOk,
    "c4FluxOk" -> c4FluxOk, "gaussBiOk" -> gaussBiOk, "uniformChargeObstructionOk" -> uniformChargeObstructionOk,
    "radialCurrentAwOk" -> radialCurrentAwOk, "diracEom4Ok" -> diracEom4Ok,
    "cov5x5MatterDiagOk" -> cov5x5MatterDiagOk, "cov5x5OffDiagZeroOk" -> cov5x5OffDiagZeroOk,
    "einstein3Warp5CompOk" -> einstein3Warp5CompOk, "electricT33T00Ok" -> electricT33T00Ok,
    "mag2WarpTruncOk" -> mag2WarpTruncOk, "bianchi4Ok" -> bianchi4Ok,
    "ttEqOk" -> ttEqOk, "gaugeScalarOk" -> gaugeScalarOk, "giovanniniEquivOk" -> giovanniniEquivOk
  |>
];

End[];
EndPackage[];
