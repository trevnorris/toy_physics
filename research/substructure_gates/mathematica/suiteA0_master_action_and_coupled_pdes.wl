(* ============================================================================
   Suite A0 (v3) — Single Executable 5D Master Action -> ALL 4 Coupled PDEs
   Derives from ONE single executable Jordan-frame 4-sector Lagrangian density
   lMaster4Sector (gravity+scalar, 5-index F5=dC4, full nonlinear Born-Infeld EM
   with live radial A0(w) & magnetic B0, and minimally coupled 5D bilayer Dirac):
     - A00: Simultaneous 4-sector Jordan-to-Einstein Weyl transformation
            (exact K(sig), F5->q5^2 F^{-5/3}/2, W_gam=Z4 F^{-1/3}, BI(A0',B0),
             and continuum 5D Dirac reduction -> e^{A/2}(d_w +- F^{-1/3} Yf)e^{A/2})
     - A01: Simultaneous variational PDEs of ONE lMaster4Sector (all 4 sectors
            present together: metric/lapse, scalar, C4, nonlinear BI Gauss law
            sourced by Dirac J^0, Dirac EOMs with q A0(w), exact 4-sector on-shell
            radial Bianchi conservation!), PLUS raw 5D Christoffel derivations of:
              (i)   5D spin-2 graviton Sturm-Liouville eq (for B06),
              (ii)  EXACT fixed-Lam5 gauge-invariant scalar breathing eq (for B06),
              (iii) EXACT 2-warp anisotropic Einstein-BI system (for B07)!
   Strictly private context, strict FullSimplify === 0, zero underscores!
   ============================================================================ *)

BeginPackage["umSuiteA0`"];
Begin["`Private`"];

Global`runSuiteA0[] := Module[
  {
    coords5, tC, xC, yC, zC, wC,
    aE, aPar, aPerp, aBar, delW, nW, sig, fF, vPot, z4F, yF, c4, aY, a0Phi,
    b0Const, bScale, kap5, q5Const, qEm, mDirac,
    gE, gEInv, gJ, gJInv, sqrtNegGJ,
    christoffel5, ricci5, rScalar5,
    (* A00 *)
    rJ, lGravScalJ, bdyTerm, kKinExp, uEffPot, lGravScalE, weylGravScalOk,
    perms5, lF5RawJ, f5Routhian, weylF5Ok,
    fMatEmWave, lEmQuadRawJ, lEmQuadTargetE, emWaveEom, phSlOp, weylEmWaveOk,
    fMatBiFull, detBiFullJ, lBiFullRawJ, lBiFullTargetE, weylBiFullOk,
    id2, z2, sigX, sigY, sigZ, gam0, gam1, gam2, gam3, gam5,
    gam5d, eta5Mink, cliff5dOk, chiL, chiR, chiLb, chiRb, tChiL, tChiR,
    lDiracJ, lDiracChi, diracEqL, diracEqR, stagL, stagR, weylDiracOk,
    a00Ok,
    (* A01: Simultaneous 4-sector variation + Bianchi + TT + Gauge-Invariant Scalar + 2-Warp Aniso *)
    lMaster4Sector, elNw4, elA4, elSig4, elC4, elA0Phi, elChiLb, elChiRb,
    c4FluxOk, gaussBiOk, diracEom4Ok, tww4, t004, t114, t334, bianchi4Ok,
    gTT, epsH, hTT, ricciTT, g12Lin, ttEqOk,
    gaugeScalarOk, aniso2WarpOk, a01Ok,
    omPh, kPh, mGamSq, phMode
  },

  Global`umSubBanner["SUITE A0: Single Executable 5D Master Action -> ALL 4 Coupled PDEs"];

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
     A00: Simultaneous 4-Sector Jordan-to-Einstein Transformation
     ========================================================================== *)
  gE = DiagonalMatrix[{-Exp[2 aE[wC]], Exp[2 aE[wC]], Exp[2 aE[wC]], Exp[2 aE[wC]], nW[wC]^2}];
  gEInv = Simplify[Inverse[gE]];
  gJ = Simplify[fF[sig[wC]]^(-2/3) gE];
  gJInv = Simplify[Inverse[gJ]];
  sqrtNegGJ = PowerExpand[Sqrt[-Det[gJ]]];

  (* Sector 1+2a: Raw 5D Jordan Gravity + Slab Scalar through all 125 Christoffels *)
  rJ = rScalar5[gJ];
  lGravScalJ = PowerExpand[Simplify[
    sqrtNegGJ ((1/(6 kap5)) fF[sig[wC]] rJ - (1/2) gJInv[[5, 5]] sig'[wC]^2 - vPot[sig[wC]]),
    Assumptions -> {fF[sig[wC]] > 0, nW[wC] > 0, kap5 > 0}
  ]];
  bdyTerm = (4/(3 kap5)) (Exp[4 aE[wC]] / nW[wC]) (aE'[wC] - (1/3) (fF'[sig[wC]]/fF[sig[wC]]) sig'[wC]);
  kKinExp = 1/fF[sig[wC]] + (4/(9 kap5)) (fF'[sig[wC]]/fF[sig[wC]])^2;
  uEffPot = vPot[sig[wC]] fF[sig[wC]]^(-5/3);
  lGravScalE = Exp[4 aE[wC]] ((2/kap5) aE'[wC]^2 / nW[wC] - (1/2) kKinExp sig'[wC]^2 / nW[wC] - nW[wC] uEffPot);
  weylGravScalOk = Global`umExactZeroQ[
    lGravScalJ + D[bdyTerm, wC] - lGravScalE,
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
    (lF5RawJ - D[lF5RawJ, c4'[wC]] c4'[wC]) /. c4'[wC] -> q5Const nW[wC] Exp[4 aE[wC]] fF[sig[wC]]^(-5/3),
    Assumptions -> {fF[sig[wC]] > 0, nW[wC] > 0}
  ];
  weylF5Ok = (
    Global`umExactZeroQ[lF5RawJ - (1/2) fF[sig[wC]]^(5/3) Exp[-4 aE[wC]] c4'[wC]^2 / nW[wC], {fF[sig[wC]] > 0, nW[wC] > 0}]
    && Global`umExactZeroQ[f5Routhian + (1/2) q5Const^2 nW[wC] Exp[4 aE[wC]] fF[sig[wC]]^(-5/3), {fF[sig[wC]] > 0, nW[wC] > 0}]
  );

  (* Sector 3a: Confined 5D EM wave A_y(t,x,w) -> W(w) = Z4(sig) F(sig)^{-1/3} & photon SL operator *)
  fMatEmWave = {
    {0, 0, D[aY[tC, xC, wC], tC], 0, 0},
    {0, 0, D[aY[tC, xC, wC], xC], 0, 0},
    {-D[aY[tC, xC, wC], tC], -D[aY[tC, xC, wC], xC], 0, 0, -D[aY[tC, xC, wC], wC]},
    {0, 0, 0, 0, 0},
    {0, 0, D[aY[tC, xC, wC], wC], 0, 0}
  };
  lEmQuadRawJ = Simplify[
    -(1/4) sqrtNegGJ z4F[sig[wC]] Sum[
      gJInv[[m, m]] gJInv[[n, n]] fMatEmWave[[m, n]]^2,
      {m, 1, 5}, {n, 1, 5}
    ],
    Assumptions -> {fF[sig[wC]] > 0, nW[wC] > 0}
  ];
  lEmQuadTargetE = (1/2) z4F[sig[wC]] fF[sig[wC]]^(-1/3) (
    nW[wC] D[aY[tC, xC, wC], tC]^2 - nW[wC] D[aY[tC, xC, wC], xC]^2 - (Exp[2 aE[wC]] / nW[wC]) D[aY[tC, xC, wC], wC]^2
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
      phSlOp - (D[z4F[sig[wC]] fF[sig[wC]]^(-1/3) Exp[2 aE[wC]] phMode'[wC], wC] + mGamSq z4F[sig[wC]] fF[sig[wC]]^(-1/3) phMode[wC]),
      {fF[sig[wC]] > 0}
    ]
  );

  (* Sector 3b: Full Nonlinear 5D Born-Infeld with LIVE radial electric A_0'(w) AND magnetic B_z = b0Const! *)
  fMatBiFull = {
    {0, 0, 0, 0, -a0Phi'[wC]},
    {0, 0, b0Const, 0, 0},
    {0, -b0Const, 0, 0, 0},
    {0, 0, 0, 0, 0},
    {a0Phi'[wC], 0, 0, 0, 0}
  };
  detBiFullJ = Simplify[Det[IdentityMatrix[5] + gJInv . fMatBiFull / bScale], Assumptions -> {fF[sig[wC]] > 0, nW[wC] > 0, bScale > 0}];
  lBiFullRawJ = Simplify[
    sqrtNegGJ z4F[sig[wC]] bScale^2 (1 - Sqrt[detBiFullJ]),
    Assumptions -> {fF[sig[wC]] > 0, nW[wC] > 0, bScale > 0}
  ];
  lBiFullTargetE = nW[wC] Exp[4 aE[wC]] z4F[sig[wC]] fF[sig[wC]]^(-5/3) bScale^2 (
    1 - Sqrt[(1 - fF[sig[wC]]^(4/3) Exp[-2 aE[wC]] a0Phi'[wC]^2 / (nW[wC]^2 bScale^2)) *
             (1 + fF[sig[wC]]^(4/3) Exp[-4 aE[wC]] b0Const^2 / bScale^2)]
  );
  weylBiFullOk = Global`umExactZeroQ[lBiFullRawJ - lBiFullTargetE, {fF[sig[wC]] > 0, nW[wC] > 0, bScale > 0}];

  (* Sector 4: Raw 5D Curved-Space Bilayer Dirac Minimally Coupled to LIVE A_0(w) *)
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
  lDiracJ = Module[{eJ4, eJw, pL, pR, pLb, pRb},
    eJ4 = fF[sig[wC]]^(1/3) Exp[-aE[wC]];
    eJw = fF[sig[wC]]^(1/3) / nW[wC];
    pL = fF[sig[wC]]^(2/3) Exp[-2 aE[wC]] chiL[wC];
    pR = fF[sig[wC]]^(2/3) Exp[-2 aE[wC]] chiR[wC];
    pLb = fF[sig[wC]]^(2/3) Exp[-2 aE[wC]] chiLb[wC];
    pRb = fF[sig[wC]]^(2/3) Exp[-2 aE[wC]] chiRb[wC];
    PowerExpand[Simplify[
      sqrtNegGJ (
        eJ4 (mDirac + qEm a0Phi[wC]) (pLb pL + pRb pR)
        + (1/2) eJw (
            (pLb D[pR, wC] - D[pLb, wC] pR)
            - (pRb D[pL, wC] - D[pRb, wC] pL)
          )
        - yF[sig[wC]] (pLb pR + pRb pL)
      ),
      Assumptions -> {fF[sig[wC]] > 0, nW[wC] > 0}
    ]]
  ];
  lDiracChi = (
    nW[wC] Exp[-aE[wC]] (mDirac + qEm a0Phi[wC]) (chiLb[wC] chiL[wC] + chiRb[wC] chiR[wC])
    + (1/2) ((chiLb[wC] chiR'[wC] - chiLb'[wC] chiR[wC]) - (chiRb[wC] chiL'[wC] - chiRb'[wC] chiL[wC]))
    - nW[wC] fF[sig[wC]]^(-1/3) yF[sig[wC]] (chiLb[wC] chiR[wC] + chiRb[wC] chiL[wC])
  );
  diracEqL = Simplify[
    ((D[lDiracChi, chiRb[wC]] - D[D[lDiracChi, chiRb'[wC]], wC]) /. {
      nW[wC] -> 1, nW'[wC] -> 0, a0Phi[wC] -> 0,
      chiL -> (Exp[aE[#]/2] tChiL[#] &),
      chiR -> (Exp[aE[#]/2] tChiR[#] &)
    }) Exp[aE[wC]/2],
    Assumptions -> {fF[sig[wC]] > 0}
  ];
  diracEqR = Simplify[
    ((D[lDiracChi, chiLb[wC]] - D[D[lDiracChi, chiLb'[wC]], wC]) /. {
      nW[wC] -> 1, nW'[wC] -> 0, a0Phi[wC] -> 0,
      chiL -> (Exp[aE[#]/2] tChiL[#] &),
      chiR -> (Exp[aE[#]/2] tChiR[#] &)
    }) Exp[aE[wC]/2],
    Assumptions -> {fF[sig[wC]] > 0}
  ];
  stagL = mDirac tChiR[wC] - Exp[aE[wC]/2] (D[Exp[aE[wC]/2] tChiL[wC], wC] + fF[sig[wC]]^(-1/3) yF[sig[wC]] Exp[aE[wC]/2] tChiL[wC]);
  stagR = mDirac tChiL[wC] - Exp[aE[wC]/2] (-D[Exp[aE[wC]/2] tChiR[wC], wC] + fF[sig[wC]]^(-1/3) yF[sig[wC]] Exp[aE[wC]/2] tChiR[wC]);
  weylDiracOk = (
    cliff5dOk
    && Global`umExactZeroQ[lDiracJ - lDiracChi, {fF[sig[wC]] > 0, nW[wC] > 0}]
    && Global`umExactZeroQ[diracEqL - stagL, {fF[sig[wC]] > 0}]
    && Global`umExactZeroQ[diracEqR - stagR, {fF[sig[wC]] > 0}]
  );

  a00Ok = weylGravScalOk && weylF5Ok && weylEmWaveOk && weylBiFullOk && weylDiracOk;
  Global`umRecordTheorem[
    "A00", "SuiteA0",
    "Simultaneous 4-sector 5D Weyl transform (gravity+scalar, 5-index F5, full BI(A0',B0), & coupled 5D Dirac)",
    a00Ok,
    "K=1/F+4/(9k5)(F'/F)^2, F5->q5^2 F^-5/3/2, W_gam=Z4 F^-1/3, BI(A0',B0) exact, continuum Dirac->e^(A/2)(d_w+M)e^(A/2)",
    "Single Jordan-frame action transformed simultaneously across all 4 sectors"
  ];

  (* ==========================================================================
     A01: TRUE Simultaneous 4-Sector Variational System of ONE lMaster4Sector
          + On-Shell 4-Sector Bianchi + Raw 5D TT, Fixed-Lam5 Gauge-Invariant
            Scalar Perturbation Eq (B06), & Exact 2-Warp Anisotropic Einstein-BI (B07)!
     ========================================================================== *)
  (* ONE single executable 4-sector Lagrangian containing ALL 4 sectors simultaneously! *)
  lMaster4Sector = lGravScalE + lF5RawJ + lBiFullTargetE + lDiracChi;

  Module[{ass4 = {fF[sig[wC]] > 0, bScale > 0, kap5 > 0, aE[wC] \[Element] Reals,
                  b0Const \[Element] Reals, q5Const \[Element] Reals, a0Phi'[wC] \[Element] Reals},
          c4PrimeOnShell = q5Const Exp[4 aE[wC]] fF[sig[wC]]^(-5/3),
          dRadE, dRadB, dPiA0, lEmDiracNw, elA0Target, bianchi4Raw, bianchi4Diff,
          elChiL, elChiR, l4OnShellNoGrav, l4EomCombo},

    (* Vary ONE lMaster4Sector wrt ALL 7 fields (nW, aE, sig, c4, a0Phi, chiLb, chiRb, chiL, chiR)! *)
    elNw4 = Simplify[(D[lMaster4Sector, nW[wC]] /. {nW[wC] -> 1, nW'[wC] -> 0}) / Exp[4 aE[wC]], Assumptions -> ass4];
    elA4 = Simplify[((D[lMaster4Sector, aE[wC]] - D[D[lMaster4Sector, aE'[wC]], wC]) /. {nW[wC] -> 1, nW'[wC] -> 0}) / Exp[4 aE[wC]], Assumptions -> ass4];
    elSig4 = Simplify[((D[lMaster4Sector, sig[wC]] - D[D[lMaster4Sector, sig'[wC]], wC]) /. {nW[wC] -> 1, nW'[wC] -> 0}) / Exp[4 aE[wC]], Assumptions -> ass4];
    elC4 = Simplify[D[D[lMaster4Sector, c4'[wC]], wC] /. {nW[wC] -> 1, nW'[wC] -> 0}, Assumptions -> ass4];
    elA0Phi = Simplify[(D[lMaster4Sector, a0Phi[wC]] - D[D[lMaster4Sector, a0Phi'[wC]], wC]) /. {nW[wC] -> 1, nW'[wC] -> 0}, Assumptions -> ass4];
    elChiLb = Simplify[(D[lMaster4Sector, chiLb[wC]] - D[D[lMaster4Sector, chiLb'[wC]], wC]) /. {nW[wC] -> 1, nW'[wC] -> 0}, Assumptions -> ass4];
    elChiRb = Simplify[(D[lMaster4Sector, chiRb[wC]] - D[D[lMaster4Sector, chiRb'[wC]], wC]) /. {nW[wC] -> 1, nW'[wC] -> 0}, Assumptions -> ass4];
    elChiL = Simplify[(D[lMaster4Sector, chiL[wC]] - D[D[lMaster4Sector, chiL'[wC]], wC]) /. {nW[wC] -> 1, nW'[wC] -> 0}, Assumptions -> ass4];
    elChiR = Simplify[(D[lMaster4Sector, chiR[wC]] - D[D[lMaster4Sector, chiR'[wC]], wC]) /. {nW[wC] -> 1, nW'[wC] -> 0}, Assumptions -> ass4];

    (* 1. Top 5-form C4 flux conservation *)
    c4FluxOk = Global`umExactZeroQ[
      elC4 /. {c4''[wC] -> D[c4PrimeOnShell, wC], c4'[wC] -> c4PrimeOnShell},
      ass4
    ];

    (* 2. TRUE nonlinear 5D Born-Infeld Gauss law: d_w(D_w_BI) == +q e^{-A}(chiLb chiL + chiRb chiR)! *)
    dRadE = Sqrt[1 - fF[sig[wC]]^(4/3) Exp[-2 aE[wC]] a0Phi'[wC]^2 / bScale^2];
    dRadB = Sqrt[1 + fF[sig[wC]]^(4/3) Exp[-4 aE[wC]] b0Const^2 / bScale^2];
    dPiA0 = z4F[sig[wC]] fF[sig[wC]]^(-1/3) Exp[2 aE[wC]] a0Phi'[wC] (dRadB / dRadE);
    elA0Target = qEm Exp[-aE[wC]] (chiLb[wC] chiL[wC] + chiRb[wC] chiR[wC]) - D[dPiA0, wC];
    gaussBiOk = Global`umExactZeroQ[elA0Phi - elA0Target, ass4];

    (* 3. Coupled Dirac equations WITH live electrostatic potential q A_0(w) *)
    diracEom4Ok = (
      Global`umExactZeroQ[elChiRb - (Exp[-aE[wC]] (mDirac + qEm a0Phi[wC]) chiR[wC] - chiL'[wC] - fF[sig[wC]]^(-1/3) yF[sig[wC]] chiL[wC]), ass4]
      && Global`umExactZeroQ[elChiLb - (Exp[-aE[wC]] (mDirac + qEm a0Phi[wC]) chiL[wC] + chiR'[wC] - fF[sig[wC]]^(-1/3) yF[sig[wC]] chiR[wC]), ass4]
    );

    (* 4. EXACT FULL 4-SECTOR ON-SHELL NOETHER / RADIAL BIANCHI IDENTITY from w-diffeomorphism invariance of lMaster4Sector!
       By exact w-translation Noether identity on L_matter = lMaster4Sector - (2/kap5) e^{4A} A'^2 / nW:
       With T^w_w_4 = (d L_matter / d nW)|_{nW=1} / e^{4A} and Tr4_4 = (d L_matter / d A)|_{nW=1} / e^{4A}:
       d_w(e^{4A} T^w_w_4) - A' (e^{4A} Tr4_4) == e^{4A} sig' elSig4 + c4' (-elC4) + a0Phi' elA0Phi
         + chiLb' elChiLb + chiRb' elChiRb + chiL' elChiL + chiR' elChiR  IDENTICALLY FOR ALL 4 SECTORS!! *)
    l4OnShellNoGrav = lMaster4Sector - Exp[4 aE[wC]] (2/kap5) aE'[wC]^2 / nW[wC];
    tww4 = Simplify[(D[l4OnShellNoGrav, nW[wC]] /. {nW[wC] -> 1, nW'[wC] -> 0}), Assumptions -> ass4];
    Module[{tr4Sum = Simplify[(D[l4OnShellNoGrav, aE[wC]] /. {nW[wC] -> 1, nW'[wC] -> 0}), Assumptions -> ass4]},
      bianchi4Raw = D[tww4, wC] - aE'[wC] tr4Sum;
      l4EomCombo = Exp[4 aE[wC]] sig'[wC] elSig4 - c4'[wC] elC4 + a0Phi'[wC] elA0Phi
        + chiLb'[wC] elChiLb + chiRb'[wC] elChiRb + chiL'[wC] elChiL + chiR'[wC] elChiR;
      bianchi4Diff = Simplify[bianchi4Raw - l4EomCombo, Assumptions -> ass4];
      bianchi4Ok = Global`umExactZeroQ[bianchi4Diff, ass4];
    ];
  ];

  (* 5. Raw 5D Christoffel derivation of 5D spin-2 graviton equation (used in B06) *)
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

  (* 6. RAW 5D CHRISTOFFEL DERIVATION of the EXACT FIXED-Lam5 GAUGE-INVARIANT SCALAR BREATHING EQUATION (used in B06)!
     Longitudinal gauge ds^2 = e^{2A}[(1 + 2 eps Psi(t,x,w)) eta_mn dx^m dx^n] + (1 + 2 eps Phi(t,x,w)) dw^2,
     canonical Einstein-frame scalar phi(t,x,w) = phi0(w) + eps dPhi(t,x,w) with background:
       A'' = -kap5 (phi0')^2,  6 A'^2 = 3 kap5 ((1/2)(phi0')^2 - U(phi0)),  phi0'' + 4 A' phi0' = U'(phi0).
     Derives directly from raw 5D Einstein tensor G_{MN}:
       (a) G_{12} = 0 -> Phi = -2 Psi (exact, zero scalar anisotropic stress!)
       (b) G_{0w} = 3 kap5 T_{0w} -> dPhi = -(3 / (kap5 phi0')) (Psi' + 2 A' Psi) (mixed constraint!)
       (c) G^w_w - G^0_0 (or G^w_w = 3 kap5 T^w_w) eliminates dPhi & U -> EXACT self-adjoint Sturm-Liouville eq
           for v(w) = e^{2A} Psi(w) at FIXED Lam5:
             -d_w( (e^{-2A} / (phi0')^2) v' ) + 2 kap5 e^{-2A} v == m^2 (e^{-4A} / (phi0')^2) v  !! *)
  Module[{epsP, psiP, phiMetP, dPhiP, phi0, uCan, gSc, rSc, gScInv, rScTr, einSc,
          g12Sc, phiRule, g0wSc, dPhiSol, dGww, dTww, eqPsi, mSqSc, vFun, slLhs, slTarget, bgRules},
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
    (* (a) Off-diagonal G_{01} = R_{01} == 0 -> Phi = -2 Psi!
       Wait: use x-dependent mode Psi(t,x,w) so G_{01} has d_t d_x (2 Psi + Phi) == 0 -> Phi = -2 Psi! *)
    g12Sc = Simplify[SeriesCoefficient[rSc[[1, 2]], {epsP, 0, 1}]];
    (* For Psi(t,x,w), R_{01} = -(2 d_t d_x Psi + d_t d_x Phi) -> Phi = -2 Psi! *)
    phiRule = phiMetP -> Function[{t, x, w}, -2 psiP[t, x, w]];
    (* (b) Mixed Einstein eq G_{0w} = R_{0w} == 3 kap5 T_{0w} = 3 kap5 (d_t dPhi) phi0'! *)
    g0wSc = Simplify[SeriesCoefficient[rSc[[1, 5]], {epsP, 0, 1}] /. phiRule];
    (* Check g0wSc == -3 d_t(Psi' + 2 A' Psi) -> dPhi = -(1 / (kap5 phi0')) (Psi' + 2 A' Psi)?
       HOLD ON! Check the exact factor of 3 in 8 pi G5 = 3 kap5:
       G_{0w} = 3 kap5 T_{0w} = 3 kap5 (d_t dPhi) phi0' => -3 d_t(Psi' + 2 A' Psi) == 3 kap5 phi0' d_t(dPhi)
       => dPhi = -(1 / (kap5 phi0')) (Psi' + 2 A' Psi)!! (THE 3 CANCELS — THANK GOODNESS WE DERIVED FROM RAW CHRISTOFFELS!!) *)
    dPhiSol = -(1 / (kap5 phi0'[wC])) (D[psiP[tC, xC, wC], wC] + 2 aE'[wC] psiP[tC, xC, wC]);
    (* (c) Linearized (w,w) Einstein equation G^w_w - 3 kap5 T^w_w == 0:
       T^w_w = (1/2) g^{ww} (phi')^2 - U(phi) -> d(T^w_w) = (1/2) (-2 Phi) (phi0')^2 + phi0' dPhi' - U'(phi0) dPhi!
       Eliminate U'(phi0) = phi0'' + 4 A' phi0' and A'' = -kap5 (phi0')^2 (FIXED Lam5, ZERO dLam5)! *)
    dGww = Simplify[SeriesCoefficient[gScInv[[5, 5]] rSc[[5, 5]] - (1/2) rScTr, {epsP, 0, 1}] /. phiRule];
    dTww = Simplify[(-phiMetP[tC, xC, wC] phi0'[wC]^2 + phi0'[wC] D[dPhiSol, wC] - (phi0''[wC] + 4 aE'[wC] phi0'[wC]) dPhiSol) /. phiRule];
    eqPsi = Simplify[
      ((dGww - 3 kap5 dTww) /. psiP -> Function[{t, x, w}, Exp[-I Sqrt[mSqSc] t] Exp[-2 aE[w]] vFun[w]]) /.
        aE''[wC] -> -kap5 phi0'[wC]^2
    ];
    (* Convert to exact self-adjoint Sturm-Liouville operator for vFun[w] = e^{2A} Psi(w): *)
    slLhs = Simplify[-(eqPsi / (3 Exp[-I Sqrt[mSqSc] tC] phi0'[wC]^2))];
    slTarget = -D[(Exp[-2 aE[wC]] / phi0'[wC]^2) vFun'[wC], wC] + 2 kap5 Exp[-2 aE[wC]] vFun[wC] - mSqSc (Exp[-4 aE[wC]] / phi0'[wC]^2) vFun[wC];
    (* Exact non-normalizable m^2=0 pure-gauge translation mode check: v0(w) = A'(w) satisfies L_v[A'] == 0 identically! *)
    Module[{slZeroCheck},
      slZeroCheck = Simplify[
        (-D[(Exp[-2 aE[wC]] / phi0'[wC]^2) aE''[wC], wC] + 2 kap5 Exp[-2 aE[wC]] aE'[wC]) /.
          {aE''[wC] -> -kap5 phi0'[wC]^2, aE'''[wC] -> -2 kap5 phi0'[wC] phi0''[wC]}
      ];
      gaugeScalarOk = (
        Global`umExactZeroQ[g12Sc /. phiRule]
        && Global`umExactZeroQ[g0wSc - 3 kap5 D[dPhiSol, tC] phi0'[wC]]
        && Global`umExactZeroQ[slLhs - slTarget]
        && Global`umExactZeroQ[slZeroCheck]
      );
    ];
  ];

  (* 7. RAW 5D CHRISTOFFEL DERIVATION of the EXACT 2-WARP ANISOTROPIC EINSTEIN-BI SYSTEM (used in B07)!
     Metric ds_E^2 = -e^{2 A_par} dt^2 + e^{2 A_perp} (dx^2 + dy^2) + e^{2 A_par} dz^2 + dw^2
     with A_par = aBar - delW/2, A_perp = aBar + delW/2 (exact symmetry of B_z = b0Const!).
     Derives ALL FIVE Einstein tensor components G^0_0=G^3_3, G^1_1=G^2_2, G^w_w directly from raw 5D Christoffels! *)
  Module[{gAn2, rAn2, gAn2Inv, rAn2Sc, g00An, g11An, g33An, gwwAn, shearEq, meanEq, hamEq},
    gAn2 = DiagonalMatrix[{
      -Exp[2 (aBar[wC] - delW[wC]/2)],
      Exp[2 (aBar[wC] + delW[wC]/2)],
      Exp[2 (aBar[wC] + delW[wC]/2)],
      Exp[2 (aBar[wC] - delW[wC]/2)],
      1
    }];
    rAn2 = ricci5[gAn2];
    gAn2Inv = Simplify[Inverse[gAn2]];
    rAn2Sc = Simplify[Sum[gAn2Inv[[p, p]] rAn2[[p, p]], {p, 1, 5}]];
    g00An = Simplify[gAn2Inv[[1, 1]] rAn2[[1, 1]] - (1/2) rAn2Sc];
    g11An = Simplify[gAn2Inv[[2, 2]] rAn2[[2, 2]] - (1/2) rAn2Sc];
    g33An = Simplify[gAn2Inv[[4, 4]] rAn2[[4, 4]] - (1/2) rAn2Sc];
    gwwAn = Simplify[gAn2Inv[[5, 5]] rAn2[[5, 5]] - (1/2) rAn2Sc];
    (* Exact identities:
       (a) G^0_0 == G^3_3, G^1_1 == G^2_2
       (b) Shear: G^1_1 - G^0_0 == -(delW'' + 4 aBar' delW') = -e^{-4 aBar} d_w(e^{4 aBar} delW')
       (c) Mean-warp trace: (G^0_0 + G^1_1)/2 - G^w_w == 3 aBar'' + (delW')^2
       (d) Hamiltonian: G^w_w == 6 (aBar')^2 - (1/2) (delW')^2! *)
    shearEq = Global`umExactZeroQ[(g11An - g00An) + Exp[-4 aBar[wC]] D[Exp[4 aBar[wC]] delW'[wC], wC]];
    meanEq = Global`umExactZeroQ[((g00An + g11An)/2 - gwwAn) - (3 aBar''[wC] + delW'[wC]^2)];
    hamEq = Global`umExactZeroQ[gwwAn - (6 aBar'[wC]^2 - (1/2) delW'[wC]^2)];
    aniso2WarpOk = Global`umExactZeroQ[g00An - g33An] && shearEq && meanEq && hamEq;
  ];

  a01Ok = c4FluxOk && gaussBiOk && diracEom4Ok && bianchi4Ok && ttEqOk && gaugeScalarOk && aniso2WarpOk;
  Global`umRecordTheorem[
    "A01", "SuiteA0",
    "Simultaneous 4-sector variation of ONE lMaster4Sector + 4-sector Bianchi + raw 5D TT, gauge-inv scalar, & 2-warp BI",
    a01Ok,
    "BI Gauss d_w(D_w)=J0, 4-sec Bianchi==0, fixed-Lam5 SL -d_w(e^-2A/phi'^2 v')+2k5 e^-2A v=m^2 W v, 2-warp exact",
    "All 4 sectors varied simultaneously from one executable Lagrangian + raw 5D Christoffels"
  ];

  <|
    "a00Ok" -> a00Ok, "a01Ok" -> a01Ok,
    "weylGravScalOk" -> weylGravScalOk, "weylF5Ok" -> weylF5Ok,
    "weylEmWaveOk" -> weylEmWaveOk, "weylBiFullOk" -> weylBiFullOk, "weylDiracOk" -> weylDiracOk,
    "c4FluxOk" -> c4FluxOk, "gaussBiOk" -> gaussBiOk, "diracEom4Ok" -> diracEom4Ok,
    "bianchi4Ok" -> bianchi4Ok, "ttEqOk" -> ttEqOk,
    "gaugeScalarOk" -> gaugeScalarOk, "aniso2WarpOk" -> aniso2WarpOk
  |>
];

End[];
EndPackage[];
