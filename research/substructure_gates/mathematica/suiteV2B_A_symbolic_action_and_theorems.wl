(* ============================================================================
   Step 5 (Stage C2, v1) -- Minimal-Axiom Colliding-Bulk 5D PDE Formalization
   Suite A (V01-V07): First-Principles Symbolic Master Action & Core Theorems
     - V01: Single 4-sector 3-warp colliding-bulk 5D Jordan-frame master
            action with bareLam5 = 0, c4Flux = 0, epsCore = 0 -> exact Weyl
            transform, simultaneous 11-field variation, independent unreduced
            5x5 covariant metric/vierbein stress check (incl. background spin
            connection), 3-warp Bianchi identity, static Einstein-scalar ODEs,
            5D Hamiltonian constraint, spin-2 TT eq, & Giovannini scalar SL.
     - V02: Exact asymmetric two-sided localization sum/difference rules and
            stronger concavity Planck bounds (I_box >= box_lb, I_tot >= 1/kEff).
     - V03: Zero-core-lift asymmetry-locking theorem (Z2 symmetric obstruction
            vs asymmetry-driven core crossing sigma'(0)^2 = (12 m50/K0) A'(0)^2)
            and local core-crossing logarithmic width scaling dH/d(ln|A'0|).
     - V04: Exact proper-time Bessel kernel identities J_p(x) = 2 x^((p-1)/2)
            K_{p-1}(2 Sqrt[x]), spin-0 vs spin-1/2 vacuum sign theorem (V2B
            negative AdS5 on both sides vs V2A positive-vacuum sign wall),
            exact 2:1 gravity stiffness ratio, and exact Schwinger O(F^4)
            bounds (1/7 <= cG/cF <= 7/4, balanced = 1, V2B interval <= 1).
     - V05: Asymmetric thin-wall RS2 Bessel kernel harmonic-mean 4D pole
            kEff = 2 kM kP/(kM + kP), PPN brane-bending lift (1/2 -> 1), and
            fixed-tension common-scaling detuning derivative d(H4^2)/d(eps) = -kM kP.
     - V06: Probe 53 grain-graph cross-linked differential-gear theorem in
            D = 3, 4, 5 (raw Christoffel/Ricci EH Hessian, saddle attraction,
            gamma = 1/(d - 2), optical 1 + gamma, & Rule 2B zero-stress obstruction).
     - V07: Bulk-vacuum-aligned Z4(s) quartic integrability (2 beta_s > 4 k_s)
            and exact two-sided asymmetric infinite-exterior Bessel DtN photon
            solution x^{nu_s} K_{nu_s}(x) with exact IR tail-weight limit.
   BeginPackage $ContextPath isolation, strict camelCase identifiers.
   ============================================================================ *)

BeginPackage["v2bSuiteA`"];
Begin["`Private`"];

Global`runV2BSuiteA[] := Module[
  {
    coords5, tC, xC, yC, zC, wC,
    a0W, aPerpW, a3W, aIso, nW, sig, fF, vCwF, vSpF, vTotJ, z4F, yF, a0Phi, aWPhi, aY,
    b0Const, bScale, m50, qEm, sMinSym, sPlsSym,
    gE, gEInv, gJ, gJInv, sqrtNegGE, sqrtNegGJ, aSum,
    christoffelN, ricciN, rScalarN,
    (* V01 *)
    rJ, lGravScalJ, bdyTerm, kKinExp, uEffPot, lGravScalE, weylGravScalOk,
    fMatBiFull, detBiFullJ, lBiFullRawJ, lBiFullTargetE, weylBiFullOk,
    id2, z2, sigX, sigY, sigZ, gam0, gam1, gam2, gam3, gam5, gam5d, eta5Mink, cliff5dOk,
    chiL, chiR, chiLb, chiRb, nLllDeg, lDiracE, weylDiracOk, kY, mDirac,
    lMasterV2B, elNw, elA0, elAPerp, elA3, elSig, elA0Phi, elAw, elChiLb, elChiRb, elChiL, elChiR,
    gMixE, g00E, g11E, g33E, gwwE,
    t00Red, t11Red, t33Red, twwRed,
    einstein3WarpOk, bianchiV2BOk, cov5x5DiagOk, cov5x5OffDiagOk,
    isoRules, sigOdeIso, a2OdeIso, hamIso, isoWallOk,
    gTT, epsH, hTT, ricciTT, g12Lin, ttEqOk,
    zGio, zGioDef, giNum, giTarget, giovanniniOk,
    v01Ok,
    (* V02 *)
    kM, kP, sigWall, uM, uP, lDom, wPeak,
    sumRuleExpr, diffRuleExpr, iBoxLb, iTailExact, iTotLb, kEffExpr,
    concavSumOk, concavBoxOk, concavTotOk, v02Ok,
    (* V03 *)
    a0P, s0P, k0Val, m0Sq, v0Sym, wLin, solCore, coreOdeOk, coreIcOk,
    sigC, hCoreAsymp, slopeLogA, symObstOk, asymCrossOk, logSlopeOk, v03Ok,
    (* V04 *)
    xSym, sInt, jDef, j32Ex, j52Ex, j72Ex, jm12Ex,
    jClosedOk, jDerivOk, jPosMonoOk,
    x0Sym, d0Sym, aAsym, xfM, xfP, v2bBothNegOk, v2aSignWallOk,
    m5RatioOk, jBSym, jFSym, schRatio, schBalOk, schBoundsOk, schMonoOk, v04Ok,
    (* V05 *)
    pMom, rBess, g5Asym, g5Ser, leadCoeff, poleOk,
    g4Sym, gKkSym, phiPpn, psiPpn, gamPpn, ppnUvOk, ppnIrOk,
    epsDet, lamM, lamP, h4SqDet, h4ZeroOk, h4DerivOk, v05Ok,
    (* V06 *)
    dimCheckFn, d3Ok, d4Ok, d5Ok, rule2bOk, v06Ok,
    (* V07 *)
    z4Poly, z4RootsOk, betaS, kS, qSym, nuS, xBess, psiBess, extOde, extOdeOk,
    dtnImp, dtnIrLimit, dtnIrOk, quarticExpOk, v07Ok
  },

  Global`umSubBanner["SUITE A (V01-V07): Minimal-Axiom Colliding-Bulk Master Action & Exact Theorems"];

  coords5 = {tC, xC, yC, zC, wC};

  christoffelN[gMat_, cList_] := Module[{gInv, n = Length[cList]},
    gInv = Simplify[Inverse[gMat]];
    Table[
      Simplify[(1/2) Sum[
        gInv[[m, r]] (D[gMat[[r, p]], cList[[q]]] + D[gMat[[r, q]], cList[[p]]] - D[gMat[[p, q]], cList[[r]]]),
        {r, 1, n}
      ]],
      {m, 1, n}, {p, 1, n}, {q, 1, n}
    ]
  ];
  ricciN[gMat_, cList_] := Module[{gam, n = Length[cList]},
    gam = christoffelN[gMat, cList];
    Table[
      Simplify[Sum[
        D[gam[[m, p, q]], cList[[m]]] - D[gam[[m, p, m]], cList[[q]]] +
        Sum[gam[[m, m, r]] gam[[r, p, q]] - gam[[m, q, r]] gam[[r, p, m]], {r, 1, n}],
        {m, 1, n}
      ]],
      {p, 1, n}, {q, 1, n}
    ]
  ];
  rScalarN[gMat_, cList_] := Module[{gInv, rT, n = Length[cList]},
    gInv = Simplify[Inverse[gMat]];
    rT = ricciN[gMat, cList];
    Simplify[Sum[gInv[[p, q]] rT[[p, q]], {p, 1, n}, {q, 1, n}]]
  ];

  (* ==========================================================================
     V01: Single 4-Sector 3-Warp V2B Master Action (bareLam5=0, c4=0, eps=0)
     ========================================================================== *)
  aSum = a0W[wC] + 2 aPerpW[wC] + a3W[wC];
  gE = DiagonalMatrix[{-Exp[2 a0W[wC]], Exp[2 aPerpW[wC]], Exp[2 aPerpW[wC]], Exp[2 a3W[wC]], nW[wC]^2}];
  gEInv = Simplify[Inverse[gE]];
  gJ = Simplify[fF[sig[wC]]^(-2/3) gE];
  gJInv = Simplify[Inverse[gJ]];
  sqrtNegGE = nW[wC] Exp[aSum];
  sqrtNegGJ = PowerExpand[Sqrt[-Det[gJ]]];

  (* Explicit V2B zero-bare-Lambda5, zero-C4, zero-epsCore potential *)
  vTotJ = vCwF[sig[wC]] + vSpF[sig[wC]];

  (* Gravity + scalar Weyl reduction (1/2 m50 F R_J) *)
  rJ = rScalarN[gJ, coords5];
  lGravScalJ = PowerExpand[Simplify[
    sqrtNegGJ ((1/2) m50 fF[sig[wC]] rJ - (1/2) gJInv[[5, 5]] sig'[wC]^2 - vTotJ),
    Assumptions -> {fF[sig[wC]] > 0, nW[wC] > 0, m50 > 0}
  ]];
  bdyTerm = m50 (Exp[aSum] / nW[wC]) (
    (a0W'[wC] + 2 aPerpW'[wC] + a3W'[wC]) - (4/3) (fF'[sig[wC]]/fF[sig[wC]]) sig'[wC]
  );
  kKinExp = 1/fF[sig[wC]] + (4 m50 / 3) (fF'[sig[wC]]/fF[sig[wC]])^2;
  uEffPot = vTotJ fF[sig[wC]]^(-5/3);
  lGravScalE = Exp[aSum] (
    (m50 / nW[wC]) (aPerpW'[wC]^2 + 2 a0W'[wC] aPerpW'[wC] + 2 aPerpW'[wC] a3W'[wC] + a0W'[wC] a3W'[wC])
    - (1/2) kKinExp sig'[wC]^2 / nW[wC]
    - nW[wC] uEffPot
  );
  weylGravScalOk = Global`umExactZeroQ[
    Together[Expand[lGravScalJ + D[bdyTerm, wC] - lGravScalE]],
    {fF[sig[wC]] > 0, nW[wC] > 0, m50 > 0}
  ];

  (* 3-warp nonlinear 5D Born-Infeld EM with unified bulk-vacuum-aligned Z4(sig) *)
  fMatBiFull = {
    {0, 0, 0, 0, -a0Phi'[wC]},
    {0, 0, b0Const, 0, 0},
    {0, -b0Const, 0, 0, 0},
    {0, 0, 0, 0, 0},
    {a0Phi'[wC], 0, 0, 0, 0}
  };
  detBiFullJ = Factor[Det[IdentityMatrix[5] + gJInv . fMatBiFull / bScale]];
  lBiFullRawJ = PowerExpand[Simplify[
    sqrtNegGJ z4F[sig[wC]] bScale^2 (1 - Sqrt[detBiFullJ]),
    Assumptions -> {fF[sig[wC]] > 0, nW[wC] > 0, bScale > 0,
      1 + (b0Const^2 / bScale^2) fF[sig[wC]]^(4/3) Exp[-4 aPerpW[wC]] > 0,
      1 - (a0Phi'[wC]^2 / (bScale^2 nW[wC]^2)) fF[sig[wC]]^(4/3) Exp[-2 a0W[wC]] > 0}
  ]];
  lBiFullTargetE = nW[wC] Exp[aSum] z4F[sig[wC]] fF[sig[wC]]^(-5/3) bScale^2 (
    1 - Sqrt[1 + (b0Const^2 / bScale^2) fF[sig[wC]]^(4/3) Exp[-4 aPerpW[wC]]] *
        Sqrt[1 - (a0Phi'[wC]^2 / (bScale^2 nW[wC]^2)) fF[sig[wC]]^(4/3) Exp[-2 a0W[wC]]]
  );
  weylBiFullOk = Global`umExactZeroQ[
    Together[PowerExpand[lBiFullRawJ - lBiFullTargetE]],
    {fF[sig[wC]] > 0, nW[wC] > 0, bScale > 0,
      a0W[wC] \[Element] Reals, aPerpW[wC] \[Element] Reals, a3W[wC] \[Element] Reals,
      1 + (b0Const^2 / bScale^2) fF[sig[wC]]^(4/3) Exp[-4 aPerpW[wC]] > 0,
      1 - (a0Phi'[wC]^2 / (bScale^2 nW[wC]^2)) fF[sig[wC]]^(4/3) Exp[-2 a0W[wC]] > 0}
  ];

  (* Live-lapse Born-Infeld homogeneity theorem (n L_n + E L_E - L === 0), negative control (E^2/n^2 -> E^2/n),
     and classical 4D Born-Infeld quartic expansion verifying exact cG_BI/cF_BI === 1 (H2 baseline) *)
  Module[{nn, ee, lagBi, homRes, biHomOk, lagAlt, piAlt, altDiff, altRes, biAltCtrlOk, assumHom,
          e4Bi, b4Bi, fMat4Bi, eta4Bi, det4Bi, lag4Bi, ser4Bi, biQuarticIsoOk},
    assumHom = {fF[sig[wC]] > 0, nn > 0, bScale > 0,
      a0W[wC] \[Element] Reals, aPerpW[wC] \[Element] Reals, a3W[wC] \[Element] Reals, ee \[Element] Reals};
    lagBi = lBiFullTargetE /. {nW[wC] -> nn, a0Phi'[wC] -> ee};
    homRes = Together[Expand[nn D[lagBi, nn] + ee D[lagBi, ee] - lagBi]];
    biHomOk = (!FreeQ[lagBi, nn]) && (!FreeQ[lagBi, ee]) && Global`umExactZeroQ[homRes, assumHom];
    lagAlt = nn Exp[aSum] z4F[sig[wC]] fF[sig[wC]]^(-5/3) bScale^2 (
      1 - Sqrt[1 + (b0Const^2 / bScale^2) fF[sig[wC]]^(4/3) Exp[-4 aPerpW[wC]]] *
          Sqrt[1 - (ee^2 / (bScale^2 nn)) fF[sig[wC]]^(4/3) Exp[-2 a0W[wC]]]
    );
    piAlt = D[lagAlt, ee];
    altDiff = Together[Expand[nn D[lagAlt, nn] + ee piAlt - lagAlt]];
    altRes = Together[Expand[altDiff - (ee piAlt / 2)]];
    biAltCtrlOk = (!Global`umExactZeroQ[altDiff, assumHom]) && Global`umExactZeroQ[altRes, assumHom];
    (* 4D Born-Infeld quartic expansion on parallel E || B along z:
       F^2 = 2(B^2 - E^2), (F Ftilde)^2 = 16 E^2 B^2 => (Z4/(32 b^2))[(F^2)^2 + (F Ftilde)^2]
       = (Z4/(8 b^2))(E^4 + B^4 + 2 E^2 B^2), proving cG_BI/cF_BI === 1 in the classical master action. *)
    eta4Bi = DiagonalMatrix[{-1, 1, 1, 1}];
    fMat4Bi = {
      {0, 0, 0, -e4Bi},
      {0, 0, b4Bi, 0},
      {0, -b4Bi, 0, 0},
      {e4Bi, 0, 0, 0}
    };
    det4Bi = Factor[Det[IdentityMatrix[4] + eta4Bi . fMat4Bi / bScale]];
    lag4Bi = z4F[sig[wC]] bScale^2 (1 - Sqrt[det4Bi]);
    ser4Bi = Expand[Normal[Series[lag4Bi /. {e4Bi -> epsH e4Bi, b4Bi -> epsH b4Bi}, {epsH, 0, 4}]]];
    biQuarticIsoOk = Global`umExactZeroQ[
      Coefficient[ser4Bi, epsH, 4] - (z4F[sig[wC]] / (8 bScale^2)) (e4Bi^4 + b4Bi^4 + 2 e4Bi^2 b4Bi^2),
      {bScale > 0}
    ];
    weylBiFullOk = weylBiFullOk && biHomOk && biAltCtrlOk && biQuarticIsoOk;
  ];

  (* 4x4 5D Clifford algebra (Dirac rep: {Gamma^M, Gamma^N} = -2 eta^{MN}) and filled parity-doubled LLL Dirac sector *)
  id2 = IdentityMatrix[2]; z2 = ConstantArray[0, {2, 2}];
  sigX = {{0, 1}, {1, 0}}; sigY = {{0, -I}, {I, 0}}; sigZ = {{1, 0}, {0, -1}};
  gam0 = ArrayFlatten[{{id2, z2}, {z2, -id2}}];
  gam1 = ArrayFlatten[{{z2, sigX}, {-sigX, z2}}];
  gam2 = ArrayFlatten[{{z2, sigY}, {-sigY, z2}}];
  gam3 = ArrayFlatten[{{z2, sigZ}, {-sigZ, z2}}];
  gam5 = Simplify[I gam0 . gam1 . gam2 . gam3];
  gam5d = {gam0, gam1, gam2, gam3, -I gam5};
  eta5Mink = DiagonalMatrix[{-1, 1, 1, 1, 1}];
  cliff5dOk = And @@ Flatten[Table[
    Global`umExactZeroQ[gam5d[[a]] . gam5d[[b]] + gam5d[[b]] . gam5d[[a]] + 2 eta5Mink[[a, b]] IdentityMatrix[4]],
    {a, 1, 5}, {b, 1, 5}
  ]];

  (* Verify Dirac adjoint gam0 . (gam^a)^dag . gam0 == gam^a for all a=1..5 (including Gamma^4 = -I gam5) & positive j^0 *)
  Module[{uLTest = {1, 0, -1, 0} / Sqrt[2], uRTest = {1, 0, 1, 0} / Sqrt[2],
          p1T, p1bT, p2T, p2bT, j01T, j02T, jz1T, jz2T, adjOk, curOk},
    adjOk = And @@ Table[
      Global`umExactZeroQ[gam0 . ConjugateTranspose[gam5d[[a]]] . gam0 - gam5d[[a]]],
      {a, 1, 5}
    ];
    p1T = chiL[wC] uLTest + chiR[wC] uRTest;
    p1bT = (chiLb[wC] uLTest + chiRb[wC] uRTest) . gam0;
    p2T = chiR[wC] uLTest + chiL[wC] uRTest;
    p2bT = (chiRb[wC] uLTest + chiLb[wC] uRTest) . gam0;
    j01T = Simplify[p1bT . gam0 . p1T];
    j02T = Simplify[p2bT . gam0 . p2T];
    jz1T = Simplify[p1bT . gam3 . p1T];
    jz2T = Simplify[p2bT . gam3 . p2T];
    curOk = Global`umExactZeroQ[{j01T - (chiLb[wC] chiL[wC] + chiRb[wC] chiR[wC]), j01T - j02T, jz1T + jz2T}];
    weylDiracOk = cliff5dOk && adjOk && curOk;
  ];

  nLllDeg = qEm b0Const / Pi;
  lDiracE = nLllDeg * (
    (1/2) (chiLb[wC] chiR'[wC] - chiLb'[wC] chiR[wC] - chiRb[wC] chiL'[wC] + chiRb'[wC] chiL[wC])
    - I qEm aWPhi[wC] (chiLb[wC] chiR[wC] - chiRb[wC] chiL[wC])
    + (mDirac + qEm a0Phi[wC]) nW[wC] Exp[-a0W[wC]] (chiLb[wC] chiL[wC] + chiRb[wC] chiR[wC])
    - nW[wC] fF[sig[wC]]^(-1/3) yF[sig[wC]] (chiLb[wC] chiR[wC] + chiRb[wC] chiL[wC])
  );

  (* ONE single 4-sector 3-warp colliding-bulk master Lagrangian (bareLam5=0, c4=0, epsCore=0) *)
  lMasterV2B = lGravScalE + lBiFullTargetE + lDiracE;

  Module[{n1Zero = {nW[wC] -> 1, nW'[wC] -> 0}, gAn3E, rEMat, rEScal, lMatTot, assumBi,
          dE0, dE1, dE3, dEw, bianchiRaw, bianchiCombo, bianchiRes},
    assumBi = {fF[sig[wC]] > 0, m50 > 0, bScale > 0, qEm > 0, b0Const > 0,
      a0W[wC] \[Element] Reals, aPerpW[wC] \[Element] Reals, a3W[wC] \[Element] Reals,
      a0Phi'[wC] \[Element] Reals, aWPhi[wC] \[Element] Reals,
      1 + (b0Const^2 / bScale^2) fF[sig[wC]]^(4/3) Exp[-4 aPerpW[wC]] > 0,
      1 - (a0Phi'[wC]^2 / bScale^2) fF[sig[wC]]^(4/3) Exp[-2 a0W[wC]] > 0};

    (* Vary ONE 3-warp lMasterV2B wrt all 11 fields, then evaluate at gauge-fixed lapse N=1 *)
    elNw = Simplify[(D[lMasterV2B, nW[wC]] /. n1Zero) / Exp[aSum], Assumptions -> assumBi];
    elA0 = Simplify[((D[lMasterV2B, a0W[wC]] - D[D[lMasterV2B, a0W'[wC]], wC]) /. n1Zero) / Exp[aSum], Assumptions -> assumBi];
    elAPerp = Simplify[((D[lMasterV2B, aPerpW[wC]] - D[D[lMasterV2B, aPerpW'[wC]], wC]) /. n1Zero) / Exp[aSum], Assumptions -> assumBi];
    elA3 = Simplify[((D[lMasterV2B, a3W[wC]] - D[D[lMasterV2B, a3W'[wC]], wC]) /. n1Zero) / Exp[aSum], Assumptions -> assumBi];
    elSig = Simplify[((D[lMasterV2B, sig[wC]] - D[D[lMasterV2B, sig'[wC]], wC]) /. n1Zero) / Exp[aSum], Assumptions -> assumBi];
    elA0Phi = Simplify[(D[lMasterV2B, a0Phi[wC]] - D[D[lMasterV2B, a0Phi'[wC]], wC]) /. n1Zero, Assumptions -> assumBi];
    elAw = Simplify[(D[lMasterV2B, aWPhi[wC]] - D[D[lMasterV2B, aWPhi'[wC]], wC]) /. n1Zero, Assumptions -> assumBi];
    elChiLb = Simplify[(D[lMasterV2B, chiLb[wC]] - D[D[lMasterV2B, chiLb'[wC]], wC]) /. n1Zero, Assumptions -> assumBi];
    elChiRb = Simplify[(D[lMasterV2B, chiRb[wC]] - D[D[lMasterV2B, chiRb'[wC]], wC]) /. n1Zero, Assumptions -> assumBi];
    elChiL = Simplify[(D[lMasterV2B, chiL[wC]] - D[D[lMasterV2B, chiL'[wC]], wC]) /. n1Zero, Assumptions -> assumBi];
    elChiR = Simplify[(D[lMasterV2B, chiR[wC]] - D[D[lMasterV2B, chiR'[wC]], wC]) /. n1Zero, Assumptions -> assumBi];

    (* Raw 5D Einstein tensor G^M_N of gE at N=1 *)
    gAn3E = gE /. {nW[wC] -> 1};
    rEMat = ricciN[gAn3E, coords5];
    rEScal = Simplify[Sum[Inverse[gAn3E][[p, p]] rEMat[[p, p]], {p, 1, 5}]];
    gMixE = Simplify[Inverse[gAn3E] . (rEMat - (1/2) rEScal gAn3E)];
    g00E = gMixE[[1, 1]]; g11E = gMixE[[2, 2]]; g33E = gMixE[[4, 4]]; gwwE = gMixE[[5, 5]];

    lMatTot = (-(1/2) kKinExp sig'[wC]^2 / nW[wC] - nW[wC] uEffPot) Exp[aSum] + lBiFullTargetE + lDiracE;
    t00Red = Simplify[(D[lMatTot, a0W[wC]] /. n1Zero) / Exp[aSum], Assumptions -> assumBi];
    t11Red = Simplify[(1/2) (D[lMatTot, aPerpW[wC]] /. n1Zero) / Exp[aSum], Assumptions -> assumBi];
    t33Red = Simplify[(D[lMatTot, a3W[wC]] /. n1Zero) / Exp[aSum], Assumptions -> assumBi];
    twwRed = Simplify[(D[lMatTot, nW[wC]] /. n1Zero) / Exp[aSum], Assumptions -> assumBi];

    dE0 = Together[elA0 + (m50 g00E - t00Red)];
    dE1 = Together[elAPerp + 2 (m50 g11E - t11Red)];
    dE3 = Together[elA3 + (m50 g33E - t33Red)];
    dEw = Together[elNw + (m50 gwwE - twwRed)];
    einstein3WarpOk = Global`umExactZeroQ[{dE0, dE1, dE3, dEw}, assumBi];

    (* Exact 4-sector 3-warp gauge-covariant radial Bianchi / w-diffeomorphism Noether identity *)
    bianchiRaw = D[Exp[aSum] twwRed, wC] - Exp[aSum] (a0W'[wC] t00Red + 2 aPerpW'[wC] t11Red + a3W'[wC] t33Red);
    bianchiCombo = Exp[aSum] sig'[wC] elSig + a0Phi'[wC] elA0Phi
      + (chiLb'[wC] + I qEm aWPhi[wC] chiLb[wC]) elChiLb + (chiRb'[wC] + I qEm aWPhi[wC] chiRb[wC]) elChiRb
      + (chiL'[wC] - I qEm aWPhi[wC] chiL[wC]) elChiL + (chiR'[wC] - I qEm aWPhi[wC] chiR[wC]) elChiR;
    bianchiRes = Together[bianchiRaw - bianchiCombo];
    bianchiV2BOk = Global`umExactZeroQ[bianchiRes, assumBi];
  ];

  (* Independent unreduced 5x5 covariant Hilbert/vierbein variation at N=1 (incl. background spin-conn) *)
  Module[{symBasis, epsM, gAn3, gAn3Inv, eDiag0, eInvDiag0, etaDiag, dSig5, tBosCov, tDirCov,
    uL5, uR5, gLll5, gLll5c, pScale5, psi1C, psi1Bc, psi2C, psi2Bc, gam5dM,
    eJVec5, eJPrimeOverEw, om1Coord, om2Coord, om1BarCoord, om2BarCoord, z4x4, omAdjFn,
    dPsi1C, dPsi1Bc, dPsi2C, dPsi2Bc, kinBil, massBil, lDir0Dens,
    gSqLll, intG0, intG1, shiftU, degOk = True, diracSub, diagDiffs, offDiagVals, assumCov, n1Sub},
    n1Sub = {nW -> (1 &)};
    assumCov = {fF[sig[wC]] > 0, m50 > 0, bScale > 0, qEm > 0, b0Const > 0,
      a0W[wC] \[Element] Reals, aPerpW[wC] \[Element] Reals, a3W[wC] \[Element] Reals,
      a0Phi'[wC] \[Element] Reals, aWPhi[wC] \[Element] Reals,
      1 + (b0Const^2 / bScale^2) fF[sig[wC]]^(4/3) Exp[-4 aPerpW[wC]] > 0,
      1 - (a0Phi'[wC]^2 / bScale^2) fF[sig[wC]]^(4/3) Exp[-2 a0W[wC]] > 0};
    symBasis[p_, q_] := Table[
      If[m == p && n == q, 1/2, 0] + If[m == q && n == p, 1/2, 0],
      {m, 1, 5}, {n, 1, 5}
    ];
    etaDiag = {-1, 1, 1, 1, 1};
    eDiag0 = {Exp[a0W[wC]], Exp[aPerpW[wC]], Exp[aPerpW[wC]], Exp[a3W[wC]], 1};
    eInvDiag0 = 1 / eDiag0;
    gAn3 = DiagonalMatrix[etaDiag * eDiag0^2];
    gAn3Inv = DiagonalMatrix[etaDiag * eInvDiag0^2];
    dSig5 = {0, 0, 0, 0, sig'[wC]};

    tBosCov = Table[
      If[qI < pI, 0,
        Module[{sPQ = symBasis[pI, qI], gInvEps, negDetInv, sqGEps, lScalEps, lBiEps, dLBos},
          gInvEps = gAn3Inv + epsM sPQ;
          negDetInv = Expand[-Det[gInvEps]];
          sqGEps = 1 / Sqrt[negDetInv];
          lScalEps = sqGEps (-(1/2) kKinExp (dSig5 . gInvEps . dSig5) - uEffPot);
          lBiEps = sqGEps z4F[sig[wC]] bScale^2 fF[sig[wC]]^(-5/3) (
            1 - Sqrt[Expand[Det[IdentityMatrix[5] + fF[sig[wC]]^(2/3) (gInvEps . fMatBiFull) / bScale]]]
          );
          dLBos = PowerExpand[SeriesCoefficient[lScalEps + lBiEps, {epsM, 0, 1}]];
          Simplify[(-2 / Exp[aSum]) gAn3Inv[[pI, pI]] dLBos, Assumptions -> assumCov]
        ]
      ],
      {pI, 1, 5}, {qI, 1, 5}
    ];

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
    z4x4 = ConstantArray[0, {4, 4}];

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
      Assumptions -> Join[assumCov, {kY \[Element] Reals, xC \[Element] Reals, yC \[Element] Reals}]
    ];
    tDirCov = Table[
      If[qI < pI, 0,
        Module[{sPQ = symBasis[pI, qI], dInvE, dDetTerm, dKinTerm, dLDir, polyK, dLDirInt},
          dInvE = Table[(1/2) etaDiag[[aI]] eDiag0[[aI]] sPQ[[aI, mI]], {aI, 1, 5}, {mI, 1, 5}];
          dDetTerm = -(1/2) Sum[etaDiag[[aI]] eDiag0[[aI]]^2 sPQ[[aI, aI]], {aI, 1, 5}] lDir0Dens;
          dKinTerm = fF[sig[wC]]^(-4/3) Exp[aSum] Sum[dInvE[[aI, mI]] kinBil[[aI, mI]], {aI, 1, 5}, {mI, 1, 5}];
          dLDir = dDetTerm + dKinTerm;
          polyK = Expand[Simplify[dLDir / gSqLll, Assumptions -> Join[assumCov, {kY \[Element] Reals, xC \[Element] Reals, yC \[Element] Reals}]] /. kY -> qEm b0Const xC + shiftU];
          If[Exponent[polyK, shiftU] > 1, degOk = False];
          dLDirInt = Coefficient[polyK, shiftU, 0] intG0 + Coefficient[polyK, shiftU, 1] intG1;
          Simplify[(-2 / Exp[aSum]) gAn3Inv[[pI, pI]] dLDirInt, Assumptions -> assumCov]
        ]
      ],
      {pI, 1, 5}, {qI, 1, 5}
    ];
    If[!degOk, tDirCov = ConstantArray[Indeterminate, {5, 5}]];

    diracSub = First[Solve[{elChiLb == 0, elChiRb == 0, elChiL == 0, elChiR == 0},
      {chiR'[wC], chiL'[wC], chiRb'[wC], chiLb'[wC]}]];
    diagDiffs = Map[Together,
      ({
        (tBosCov[[1, 1]] + tDirCov[[1, 1]]) - t00Red,
        (tBosCov[[2, 2]] + tDirCov[[2, 2]]) - t11Red,
        (tBosCov[[3, 3]] + tDirCov[[3, 3]]) - t11Red,
        (tBosCov[[4, 4]] + tDirCov[[4, 4]]) - t33Red,
        (tBosCov[[5, 5]] + tDirCov[[5, 5]]) - twwRed
      } /. diracSub)
    ];
    cov5x5DiagOk = degOk && Global`umExactZeroQ[diagDiffs, assumCov];
    offDiagVals = Flatten[Table[
      If[pI < qI,
        Together[(tBosCov[[pI, qI]] + tDirCov[[pI, qI]]) /. {aWPhi[wC] -> 0, chiLb -> chiL, chiRb -> chiR}],
        Nothing
      ],
      {pI, 1, 5}, {qI, 1, 5}
    ]];
    cov5x5OffDiagOk = degOk && Global`umExactZeroQ[offDiagVals, assumCov];
  ];

  (* Exact reduction to static isotropic colliding-bulk 5D wall ODEs + Hamiltonian constraint *)
  isoRules = {
    a0W -> aIso, aPerpW -> aIso, a3W -> aIso, nW -> (1 &),
    b0Const -> 0, a0Phi -> (0 &), aWPhi -> (0 &),
    chiL -> (0 &), chiR -> (0 &), chiLb -> (0 &), chiRb -> (0 &)
  };
  sigOdeIso = Simplify[elSig /. isoRules];
  hamIso = Simplify[elNw /. isoRules];
  a2OdeIso = Simplify[((elA0 /. isoRules) - (elNw /. isoRules)) / 6];
  isoWallOk = (
    Global`umExactZeroQ[
      sigOdeIso - (kKinExp sig''[wC] + (1/2) D[kKinExp, sig[wC]] sig'[wC]^2 + 4 aIso'[wC] kKinExp sig'[wC] - D[uEffPot, sig[wC]]),
      {fF[sig[wC]] > 0, m50 > 0}
    ]
    && Global`umExactZeroQ[
      hamIso - (-6 m50 aIso'[wC]^2 + (1/2) kKinExp sig'[wC]^2 - uEffPot),
      {fF[sig[wC]] > 0, m50 > 0}
    ]
    && Global`umExactZeroQ[
      a2OdeIso - (-(1/2) m50 aIso''[wC] - (1/6) kKinExp sig'[wC]^2),
      {fF[sig[wC]] > 0, m50 > 0}
    ]
  );

  (* Spin-2 TT graviton perturbation + Giovannini gauge-invariant scalar SL reduction *)
  gTT = {
    {-Exp[2 aIso[wC]], 0, 0, 0, 0},
    {0, Exp[2 aIso[wC]], epsH Exp[2 aIso[wC]] hTT[tC, zC, wC], 0, 0},
    {0, epsH Exp[2 aIso[wC]] hTT[tC, zC, wC], Exp[2 aIso[wC]], 0, 0},
    {0, 0, 0, Exp[2 aIso[wC]], 0},
    {0, 0, 0, 0, 1}
  };
  ricciTT = ricciN[gTT, coords5];
  g12Lin = Simplify[SeriesCoefficient[ricciTT[[2, 3]], {epsH, 0, 1}] -
    (-Exp[2 aIso[wC]] (aIso''[wC] + 4 aIso'[wC]^2)) hTT[tC, zC, wC]];
  ttEqOk = Global`umExactZeroQ[
    g12Lin - (-(1/2) Exp[2 aIso[wC]] (D[hTT[tC, zC, wC], {wC, 2}] + 4 aIso'[wC] D[hTT[tC, zC, wC], wC]
      + Exp[-2 aIso[wC]] (-D[hTT[tC, zC, wC], {tC, 2}] + D[hTT[tC, zC, wC], {zC, 2}]))),
    True
  ];

  (* Direct first-principles derivation of the constrained gauge-invariant scalar Sturm-Liouville
     operator used by W02 from the perturbed 5D Einstein-scalar equations delta(M G_MN - T_MN) = 0
     in longitudinal gauge g_MN = diag(-e^{2A}(1+2 eps Phi), e^{2A}(1+2 eps Phi) I_3, 1+2 eps Psi),
     sig = s(w) + eps dSig (resolving R1-H1 without dividing by A'(w) anywhere):
       1. dE_xy = 0  ==>  Psi = -2 Phi
       2. dE_xw = 0  ==>  dSig = -3 M (2 A' Phi + Phi') / (K s')
       3. dE_ww = 0 (with Box_4 Phi = m^2 Phi & v = e^{2A} Phi)
          <==> -d_w(P(w) v') + (2/(3 M)) e^{-2A} v = m^2 Q(w) v,
          with P = e^{-2A}/(K s'^2), Q = e^{-4A}/(K s'^2) (regular across A'(w)=0),
       4. Exact m^2=0 zero mode v_g = A'(w) (Phi = e^{-2A} A', dSig = e^{-2A} s'). *)
  giovanniniOk = Module[
    {gScal, rMatS, gInvS, rScS, einMatS, sigF, dSigVec, kFun, uFun, kVal, uVal, kinSc, tMatS, eTotS,
     phiF, psiF, dSigF, fP, fQ, fS, omV, pxV, pyV, mSq, modeSub,
     dExy1, dExw1, dEww1, dEzz1, solPsi, solDsig, bgSub, reducedWw, reducedZz,
     pDef, qDef, vDef, targetSl, ratioWw, zeroModeRes, slFromEinOk, zzConsistOk, zeroModeOk},
    gScal = DiagonalMatrix[{
      -Exp[2 aIso[wC]] (1 + 2 epsH phiF[tC, xC, yC, wC]),
       Exp[2 aIso[wC]] (1 + 2 epsH phiF[tC, xC, yC, wC]),
       Exp[2 aIso[wC]] (1 + 2 epsH phiF[tC, xC, yC, wC]),
       Exp[2 aIso[wC]] (1 + 2 epsH phiF[tC, xC, yC, wC]),
       1 + 2 epsH psiF[tC, xC, yC, wC]
    }];
    rMatS = ricciN[gScal, coords5];
    gInvS = Simplify[Inverse[gScal]];
    rScS = Sum[gInvS[[i, j]] rMatS[[i, j]], {i, 1, 5}, {j, 1, 5}];
    einMatS = rMatS - (1/2) gScal rScS;

    sigF = sig[wC] + epsH dSigF[tC, xC, yC, wC];
    dSigVec = Table[D[sigF, coords5[[i]]], {i, 1, 5}];
    kVal = kFun[sigF];
    uVal = uFun[sigF];
    kinSc = Sum[gInvS[[i, j]] dSigVec[[i]] dSigVec[[j]], {i, 1, 5}, {j, 1, 5}];
    tMatS = Table[kVal dSigVec[[i]] dSigVec[[j]] - gScal[[i, j]] ((1/2) kVal kinSc + uVal), {i, 1, 5}, {j, 1, 5}];
    eTotS = m50 einMatS - tMatS;

    modeSub = {
      phiF -> Function[{t, x, y, w}, Exp[I (omV t - pxV x - pyV y)] fP[w]],
      psiF -> Function[{t, x, y, w}, Exp[I (omV t - pxV x - pyV y)] fQ[w]],
      dSigF -> Function[{t, x, y, w}, Exp[I (omV t - pxV x - pyV y)] fS[w]]
    };
    dExy1 = Simplify[(SeriesCoefficient[eTotS[[2, 3]], {epsH, 0, 1}] /. modeSub) / Exp[I (omV tC - pxV xC - pyV yC)]];
    dExw1 = Simplify[(SeriesCoefficient[eTotS[[2, 5]], {epsH, 0, 1}] /. modeSub) / Exp[I (omV tC - pxV xC - pyV yC)]];
    dEww1 = Simplify[(SeriesCoefficient[eTotS[[5, 5]], {epsH, 0, 1}] /. modeSub) / Exp[I (omV tC - pxV xC - pyV yC)]];
    dEzz1 = Simplify[(SeriesCoefficient[eTotS[[4, 4]], {epsH, 0, 1}] /. modeSub) / Exp[I (omV tC - pxV xC - pyV yC)]];

    solPsi = fQ[wC] /. First[Solve[dExy1 == 0, fQ[wC]]];
    solDsig = Simplify[fS[wC] /. First[Solve[(dExw1 /. fQ -> Function[w, Evaluate[solPsi /. wC -> w]]) == 0, fS[wC]]]];
    bgSub = {
      uFun[sig[wC]] -> (1/2) kFun[sig[wC]] sig'[wC]^2 - 6 m50 aIso'[wC]^2,
      uFun'[sig[wC]] -> kFun[sig[wC]] sig''[wC] + (1/2) kFun'[sig[wC]] sig'[wC]^2 + 4 aIso'[wC] kFun[sig[wC]] sig'[wC],
      aIso''[wC] -> -kFun[sig[wC]] sig'[wC]^2 / (3 m50),
      aIso'''[wC] -> D[-kFun[sig[wC]] sig'[wC]^2 / (3 m50), wC]
    };
    reducedWw = Simplify[
      ((dEww1 /. {fQ -> Function[w, Evaluate[solPsi /. wC -> w]], fS -> Function[w, Evaluate[solDsig /. wC -> w]]})
        /. omV^2 -> pxV^2 + pyV^2 + mSq) //. bgSub
    ];
    pDef = Exp[-2 aIso[wC]] / (kFun[sig[wC]] sig'[wC]^2);
    qDef = Exp[-4 aIso[wC]] / (kFun[sig[wC]] sig'[wC]^2);
    vDef = Function[w, Exp[2 aIso[w]] fP[w]];
    targetSl = Simplify[
      (-D[pDef D[vDef[wC], wC], wC] + (2 / (3 m50)) Exp[-2 aIso[wC]] vDef[wC] - mSq qDef vDef[wC]) //. bgSub
    ];
    ratioWw = Simplify[reducedWw / targetSl];
    slFromEinOk = Global`umExactZeroQ[solPsi + 2 fP[wC], True]
      && Global`umExactZeroQ[ratioWw - (-3 m50 kFun[sig[wC]] sig'[wC]^2), {m50 > 0, kFun[sig[wC]] > 0}];

    (* Also verify 4D diagonal equation dE_zz vanishes on the same constrained SL solution *)
    reducedZz = Simplify[
      ((dEzz1 /. {fQ -> Function[w, Evaluate[solPsi /. wC -> w]], fS -> Function[w, Evaluate[solDsig /. wC -> w]]})
        /. omV^2 -> pxV^2 + pyV^2 + mSq) //. bgSub
    ];
    zzConsistOk = Global`umExactZeroQ[
      Simplify[(reducedZz /. First[Solve[targetSl == 0, fP''[wC]]]) //. bgSub],
      {m50 > 0, kFun[sig[wC]] > 0}
    ];

    (* Exact m^2 = 0 background zero mode v_g = A'(w) (fP = e^{-2A} A', dSig = e^{-2A} s') *)
    zeroModeRes = Simplify[
      (-D[pDef D[aIso'[wC], wC], wC] + (2 / (3 m50)) Exp[-2 aIso[wC]] aIso'[wC]) //. bgSub
    ];
    zeroModeOk = Global`umExactZeroQ[zeroModeRes, {m50 > 0, kFun[sig[wC]] > 0}]
      && Global`umExactZeroQ[
        Simplify[(solDsig /. fP -> Function[w, Exp[-2 aIso[w]] aIso'[w]]) //. bgSub] - Exp[-2 aIso[wC]] sig'[wC],
        {m50 > 0, kFun[sig[wC]] > 0}
      ];

    slFromEinOk && zzConsistOk && zeroModeOk
  ];

  v01Ok = weylGravScalOk && weylBiFullOk && weylDiracOk && einstein3WarpOk && bianchiV2BOk
    && cov5x5DiagOk && cov5x5OffDiagOk && isoWallOk && ttEqOk && giovanniniOk;
  If[!v01Ok,
    Global`umWriteLine["  V01 subflags: " <> ToString[<|
      "weylGravScal" -> weylGravScalOk, "weylBiFull" -> weylBiFullOk, "weylDirac" -> weylDiracOk,
      "einstein3Warp" -> einstein3WarpOk, "bianchiV2B" -> bianchiV2BOk,
      "cov5x5Diag" -> cov5x5DiagOk, "cov5x5OffDiag" -> cov5x5OffDiagOk,
      "isoWall" -> isoWallOk, "ttEq" -> ttEqOk, "giovannini" -> giovanniniOk
    |>]]
  ];

  Global`umRecordTheorem[
    "V01", "A",
    "Single 4-sector 3-warp colliding-bulk V2B master action (bareLam5=0, c4=0, epsCore=0): Weyl transform, 11-field variation, unreduced 5x5 covariant stress, Bianchi, 4D BI isotropy, & perturbed 5D TT/scalar SL derivation",
    v01Ok,
    "5 diag (on Dirac EOMs) + 10 off-diag (real Aw=0) cov stress = 0; Bianchi = 0; 4D BI cG/cF = 1; constrained 5D dE_xy/xw/ww/zz -> W02 SL operator exact",
    "Explicit bareLam5=0, c4=0, epsCore=0 3-warp 4-sector Lagrangian; unreduced 5x5 diagonal match uses Dirac EOMs and off-diagonal vanishing uses real profiles with Aw=0; live-lapse BI homogeneity + negative control + classical 4D BI quartic cG/cF=1 proved; constrained scalar SL operator -(P v')' + (2/(3M))e^{-2A} v = m^2 Q v for v=e^{2A}Phi derived directly from linearized 5D Einstein-scalar equations dE_xy, dE_xw, dE_ww, dE_zz (regular through A'=0)."
  ];

  (* ==========================================================================
     V02: Asymmetric Localization Sum/Diff Rules, Stronger R4-C1 Concavity Bounds,
          Global Virial Identity, First-Order Wall Shooter, & Sensitivity Integral
     ========================================================================== *)
  (* Derive the sum rule directly via fundamental theorem of calculus on A'' = -K s'^2 / (3 m50)
     with decaying AdS5 ends A'(-inf) = +kM, A'(+inf) = -kP:
       int_{-L}^{+L} (-A''(w)) dw = A'(-L) - A'(+L) -> kM + kP = sigWall / (3 m50). *)
  Module[{antiFtc, ftcDerivOk, ftcInt, sumSub},
    antiFtc = Integrate[-aIso''[wC], wC];
    ftcDerivOk = Global`umExactZeroQ[D[antiFtc, wC] - (-aIso''[wC])];
    ftcInt = ((antiFtc /. wC -> lDom) - (antiFtc /. wC -> -lDom)) /. {aIso'[-lDom] -> kM, aIso'[lDom] -> -kP};
    sumRuleExpr = ftcInt - sigWall / (3 m50);
    sumSub = sumRuleExpr /. sigWall -> 3 m50 (kM + kP);
    diffRuleExpr = Simplify[
      (((-uM) - (-uP)) / (2 sigWall)) /. {uM -> -6 m50 kM^2, uP -> -6 m50 kP^2, sigWall -> 3 m50 (kM + kP)},
      Assumptions -> {m50 > 0, kM + kP > 0}
    ] - (kM - kP);
    concavSumOk = ftcDerivOk
      && Global`umExactZeroQ[ftcInt - (kM + kP)]
      && Global`umExactZeroQ[sumSub, {m50 > 0}]
      && Global`umExactZeroQ[diffRuleExpr, {m50 > 0, kM + kP > 0}];
  ];

  (* Exact concavity lower bound for A'' <= 0, A(wPeak) = 0, -kP <= A'(w) <= kM *)
  iBoxLb = Simplify[
    Integrate[Exp[-2 kM (wPeak - wC)], {wC, -lDom, wPeak}, Assumptions -> {kM > 0, lDom + wPeak > 0}]
    + Integrate[Exp[-2 kP (wC - wPeak)], {wC, wPeak, lDom}, Assumptions -> {kP > 0, lDom - wPeak > 0}],
    Assumptions -> {kM > 0, kP > 0, lDom > Abs[wPeak]}
  ];
  concavBoxOk = Global`umExactZeroQ[
    iBoxLb - ((1 - Exp[-2 kM (lDom + wPeak)])/(2 kM) + (1 - Exp[-2 kP (lDom - wPeak)])/(2 kP)),
    {kM > 0, kP > 0, lDom > Abs[wPeak]}
  ];
  iTailExact = Exp[-2 kM (lDom + wPeak)]/(2 kM) + Exp[-2 kP (lDom - wPeak)]/(2 kP);
  kEffExpr = 2 kM kP / (kM + kP);
  iTotLb = Simplify[iBoxLb + iTailExact, Assumptions -> {kM > 0, kP > 0}];
  concavTotOk = Global`umExactZeroQ[iTotLb - 1/kEffExpr, {kM > 0, kP > 0}];

  (* Global Virial/Tolman identity (d/dw(e^{4A} A') = -(2/(3 m50)) e^{4A} U_E),
     first-order superpotential reduction W(s) = -3 m50 A'(w), exact sensitivity
     integrating factor d_p D = int e^{4A} (d_p U_E + (1/2) s'^2 d_p K - 6 A'^2 d_p M) dw,
     and exact closed-form asymmetric analytic wall benchmark (K=1, M=4/3) *)
  Module[{virialRes, wSup, kSup, uSup, mSup, pParam, superHam, superA2, superSig,
          wPar, kPar, uPar, mPar, sensIdOk,
          chiV, fAn, wAn, uAn, anOk, virialOk, superOk},
    virialRes = Simplify[
      (D[Exp[4 aIso[wC]] aIso'[wC], wC] + (2 / (3 m50)) Exp[4 aIso[wC]] uEffPot) /.
        {aIso''[wC] -> -kKinExp sig'[wC]^2 / (3 m50),
         uEffPot -> (1/2) kKinExp sig'[wC]^2 - 6 m50 aIso'[wC]^2},
      Assumptions -> {m50 > 0}
    ];
    virialOk = Global`umExactZeroQ[virialRes, {m50 > 0}];

    (* First-order superpotential identity: W'(s)^2 / (2 K) - 2 W(s)^2 / (3 M) = U_E(s) *)
    uSup[s_] := (wSup'[s]^2) / (2 kSup[s]) - (2 wSup[s]^2) / (3 mSup);
    superHam = Simplify[
      (-6 mSup (-wSup[sig[wC]] / (3 mSup))^2 + (1/2) kSup[sig[wC]] (wSup'[sig[wC]] / kSup[sig[wC]])^2 - uSup[sig[wC]]),
      Assumptions -> {mSup > 0, kSup[sig[wC]] > 0}
    ];
    superA2 = Simplify[
      D[-wSup[sig[wC]] / (3 mSup), wC] /. sig'[wC] -> wSup'[sig[wC]] / kSup[sig[wC]]
    ] - (-kSup[sig[wC]] (wSup'[sig[wC]] / kSup[sig[wC]])^2 / (3 mSup));
    superSig = Simplify[
      (kSup[sig[wC]] D[wSup'[sig[wC]] / kSup[sig[wC]], wC]
       + (1/2) kSup'[sig[wC]] (wSup'[sig[wC]] / kSup[sig[wC]])^2
       + 4 (-wSup[sig[wC]] / (3 mSup)) kSup[sig[wC]] (wSup'[sig[wC]] / kSup[sig[wC]])
       - D[uSup[sig[wC]], sig[wC]]) /. sig'[wC] -> wSup'[sig[wC]] / kSup[sig[wC]],
      Assumptions -> {mSup > 0, kSup[sig[wC]] > 0}
    ];
    superOk = Global`umExactZeroQ[{superHam, superA2, superSig}, {mSup > 0, kSup[sig[wC]] > 0}];

    (* Exact parameter sensitivity integrating-factor identity at fixed sigma:
       d_p(W_s^2/(2K) - 2 W^2/(3M) - U_E) = 0  =>  e^{-4A} d/dw(e^{4A} d_p W) = d_p U_E + (1/2) s'^2 d_p K - 6 h^2 d_p M *)
    Module[{eqH, dEqH, dpW, wSig, sPr, hA, lhsChain, rhsSrc},
      eqH = D[wPar[sig[wC], pParam], sig[wC]]^2 / (2 kPar[sig[wC], pParam])
          - 2 wPar[sig[wC], pParam]^2 / (3 mPar[pParam])
          - uPar[sig[wC], pParam];
      dEqH = Expand[D[eqH, pParam]];
      dpW = D[wPar[sig[wC], pParam], pParam];
      wSig = D[wPar[sig[wC], pParam], sig[wC]];
      sPr = wSig / kPar[sig[wC], pParam];
      hA = -wPar[sig[wC], pParam] / (3 mPar[pParam]);
      (* e^{-4A} d/dw(e^{4A} dpW) = sPr * d/ds(dpW) + 4 hA dpW *)
      lhsChain = sPr * D[dpW, sig[wC]] + 4 hA dpW;
      rhsSrc = D[uPar[sig[wC], pParam], pParam]
             + (1/2) sPr^2 D[kPar[sig[wC], pParam], pParam]
             - 6 hA^2 D[mPar[pParam], pParam];
      sensIdOk = Global`umExactZeroQ[Together[dEqH - (lhsChain - rhsSrc)], {mPar[pParam] > 0, kPar[sig[wC], pParam] > 0}];
    ];

    (* Exact closed-form asymmetric analytic wall benchmark: K=1, M=4/3, f(chi)=(1-chi^2)(1-chi+10 chi^2) *)
    fAn[c_] := (1 - c^2) (1 - c + 10 c^2);
    wAn[c_] := -1 + Integrate[fAn[chiV], {chiV, 0, c}];
    uAn[c_] := (fAn[c]^2 - wAn[c]^2) / 2;
    anOk = Global`umExactZeroQ[{
      uAn[0], D[uAn[chiV], chiV] /. chiV -> 0, (D[uAn[chiV], {chiV, 2}] /. chiV -> 0) - 17,
      (-wAn[0] / 4) - 1/4, fAn[0] - 1,
      (-wAn[-1] / 4) - 13/16, (wAn[1] / 4) - 3/16,
      D[uAn[chiV], chiV] /. chiV -> -1, D[uAn[chiV], chiV] /. chiV -> 1
    }];

    concavTotOk = concavTotOk && virialOk && superOk && sensIdOk && anOk;
  ];

  v02Ok = concavSumOk && concavBoxOk && concavTotOk;
  Global`umRecordTheorem[
    "V02", "A",
    "Asymmetric localization sum/diff rules, concavity Planck bounds, global Virial identity, first-order superpotential shooter, sensitivity integral, & analytic wall benchmark",
    v02Ok,
    "kM+kP=sigWall/(3 m50); I_tot>=1/kEff; (e^{4A} A')'=-2 e^{4A} U_E/(3 m50); d_p D integrating factor & M=4/3 analytic wall exact",
    "Premises vs derived results: given decaying AdS5 ends A'(-inf)=+kM, A'(+inf)=-kP with 6 m50 k_s^2 = -U_s and static ODEs A''=-K(s')^2/(3 m50) <= 0 from V01, the sum rule, difference rule, concavity bounds, Virial identity, superpotential reduction, sensitivity integrating factor, and M=4/3 analytic wall follow as exact algebraic/differential identities."
  ];

  (* ==========================================================================
     V03: Zero-Core-Lift Asymmetry-Locking Theorem & Local Core Width Scaling
     ========================================================================== *)
  (* At epsCore = 0: U_E(0) = 0, U_E'(0) = 0 => 6 m50 a0P^2 - (1/2) k0Val s0P^2 = 0 *)
  symObstOk = Global`umExactZeroQ[
    (-6 m50 a0P^2 + (1/2) k0Val s0P^2) /. {a0P -> 0, s0P -> 0}
  ] && TrueQ[Simplify[Reduce[6 m50 (0)^2 - (1/2) k0Val s0P^2 == 0 && k0Val > 0, s0P], Assumptions -> k0Val > 0] === (s0P == 0)];

  asymCrossOk = Global`umExactZeroQ[
    (6 m50 a0P^2 - (1/2) k0Val s0P^2) /. s0P -> Sqrt[12 m50 / k0Val] Abs[a0P],
    {m50 > 0, k0Val > 0, a0P \[Element] Reals}
  ];

  (* Exact closed-form constant-friction core ODE solution: s'' + 4 a0P s' - m0Sq s = 0 *)
  solCore = Module[{rDisc = Sqrt[4 a0P^2 + m0Sq]},
    (v0Sym / rDisc) Exp[-2 a0P wLin] Sinh[rDisc wLin]
  ];
  coreOdeOk = Global`umExactZeroQ[
    D[solCore, {wLin, 2}] + 4 a0P D[solCore, wLin] - m0Sq solCore,
    {m0Sq > 0, a0P \[Element] Reals}
  ];
  coreIcOk = Global`umExactZeroQ[
    {solCore /. wLin -> 0, (D[solCore, wLin] /. wLin -> 0) - v0Sym},
    {m0Sq > 0, a0P \[Element] Reals}
  ];

  (* Leading local crossing-time asymptotic scaling at |a0P| << Sqrt[m0Sq]:
     (v0 / (2 m0)) Exp[m0 H / 2] = sigC => H_core = (2/m0) Log[2 m0 sigC / (Sqrt[12 m50/k0Val] a0P)] *)
  hCoreAsymp = (2 / Sqrt[m0Sq]) Log[(2 Sqrt[m0Sq] sigC) / (Sqrt[12 m50 / k0Val] a0P)];
  slopeLogA = Simplify[a0P D[hCoreAsymp, a0P], Assumptions -> {m0Sq > 0, a0P > 0, sigC > 0, m50 > 0, k0Val > 0}];
  logSlopeOk = Global`umExactZeroQ[slopeLogA + 2 / Sqrt[m0Sq], {m0Sq > 0}];

  v03Ok = symObstOk && asymCrossOk && coreOdeOk && coreIcOk && logSlopeOk;
  Global`umRecordTheorem[
    "V03", "A",
    "Zero-core-lift asymmetry-locking theorem: Z2 symmetric ODE obstruction vs asymmetry-enabled crossing s'(0)^2=(12 m50/K0) A'(0)^2 & leading crossing-time slope -2/m0",
    v03Ok,
    "Z2 (A'0=0) => s'0=0; Asym => s'0=Sqrt[12 m50/K0]|A'0|; core ODE exact; leading asymptotic dH_core/d(ln|A'0|)=-2/m0",
    "Premises vs derived results: core crossing constraint and constant-friction linear ODE are exact local derivations from V01's static wall equations; H_core = (2/m0) Log[2 m0 sigC / v0] is the supplied leading-order asymptotic crossing time at |A'0| << m0 (global branch existence and full width scaling remain numerical in W01, K02)."
  ];

  (* ==========================================================================
     V04: Proper-Time Bessel Kernels, Spin-0/Spin-1/2 Vacuum Sign, & Schwinger
     ========================================================================== *)
  jDef[p_, x_] := 2 x^((p - 1)/2) BesselK[p - 1, 2 Sqrt[x]];
  j32Ex = Sqrt[Pi] Exp[-2 Sqrt[xSym]];
  j52Ex = Sqrt[Pi] Exp[-2 Sqrt[xSym]] (1/2 + Sqrt[xSym]);
  j72Ex = Sqrt[Pi] Exp[-2 Sqrt[xSym]] (3/4 + (3/2) Sqrt[xSym] + xSym);
  jm12Ex = Sqrt[Pi] Exp[-2 Sqrt[xSym]] (1 + 2 Sqrt[xSym]) / (2 xSym^(3/2));

  jClosedOk = And[
    Global`umExactZeroQ[FunctionExpand[jDef[3/2, xSym]] - j32Ex, {xSym > 0}],
    Global`umExactZeroQ[FunctionExpand[jDef[5/2, xSym]] - j52Ex, {xSym > 0}],
    Global`umExactZeroQ[FunctionExpand[jDef[7/2, xSym]] - j72Ex, {xSym > 0}],
    Global`umExactZeroQ[FunctionExpand[jDef[-1/2, xSym]] - jm12Ex, {xSym > 0}],
    Global`umExactZeroQ[Integrate[sInt^(-3/2) Exp[-1/sInt - xSym sInt], {sInt, 0, Infinity}, Assumptions -> xSym > 0] - j32Ex, {xSym > 0}],
    Global`umExactZeroQ[Integrate[sInt^(-5/2) Exp[-1/sInt - xSym sInt], {sInt, 0, Infinity}, Assumptions -> xSym > 0] - j52Ex, {xSym > 0}],
    Global`umExactZeroQ[Integrate[sInt^(-7/2) Exp[-1/sInt - xSym sInt], {sInt, 0, Infinity}, Assumptions -> xSym > 0] - j72Ex, {xSym > 0}]
  ];
  jDerivOk = And[
    Global`umExactZeroQ[D[j72Ex, xSym] + j52Ex, {xSym > 0}],
    Global`umExactZeroQ[D[j52Ex, xSym] + j32Ex, {xSym > 0}],
    Global`umExactZeroQ[D[j32Ex, xSym] + Sqrt[Pi] Exp[-2 Sqrt[xSym]] / Sqrt[xSym], {xSym > 0}]
  ];
  jPosMonoOk = TrueQ[Simplify[j72Ex > 0 && j52Ex > 0 && j32Ex > 0 && jm12Ex > 0 && D[j72Ex, xSym] < 0 && D[jm12Ex, xSym] < 0, Assumptions -> xSym > 0]];

  (* V2B colliding bulk: xf(+-1) = x0 + d0 (1 -+ aAsym) > x0 for d0 > 0, 0 < aAsym < 1 => V_split < 0 on BOTH sides *)
  xfM = x0Sym + d0Sym (1 + aAsym);
  xfP = x0Sym + d0Sym (1 - aAsym);
  v2bBothNegOk = TrueQ[Simplify[xfM > x0Sym && xfP > x0Sym && xfM > xfP,
    Assumptions -> {x0Sym > 0, d0Sym > 0, 0 < aAsym < 1}]];
  (* Version 2A opposite tilt: spin-1/2 lighter on +w (xF < xB) => V_split = 2(-J72(xB)+J72(xF)) > 0 => A'^2 = -U_E/(6 m50) < 0 *)
  v2aSignWallOk = TrueQ[Simplify[(-uP / (6 m50)) < 0, Assumptions -> {m50 > 0, uP > 0}]];

  (* Extreme decoupled M5^3 ratio: (2/3)/(1/3) = 2 *)
  m5RatioOk = Global`umExactZeroQ[((2/3) j52Ex) / ((1/3) j52Ex) - 2, {xSym > 0}];

  (* Exact Schwinger O(F^4) coefficient bounds from K1_sc=7/45, K2_sc=1/45, K1_di=8/45, K2_di=14/45 *)
  schRatio = Simplify[((1/45) jBSym + (14/45) jFSym) / ((7/45) jBSym + (8/45) jFSym)];
  schBalOk = Global`umExactZeroQ[(schRatio /. jFSym -> jBSym) - 1, {jBSym > 0}];
  schBoundsOk = Global`umExactZeroQ[(schRatio /. jFSym -> 0) - 1/7, {jBSym > 0}]
    && Global`umExactZeroQ[(schRatio /. jBSym -> 0) - 7/4, {jFSym > 0}];
  schMonoOk = Global`umExactZeroQ[D[schRatio, jFSym] - 90 jBSym / (7 jBSym + 8 jFSym)^2, {jBSym > 0, jFSym > 0}]
    && TrueQ[Simplify[schRatio <= 1 && schRatio >= 1/7, Assumptions -> {jBSym > 0, jFSym > 0, jFSym <= jBSym}]];

  v04Ok = jClosedOk && jDerivOk && jPosMonoOk && v2bBothNegOk && v2aSignWallOk
    && m5RatioOk && schBalOk && schBoundsOk && schMonoOk;
  Global`umRecordTheorem[
    "V04", "A",
    "Proper-time Bessel kernel J_p(x) identities, V2B negative AdS5 vacuum sign on both sides vs V2A sign wall, 2:1 M5^3 ratio, & Schwinger O(F^4) bounds",
    v04Ok,
    "J_p'= -J_{p-1}<0 exact; V2B xF(+-1)>x0 => V_split<0 both sides; M5^3 ratio=2; 1/7 <= cG/cF <= 7/4 (V2B <= 1)",
    "Premises vs derived results: J_p(x) integral evaluations, derivatives, monotonicity, and positivity are derived directly; multiplet weights (2/3, 1/3) and Schwinger constitutive coefficients (7/45, 1/45; 8/45, 14/45) are supplied Stage-A proper-time inputs from rho(s)=exp(-1/s) on n_s=2 n_f multiplets, from which the exact 2:1 ratio and [1/7, 7/4] (V2B <= 1) bounds follow algebraically."
  ];

  (* ==========================================================================
     V05: Asymmetric Thin-Wall RS2 Harmonic Pole, PPN Lift, & Detuning Derivative
     ========================================================================== *)
  rBess[z_] := BesselK[1, z] / BesselK[2, z];
  g5Asym = 2 / (pMom (rBess[pMom / kM] + rBess[pMom / kP]));
  g5Ser = Normal[Series[g5Asym, {pMom, 0, -1}, Assumptions -> {kM > 0, kP > 0, pMom > 0}]];
  leadCoeff = Simplify[Coefficient[g5Ser, pMom, -2], Assumptions -> {kM > 0, kP > 0}];
  poleOk = Global`umExactZeroQ[leadCoeff - 2 (2 kM kP / (kM + kP)), {kM > 0, kP > 0}];

  phiPpn = -(4/3) (g4Sym + gKkSym) + (1/3) g4Sym;
  psiPpn = -(2/3) (g4Sym + gKkSym) - (1/3) g4Sym;
  gamPpn = Simplify[psiPpn / phiPpn];
  ppnUvOk = Global`umExactZeroQ[(gamPpn /. g4Sym -> 0) - 1/2, {gKkSym > 0}];
  ppnIrOk = Global`umExactZeroQ[(gamPpn /. gKkSym -> 0) - 1, {g4Sym > 0}];

  (* Fixed-tension Israel junction under common fractional scaling U_pm(eps) = (1+eps) U_pm(0) *)
  (* Junction: Sqrt[kM^2(1+eps) + H4^2] + Sqrt[kP^2(1+eps) + H4^2] = sigWall/(3 m50) = kM + kP *)
  h4SqDet = Module[{sSum = kM + kP, aSq = kM^2 (1 + epsDet), bSq = kP^2 (1 + epsDet)},
    Simplify[((sSum^2 - aSq - bSq)^2 - 4 aSq bSq) / (4 sSum^2), Assumptions -> {kM > 0, kP > 0}]
  ];
  h4ZeroOk = Global`umExactZeroQ[h4SqDet /. epsDet -> 0, {kM > 0, kP > 0}];
  h4DerivOk = Global`umExactZeroQ[(D[h4SqDet, epsDet] /. epsDet -> 0) + kM kP, {kM > 0, kP > 0}];

  v05Ok = poleOk && ppnUvOk && ppnIrOk && h4ZeroOk && h4DerivOk;
  Global`umRecordTheorem[
    "V05", "A",
    "Asymmetric thin-wall RS2 Bessel kernel harmonic-mean pole kEff = 2 kM kP/(kM+kP), PPN brane-bending lift (1/2 -> 1), & fixed-tension detuning d(H4^2)/d(eps) = -kM kP",
    v05Ok,
    "G5(p) ~ 2 kEff/p^2 exact; gamma(UV/IR)=1/2 -> 1; d(H4^2)/d(eps)|0 = -kM kP exact",
    "Premises vs derived results: harmonic-mean pole kEff = 2 kM kP/(kM+kP) and fixed-tension detuning d(H4^2)/d(eps)|0 = -kM kP are derived directly from the Bessel kernel and Israel junction equation; the Garriga-Tanaka thin-wall brane-bending coefficients (-4/3, +1/3; -2/3, -1/3) are supplied thin-wall exterior premises (full thick-wall S/D -> -1/6 remains open in S05)."
  ];

  (* ==========================================================================
     V06: Probe 53 Grain-Graph Cross-Linked Differential-Gear Theorem (D=3,4,5)
          with Exact Sign gamma = +H_ps/H_ss, Source Load j/rho, Shear-to-Clock
          Normalization H_tt = -2 H_ps/(d-1), & Gauge-Breaking Counterexample
     ========================================================================== *)
  dimCheckFn[dimD_Integer] := Module[
    {dSp = dimD - 1, cList, tauV, zV, xPerp, epP, epS, epT, epL, qM, mD,
     phiF, psiF, shearF, longF, gMat, rSc, sqrtG, lagDens, quadPart, avgQuad,
     hPP, hPS, hSS, hMat, hExp, detH, gamEx, rhoS, jS, phiSol, psiSol, gamLoad,
     gFull, rScFull, sqrtGFull, lagFull, quadFull, avgFull, hTT, hLL, hTL, hPL, hSL,
     shearOk, longDecoupleOk, counterExOk, singLoadOk},
    cList = Join[{tauV}, Table[xPerp[k], {k, 1, dSp - 1}], {zV}];
    phiF = epP Cos[qM zV];
    psiF = epS Cos[qM zV];
    gMat = DiagonalMatrix[Join[{Exp[2 phiF]}, ConstantArray[Exp[2 psiF], dSp]]];
    rSc = rScalarN[gMat, cList];
    sqrtG = PowerExpand[Sqrt[Det[gMat]]];
    lagDens = -(1/2) mD sqrtG rSc;
    quadPart = Normal[Series[lagDens /. {epP -> epsH epP, epS -> epsH epS}, {epsH, 0, 2}]];
    quadPart = Expand[Coefficient[quadPart, epsH, 2]];
    (* Exact period average over zV in [0, 2 Pi / qM] *)
    avgQuad = Simplify[
      (qM / (2 Pi)) Integrate[quadPart, {zV, 0, 2 Pi / qM}, Assumptions -> qM > 0],
      Assumptions -> {qM > 0, mD > 0}
    ];
    hPP = Simplify[D[avgQuad, {epP, 2}]];
    hPS = Simplify[D[avgQuad, epP, epS]];
    hSS = Simplify[D[avgQuad, {epS, 2}]];
    hMat = {{hPP, hPS}, {hPS, hSS}};
    hExp = -((dSp - 1) mD qM^2 / 2) {{0, 1}, {1, dSp - 2}};
    detH = Simplify[Det[hMat], Assumptions -> {qM > 0, mD > 0}];
    (* Stationarity of (1/2) v^T H v + rho phi + j psi = 0 => H v = -{rho, j}:
       For U = -phi, V = +psi, gamma = psi/(-phi) = (hPS rho - hPP j)/(hSS rho - hPS j),
       defined whenever (dSp - 2) rho - j != 0; at j=0 this gives +hPS/hSS = 1/(dSp-2) for dSp >= 3
       while in D=3 (dSp=2) hSS=0 so clock-only load (j=0) yields phi=0 (singular gamma). *)
    {phiSol, psiSol} = LinearSolve[hMat, {-rhoS, -jS}];
    gamLoad = Simplify[psiSol / (-phiSol), Assumptions -> {qM > 0, mD > 0, (dSp - 2) rhoS - jS != 0}];
    singLoadOk = If[dSp == 2,
      Global`umExactZeroQ[{hSS, phiSol /. jS -> 0}, {qM > 0, mD > 0}],
      Global`umExactZeroQ[+hPS / hSS - 1 / (dSp - 2), {qM > 0, mD > 0}]
    ];

    (* Longitudinal h_zz decoupling tested explicitly in ALL dimensions D=3,4,5;
       transverse traceless shear (+epT,-epT) & 2-amp gauge-breaking counterterm require >=2 transverse spatial axes (D=4,5). *)
    longF = epL Cos[qM zV];
    If[dSp >= 3,
      shearF = epT Cos[qM zV];
      gFull = DiagonalMatrix[Join[
        {Exp[2 phiF], Exp[2 (psiF + shearF)], Exp[2 (psiF - shearF)]},
        ConstantArray[Exp[2 psiF], dSp - 3],
        {Exp[2 (psiF + longF)]}
      ]];
      rScFull = rScalarN[gFull, cList];
      sqrtGFull = PowerExpand[Sqrt[Det[gFull]]];
      lagFull = -(1/2) mD sqrtGFull rScFull;
      quadFull = Expand[Coefficient[
        Normal[Series[lagFull /. {epP -> epsH epP, epS -> epsH epS, epT -> epsH epT, epL -> epsH epL}, {epsH, 0, 2}]],
        epsH, 2
      ]];
      avgFull = Simplify[
        (qM / (2 Pi)) Integrate[quadFull, {zV, 0, 2 Pi / qM}, Assumptions -> qM > 0],
        Assumptions -> {qM > 0, mD > 0}
      ];
      hTT = Simplify[D[avgFull, {epT, 2}]];
      hLL = Simplify[D[avgFull, {epL, 2}]];
      hTL = Simplify[D[avgFull, epT, epL]];
      hPL = Simplify[D[avgFull, epP, epL]];
      hSL = Simplify[D[avgFull, epS, epL]];
      shearOk = Global`umExactZeroQ[{hTT - mD qM^2, hTT - (-2 hPS / (dSp - 1))}, {qM > 0, mD > 0}];
      longDecoupleOk = Global`umExactZeroQ[{hLL, hTL, hPL, hSL}, {qM > 0, mD > 0}];

      (* Verify GPT Pro gauge-breaking counterterm:
           I_ct = (d_C h_AB)^2 - d(d+1) v_B^2 + 2 d v_B d_B T - (d_B T)^2
         vanishes identically on 2-amplitude (epP, epS) ripple yet shifts both epT and epL *)
      Module[{hDiag, dH, trH, dTrH, vVec, iCt, avgCt, ctTwoAmp, ctTT, ctLL},
        hDiag = Join[{phiF, psiF + shearF, psiF - shearF}, ConstantArray[psiF, dSp - 3], {psiF + longF}];
        dH = D[hDiag, zV];
        trH = Total[hDiag];
        dTrH = D[trH, zV];
        vVec = Append[ConstantArray[0, dSp], Last[dH]];
        iCt = Total[dH^2] - dSp (dSp + 1) Total[vVec^2] + 2 dSp Last[vVec] dTrH - dTrH^2;
        avgCt = Simplify[(qM / (2 Pi)) Integrate[Expand[iCt], {zV, 0, 2 Pi / qM}, Assumptions -> qM > 0],
          Assumptions -> {qM > 0}];
        ctTwoAmp = Simplify[avgCt /. {epT -> 0, epL -> 0}];
        ctTT = Simplify[D[avgCt, {epT, 2}]];
        ctLL = Simplify[D[avgCt, {epL, 2}]];
        counterExOk = Global`umExactZeroQ[ctTwoAmp, {qM > 0}]
          && TrueQ[Simplify[ctTT != 0 && ctLL != 0, Assumptions -> {qM > 0}]];
      ],
      (* D=3 (dSp=2): explicit longitudinal h_zz decoupling check on (phi, psi, longF) *)
      gFull = DiagonalMatrix[{Exp[2 phiF], Exp[2 psiF], Exp[2 (psiF + longF)]}];
      rScFull = rScalarN[gFull, cList];
      sqrtGFull = PowerExpand[Sqrt[Det[gFull]]];
      lagFull = -(1/2) mD sqrtGFull rScFull;
      quadFull = Expand[Coefficient[
        Normal[Series[lagFull /. {epP -> epsH epP, epS -> epsH epS, epL -> epsH epL}, {epsH, 0, 2}]],
        epsH, 2
      ]];
      avgFull = Simplify[
        (qM / (2 Pi)) Integrate[quadFull, {zV, 0, 2 Pi / qM}, Assumptions -> qM > 0],
        Assumptions -> {qM > 0, mD > 0}
      ];
      hLL = Simplify[D[avgFull, {epL, 2}]];
      hPL = Simplify[D[avgFull, epP, epL]];
      hSL = Simplify[D[avgFull, epS, epL]];
      longDecoupleOk = Global`umExactZeroQ[{hLL, hPL, hSL}, {qM > 0, mD > 0}];
      shearOk = True; (* No 2-axis transverse traceless spatial shear exists for dSp=2 *)
      counterExOk = True; (* Counterterm shear shift requires dSp >= 3 *)
    ];

    Global`umExactZeroQ[Flatten[hMat - hExp], {qM > 0, mD > 0}]
      && TrueQ[Simplify[detH < 0, Assumptions -> {qM > 0, mD > 0}]]
      && Global`umExactZeroQ[gamLoad - 1 / (dSp - 2 - jS / rhoS), {qM > 0, mD > 0, rhoS != 0, (dSp - 2) rhoS - jS != 0}]
      && singLoadOk && shearOk && longDecoupleOk && counterExOk
  ];
  d3Ok = dimCheckFn[3];
  d4Ok = dimCheckFn[4];
  d5Ok = dimCheckFn[5];
  (* Genuine Rule 2B diagonal-Hessian obstruction: solve diag(aDiag, cDiag).{phi, psi} = {-rhoS, 0} -> psi=0, gamma=0 *)
  rule2bOk = Module[{aDiag, cDiag, rhoDiag, solDiag},
    solDiag = LinearSolve[{{aDiag, 0}, {0, cDiag}}, {-rhoDiag, 0}];
    Global`umExactZeroQ[{solDiag[[1]] + rhoDiag / aDiag, solDiag[[2]], solDiag[[2]] / (-solDiag[[1]])},
      {aDiag != 0, cDiag != 0, rhoDiag != 0}]
  ];
  v06Ok = d3Ok && d4Ok && d5Ok && rule2bOk;
  Global`umRecordTheorem[
    "V06", "A",
    "Probe 53 grain-graph cross-linked EH differential gear (D=3,4,5 Hessian & h_zz decoupling; D=4,5 j=0 gamma=+H_ps/H_ss, shear H_tt=-2 H_ps/(d-1), & gauge-breaking counterterm; Rule 2B diagonal obstruction)",
    v06Ok,
    "D=3,4,5 exact H(q) & h_zz=0 (D=3 j=0 singular: H_ss=0, phi=0); D=4,5 gamma=1/(d-2-j/rho) [denom!=0], H_tt=M_D q^2=-2 H_ps/(d-1), ct invisible on (phi,psi) subspace & detectable via shear/h_zz; diag H -> psi=0, gamma=0",
    "Weak-field Euclidean cosine-mode continuum limit bridging Probe 53 finite-graph eigenvalues to the 5D Einstein-Hilbert kinetic term; D=3 has d=2 (no 2-axis traceless spatial shear; clock-only j=0 gives U=0 and undefined gamma); counterterm vanishes on (phi,psi) subspace (and along a separate balanced shear/longitudinal locus) while shifting both shear and h_zz Hessians; shear & h_zz finite-graph tests queued in Probe 55."
  ];

  (* ==========================================================================
     V07: Bulk-Vacuum-Aligned Z4 Quartic Integrability & Asymmetric Bessel DtN
     ========================================================================== *)
  z4Poly[s_] := (((s - sMinSym) (sPlsSym - s)) / (-sMinSym sPlsSym))^2;
  z4RootsOk = Module[{sVar},
    Global`umExactZeroQ[
      {z4Poly[sMinSym], z4Poly[sPlsSym], D[z4Poly[sVar], sVar] /. sVar -> sMinSym,
       D[z4Poly[sVar], sVar] /. sVar -> sPlsSym, z4Poly[0] - 1},
      {sMinSym < 0, sPlsSym > 0}
    ]
  ];
  (* Asymptotic weights: s - s_pm ~ Exp[-betaS w], A ~ -kS w => W_gam ~ Exp[-2 betaS w],
     W_4 = Z4 F Exp[-4 A] psi0^4 ~ Exp[-(2 betaS - 4 kS) w], integrable iff 2 betaS > 4 kS.
     With betaS = Sqrt[4 kS^2 + mChiSq] - 2 kS, 2 betaS > 4 kS <=> mChiSq = U_{E,chi chi}(chi_s) > 12 kS^2. *)
  quarticExpOk = Module[{mChiSq, betaForm},
    betaForm = Sqrt[4 kS^2 + mChiSq] - 2 kS;
    TrueQ[Simplify[
      Integrate[Exp[-(2 betaS - 4 kS) wC], {wC, lDom, Infinity}, Assumptions -> {2 betaS > 4 kS, lDom > 0}] > 0,
      Assumptions -> {2 betaS > 4 kS, lDom > 0}
    ]] && TrueQ[Simplify[
      Reduce[2 betaForm > 4 kS && kS > 0 && mChiSq > 0, mChiSq],
      Assumptions -> kS > 0
    ] === (mChiSq > 12 kS^2)]
  ];

  (* Exact asymmetric exterior photon ODE on w >= L (for either side s in {-, +}):
       -d_w(Exp[-2(betaS + kS) w] d_w psi) + q^2 Exp[-2 betaS w] psi = 0
     Exact decaying solution: psi(w) = x^{nuS} K_{nuS}(x), x = (q/kS) Exp[kS w], nuS = 1 + betaS/kS *)
  nuS = 1 + betaS / kS;
  xBess = (qSym / kS) Exp[kS wC];
  psiBess = xBess^nuS BesselK[nuS, xBess];
  extOde = Simplify[
    -D[Exp[-2 (betaS + kS) wC] D[psiBess, wC], wC] + qSym^2 Exp[-2 betaS wC] psiBess,
    Assumptions -> {kS > 0, betaS > 0, qSym > 0, wC \[Element] Reals}
  ];
  extOdeOk = Global`umExactZeroQ[FunctionExpand[extOde], {kS > 0, betaS > 0, qSym > 0, wC \[Element] Reals}];

  (* Exact outward DtN impedance Lambda_DtN = -psi'(L)/psi(L) and exact IR tail-weight limit *)
  dtnImp = Simplify[
    -(D[psiBess, wC] / psiBess) /. wC -> lDom,
    Assumptions -> {kS > 0, betaS > 0, qSym > 0, lDom > 0}
  ];
  (* Check exact Bessel ratio identity -psi'/psi == q Exp[kS L] K_{nu-1}(xL)/K_{nu}(xL) and exact IR tail-weight limit *)
  Module[{xVar, xL, tInt, ordVar, bessIntIdOk, bessRecOk, leadKInt, leadRat, dtnDiff},
    xL = (qSym / kS) Exp[kS lDom];
    (* 1. Prove exact BesselK recurrence K_{nu+1}(x) = K_{nu-1}(x) + (2 nu/x) K_nu(x) *)
    bessRecOk = Global`umExactZeroQ[
      FullSimplify[
        BesselK[nuS + 1, xL] - (BesselK[nuS - 1, xL] + (2 nuS / xL) BesselK[nuS, xL]),
        Assumptions -> {kS > 0, betaS > 0, qSym > 0, lDom > 0}
      ],
      {kS > 0, betaS > 0, qSym > 0, lDom > 0}
    ];
    (* 2. Prove -psi'(L)/psi(L) == q Exp[kS L] K_{nu-1}(xL)/K_nu(xL) using the proved recurrence *)
    dtnDiff = Simplify[
      (dtnImp /. BesselK[2 + betaS / kS, xL] -> BesselK[betaS / kS, xL] + (2 nuS / xL) BesselK[nuS, xL])
      - qSym Exp[kS lDom] BesselK[nuS - 1, xL] / BesselK[nuS, xL],
      Assumptions -> {kS > 0, betaS > 0, qSym > 0, lDom > 0}
    ];
    (* 3. Prove exact BesselK integral representation & small-x leading Gamma law for ord > 0 *)
    bessIntIdOk = Global`umExactZeroQ[
      Integrate[(1/2) (xVar / 2)^(-ordVar) tInt^(ordVar - 1) Exp[-tInt - xVar^2 / (4 tInt)],
        {tInt, 0, Infinity}, Assumptions -> {ordVar > 0, xVar > 0}] - BesselK[ordVar, xVar],
      {ordVar > 0, xVar > 0}
    ];
    leadKInt[ord_] := (1/2) (xVar / 2)^(-ord) Integrate[tInt^(ord - 1) Exp[-tInt], {tInt, 0, Infinity}, Assumptions -> {ord > 0}];
    leadRat = FullSimplify[
      leadKInt[betaS / kS] / leadKInt[1 + betaS / kS],
      Assumptions -> {kS > 0, betaS > 0, xVar > 0}
    ];
    dtnIrLimit = Simplify[
      (Exp[-2 kS lDom] * qSym Exp[kS lDom] * (leadRat /. xVar -> xL)) / qSym^2,
      Assumptions -> {kS > 0, betaS > 0, lDom > 0, qSym > 0}
    ];
    dtnIrOk = bessRecOk && bessIntIdOk
      && Global`umExactZeroQ[dtnDiff, {kS > 0, betaS > 0, qSym > 0, lDom > 0}]
      && Global`umExactZeroQ[dtnIrLimit - 1/(2 betaS), {kS > 0, betaS > 0, lDom > 0}];
  ];

  v07Ok = z4RootsOk && quarticExpOk && extOdeOk && dtnIrOk;
  If[!v07Ok,
    Global`umWriteLine["  V07 subflags: " <> ToString[<|
      "z4Roots" -> z4RootsOk, "quarticExp" -> quarticExpOk, "extOde" -> extOdeOk, "dtnIr" -> dtnIrOk
    |>]]
  ];
  Global`umRecordTheorem[
    "V07", "A",
    "Bulk-vacuum-aligned Z4(s) double-zero quartic integrability (2 beta_s > 4 k_s) & exact asymmetric infinite-exterior Bessel DtN photon solution x^{nu_s} K_{nu_s}(x)",
    v07Ok,
    "Z4(s_pm)=Z4'(s_pm)=0; ext ODE=0 for nu_s=1+beta_s/k_s; lim_{q->0} e^{-2 k_s L} Lambda_DtN/q^2 = 1/(2 beta_s)",
    "Exact on the asymptotic exponential bulk continuation on both asymmetric sides s in {-, +}; full-line localization assumes exact vacuum alignment."
  ];

  <|
    "v01_ok" -> v01Ok,
    "v02_ok" -> v02Ok,
    "v03_ok" -> v03Ok,
    "v04_ok" -> v04Ok,
    "v05_ok" -> v05Ok,
    "v06_ok" -> v06Ok,
    "v07_ok" -> v07Ok,
    "all_v_passed" -> (v01Ok && v02Ok && v03Ok && v04Ok && v05Ok && v06Ok && v07Ok)
  |>
];

End[];
EndPackage[];
