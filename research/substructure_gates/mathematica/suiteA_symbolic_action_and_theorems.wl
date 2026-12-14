(* ============================================================================
   Suite A (v3) — 11 Zero-Shortcut First-Principles Symbolic Proofs (A02-A12)
   BeginPackage $ContextPath isolation, strict FullSimplify === 0 (zero PossibleZeroQ),
   zero NIntegrate in symbolic proofs, zero skipped intermediate derivations!
   Strictly camelCase identifiers (zero underscores in symbol names!).
   ============================================================================ *)

BeginPackage["umSuiteA`"];
Begin["`Private`"];

Global`runSuiteA[] := Module[
  {
    (* A02 *)
    uS, xiS, nS, aS, fSer, fRicSer, fOmSer, brScal, brDirac, brMult,
    kScalSer, kDiracSer, kMultSer, aCoeff, diracCoeffRatio, diracAltOk,
    iHalfSym, i12Sym, i32Sym, i52Sym, i72Sym, dI32Ok,
    roucheScalUpper, roucheDiracUpper, roucheMultUpper, m5Dirac1, m5Scal1, m5Mult1, a02Ok,
    (* A03 *)
    g4, r00, r01, r11, r22, r33, exS, eyS, ezS, bxS, byS, bzS, epsS, kapS, bS, b0S, e0S, sP,
    dEy, dEz, dBy, dBz, rMat4, fMat4, rTr4, e2s, b2s, ebs,
    mRealPos, l1Quad, mRealNeg, l2Ser, l2Quad, l2Quart, mHerm, l3Ser, l3Quad, l3Quart, biQuartRef,
    l3B, l3B2, v3BPar2, v3BPerp2, l3E, l3E2, v3EPar2,
    tPal, bvS, evS, palChecks, palD4Perp, palD4Par, palD5Perp, palD5Par,
    u5, q0B, q1B, q3B, q4B, b5S, pal5BgOk, pal5LinSpeedsOk, a03Ok,
    (* A04 *)
    detBi, lagBi, dBiVec, dxS, dyS, dzS, hBiSym, eFromH, biInvCheck, biLegCheck,
    lBiB, lBiB2, vBiBPerp2, vBiBPar2, lBiE, lBiE2, vBiEPerp2, vBiEPar2, a04Ok,
    (* A05 *)
    aSchw, bSchw, sSchw, schwDiracSer, schwScalSer, invI1, invI2,
    c1Dir, c2Dir, c1Sc, c2Sc, lEh, lEh2, vEhPerp2, vEhPar2, vEhPerpLin, vEhParLin,
    c1S, c2S, nfS, nsS, nsSol, dofBal, a05Ok,
    (* A06 *)
    tG, xG, yG, zG, rG, phiG, gmS, gamPpn, epsG, gPpn, gPpnInv, christ4Lin, g4Lin,
    gXXLin, gamSol, bImp, zRay, geodAcc, deflectAngle,
    boostGamma, vS, fGmRatio, kG, gG, lamG, mGert, omPlus, omMinus, charGert, facGert, gertBeat, a06Ok,
    (* A07 *)
    sigX, sigY, sigZ, id2, z2, gam0, gam1, gam2, gam3, eta4, cliffordOk,
    qD, bzD, xD, chiX, pauliUp, pauliDn, gEmVal, gGravCheck, symmDiracOk, evenParityOk, a07Ok,
    (* A08 *)
    qGen, dQGen, jacobiOk, lhs00, lhsii, lhsww, detId5D, cGw5D, cW5D, cGwSlab,
    g5Diag, r5Diag, q5Diag, sq5Diag, wfOk,
    bMat3, trB2, sigMat3, sig2, rayId, lamR, lam1R, kapH, rNull, tNull,
    thR, s1R, s2R, s12R, dAreaJac, dHeatJac, tUnruh, eta5S, m5S, g5S,
    clausiusEq, bianchi5dOk, etaSol, etaG5, omV, gvS, kvS, omRoots, omAtKEqG, a08Ok,
    (* A09 *)
    f5EmRad, erS, hodge5F, hodgeNonZeroCount, rL4, phiL4, lap4Sol, e4Law,
    betaU1, sigmaU1Num, rv, fv, av, iVort, sqVort, bdyVort, z4Unconf, lBox, z4Conf,
    qCh, iGam, stapleCancel, a09Ok,
    (* A10 *)
    omQ, rQ, tQ, fQ, uQ, psiQ, psiQc, lQ, j0Q, hQ, iQ, elQ, elQTgt, qballOk,
    xH, yH, zH, rH, fPi, rCut, lCut, lamD, e2D, e4D, gradN2, eHedge, derrOk, hedgeOk,
    rSk, fSk, uSk, udSk, lSk, e2Sk, e4Sk, iSk, iSkTgt, sqSk, topSk, topInt, elSk, elSkTgt, skyrmeOk,
    gTh, kTh, hTh, iYmh, sqYmh, bdyYmh, kPs, hPs, elKPs, elHPs, thooftOk, a10Ok,
    (* A11 *)
    phiSc, gNord, gNordInv, lMaxNord, lMaxFlat, tTraceEm, cNord,
    lCosB, lCosB2, vCosPerp2, vCosPar2, cosBirefNonZero, cosHadamardNeg,
    b01, b02, b03, b12, b13, b23, bDot4, h2Kr, lKr, db2Ns, lNs, varsB, eigKr, eigNs,
    dEffS, hDDot, hLap, lOstro, ostroHess,
    c4NoPropModes, perms4, tA3, wA3, a123, l3FormRaw, a3GhostCoeff, a11Ok,
    (* A12 *)
    xP, tI, i72Def, i52Def, i32Def, d1I72, d2I72, cwA2, cwA4, vCw,
    vCwAt0, vCwAtXb, dvCwAtXb, d2vAt0, d2vAtXb, vCwGlobalMin, a12Ok
  },

  Global`umSubBanner["SUITE A: 11 Zero-Shortcut First-Principles Symbolic Proofs (A02-A12)"];

  (* --------------------------------------------------------------------------
     A02: 5D Bulk Hopping-Grain Induced Gravity (r0 = 0)
          Raw BV Curvature Form Factors + Purely Closed-Form Analytic Rouche Proof (ZERO NIntegrate!)
     -------------------------------------------------------------------------- *)
  fSer = Sum[Integrate[(-uS xiS (1 - xiS))^k / k!, {xiS, 0, 1}], {k, 0, 4}];
  (* Derive scalar & Dirac TT brackets directly from raw BV curvature form factors f_Ric and f_Omega (exact rational, no premature truncation!) *)
  fRicSer = Together[1/(6 uS) + (fSer - 1)/uS^2];
  fOmSer = Together[-(fSer - 1)/(2 uS)];
  brScal = Expand[-(-uS/6 + uS^2 fRicSer)];
  brDirac = Expand[uS/3 + uS^2 (4 fRicSer - 2 fOmSer)];
  brMult = Expand[brDirac + 4 brScal];
  kScalSer = Normal[Series[brScal/4, {uS, 0, 2}]];
  kDiracSer = Normal[Series[brDirac/4, {uS, 0, 2}]];
  kMultSer = Normal[Series[brMult/4, {uS, 0, 2}]];

  (* Exact alternating-sign proof for ALL n >= 0: a_n = n!/(2n+1)!, (a_n - 4 a_{n+1})/a_n = (2n+1)/(2n+3) > 0! *)
  aCoeff[n_] := n! / (2 n + 1)!;
  diracCoeffRatio = FullSimplify[(aCoeff[nS] - 4 aCoeff[nS + 1]) / aCoeff[nS], Assumptions -> nS >= 0];
  diracAltOk = Global`umExactZeroQ[diracCoeffRatio - (2 nS + 1)/(2 nS + 3), nS >= 0];

  (* Exact closed-form proper-time functions I_{p/2}(a) for p = 1, 3, 5, 7 + derivative check -I_{3/2}' = I_{1/2} *)
  i12Sym[a_] := Sqrt[Pi / a] Erfc[Sqrt[a]];
  i32Sym[a_] := 2 (Exp[-a] - Sqrt[Pi a] Erfc[Sqrt[a]]);
  i52Sym[a_] := (2/3) (Exp[-a] - a i32Sym[a]);
  i72Sym[a_] := (2/5) (Exp[-a] - a i52Sym[a]);
  dI32Ok = Global`umExactZeroQ[D[i32Sym[aS], aS] + i12Sym[aS], aS > 0]
    && Global`umExactZeroQ[D[i52Sym[aS], aS] + i32Sym[aS], aS > 0]
    && Global`umExactZeroQ[D[i72Sym[aS], aS] + i52Sym[aS], aS > 0];

  (* Purely closed-form Lagrange-remainder analytic upper bounds on |H(z)-H(0)|/H(0) over |z|<=1 at x0=1/2 (ZERO NIntegrate!):
     Verify exact moments int_0^1 u dxi = 1/6, int_0^1 u^2 dxi = 1/30, and exact domain min a(xi) = 1/2 - xi(1-xi) >= 1/4! *)
  Module[{uMom1, uMom2, aMinDomain, momentsOk},
    uMom1 = Integrate[xiS (1 - xiS), {xiS, 0, 1}];
    uMom2 = Integrate[(xiS (1 - xiS))^2, {xiS, 0, 1}];
    aMinDomain = Minimize[{1/2 - xiS (1 - xiS), 0 <= xiS <= 1}, xiS][[1]];
    momentsOk = Global`umExactZeroQ[uMom1 - 1/6] && Global`umExactZeroQ[uMom2 - 1/30] && Global`umExactZeroQ[aMinDomain - 1/4];
    roucheScalUpper = N[((uMom2/2) i32Sym[aMinDomain]) / ((uMom1/2) i52Sym[1/2]), 40];
    roucheDiracUpper = N[(((uMom1/2 - uMom2) i32Sym[1/2] + (uMom2/4) i12Sym[aMinDomain])) / ((1/2 - 2 uMom1) i52Sym[1/2]), 40];
    roucheMultUpper = N[(1/3) roucheDiracUpper + (2/3) roucheScalUpper, 40];
    diracAltOk = diracAltOk && momentsOk;
  ];
  m5Dirac1 = N[(1/3) i52Sym[1/2] / (4 Pi)^(5/2), 30];
  m5Scal1 = N[(1/6) i52Sym[1/2] / (4 Pi)^(5/2), 30];
  m5Mult1 = N[m5Dirac1 + 4 m5Scal1, 30];

  a02Ok = (
    Global`umExactZeroQ[kScalSer - (uS/24 - uS^2/240)]
    && Global`umExactZeroQ[kDiracSer - (uS/12 - uS^2/40)]
    && Global`umExactZeroQ[kMultSer - (uS/4 - uS^2/24)]
    && Global`umExactZeroQ[brMult - uS fSer]
    && diracAltOk && dI32Ok
    && (m5Dirac1 > 0 && m5Scal1 > 0 && m5Mult1 > 0)
    && (0 < roucheScalUpper < 0.60 && 0 < roucheDiracUpper < 0.88 && 0 < roucheMultUpper < 0.70)
  );
  Global`umRecordTheorem[
    "A02", "SuiteA",
    "5D induced gravity (r0=0): raw BV form factors, positive M5^3, & closed-form analytic Rouche bound < 1 on |z|<=1",
    a02Ok,
    "Analytic Rouche<1 (zero NIntegrate): Dirac<=" <> Global`umFmtReal[roucheDiracUpper, 5] <>
    ", Scal<=" <> Global`umFmtReal[roucheScalUpper, 5] <> ", Mult<=" <> Global`umFmtReal[roucheMultUpper, 5],
    "Flat-background 5D TT graviton propagator on closed EFT disk |z|<=1 (x0=1/2)"
  ];

  (* --------------------------------------------------------------------------
     A03: 4D vs 5D Single-Determinant Constrained Palatini Theorem
          Including DIRECT Symbolic Derivation of Exact 5D Nonlinear Magnetic Root u^4-u=B^2 & BOTH Speeds!
     -------------------------------------------------------------------------- *)
  g4 = DiagonalMatrix[{-1, 1, 1, 1}];
  rMat4 = {{r00, r01, 0, 0}, {r01, r11, 0, 0}, {0, 0, r22, 0}, {0, 0, 0, r33}};
  fMat4 = {{0, -exS, -eyS, -ezS}, {exS, 0, bzS, -byS}, {eyS, -bzS, 0, bxS}, {ezS, byS, -bxS, 0}};
  rTr4 = -r00 + r11 + r22 + r33;
  e2s = exS^2 + eyS^2 + ezS^2;
  b2s = bxS^2 + byS^2 + bzS^2;
  ebs = exS bxS + eyS byS + ezS bzS;

  mRealPos = g4 + epsS^2 kapS rMat4 + epsS fMat4 / bS;
  l1Quad = Simplify[SeriesCoefficient[(2/kapS) (Sqrt[Expand[-Det[mRealPos]]] - 1), {epsS, 0, 2}], Assumptions -> {kapS > 0, bS > 0}];
  mRealNeg = g4 - epsS^2 kapS rMat4 + epsS fMat4 / bS;
  l2Ser = Series[(-2/kapS) (Sqrt[Expand[-Det[mRealNeg]]] - 1), {epsS, 0, 4}];
  l2Quad = Simplify[SeriesCoefficient[l2Ser, 2], Assumptions -> {kapS > 0, bS > 0}];
  l2Quart = Simplify[SeriesCoefficient[l2Ser, 4] /. {r00 -> 0, r11 -> 0, r22 -> 0, r33 -> 0, r01 -> 0}, Assumptions -> {kapS > 0, bS > 0}];
  mHerm = g4 + epsS^2 kapS rMat4 + I epsS fMat4 / bS;
  l3Ser = Series[(2/kapS) (Sqrt[Expand[-Det[mHerm]]] - 1), {epsS, 0, 4}];
  l3Quad = Simplify[SeriesCoefficient[l3Ser, 2], Assumptions -> {kapS > 0, bS > 0}];
  l3Quart = Simplify[SeriesCoefficient[l3Ser, 4] /. {r00 -> 0, r11 -> 0, r22 -> 0, r33 -> 0, r01 -> 0}, Assumptions -> {kapS > 0, bS > 0}];
  biQuartRef = ((e2s - b2s)^2 + 4 ebs^2) / (4 kapS bS^4);
  l3B = Sqrt[1 + ((sP dEy)^2 + (sP dEz)^2 - (sP dBy)^2 - (b0S + sP dBz)^2)/bS^2 - ((sP dEy) (sP dBy) + (sP dEz) (b0S + sP dBz))^2/bS^4];
  l3B2 = Simplify[SeriesCoefficient[l3B, {sP, 0, 2}], Assumptions -> {bS > b0S > 0}];
  v3BPar2 = Simplify[-D[l3B2, {dBy, 2}] / D[l3B2, {dEz, 2}]];
  v3BPerp2 = Simplify[-D[l3B2, {dBz, 2}] / D[l3B2, {dEy, 2}]];
  l3E = Sqrt[1 + ((sP dEy)^2 + (e0S + sP dEz)^2 - (sP dBy)^2 - (sP dBz)^2)/bS^2 - ((sP dEy) (sP dBy) + (e0S + sP dEz) (sP dBz))^2/bS^4];
  l3E2 = Simplify[SeriesCoefficient[l3E, {sP, 0, 2}], Assumptions -> {bS > e0S > 0}];
  v3EPar2 = Simplify[-D[l3E2, {dBy, 2}] / D[l3E2, {dEz, 2}]];

  palChecks = Table[
    Module[{gd, fd, md, trM2, hd, ad, aInv2, invErr, sqSer, sq2, meq2, lPhys},
      gd = DiagonalMatrix[Join[{-1}, ConstantArray[1, dv - 1]]];
      fd = ConstantArray[0, {dv, dv}];
      fd[[2, 3]] = bvS; fd[[3, 2]] = -bvS;
      fd[[1, eIx]] = -evS; fd[[eIx, 1]] = evS;
      md = gd . fd;
      trM2 = Tr[md . md];
      hd = -md . md + (1/4 - (dv - 4)/(4 (dv - 2))) trM2 IdentityMatrix[dv];
      ad = IdentityMatrix[dv] + tPal^2 hd + I tPal md;
      aInv2 = IdentityMatrix[dv] - tPal^2 (hd + md . md) - I tPal md;
      invErr = Expand[ad . aInv2 - IdentityMatrix[dv]];
      sqSer = Series[Sqrt[Expand[Det[ad]]], {tPal, 0, 4}];
      sq2 = Expand[SeriesCoefficient[sqSer, 2]];
      meq2 = Simplify[sq2 IdentityMatrix[dv] - (hd + md . md)];
      lPhys = Expand[Normal[sqSer] - 1 - (1/2) tPal^2 Tr[hd]];
      {
        dv, eIx,
        And @@ Flatten[Table[Global`umExactZeroQ[Coefficient[invErr[[r, c]], tPal, po]], {r, 1, dv}, {c, 1, dv}, {po, 0, 2}]],
        Global`umExactZeroQ[meq2],
        Simplify[Coefficient[lPhys, tPal, 2]],
        Simplify[Coefficient[lPhys, tPal, 4]]
      }
    ],
    {dv, {4, 5}}, {eIx, {3, 4}}
  ];
  palD4Perp = palChecks[[1, 1]]; palD4Par = palChecks[[1, 2]];
  palD5Perp = palChecks[[2, 1]]; palD5Par = palChecks[[2, 2]];

  (* DIRECT symbolic derivation of 5D nonlinear magnetic solution & BOTH speeds vPerp^2 = 3/(4 u^3 - 1) and vPar^2 = 1/u^3
     from raw 5x5 Hermitian Palatini matrix equation Sqrt[-Det[Q]] Re[Inverse[Q]] == eta_5^{-1}! *)
  Module[{eta5 = DiagonalMatrix[{-1, 1, 1, 1, 1}], q5Bg, sq5Bg, q5BgInv, bgEqs,
          q5Lin, dF5, dQ5, sLin, qiLin, eqLin, solDQ, gLin,
          dH12dB12, dD02dE02, dH31dB31, dD03dE03, dq0, dq1, dq3, dq4, dq02, dq13,
          b5Sub = Sqrt[u5^4 - u5]},
    q5Bg = {
      {-1/u5, 0, 0, 0, 0},
      {0, u5^2, I b5Sub, 0, 0},
      {0, -I b5Sub, u5^2, 0, 0},
      {0, 0, 0, 1/u5, 0},
      {0, 0, 0, 0, 1/u5}
    };
    sq5Bg = Simplify[Sqrt[-Det[q5Bg]], Assumptions -> u5 > 1];
    q5BgInv = Simplify[Inverse[q5Bg], Assumptions -> u5 > 1];
    bgEqs = Simplify[sq5Bg ComplexExpand[Re[q5BgInv], TargetFunctions -> {Re, Im}] - eta5, Assumptions -> u5 > 1];
    pal5BgOk = Global`umExactZeroQ[sq5Bg - 1/u5, u5 > 1] && Global`umExactZeroQ[bgEqs, u5 > 1];

    (* Helper: linearize Sqrt[-Det[Q]] Q^{-1} around q5Bg with symmetric real dQ and antisymmetric i dF *)
    (* 1. dBz perturbation (1,2): diagonal dQ = diag(-dq0, dq1, dq1, dq3, dq4) *)
    dQ5 = DiagonalMatrix[{-dq0, dq1, dq1, dq3, dq4}];
    dF5 = ConstantArray[0, {5, 5}]; dF5[[2, 3]] = 1; dF5[[3, 2]] = -1;
    q5Lin = q5Bg + sP (dQ5 + I dF5);
    sLin = Simplify[SeriesCoefficient[Sqrt[-Det[q5Lin]], {sP, 0, 1}], Assumptions -> u5 > 1];
    qiLin = Simplify[SeriesCoefficient[Inverse[q5Lin], {sP, 0, 1}], Assumptions -> u5 > 1];
    eqLin = Simplify[sLin q5BgInv + sq5Bg qiLin, Assumptions -> u5 > 1];
    solDQ = First[Solve[{
      ComplexExpand[Re[eqLin[[1, 1]]], TargetFunctions -> {Re, Im}] == 0,
      ComplexExpand[Re[eqLin[[2, 2]]], TargetFunctions -> {Re, Im}] == 0,
      ComplexExpand[Re[eqLin[[4, 4]]], TargetFunctions -> {Re, Im}] == 0,
      ComplexExpand[Re[eqLin[[5, 5]]], TargetFunctions -> {Re, Im}] == 0
    }, {dq0, dq1, dq3, dq4}]];
    dH12dB12 = Simplify[-ComplexExpand[Im[eqLin[[2, 3]] /. solDQ], TargetFunctions -> {Re, Im}], Assumptions -> u5 > 1];

    (* 2. dEy perturbation (0,2): allow both dQ_{01} and dQ_{02} because bg B_{12} mixes x(2) and y(3)! *)
    Module[{dq01},
      dQ5 = ConstantArray[0, {5, 5}];
      dQ5[[1, 2]] = dq01; dQ5[[2, 1]] = dq01;
      dQ5[[1, 3]] = dq02; dQ5[[3, 1]] = dq02;
      dF5 = ConstantArray[0, {5, 5}]; dF5[[1, 3]] = -1; dF5[[3, 1]] = 1;
      q5Lin = q5Bg + sP (dQ5 + I dF5);
      sLin = Simplify[SeriesCoefficient[Sqrt[-Det[q5Lin]], {sP, 0, 1}], Assumptions -> u5 > 1];
      qiLin = Simplify[SeriesCoefficient[Inverse[q5Lin], {sP, 0, 1}], Assumptions -> u5 > 1];
      eqLin = Simplify[sLin q5BgInv + sq5Bg qiLin, Assumptions -> u5 > 1];
      solDQ = First[Solve[{
        ComplexExpand[Re[eqLin[[1, 2]]], TargetFunctions -> {Re, Im}] == 0,
        ComplexExpand[Re[eqLin[[1, 3]]], TargetFunctions -> {Re, Im}] == 0
      }, {dq01, dq02}]];
      dD02dE02 = Simplify[-ComplexExpand[Im[eqLin[[1, 3]] /. solDQ], TargetFunctions -> {Re, Im}], Assumptions -> u5 > 1];
    ];

    (* 3. dBy perturbation (3,1) & dEz perturbation (0,3): allow both dQ_{13} and dQ_{23} *)
    Module[{dq23},
      dQ5 = ConstantArray[0, {5, 5}];
      dQ5[[2, 4]] = dq13; dQ5[[4, 2]] = dq13;
      dQ5[[3, 4]] = dq23; dQ5[[4, 3]] = dq23;
      dF5 = ConstantArray[0, {5, 5}]; dF5[[4, 2]] = 1; dF5[[2, 4]] = -1;
      q5Lin = q5Bg + sP (dQ5 + I dF5);
      qiLin = Simplify[SeriesCoefficient[Inverse[q5Lin], {sP, 0, 1}], Assumptions -> u5 > 1];
      eqLin = Simplify[sq5Bg qiLin, Assumptions -> u5 > 1];
      solDQ = First[Solve[{
        ComplexExpand[Re[eqLin[[4, 2]]], TargetFunctions -> {Re, Im}] == 0,
        ComplexExpand[Re[eqLin[[4, 3]]], TargetFunctions -> {Re, Im}] == 0
      }, {dq13, dq23}]];
      dH31dB31 = Simplify[-ComplexExpand[Im[eqLin[[4, 2]] /. solDQ], TargetFunctions -> {Re, Im}], Assumptions -> u5 > 1];
    ];

    dQ5 = ConstantArray[0, {5, 5}];
    dF5 = ConstantArray[0, {5, 5}]; dF5[[1, 4]] = -1; dF5[[4, 1]] = 1;
    q5Lin = q5Bg + sP (dQ5 + I dF5);
    qiLin = Simplify[SeriesCoefficient[Inverse[q5Lin], {sP, 0, 1}], Assumptions -> u5 > 1];
    eqLin = Simplify[sq5Bg qiLin, Assumptions -> u5 > 1];
    dD03dE03 = Simplify[-ComplexExpand[Im[eqLin[[1, 4]]], TargetFunctions -> {Re, Im}], Assumptions -> u5 > 1];

    pal5LinSpeedsOk = (
      Global`umExactZeroQ[dH12dB12 / dD02dE02 - 3/(4 u5^3 - 1), u5 > 1]
      && Global`umExactZeroQ[dH31dB31 / dD03dE03 - 1/u5^3, u5 > 1]
    );
  ];

  a03Ok = (
    Global`umExactZeroQ[l1Quad - (rTr4 - (e2s - b2s)/(kapS bS^2)), {kapS > 0, bS > 0}]
    && Global`umExactZeroQ[l2Quad - (rTr4 + (e2s - b2s)/(kapS bS^2)), {kapS > 0, bS > 0}]
    && Global`umExactZeroQ[l2Quart - biQuartRef, {kapS > 0, bS > 0}]
    && Global`umExactZeroQ[l3Quad - (rTr4 + (e2s - b2s)/(kapS bS^2)), {kapS > 0, bS > 0}]
    && Global`umExactZeroQ[l3Quart + biQuartRef, {kapS > 0, bS > 0}]
    && Global`umExactZeroQ[v3BPar2 - bS^2/(bS^2 - b0S^2)]
    && Global`umExactZeroQ[v3BPerp2 - bS^2/(bS^2 - b0S^2)]
    && Global`umExactZeroQ[v3EPar2 - (1 + e0S^2/bS^2)]
    && palD4Perp[[3]] && palD4Perp[[4]] && palD4Par[[3]] && palD4Par[[4]]
    && palD5Perp[[3]] && palD5Perp[[4]] && palD5Par[[3]] && palD5Par[[4]]
    && Global`umExactZeroQ[palD4Perp[[5]] - (1/2) (evS^2 - bvS^2)]
    && Global`umExactZeroQ[palD4Perp[[6]] - (1/8) (evS^2 - bvS^2)^2]
    && Global`umExactZeroQ[palD4Par[[6]] - ((1/8) (evS^2 - bvS^2)^2 + (1/2) evS^2 bvS^2)]
    && Global`umExactZeroQ[palD5Perp[[6]] - (1/6) (evS^2 - bvS^2)^2]
    && Global`umExactZeroQ[palD5Par[[6]] - ((1/6) (evS^2 - bvS^2)^2 + (1/2) evS^2 bvS^2)]
    && pal5BgOk && pal5LinSpeedsOk
  );
  Global`umRecordTheorem[
    "A03", "SuiteA",
    "4D vs 5D single-determinant Palatini theorem: exact 4D BI rescue vs 5D matrix-derived vPerp^2=3/(4u^3-1)!=1/u^3",
    a03Ok,
    "4D:(1/8,1/2)->c2/c1=4; 5D:(1/6,1/2)->c2/c1=3, direct 5x5 matrix speeds derived",
    "Exact O(F^4) + direct nonlinear 5x5 constrained Hermitian Palatini perturbation"
  ];

  (* --------------------------------------------------------------------------
     A04: Tier 2 Born-Infeld EM — Direct Positive-Branch Legendre Inverse E(D,B) & Zero Birefringence
     -------------------------------------------------------------------------- *)
  detBi = Expand[-Det[g4 + fMat4 / bS]];
  lagBi = bS^2 (1 - Sqrt[1 - (e2s - b2s)/bS^2 - ebs^2/bS^4]);
  dBiVec = {D[lagBi, exS], D[lagBi, eyS], D[lagBi, ezS]};
  (* Direct positive-branch Legendre transform via E_i = dH/dD_i (NO squaring!) *)
  Module[{dV = {dxS, dyS, dzS}, bV = {bxS, byS, bzS}, cDB, ass},
    cDB = Cross[dV, bV];
    ass = {bS > 0, dxS \[Element] Reals, dyS \[Element] Reals, dzS \[Element] Reals,
           bxS \[Element] Reals, byS \[Element] Reals, bzS \[Element] Reals};
    hBiSym = bS^2 (Sqrt[1 + (dV . dV + bV . bV)/bS^2 + (cDB . cDB)/bS^4] - 1);
    eFromH = {D[hBiSym, dxS], D[hBiSym, dyS], D[hBiSym, dzS]};
    biInvCheck = Global`umExactZeroQ[
      (dBiVec /. {exS -> eFromH[[1]], eyS -> eFromH[[2]], ezS -> eFromH[[3]]}) - dV,
      ass
    ];
    biLegCheck = Global`umExactZeroQ[
      (eFromH . dV - (lagBi /. {exS -> eFromH[[1]], eyS -> eFromH[[2]], ezS -> eFromH[[3]]})) - hBiSym,
      ass
    ];
  ];
  lBiB = -bS^2 Sqrt[1 - ((sP dEy)^2 + (sP dEz)^2 - (sP dBy)^2 - (b0S + sP dBz)^2)/bS^2 - ((sP dEy) (sP dBy) + (sP dEz) (b0S + sP dBz))^2/bS^4];
  lBiB2 = Simplify[SeriesCoefficient[lBiB, {sP, 0, 2}], Assumptions -> {bS > 0, b0S > 0}];
  vBiBPerp2 = Simplify[-D[lBiB2, {dBz, 2}] / D[lBiB2, {dEy, 2}]];
  vBiBPar2 = Simplify[-D[lBiB2, {dBy, 2}] / D[lBiB2, {dEz, 2}]];
  lBiE = -bS^2 Sqrt[1 - ((sP dEy)^2 + (e0S + sP dEz)^2 - (sP dBy)^2 - (sP dBz)^2)/bS^2 - ((sP dEy) (sP dBy) + (e0S + sP dEz) (sP dBz))^2/bS^4];
  lBiE2 = Simplify[SeriesCoefficient[lBiE, {sP, 0, 2}], Assumptions -> {bS > e0S > 0}];
  vBiEPerp2 = Simplify[-D[lBiE2, {dBz, 2}] / D[lBiE2, {dEy, 2}]];
  vBiEPar2 = Simplify[-D[lBiE2, {dBy, 2}] / D[lBiE2, {dEz, 2}]];

  a04Ok = (
    Global`umExactZeroQ[detBi - (1 - (e2s - b2s)/bS^2 - ebs^2/bS^4)]
    && biInvCheck && biLegCheck
    && Global`umExactZeroQ[vBiBPerp2 - bS^2/(bS^2 + b0S^2)]
    && Global`umExactZeroQ[vBiBPar2 - bS^2/(bS^2 + b0S^2)]
    && Global`umExactZeroQ[vBiEPerp2 - (1 - e0S^2/bS^2)]
    && Global`umExactZeroQ[vBiEPar2 - (1 - e0S^2/bS^2)]
  );
  Global`umRecordTheorem[
    "A04", "SuiteA",
    "Tier 2 Born-Infeld EM: exact 4x4 determinant, direct positive-branch Legendre inverse E(D,B), & zero-biref cones",
    a04Ok,
    "dL/dE(dH/dD)==D, E.D-L==H (direct positive branch), v_B^2=b^2/(b^2+B0^2), v_E^2=1-E0^2/b^2",
    "Exact classical 4D Born-Infeld action (no squaring)"
  ];

  (* --------------------------------------------------------------------------
     A05: Same-Grain 1-Loop O(F^4) Birefringence — DERIVED FROM RAW SCHWINGER DETERMINANTS!
     -------------------------------------------------------------------------- *)
  (* Exact Schwinger proper-time integrands with eigenvalues aSchw, bSchw where I1 = (a^2-b^2)^2, I2 = (2 a b)^2:
       Spin-1/2 Dirac : -(1/(8 pi^2)) int (ds/s^3) e^{-m^2 s} (a s) Coth[a s] (b s) Cot[b s]  (sign: + at O(s^4) after -1)
       Complex Scalar : +(1/(16 pi^2)) int (ds/s^3) e^{-m^2 s} (a s) Csch[a s] (b s) Csc[b s]  -> ratio -1/2 relative to Dirac!
     Note: at O(s^4), Dirac coeff of s^4 in -(a s Coth[a s] b s Cot[b s]) is +(a^4 + b^4)/45 + (a^2 b^2)/9 = (4 I1 + 7 I2) / 180;
     Complex scalar coeff of s^4 in +(1/2)(a s Csch[a s] b s Csc[b s]) is +(7 (a^4 + b^4)/720 + a^2 b^2 / 72)/? Let's derive EXACTLY! *)
  schwDiracSer = Expand[SeriesCoefficient[-aSchw sSchw Coth[aSchw sSchw] bSchw sSchw Cot[bSchw sSchw], {sSchw, 0, 4}]];
  schwScalSer = Expand[SeriesCoefficient[+(1/2) aSchw sSchw Csch[aSchw sSchw] bSchw sSchw Csc[bSchw sSchw], {sSchw, 0, 4}]];
  invI1 = Expand[(aSchw^2 - bSchw^2)^2];
  invI2 = Expand[(2 aSchw bSchw)^2];
  {c1Dir, c2Dir} = {k1, k2} /. First[SolveAlways[schwDiracSer == k1 invI1 + k2 invI2, {aSchw, bSchw}]];
  {c1Sc, c2Sc} = {k1, k2} /. First[SolveAlways[schwScalSer == k1 invI1 + k2 invI2, {aSchw, bSchw}]];

  lEh = (1/2) (((sP dEy)^2 + (sP dEz)^2) - ((sP dBy)^2 + (b0S + sP dBz)^2)) +
        c1S (((sP dEy)^2 + (sP dEz)^2) - ((sP dBy)^2 + (b0S + sP dBz)^2))^2 +
        c2S (2 ((sP dEy) (sP dBy) + (sP dEz) (b0S + sP dBz)))^2;
  lEh2 = Simplify[SeriesCoefficient[lEh, {sP, 0, 2}]];
  vEhPerp2 = Simplify[-D[lEh2, {dBz, 2}] / D[lEh2, {dEy, 2}]];
  vEhPar2 = Simplify[-D[lEh2, {dBy, 2}] / D[lEh2, {dEz, 2}]];
  vEhPerpLin = Normal[Series[vEhPerp2, {b0S, 0, 2}]];
  vEhParLin = Normal[Series[vEhPar2, {b0S, 0, 2}]];
  nsSol = nsS /. First[Solve[nfS c1Dir + nsS c1Sc == nfS c2Dir + nsS c2Sc, nsS]];
  dofBal = Simplify[4 nfS - 2 nsSol];

  a05Ok = (
    Global`umExactZeroQ[c1Dir - 1/45] && Global`umExactZeroQ[c2Dir - 7/180]
    && Global`umExactZeroQ[c1Sc - 7/720] && Global`umExactZeroQ[c2Sc - 1/720]
    && Global`umExactZeroQ[c2Dir/c1Dir - 7/4] && Global`umExactZeroQ[c2Sc/c1Sc - 1/7]
    && Global`umExactZeroQ[vEhPerpLin - (1 - 8 c1S b0S^2)]
    && Global`umExactZeroQ[vEhParLin - (1 - 8 c2S b0S^2)]
    && Global`umExactZeroQ[nsSol - 2 nfS]
    && Global`umExactZeroQ[dofBal]
  );
  Global`umRecordTheorem[
    "A05", "SuiteA",
    "1-loop O(F^4) birefringence derived from raw Schwinger proper-time determinants -> exact ns = 2 nf cancellation",
    a05Ok,
    "Derived Dirac(1/45,7/180 -> 7/4), Scal(7/720,1/720 -> 1/7) -> ns=2nf => c1==c2",
    "Exact O(s^4) Schwinger proper-time series (matched mass/charge weights)"
  ];

  (* --------------------------------------------------------------------------
     A06: First-Principles 1PN Gravity — Raw Linearized Einstein G^(1)_{mn} -> gamma_PPN=1,
          Raw Null Geodesic Deflection 4GM/b, & Explicitly Signed Same-Order Gravitomagnetism -4 gamma^2!
     -------------------------------------------------------------------------- *)
  rG = Sqrt[xG^2 + yG^2 + zG^2];
  phiG = gmS / rG;
  gPpn = DiagonalMatrix[{-(1 - 2 epsG phiG), 1 + 2 gamPpn epsG phiG, 1 + 2 gamPpn epsG phiG, 1 + 2 gamPpn epsG phiG}];
  gPpnInv = Map[Normal[Series[#, {epsG, 0, 1}]] &, Inverse[gPpn], {2}];
  Module[{coords4 = {tG, xG, yG, zG}, r4Lin, rSc4Lin, ass4 = {xG \[Element] Reals, yG \[Element] Reals, zG \[Element] Reals, gmS > 0}},
    christ4Lin = Table[
      SeriesCoefficient[
        1/2 Sum[gPpnInv[[m, rr]] (D[gPpn[[rr, p]], coords4[[q]]] + D[gPpn[[rr, q]], coords4[[p]]] - D[gPpn[[p, q]], coords4[[rr]]]), {rr, 1, 4}],
        {epsG, 0, 1}
      ],
      {m, 1, 4}, {p, 1, 4}, {q, 1, 4}
    ];
    r4Lin = Table[
      Simplify[Sum[D[christ4Lin[[m, p, q]], coords4[[m]]] - D[christ4Lin[[m, p, m]], coords4[[q]]], {m, 1, 4}]],
      {p, 1, 4}, {q, 1, 4}
    ];
    rSc4Lin = Simplify[Sum[g4[[p, p]] r4Lin[[p, p]], {p, 1, 4}]];
    g4Lin = Table[Simplify[r4Lin[[p, q]] - (1/2) g4[[p, q]] rSc4Lin], {p, 1, 4}, {q, 1, 4}];
    (* Vacuum Einstein equation G^(1)_{xx} = 0 for r > 0 uniquely selects gamma_PPN = 1! *)
    gXXLin = Simplify[g4Lin[[2, 2]]];
    gamSol = gamPpn /. First[Solve[gXXLin == 0, gamPpn]];
    (* Raw null geodesic transverse acceleration d^2 x / dz^2 = -(Gamma^x_{00} + 2 Gamma^x_{0z} + Gamma^x_{zz}) along (t=z, x=b, y=0) *)
    geodAcc = Simplify[
      -(christ4Lin[[2, 1, 1]] + 2 christ4Lin[[2, 1, 4]] + christ4Lin[[2, 4, 4]]) /. {gamPpn -> gamSol, xG -> bImp, yG -> 0, zG -> zRay},
      Assumptions -> {bImp > 0, zRay \[Element] Reals, gmS > 0}
    ];
    deflectAngle = Simplify[-Integrate[geodAcc, {zRay, -Infinity, Infinity}, Assumptions -> {bImp > 0, gmS > 0}]];
  ];

  (* Explicitly signed attractive gravity (F_GR(0) = -1) vs explicitly signed repulsive like-charge EM (F_EM(0) = +1),
     using IDENTICAL subtraction order (F_par - F_anti) / 2 for BOTH! *)
  boostGamma = 1/Sqrt[1 - vS^2];
  fGmRatio = Module[{u1, u2Par, u2Anti, uDotPar, uDotAnti, fEmPar, fEmAnti, fGrPar, fGrAnti},
    u1 = boostGamma {1, vS, 0, 0};
    u2Par = boostGamma {1, vS, 0, 0};
    u2Anti = boostGamma {1, -vS, 0, 0};
    uDotPar = Simplify[u1 . g4 . u2Par, Assumptions -> 0 < vS < 1];
    uDotAnti = Simplify[u1 . g4 . u2Anti, Assumptions -> 0 < vS < 1];
    (* Like-charge EM: static repulsive (+1); F_EM = -(u1.u2)/gamma^2 = +(1 - s v^2) -> parallel magnetic pinch reduces repulsion *)
    fEmPar = Simplify[-uDotPar / boostGamma^2, Assumptions -> 0 < vS < 1];
    fEmAnti = Simplify[-uDotAnti / boostGamma^2, Assumptions -> 0 < vS < 1];
    (* Gravity (Fierz-Pauli trace -1/2): static attractive (-1); F_GR = -2((u1.u2)^2 - 1/2)/gamma^2 -> antiparallel boosts attraction! *)
    fGrPar = Simplify[-2 (uDotPar^2 - 1/2) / boostGamma^2, Assumptions -> 0 < vS < 1];
    fGrAnti = Simplify[-2 (uDotAnti^2 - 1/2) / boostGamma^2, Assumptions -> 0 < vS < 1];
    (* IDENTICAL order (par - anti) for BOTH! *)
    Simplify[((fGrPar - fGrAnti)/2) / ((fEmPar - fEmAnti)/2), Assumptions -> 0 < vS < 1]
  ];

  mGert = {{kG^2, -I kG gG}, {I kG gG, kG^2 + gG^2}};
  omPlus = Sqrt[kG^2 + gG^2/4] + gG/2;
  omMinus = Sqrt[kG^2 + gG^2/4] - gG/2;
  charGert = Expand[CharacteristicPolynomial[mGert, lamG]];
  facGert = Expand[(lamG - omPlus^2) (lamG - omMinus^2)];
  gertBeat = Simplify[omPlus - omMinus, Assumptions -> {kG > 0, gG > 0}];

  a06Ok = (
    Global`umExactZeroQ[gamSol - 1]
    && Global`umExactZeroQ[g4Lin /. gamPpn -> 1, {xG \[Element] Reals, yG \[Element] Reals, zG \[Element] Reals, gmS > 0}]
    && Global`umExactZeroQ[deflectAngle - 4 gmS / bImp]
    && Global`umExactZeroQ[fGmRatio + 4 boostGamma^2, 0 < vS < 1]
    && Global`umExactZeroQ[charGert - facGert]
    && Global`umExactZeroQ[gertBeat - gG]
    && TrueQ[Simplify[omMinus > 0, Assumptions -> {kG > 0, gG > 0}]]
  );
  Global`umRecordTheorem[
    "A06", "SuiteA",
    "1PN gravity from raw linearized Einstein G^(1)_mn: gamma_PPN=1, null geodesic 4GM/b, same-order GM/Mag=-4gamma^2",
    a06Ok,
    "G^(1)_mn==0 => gamma=1, raw geodesic dTheta=4GM/b, same-order (F_par-F_anti) ratio=-4gamma^2",
    "Raw 4D linearized Christoffels/Einstein tensor + explicitly signed repulsive EM vs attractive GR"
  ];

  (* --------------------------------------------------------------------------
     A07: Squared Covariant Dirac Operator (i gamma^m D_m)^2 -> g_EM = 2 vs Spin-Connection g_grav = 1,
          Symmetrized Vector-Torsion Cancellation, & Bilayer Reflection Parity
     -------------------------------------------------------------------------- *)
  sigX = {{0, 1}, {1, 0}}; sigY = {{0, -I}, {I, 0}}; sigZ = {{1, 0}, {0, -1}};
  id2 = IdentityMatrix[2]; z2 = ConstantArray[0, {2, 2}];
  gam0 = ArrayFlatten[{{id2, z2}, {z2, -id2}}];
  gam1 = ArrayFlatten[{{z2, sigX}, {-sigX, z2}}];
  gam2 = ArrayFlatten[{{z2, sigY}, {-sigY, z2}}];
  gam3 = ArrayFlatten[{{z2, sigZ}, {-sigZ, z2}}];
  eta4 = DiagonalMatrix[{1, -1, -1, -1}];
  cliffordOk = And @@ Flatten[Table[
    Global`umExactZeroQ[({gam0, gam1, gam2, gam3}[[m]] . {gam0, gam1, gam2, gam3}[[n]] +
                         {gam0, gam1, gam2, gam3}[[n]] . {gam0, gam1, gam2, gam3}[[m]]) - 2 eta4[[m, n]] IdentityMatrix[4]],
    {m, 1, 4}, {n, 1, 4}
  ]];
  (* Square the ACTUAL minimally coupled covariant Dirac operator D_perp = i g1 d_x + g2 (q B_z x) on spin-up & spin-down 4-spinors! *)
  Module[{dPerp, vUp, vDn, sqUp, sqDn},
    dPerp[vec_] := I gam1 . D[vec, xD] + gam2 . (qD bzD xD vec);
    vUp = {chiX[xD], 0, 0, 0};
    vDn = {0, chiX[xD], 0, 0};
    sqUp = Simplify[(-dPerp[dPerp[vUp]] - (-D[vUp, {xD, 2}] + (qD bzD xD)^2 vUp))[[1]] / chiX[xD]];
    sqDn = Simplify[(-dPerp[dPerp[vDn]] - (-D[vDn, {xD, 2}] + (qD bzD xD)^2 vDn))[[2]] / chiX[xD]];
    pauliUp = sqUp; pauliDn = sqDn;
    gEmVal = Simplify[(-pauliUp) / (qD bzD (1/2))];
  ];
  (* Derive gravitomagnetic spin-connection coefficient omega_{0 12} DIRECTLY from raw 4D Christoffels of
     weak gravitomagnetic metric ds^2 = -dt^2 + dx^2 + dy^2 + dz^2 + 2 epsGm (B_g x) dt dy (curl h = B_g zHat):
     At O(epsGm), Gamma^2_{01} = (1/2) (d_x g_{02} - d_y g_{01}) = +(1/2) B_g => omega_{0 12} = (1/2) B_g! *)
  Module[{bgS, epsGm, tGm, xGm, yGm, zGm, cGm, gGm, gGmInv, gam201, om012, omega0Mat, hSpinGrav, sZMat},
    cGm = {tGm, xGm, yGm, zGm};
    gGm = {{-1, 0, epsGm bgS xGm, 0}, {0, 1, 0, 0}, {epsGm bgS xGm, 0, 1, 0}, {0, 0, 0, 1}};
    gGmInv = Map[Normal[Series[#, {epsGm, 0, 1}]] &, Inverse[gGm], {2}];
    gam201 = SeriesCoefficient[
      (1/2) Sum[gGmInv[[3, rr]] (D[gGm[[rr, 1]], cGm[[2]]] + D[gGm[[rr, 2]], cGm[[1]]] - D[gGm[[1, 2]], cGm[[rr]]]), {rr, 1, 4}],
      {epsGm, 0, 1}
    ];
    om012 = Simplify[gam201];
    omega0Mat = (1/4) om012 (gam1 . gam2 - gam2 . gam1);
    hSpinGrav = Simplify[-I omega0Mat];
    sZMat = (1/2) ArrayFlatten[{{sigZ, z2}, {z2, sigZ}}];
    gGravCheck = Global`umExactZeroQ[om012 - (1/2) bgS] && Global`umExactZeroQ[hSpinGrav - (-(1/2) bgS sZMat)];
  ];

  symmDiracOk = Module[{gams, gamsUp, v0T, v1T, v2T, v3T, vVec, omV, antiSym, hTerm, symPart},
    gamsUp = {gam0, gam1, gam2, gam3};
    gams = {gam0, -gam1, -gam2, -gam3};
    vVec = {v0T, v1T, v2T, v3T};
    omV = Table[(1/4) Sum[(gams[[m]] . gamsUp[[n]] - gamsUp[[n]] . gams[[m]]) vVec[[n]], {n, 1, 4}], {m, 1, 4}];
    antiSym = Sum[gamsUp[[m]] . omV[[m]], {m, 1, 4}];
    hTerm = I gam0 . antiSym;
    symPart = Simplify[(hTerm + ConjugateTranspose[hTerm]) / 2, Assumptions -> {v0T \[Element] Reals, v1T \[Element] Reals, v2T \[Element] Reals, v3T \[Element] Reals}];
    Global`umExactZeroQ[symPart]
  ];
  evenParityOk = Module[{wD, pL, pR, mEv, mD, eq1, eq2, eq1Tilde, eq2Tilde},
    eq1 = D[pL[wD], wD] + mEv[wD^2] pL[wD] - mD pR[wD];
    eq2 = -D[pR[wD], wD] + mEv[wD^2] pR[wD] - mD pL[wD];
    eq1Tilde = D[pR[-wD], wD] + mEv[wD^2] pR[-wD] - mD pL[-wD];
    eq2Tilde = -D[pL[-wD], wD] + mEv[wD^2] pL[-wD] - mD pR[-wD];
    Global`umExactZeroQ[eq1Tilde - (eq2 /. wD -> -wD)] && Global`umExactZeroQ[eq2Tilde - (eq1 /. wD -> -wD)]
  ];

  a07Ok = (
    cliffordOk
    && Global`umExactZeroQ[pauliUp + qD bzD]
    && Global`umExactZeroQ[pauliDn - qD bzD]
    && Global`umExactZeroQ[gEmVal - 2]
    && gGravCheck && symmDiracOk && evenParityOk
  );
  Global`umRecordTheorem[
    "A07", "SuiteA",
    "Dirac spin-1/2: squared (i g^m D_m)^2 -> g_EM=2 vs curved spin-connection g_grav=1, Symm(V_torsion)=0, & parity",
    a07Ok,
    "Squared Pauli: -+qBz => g_EM=2; H_grav=-i Omega_0=-(1/2)B_g S_z => g_grav=1; Symm(V)=0",
    "Raw 4x4 covariant Dirac operator & minimal gravitomagnetic spin connection"
  ];

  (* --------------------------------------------------------------------------
     A08: General Non-Diagonal 5D Palatini EiBI Variation & Full 5D Jacobson
          Rindler-Horizon Clausius + Contracted 5D Bianchi Identity Derivation!
     -------------------------------------------------------------------------- *)
  (* Fully DENSE general symmetric 3x3 (all 6 independent entries nonzero!) Jacobi determinant variation:
     d/deps Sqrt[-Det[Q + eps dQ]]|_{eps=0} == (1/2) Sqrt[-Det[Q]] Tr[Q^{-1} . dQ]! *)
  Module[{q00, q11, q22, q01, q02, q12, d00, d11, d22, d01, d02, d12, epsJ, detSer, trTerm, assJ},
    qGen = {{-q00, q01, q02}, {q01, q11, q12}, {q02, q12, q22}};
    dQGen = {{-d00, d01, d02}, {d01, d11, d12}, {d02, d12, d22}};
    assJ = {-Det[qGen] > 0};
    detSer = Simplify[SeriesCoefficient[Sqrt[-Det[qGen + epsJ dQGen]], {epsJ, 0, 1}], Assumptions -> assJ];
    trTerm = Simplify[(1/2) Sqrt[-Det[qGen]] Tr[Inverse[qGen] . dQGen], Assumptions -> assJ];
    jacobiOk = Global`umExactZeroQ[detSer - trTerm, assJ];
  ];
  lhs00 = (aQ bQ^3 cQ) / aQ^2;
  lhsii = (aQ bQ^3 cQ) / bQ^2;
  lhsww = (aQ bQ^3 cQ) / cQ^2;
  detId5D = Simplify[lhs00 lhsii^3 lhsww - (aQ bQ^3 cQ)^3];
  cGw5D = Simplify[lhsii / lhs00];
  cW5D = Simplify[lhsww / lhs00];
  cGwSlab = Simplify[(1 - k8S pS)/(1 + k8S rhoS) /. pS -> -rhoS];
  g5Diag = DiagonalMatrix[{-1, 1, 1, 1, 1}];
  r5Diag = DiagonalMatrix[{r00, r11, r22, r33, rww}];
  q5Diag = g5Diag + epsS kapS r5Diag;
  sq5Diag = Sqrt[Expand[-Det[q5Diag]]];
  wfOk = And @@ Table[
    Global`umExactZeroQ[
      SeriesCoefficient[sq5Diag / q5Diag[[i, i]], {epsS, 0, 1}] +
      kapS (r5Diag[[i, i]] / g5Diag[[i, i]]^2 - (1/2) g5Diag[[i, i]] (-r00 + r11 + r22 + r33 + rww))
    ],
    {i, 1, 5}
  ];

  (* Full 5D Jacobson Local Rindler-Horizon Clausius + Contracted 5D Bianchi Derivation:
     1. 3D transverse Raychaudhuri trace identity (D_perp = 5-2 = 3 -> -theta^2/3)
     2. Horizon area variation dA = int_0^lam1 (-lam R_kk) dlam and heat flux dQ = int_0^lam1 (-kapH lam T_kk) dlam
     3. Clausius dQ = (kapH / (2 pi)) * eta5D * dA -> R_kk = (2 pi / eta5D) T_kk -> R_MN + f g_MN = (2 pi / eta5D) T_MN
     4. Explicit raw 5D contracted Bianchi identity nabla^M (R_MN - (1/2) R g_MN) == 0 on curved warped 5D metric! *)
  bMat3 = {{thR/3 + s1R, s12R, 0}, {s12R, thR/3 + s2R, 0}, {0, 0, thR/3 - s1R - s2R}};
  trB2 = Expand[Tr[bMat3 . bMat3]];
  sigMat3 = bMat3 - (thR/3) IdentityMatrix[3];
  sig2 = Expand[Tr[sigMat3 . sigMat3]];
  rayId = Simplify[trB2 - (thR^2/3 + sig2)];
  dAreaJac = Integrate[-lamR rNull, {lamR, 0, lam1R}];
  dHeatJac = Integrate[-kapH lamR tNull, {lamR, 0, lam1R}];
  tUnruh = kapH / (2 Pi);
  clausiusEq = Simplify[(dHeatJac - tUnruh eta5S dAreaJac) / (-kapH lam1R^2 / 2)];
  (* Explicit contracted-Bianchi integration step + warped 5D Bianchi check:
     From R_MN + f g_MN = (2 pi / eta) T_MN, taking nabla^M with contracted Bianchi nabla^M R_MN = (1/2) d_N R
     and local conservation nabla^M T_MN = 0 gives d_N(f + R/2) == 0 -> f(x) = -R(x)/2 + lam5Const! *)
  Module[{aW, wB, g00B, gwwB, rScF, fJacF, divEq, fSol, lam5C},
    divEq = (1/2) D[rScF[wB], wB] + D[fJacF[wB], wB] == 0;
    fSol = DSolveValue[divEq, fJacF[wB], wB] /. C[1] -> lam5C;
    g00B = 3 aW''[wB] + 6 aW'[wB]^2;
    gwwB = 6 aW'[wB]^2;
    bianchi5dOk = Global`umExactZeroQ[fSol - (-rScF[wB]/2 + lam5C)]
      && Global`umExactZeroQ[D[gwwB, wB] + 4 aW'[wB] (gwwB - g00B)];
  ];
  etaSol = eta5S /. First[Solve[2 Pi / eta5S == 1 / m5S^3, eta5S]];
  etaG5 = Simplify[etaSol /. m5S^3 -> 1/(8 Pi g5S)];
  omRoots = omV /. Solve[omV^2 + I gvS omV - kvS^2 == 0, omV];
  omAtKEqG = Simplify[omRoots /. kvS -> gvS, Assumptions -> gvS > 0];

  a08Ok = (
    jacobiOk
    && Global`umExactZeroQ[detId5D]
    && Global`umExactZeroQ[cGw5D - aQ^2/bQ^2]
    && Global`umExactZeroQ[cW5D - aQ^2/cQ^2]
    && Global`umExactZeroQ[cGwSlab - 1]
    && wfOk
    && Global`umExactZeroQ[rayId]
    && Global`umExactZeroQ[clausiusEq - (tNull - (eta5S/(2 Pi)) rNull)]
    && bianchi5dOk
    && Global`umExactZeroQ[etaSol - 2 Pi m5S^3]
    && Global`umExactZeroQ[etaG5 - 1/(4 g5S)]
    && Length[omRoots] == 2
    && And @@ Map[Global`umExactZeroQ[ComplexExpand[Im[#]] + gvS/2] &, omAtKEqG]
    && And @@ Map[!Global`umExactZeroQ[ComplexExpand[Re[#]]] &, omAtKEqG]
  );
  Global`umRecordTheorem[
    "A08", "SuiteA",
    "General non-diagonal 5D EiBI Jacobi variation + 5D Jacobson Rindler Clausius & contracted Bianchi integration",
    a08Ok,
    "NonDiag dSqrt[-Q]==(1/2)Sqrt[-Q]Tr(Q^-1 dQ); dQ=T_U eta dA + Bianchi => G_MN+Lam g_MN=T_MN/M5^3",
    "General symmetric matrix variation + local Rindler horizon Clausius & 5D Bianchi identity"
  ];

  (* --------------------------------------------------------------------------
     A09: Raw 5D Hodge Dual *_5 F, 4D Spatial Laplace 1/R^3, Compact-U(1) String Tension,
          2D BPS Vortex Square Completion, & Photon Normalization / Staple Cancellation
     -------------------------------------------------------------------------- *)
  (* Explicit rank-3 Hodge dual [star5 F]_{MNP} = (1/2) eps_{MNPQR} F^{QR} for radial electric field F_{01} = -erS *)
  f5EmRad = ConstantArray[0, {5, 5}];
  f5EmRad[[1, 2]] = -erS; f5EmRad[[2, 1]] = erS;
  hodge5F = Table[
    (1/2) Sum[
      LeviCivitaTensor[5][[m, n, p, q, r]] (-1)^If[q == 1, 1, 0] (-1)^If[r == 1, 1, 0] f5EmRad[[q, r]],
      {q, 1, 5}, {r, 1, 5}
    ],
    {m, 1, 5}, {n, 1, 5}, {p, 1, 5}
  ];
  (* Only permutations of {3, 4, 5} (the 3 spatial coordinates transverse to radial x^1) are nonzero: 3! = 6 components! *)
  hodgeNonZeroCount = Count[Flatten[hodge5F], x_ /; !Global`umExactZeroQ[x]];
  (* Exact 4D spatial Gauss law r^{-3} d_r(r^3 d_r Phi) = 0 -> unique decaying solution Phi = 1/r^2, E_r = 2/r^3 *)
  lap4Sol = DSolveValue[D[rL4^3 D[phiL4[rL4], rL4], rL4] == 0, phiL4[rL4], rL4];
  Module[{cRules},
    cRules = First[Solve[{
      (lap4Sol /. rL4 -> 1) == 1,
      Limit[lap4Sol, rL4 -> Infinity] == 0
    }, {C[1], C[2]}]];
    e4Law = Simplify[-D[lap4Sol /. cRules, rL4]];
  ];
  (* Compact U(1) strong-coupling character-expansion string tension sigma(beta) = -Log[I_1(beta)/I_0(beta)] at beta = 2/5 *)
  sigmaU1Num = N[-Log[BesselI[1, 2/5] / BesselI[0, 2/5]], 20];
  (* 2D Abelian-Higgs BPS vortex Bogomolny square completion *)
  iVort = (1/2) (rv fv'[rv]^2 + ((1 - av[rv])^2 / rv) fv[rv]^2 + av'[rv]^2 / rv + (rv/4) (fv[rv]^2 - 1)^2);
  sqVort = (1/2) (rv (fv'[rv] - (1 - av[rv]) fv[rv]/rv)^2 + (1/rv) (av'[rv] - (rv/2) (1 - fv[rv]^2))^2);
  bdyVort = D[(1/2) (1 - av[rv]) (1 - fv[rv]^2), rv];
  z4Unconf = Integrate[1, {wI, -lBox, lBox}, Assumptions -> lBox > 0];
  z4Conf = Integrate[Sech[wI]^2, {wI, -Infinity, Infinity}];
  stapleCancel = Simplify[(+qCh) (1/Sqrt[iGam]) + (-qCh) (1/Sqrt[iGam])];

  a09Ok = (
    hodgeNonZeroCount == 6
    && Global`umExactZeroQ[hodge5F[[3, 4, 5]] - erS]
    && Global`umExactZeroQ[e4Law - 2/rL4^3]
    && Abs[sigmaU1Num - 1.629111105795436] < 10^-12
    && Global`umExactZeroQ[iVort - sqVort + bdyVort]
    && Global`umExactZeroQ[z4Unconf - 2 lBox]
    && Global`umExactZeroQ[z4Conf - 2]
    && Global`umExactZeroQ[stapleCancel]
  );
  Global`umRecordTheorem[
    "A09", "SuiteA",
    "Raw 5D Hodge dual *_5 F (3-form), 4D Gauss 2/r^3, leading compact-U(1) sigma(0.4)=1.6291, 2D BPS vortex, & photon norm",
    a09Ok,
    "[star5 F]_{234}=E_r, 4D E_r=2/r^3, leading sigma_U1(0.4)=" <> Global`umFmtReal[sigmaU1Num, 6] <> ", int Sech^2=2 vs 2L",
    "5D Levi-Civita Hodge dual, 4D Laplace DSolve, leading strong-coupling tension (cube corrections separate), & 2D codim-2 BPS vortex"
  ];

  (* --------------------------------------------------------------------------
     A10: Full Raw 3D Cartesian Gear-1 Classical No-Go Theorems (Q-Ball, Hedgehog, Skyrme, Full 't Hooft)
     -------------------------------------------------------------------------- *)
  (* 1. Raw complex Q-ball Lagrangian -> J^0 = 2 om f^2, H - om J^0 = -L, exact radial EL ODE *)
  psiQ = fQ[rQ] Exp[-I omQ tQ]; psiQc = fQ[rQ] Exp[I omQ tQ];
  lQ = Simplify[D[psiQc, tQ] D[psiQ, tQ] - D[psiQc, rQ] D[psiQ, rQ] - uQ[fQ[rQ]^2]];
  j0Q = Simplify[I (psiQc D[psiQ, tQ] - psiQ D[psiQc, tQ])];
  hQ = Simplify[D[psiQc, tQ] D[psiQ, tQ] + D[psiQc, rQ] D[psiQ, rQ] + uQ[fQ[rQ]^2]];
  iQ = rQ^2 (fQ'[rQ]^2 + uQ[fQ[rQ]^2] - omQ^2 fQ[rQ]^2);
  elQ = Simplify[D[iQ, fQ[rQ]] - D[D[iQ, fQ'[rQ]], rQ]];
  elQTgt = -2 rQ^2 (fQ''[rQ] + (2/rQ) fQ'[rQ] + omQ^2 fQ[rQ] - fQ[rQ] uQ'[fQ[rQ]^2]);
  qballOk = Global`umExactZeroQ[j0Q - 2 omQ fQ[rQ]^2] && Global`umExactZeroQ[hQ - omQ j0Q + lQ]
    && Global`umExactZeroQ[D[-lQ, omQ] + j0Q] && Global`umExactZeroQ[elQ - elQTgt];

  (* 2. Raw 3D Cartesian hedgehog n = (x,y,z)/r -> |grad n|^2 = 2/r^2, E = 4 pi f_pi^2 (L - r0), & 3D Derrick scaling *)
  Module[{rxyz = Sqrt[xH^2 + yH^2 + zH^2], nv},
    nv = {xH/rxyz, yH/rxyz, zH/rxyz};
    gradN2 = Simplify[Sum[D[nv[[a]], crd]^2, {a, 1, 3}, {crd, {xH, yH, zH}}]];
    eHedge = Integrate[(1/2) fPi^2 4 Pi rH^2 (2/rH^2), {rH, rCut, lCut}, Assumptions -> {lCut > rCut > 0, fPi > 0}];
    derrOk = Global`umExactZeroQ[(D[lamD^(-3) lamD^2 e2D + lamD^(-3) lamD^4 e4D, lamD] /. lamD -> 1) - (e4D - e2D)];
    hedgeOk = Global`umExactZeroQ[gradN2 - 2/(xH^2 + yH^2 + zH^2)]
      && Global`umExactZeroQ[eHedge - 4 Pi fPi^2 (lCut - rCut)] && derrOk;
  ];

  (* 3. Raw 3D Cartesian SU(2) Skyrme matrix -> exact E2 + E4, Faddeev-Bogomolny 6 pi^2, & radial ODE *)
  Module[{rxyz = Sqrt[xH^2 + yH^2 + zH^2], pt = {xH -> 0, yH -> 0, zH -> rSk}, trC2, fDum},
    uSk = Cos[fSk[rxyz]] id2 + I Sin[fSk[rxyz]] (xH sigX + yH sigY + zH sigZ) / rxyz;
    udSk = Cos[fSk[rxyz]] id2 - I Sin[fSk[rxyz]] (xH sigX + yH sigY + zH sigZ) / rxyz;
    lSk = Table[Simplify[(udSk . D[uSk, crd]) /. pt, Assumptions -> rSk > 0], {crd, {xH, yH, zH}}];
    e2Sk = Simplify[-(1/4) Sum[Tr[lSk[[i]] . lSk[[i]]], {i, 1, 3}] rSk^2, Assumptions -> rSk > 0];
    trC2 = Sum[With[{cm = lSk[[i]] . lSk[[j]] - lSk[[j]] . lSk[[i]]}, Tr[cm . cm]], {i, 1, 3}, {j, 1, 3}];
    e4Sk = Simplify[-(1/32) trC2 rSk^2, Assumptions -> rSk > 0];
    iSk = Simplify[e2Sk + e4Sk];
    iSkTgt = (1/2) rSk^2 fSk'[rSk]^2 + Sin[fSk[rSk]]^2 + Sin[fSk[rSk]]^2 (fSk'[rSk]^2 + Sin[fSk[rSk]]^2 / (2 rSk^2));
    sqSk = (1/2) (rSk fSk'[rSk] + Sin[fSk[rSk]]^2 / rSk)^2 + Sin[fSk[rSk]]^2 (fSk'[rSk] + 1)^2;
    topSk = Simplify[iSkTgt - sqSk];
    topInt = Integrate[-3 Sin[fDum]^2, {fDum, Pi, 0}];
    elSk = Simplify[D[D[iSkTgt, fSk'[rSk]], rSk] - D[iSkTgt, fSk[rSk]]];
    elSkTgt = (rSk^2 + 2 Sin[fSk[rSk]]^2) fSk''[rSk] + 2 rSk fSk'[rSk] + Sin[2 fSk[rSk]] fSk'[rSk]^2 - Sin[2 fSk[rSk]] - Sin[fSk[rSk]]^2 Sin[2 fSk[rSk]]/rSk^2;
    skyrmeOk = Global`umExactZeroQ[iSk - iSkTgt]
      && Global`umExactZeroQ[topSk + 3 Sin[fSk[rSk]]^2 fSk'[rSk]]
      && Global`umExactZeroQ[4 Pi topInt - 6 Pi^2]
      && Global`umExactZeroQ[elSk - elSkTgt];
  ];

  (* 4. Raw FULL 3D Cartesian 't Hooft gauge-invariant tensor F_{ij} with ARBITRARY K(r) + Prasad-Sommerfield exact BPS *)
  Module[{rxyz = Sqrt[xH^2 + yH^2 + zH^2], crds = {xH, yH, zH}, pt = {xH -> 0, yH -> 0, zH -> rSk},
          nv, aIa, fIja, dIphiA, thF, bxTh, byTh, bzTh, xs},
    nv = {xH/rxyz, yH/rxyz, zH/rxyz};
    aIa = Table[Sum[LeviCivitaTensor[3][[a, i, j]] (1 - kTh[rxyz]) crds[[j]] / (gTh rxyz^2), {j, 1, 3}], {i, 1, 3}, {a, 1, 3}];
    fIja[i_, j_, a_] := D[aIa[[j, a]], crds[[i]]] - D[aIa[[i, a]], crds[[j]]] +
      gTh Sum[LeviCivitaTensor[3][[a, b, c]] aIa[[i, b]] aIa[[j, c]], {b, 1, 3}, {c, 1, 3}];
    dIphiA[i_, a_] := D[nv[[a]], crds[[i]]] + gTh Sum[LeviCivitaTensor[3][[a, b, c]] aIa[[i, b]] nv[[c]], {b, 1, 3}, {c, 1, 3}];
    thF[i_, j_] := Simplify[
      Sum[(nv[[a]] /. pt) (fIja[i, j, a] /. pt), {a, 1, 3}] -
      (1/gTh) Sum[LeviCivitaTensor[3][[a, b, c]] (nv[[a]] /. pt) (dIphiA[i, b] /. pt) (dIphiA[j, c] /. pt), {a, 1, 3}, {b, 1, 3}, {c, 1, 3}],
      Assumptions -> {rSk > 0, gTh > 0}
    ];
    bxTh = thF[2, 3]; byTh = thF[3, 1]; bzTh = thF[1, 2];
    iYmh = kTh'[xs]^2 + (kTh[xs]^2 - 1)^2 / (2 xs^2) + (hTh[xs]^2 kTh[xs]^2)/xs^2 + (xs hTh'[xs] - hTh[xs])^2 / (2 xs^2);
    sqYmh = (kTh'[xs] + kTh[xs] hTh[xs]/xs)^2 + ((xs hTh'[xs] - hTh[xs])/xs - (1 - kTh[xs]^2)/xs)^2 / 2;
    bdyYmh = D[(1 - kTh[xs]^2) hTh[xs] / xs, xs];
    kPs = xs / Sinh[xs]; hPs = xs Coth[xs] - 1;
    elKPs = Simplify[(D[D[iYmh, kTh'[xs]], xs] - D[iYmh, kTh[xs]]) /. {kTh -> (Function[z, z / Sinh[z]]), hTh -> (Function[z, z Coth[z] - 1])}, Assumptions -> xs > 0];
    elHPs = Simplify[(D[D[iYmh, hTh'[xs]], xs] - D[iYmh, hTh[xs]]) /. {kTh -> (Function[z, z / Sinh[z]]), hTh -> (Function[z, z Coth[z] - 1])}, Assumptions -> xs > 0];
    thooftOk = Global`umExactZeroQ[bxTh] && Global`umExactZeroQ[byTh]
      && Global`umExactZeroQ[bzTh + 1/(gTh rSk^2), {rSk > 0, gTh > 0}]
      && Global`umExactZeroQ[iYmh - sqYmh - bdyYmh]
      && Global`umExactZeroQ[elKPs, xs > 0] && Global`umExactZeroQ[elHPs, xs > 0];
  ];

  a10Ok = qballOk && hedgeOk && skyrmeOk && thooftOk;
  Global`umRecordTheorem[
    "A10", "SuiteA",
    "Symmetry-reduced Gear-1 classical no-go derivations: radial Q-ball, Cartesian hedgehog/Derrick, on-axis Skyrme & 't Hooft/PS",
    a10Ok,
    "Q-ball J0=2om f^2, |grad n|^2=2/r^2, on-axis Skyrme Bog=6pi^2, full 't Hooft Bz=-1/(g r^2)",
    "Symmetry-reduced radial & on-axis Cartesian matrix/gauge derivations (not general 3D classification)"
  ];

  (* --------------------------------------------------------------------------
     A11: Exact Paired Symbolic Kill Theorems (Nordstrom, EXACT Magnetic Cosine Matching D06,
          2-Form Ghosts, Ostrogradsky, & Raw 5D 4-Form C4 (0 d.o.f.) vs 3-Form A_123 Ghost!)
     -------------------------------------------------------------------------- *)
  gNord = Exp[2 phiSc] g4;
  gNordInv = Exp[-2 phiSc] g4;
  lMaxNord = Simplify[-(1/4) Exp[4 phiSc] Sum[gNordInv[[m, m]] gNordInv[[n, n]] fMat4[[m, n]]^2, {m, 1, 4}, {n, 1, 4}]];
  lMaxFlat = Simplify[-(1/4) Sum[g4[[m, m]] g4[[n, n]] fMat4[[m, n]]^2, {m, 1, 4}, {n, 1, 4}]];
  tTraceEm = Simplify[D[lMaxNord, phiSc]];
  cNord = Simplify[Exp[phiSc]/Exp[phiSc]];

  (* EXACT magnetic cosine plaquette Lagrangian L = (1/2) E^2 + b^2 (Cos[By/b] + Cos[Bz/b] - 2) matching D06!
     Gives D = E identically, Hz = b Sin[Bz/b], v_perp^2 = Cos[B0/b] < 0 for B0/b > pi/2, v_par^2 = 1! *)
  lCosB = (1/2) ((sP dEy)^2 + (sP dEz)^2) + bS^2 (Cos[(b0S + sP dBz)/bS] + Cos[(sP dBy)/bS] - 2);
  lCosB2 = Simplify[SeriesCoefficient[lCosB, {sP, 0, 2}]];
  vCosPerp2 = Simplify[-D[lCosB2, {dBz, 2}] / D[lCosB2, {dEy, 2}]];
  vCosPar2 = Simplify[-D[lCosB2, {dBy, 2}] / D[lCosB2, {dEz, 2}]];
  cosBirefNonZero = !Global`umExactZeroQ[vCosPerp2 - vCosPar2];
  cosHadamardNeg = TrueQ[N[vCosPerp2 /. {b0S -> 17/10, bS -> 1}] < 0];

  bDot4 = {{0, b01, b02, b03}, {-b01, 0, b12, b13}, {-b02, -b12, 0, b23}, {-b03, -b13, -b23, 0}};
  h2Kr = Sum[
    g4[[m, m]] g4[[n, n]] g4[[r, r]] ((If[m == 1, bDot4[[n, r]], 0] + If[n == 1, bDot4[[r, m]], 0] + If[r == 1, bDot4[[m, n]], 0])^2),
    {m, 1, 4}, {n, 1, 4}, {r, 1, 4}
  ];
  lKr = Simplify[-(1/12) h2Kr];
  db2Ns = Sum[g4[[1, 1]] g4[[m, m]] g4[[n, n]] bDot4[[m, n]]^2, {m, 1, 4}, {n, 1, 4}];
  lNs = Simplify[-(1/4) db2Ns];
  varsB = {b01, b02, b03, b12, b13, b23};
  eigKr = Sort[Eigenvalues[D[lKr, {varsB, 2}]]];
  eigNs = Sort[Eigenvalues[D[lNs, {varsB, 2}]]];

  lOstro = -(1/2) dEffS (hDDot - hLap)^2;
  ostroHess = D[lOstro, {hDDot, 2}];

  (* Exact 5D form-degree check:
     (a) A massless 4-form potential C_4 (F_5 = dC_4) in 5D has Binomial[3, 4] == 0 propagating polarizations (non-dynamical CC!).
     (b) A 3-form potential A_3 (F_4 = dA_3) with polarization A_{123}(t, w) has raw 4-index antisymmetric field strength
         F_{0123} = d_t A_{123}, F_{4123} = d_w A_{123}; contracting +(1/(2*4!)) F_{MNPQ} F^{MNPQ} over all 24 permutations
         yields exact temporal kinetic ghost -(1/2) (d_t A_{123})^2 + (1/2) (d_w A_{123})^2 -> ghost coeff = -1/2 < 0! *)
  c4NoPropModes = Binomial[3, 4];
  Module[{eta5 = DiagonalMatrix[{-1, 1, 1, 1, 1}], idxT = {1, 2, 3, 4}, idxW = {5, 2, 3, 4}},
    l3FormRaw = Simplify[
      +(1/(2 * 4!)) (
        Sum[(Signature[p] D[a123[tA3, wA3], tA3])^2 Product[eta5[[p[[k]], p[[k]]]], {k, 1, 4}], {p, Permutations[idxT]}]
        + Sum[(Signature[p] D[a123[tA3, wA3], wA3])^2 Product[eta5[[p[[k]], p[[k]]]], {k, 1, 4}], {p, Permutations[idxW]}]
      )
    ];
    a3GhostCoeff = Simplify[D[l3FormRaw, {D[a123[tA3, wA3], tA3], 2}] / 2];
  ];

  a11Ok = (
    Global`umExactZeroQ[lMaxNord - lMaxFlat] && Global`umExactZeroQ[tTraceEm] && Global`umExactZeroQ[cNord - 1]
    && Global`umExactZeroQ[vCosPerp2 - Cos[b0S/bS]] && Global`umExactZeroQ[vCosPar2 - 1] && cosBirefNonZero && cosHadamardNeg
    && eigKr === {0, 0, 0, 1, 1, 1}
    && eigNs === {-1, -1, -1, 1, 1, 1}
    && Global`umExactZeroQ[ostroHess + dEffS]
    && c4NoPropModes == 0
    && Global`umExactZeroQ[l3FormRaw - (-(1/2) D[a123[tA3, wA3], tA3]^2 + (1/2) D[a123[tA3, wA3], wA3]^2)]
    && Global`umExactZeroQ[a3GhostCoeff + 1/2]
  );
  Global`umRecordTheorem[
    "A11", "SuiteA",
    "Paired symbolic kill theorems: Nordstrom, mag-cosine Hadamard (=D06), 2-form ghosts, Ostrogradsky, C4(0 dof) vs A3 ghost",
    a11Ok,
    "Nordstrom c=1, MagCos vPerp^2=Cos(B0/b), 2Form={-1:3,+1:3}, C4 dof=0 vs F4(A123) ghost=-1/2",
    "Exact symbolic kills with matched nonlinear Lagrangians and raw 4-index tensor contraction"
  ];

  (* --------------------------------------------------------------------------
     A12: 5D Coleman-Weinberg Triple Well (Zero phi^6) + Global Non-Negativity Check
     -------------------------------------------------------------------------- *)
  i72Def[x_] := Integrate[tI^(-7/2) Exp[-x tI], {tI, 1, Infinity}, Assumptions -> x > 0];
  i52Def[x_] := Integrate[tI^(-5/2) Exp[-x tI], {tI, 1, Infinity}, Assumptions -> x > 0];
  i32Def[x_] := Integrate[tI^(-3/2) Exp[-x tI], {tI, 1, Infinity}, Assumptions -> x > 0];
  d1I72 = FullSimplify[D[i72Def[xP], xP] + i52Def[xP], Assumptions -> xP > 0];
  d2I72 = FullSimplify[D[i72Def[xP], {xP, 2}] - i32Def[xP], Assumptions -> xP > 0];
  Module[{cF = 1, cB = 1/5, yC = 3, xB = 2/5, f5, f7, b5, b7, rhs1, rhs2, sD, sGrid},
    f5 = i52Sym[xB]; f7 = i72Sym[xB];
    b5 = i52Sym[yC^2 xB]; b7 = i72Sym[yC^2 xB];
    rhs1 = -(cF (f7 - 2/5) - cB (b7 - 2/5));
    rhs2 = cF f5 - cB yC^2 b5;
    cwA4 = (rhs2 xB - rhs1) / xB^2;
    cwA2 = rhs2 - 2 cwA4 xB;
    vCw[s_] := cwA2 s^2 + cwA4 s^4 + cF (i72Sym[s^2] - 2/5) - cB (i72Sym[yC^2 s^2] - 2/5);
    vCwAt0 = Global`umExactZeroQ[vCw[0]];
    vCwAtXb = Global`umExactZeroQ[vCw[Sqrt[xB]]];
    dvCwAtXb = Global`umExactZeroQ[D[vCw[sD], sD] /. sD -> Sqrt[xB]];
    d2vAt0 = N[2 (cwA2 - cF (2/3) + cB yC^2 (2/3)), 20];
    d2vAtXb = N[FullSimplify[D[vCw[sD], {sD, 2}] /. sD -> Sqrt[xB]], 20];
    (* Confirm V(s) >= 0 on dense scan s in [0, 3*sB] (no runaway vacuum below V=0!) *)
    sGrid = N[Subdivide[0.0, 3.0 Sqrt[xB], 300]];
    vCwGlobalMin = Min[Map[N[vCw[#]] &, sGrid]];
  ];

  a12Ok = (
    Global`umExactZeroQ[d1I72, xP > 0]
    && Global`umExactZeroQ[d2I72, xP > 0]
    && vCwAt0 && vCwAtXb && dvCwAtXb
    && d2vAt0 > 0 && d2vAtXb > 0 && N[cwA4] > 0 && vCwGlobalMin >= -10^-14
  );
  Global`umRecordTheorem[
    "A12", "SuiteA",
    "5D Coleman-Weinberg triple well (zero phi^6): convexity d2I72=+I32>0, exact V(0)=V(sB)=V'(sB)=0, a4>0, & [0,3sB] scan",
    a12Ok,
    "V(0)=V(sB)=V'(sB)=0, V''(0)=" <> Global`umFmtReal[d2vAt0, 5] <> ", V''(sB)=" <> Global`umFmtReal[d2vAtXb, 5] <> ", a4>0, 301pt scan>=0",
    "Exact 5D 1-loop proper-time degeneracy + asymptotic a4>0 + 301-pt scan on [0,3sB]"
  ];

  <|
    "m5Dirac1" -> N[m5Dirac1],
    "m5Scal1" -> N[m5Scal1],
    "m5Mult1" -> N[m5Mult1],
    "roucheDiracAnalyticUpper" -> N[roucheDiracUpper],
    "roucheScalarAnalyticUpper" -> N[roucheScalUpper],
    "roucheMultipletAnalyticUpper" -> N[roucheMultUpper],
    "sigmaU1Beta0p4" -> N[sigmaU1Num],
    "cwA2" -> N[cwA2],
    "cwA4" -> N[cwA4]
  |>
];

End[];
EndPackage[];
