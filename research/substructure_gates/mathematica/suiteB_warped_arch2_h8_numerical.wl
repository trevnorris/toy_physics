(* ============================================================================
   Suite B (v3) — Independent Numerical Warped Arch2 H=8 Slab, Bulk-Grain BV,
   5D Palatini EiBI, 4D vs 5D Constrained Palatini, Fixed-Lam5 Gauge-Invariant
   Linearized Slab Stability (A01), & Exact 2-Warp Anisotropic BI Backreaction
   Private context (zero Global leaks), strict camelCase identifiers!
   ============================================================================ *)

BeginPackage["umSuiteB`"];
Begin["`Private`"];

Global`runSuiteB[repoRoot_String] := Module[
  {
    (* Constants *)
    cwCf = 1.0, cwCb = 0.2, cwY = 3.0, cwXb = 0.4, cwLBase = 20.0, cwDiracMb = 2.0,
    arch2HTarget = 8.0, arch2NGapRef = 12.0, arch2NY = 385.0, arch2FLoc = 10.0^-6,
    smNGauge = 12.0, smNDiracEq = 22.5, smNHiggsReal = 4.0,
    electronMrBench = 2.5896050756169176*10^-7,
    arch2LamGev = 3.459*10^15,
    bvX0 = 0.5, finerBulkRatio = 20.0, palB0 = 0.5, palE0 = 0.5,
    (* Helper functions *)
    iHalfRealVec, iHalfComplexVec, cwA2, cwA4, cwSb,
    vCwVec, dvCwVec, d2vCwVec, fCovVec, dfCovVec, d2fCovVec, d3fCovVec,
    kCovVec, dkCovVec, d2kCovVec, slabEnvVec,
    buildGridOps, solveCovBvp4th, solveFlatEpsH, solvePhotonDiracBg, solveArch2H8,
    glNodesWeights, evalBvInducedGravity, evalEibiSlabAndRad, evalPalatini4dVs5d,
    evalSlabStability, solveCoupledBiBackreaction,
    (* Outputs *)
    archRes, slabOut, slabArr, slabArr201, ops401Saved, ops201Saved, phOut, b01Ok,
    mrDiagH8, mrRatioBench, mD0GevEst, cLKeep, cRKeep, evalsKeep,
    effPowSingle, effPowStaple, stapleZeroCancel, b02Ok,
    bvOut, b03Ok, eibiOut, b04Ok, palOut, b05Ok,
    stabOut, b06Ok, biBackOut, b07Ok,
    p43Path, p44Path, p43Sha, p44Sha, p43Json, p44Json, p43Slab, p44Slab, p44Bv, p44Eibi, p44Pal,
    crossChecks, maxCrossRelErr, b08Ok
  },

  Global`umSubBanner["SUITE B: Warped Arch2 H=8 Slab, BV, Palatini, Stability, & BI Backreaction"];

  (* --------------------------------------------------------------------------
     Exact 5D Proper-Time Integrals & CW Triple-Well Coefficients
     -------------------------------------------------------------------------- *)
  iHalfRealVec[xIn_] := Module[{arr, sx, ex, i32, i52, i72},
    arr = Clip[N[xIn], {0.0, Infinity}];
    sx = Sqrt[arr];
    ex = Exp[-arr];
    i32 = 2.0 (ex - Sqrt[N[Pi]] sx Erfc[sx]);
    i52 = (2.0/3.0) (ex - arr i32);
    i72 = (2.0/5.0) (ex - arr i52);
    {i32, i52, i72}
  ];

  iHalfComplexVec[pNum_Integer, aIn_] := Module[{sa, ea, i32, i52},
    sa = Sqrt[aIn];
    ea = Exp[-aIn];
    i32 = 2.0 (ea - Sqrt[N[Pi]] sa Erfc[sa]);
    If[pNum == 3, Return[i32]];
    i52 = (2.0/3.0) (ea - aIn i32);
    If[pNum == 5, Return[i52]];
    (2.0/5.0) (ea - aIn i52)
  ];

  Module[{f5, f7, b5, b7, rhs1, rhs2},
    {f5, f7} = Rest[iHalfRealVec[cwXb]];
    {b5, b7} = Rest[iHalfRealVec[cwY^2 cwXb]];
    rhs1 = -(cwCf (f7 - 0.4) - cwCb (b7 - 0.4));
    rhs2 = cwCf f5 - cwCb cwY^2 b5;
    cwA4 = (rhs2 cwXb - rhs1) / cwXb^2;
    cwA2 = rhs2 - 2.0 cwA4 cwXb;
    cwSb = Sqrt[cwXb];
  ];

  vCwVec[s_, eps_] := Module[{x = s^2, f7, b7},
    f7 = iHalfRealVec[x][[3]];
    b7 = iHalfRealVec[cwY^2 x][[3]];
    cwA2 x + cwA4 x^2 + cwCf (f7 - 0.4) - cwCb (b7 - 0.4) + eps (1.0 - x/cwXb)^2
  ];

  dvCwVec[s_, eps_] := Module[{x = s^2, f5, b5, dvdx},
    f5 = iHalfRealVec[x][[2]];
    b5 = iHalfRealVec[cwY^2 x][[2]];
    dvdx = cwA2 + 2.0 cwA4 x - cwCf f5 + cwCb cwY^2 b5 - (2.0 eps/cwXb) (1.0 - x/cwXb);
    2.0 s dvdx
  ];

  d2vCwVec[s_, eps_] := Module[{x = s^2, f3, f5, b3, b5, dvdx, d2vdx2},
    {f3, f5} = Take[iHalfRealVec[x], 2];
    {b3, b5} = Take[iHalfRealVec[cwY^2 x], 2];
    dvdx = cwA2 + 2.0 cwA4 x - cwCf f5 + cwCb cwY^2 b5 - (2.0 eps/cwXb) (1.0 - x/cwXb);
    d2vdx2 = 2.0 cwA4 + cwCf f3 - cwCb cwY^4 b3 + 2.0 eps/cwXb^2;
    2.0 dvdx + 4.0 x d2vdx2
  ];

  fCovVec[s_, alpha_] := 1.0 + alpha (1.0 - s^2/cwXb)^2;
  dfCovVec[s_, alpha_] := -4.0 alpha (s/cwXb) (1.0 - s^2/cwXb);
  d2fCovVec[s_, alpha_] := (-4.0 alpha/cwXb) (1.0 - 3.0 s^2/cwXb);
  d3fCovVec[s_, alpha_] := (24.0 alpha/cwXb^2) s;

  kCovVec[s_, kap5_, alpha_] := Module[{fV, dfV},
    fV = fCovVec[s, alpha];
    If[alpha == 0.0, Return[ConstantArray[1.0, Length[s]]]];
    dfV = dfCovVec[s, alpha];
    1.0/fV + (4.0/(9.0 kap5)) (dfV/fV)^2
  ];

  dkCovVec[s_, kap5_, alpha_] := Module[{fV, dfV, d2fV, rV, drV},
    If[alpha == 0.0, Return[ConstantArray[0.0, Length[s]]]];
    fV = fCovVec[s, alpha];
    dfV = dfCovVec[s, alpha];
    d2fV = d2fCovVec[s, alpha];
    rV = dfV/fV;
    drV = (d2fV fV - dfV^2)/fV^2;
    -dfV/fV^2 + (8.0/(9.0 kap5)) rV drV
  ];

  d2kCovVec[s_, kap5_, alpha_] := Module[{fV, dfV, d2fV, d3fV, rV, drV, d2rV},
    If[alpha == 0.0, Return[ConstantArray[0.0, Length[s]]]];
    fV = fCovVec[s, alpha];
    dfV = dfCovVec[s, alpha];
    d2fV = d2fCovVec[s, alpha];
    d3fV = d3fCovVec[s, alpha];
    rV = dfV/fV;
    drV = (d2fV fV - dfV^2)/fV^2;
    d2rV = (d3fV fV^2 - 3.0 d2fV dfV fV + 2.0 dfV^3)/fV^3;
    -(d2fV fV - 2.0 dfV^2)/fV^3 + (8.0/(9.0 kap5)) (drV^2 + rV d2rV)
  ];

  slabEnvVec[wVec_, wCut_: 8.0, dwEdge_: 0.25] := 0.5 (Tanh[(wVec + wCut)/dwEdge] - Tanh[(wVec - wCut)/dwEdge]);

  (* --------------------------------------------------------------------------
     Exact 4th-Order Differential & Cumulative-Integral Matrix Operators
     -------------------------------------------------------------------------- *)
  buildGridOps[nHalf_Integer, lDom_] := Module[
    {wGrid, dw, d1Mat, d2Mat, d1EvenMat, d2EvenMat, cellMat, cumIntMat, intWeights,
     rules1, rules2, rules1Even, rules2Even, i},
    wGrid = N[Subdivide[0.0, lDom, nHalf - 1]];
    dw = lDom / (nHalf - 1.0);

    rules1 = Join[
      {{1, 2} -> 16.0, {1, 3} -> -2.0,
       {2, 1} -> -8.0, {2, 2} -> -1.0, {2, 3} -> 8.0, {2, 4} -> -1.0,
       {nHalf - 1, nHalf - 4} -> -1.0, {nHalf - 1, nHalf - 3} -> 6.0, {nHalf - 1, nHalf - 2} -> -18.0,
       {nHalf - 1, nHalf - 1} -> 10.0, {nHalf - 1, nHalf} -> 3.0,
       {nHalf, nHalf - 4} -> 3.0, {nHalf, nHalf - 3} -> -16.0, {nHalf, nHalf - 2} -> 36.0,
       {nHalf, nHalf - 1} -> -48.0, {nHalf, nHalf} -> 25.0},
      Flatten[Table[
        {{i, i - 2} -> 1.0, {i, i - 1} -> -8.0, {i, i + 1} -> 8.0, {i, i + 2} -> -1.0},
        {i, 3, nHalf - 2}
      ], 1]
    ];
    d1Mat = Normal[SparseArray[rules1, {nHalf, nHalf}]] / (12.0 dw);

    rules1Even = Join[
      {{2, 1} -> -8.0, {2, 2} -> 1.0, {2, 3} -> 8.0, {2, 4} -> -1.0,
       {nHalf - 1, nHalf - 4} -> -1.0, {nHalf - 1, nHalf - 3} -> 6.0, {nHalf - 1, nHalf - 2} -> -18.0,
       {nHalf - 1, nHalf - 1} -> 10.0, {nHalf - 1, nHalf} -> 3.0,
       {nHalf, nHalf - 4} -> 3.0, {nHalf, nHalf - 3} -> -16.0, {nHalf, nHalf - 2} -> 36.0,
       {nHalf, nHalf - 1} -> -48.0, {nHalf, nHalf} -> 25.0},
      Flatten[Table[
        {{i, i - 2} -> 1.0, {i, i - 1} -> -8.0, {i, i + 1} -> 8.0, {i, i + 2} -> -1.0},
        {i, 3, nHalf - 2}
      ], 1]
    ];
    d1EvenMat = Normal[SparseArray[rules1Even, {nHalf, nHalf}]] / (12.0 dw);

    rules2 = Join[
      {{2, 1} -> 16.0, {2, 2} -> -29.0, {2, 3} -> 16.0, {2, 4} -> -1.0,
       {nHalf - 1, nHalf - 5} -> 1.0, {nHalf - 1, nHalf - 4} -> -6.0, {nHalf - 1, nHalf - 3} -> 14.0,
       {nHalf - 1, nHalf - 2} -> -4.0, {nHalf - 1, nHalf - 1} -> -15.0, {nHalf - 1, nHalf} -> 10.0,
       {nHalf, nHalf - 5} -> -10.0, {nHalf, nHalf - 4} -> 61.0, {nHalf, nHalf - 3} -> -156.0,
       {nHalf, nHalf - 2} -> 214.0, {nHalf, nHalf - 1} -> -154.0, {nHalf, nHalf} -> 45.0},
      Flatten[Table[
        {{i, i - 2} -> -1.0, {i, i - 1} -> 16.0, {i, i} -> -30.0, {i, i + 1} -> 16.0, {i, i + 2} -> -1.0},
        {i, 3, nHalf - 2}
      ], 1]
    ];
    d2Mat = Normal[SparseArray[rules2, {nHalf, nHalf}]] / (12.0 dw^2);

    rules2Even = Join[
      {{1, 1} -> -30.0, {1, 2} -> 32.0, {1, 3} -> -2.0,
       {2, 1} -> 16.0, {2, 2} -> -31.0, {2, 3} -> 16.0, {2, 4} -> -1.0,
       {nHalf - 1, nHalf - 5} -> 1.0, {nHalf - 1, nHalf - 4} -> -6.0, {nHalf - 1, nHalf - 3} -> 14.0,
       {nHalf - 1, nHalf - 2} -> -4.0, {nHalf - 1, nHalf - 1} -> -15.0, {nHalf - 1, nHalf} -> 10.0,
       {nHalf, nHalf - 5} -> -10.0, {nHalf, nHalf - 4} -> 61.0, {nHalf, nHalf - 3} -> -156.0,
       {nHalf, nHalf - 2} -> 214.0, {nHalf, nHalf - 1} -> -154.0, {nHalf, nHalf} -> 45.0},
      Flatten[Table[
        {{i, i - 2} -> -1.0, {i, i - 1} -> 16.0, {i, i} -> -30.0, {i, i + 1} -> 16.0, {i, i + 2} -> -1.0},
        {i, 3, nHalf - 2}
      ], 1]
    ];
    d2EvenMat = Normal[SparseArray[rules2Even, {nHalf, nHalf}]] / (12.0 dw^2);

    cellMat = ConstantArray[0.0, {nHalf, nHalf}];
    cellMat[[2, {1, 2, 3, 4}]] = {9.0, 19.0, -5.0, 1.0} (dw/24.0);
    Do[
      cellMat[[i + 1, {i - 1, i, i + 1, i + 2}]] = {-1.0, 13.0, 13.0, -1.0} (dw/24.0),
      {i, 2, nHalf - 2}
    ];
    cellMat[[nHalf, {nHalf - 3, nHalf - 2, nHalf - 1, nHalf}]] = {1.0, -5.0, 19.0, 9.0} (dw/24.0);
    cumIntMat = Accumulate[cellMat];
    intWeights = cumIntMat[[nHalf]];

    <|
      "w" -> wGrid, "dw" -> dw, "nHalf" -> nHalf,
      "d1Mat" -> d1Mat, "d2Mat" -> d2Mat,
      "d1EvenMat" -> d1EvenMat, "d2EvenMat" -> d2EvenMat,
      "cumIntMat" -> cumIntMat, "intW" -> intWeights
    |>
  ];

  (* --------------------------------------------------------------------------
     B01 Helper: Analytical-Jacobian 4th-Order Warped CW Slab BVP Solver
     -------------------------------------------------------------------------- *)
  solveCovBvp4th[kap5_, alpha_, eps_, ops_Association, sInit_: None, hSeed_: 8.0] := Module[
    {
      w, dw, n, d1Mat, d2Mat, cumIntMat, intW, s, evalResJac,
      it, res, jac, maxr, ds, step, cand, maxc, converged = False,
      ap, sp1, kV, kAds, lam5, mE2, betaExt, aVec, fV, uE, ham, hamMax, hamRelK2,
      e2A, uProf, sigGradE, hGradE, iFJRaw, iTotBox, iTotTail, iTot, iBulkBox, iBulk, fBulk,
      unit1, unitN, d2vSb
    },
    w = ops["w"]; dw = ops["dw"]; n = ops["nHalf"];
    d1Mat = ops["d1Mat"]; d2Mat = ops["d2Mat"]; cumIntMat = ops["cumIntMat"]; intW = ops["intW"];
    unit1 = UnitVector[n, 1];
    unitN = UnitVector[n, n];
    d2vSb = d2vCwVec[{cwSb}, eps][[1]];

    If[sInit === None,
      s = cwSb 0.5 (Tanh[0.8 (w - 0.5 hSeed)] + Tanh[0.8 (w + 0.5 hSeed)]),
      If[Length[sInit] == n,
        s = N[sInit],
        Module[{wOld = N[Subdivide[0.0, cwLBase, Length[sInit] - 1]], interp},
          interp = Interpolation[Transpose[{wOld, N[sInit]}], InterpolationOrder -> 1];
          s = interp /@ w
        ]
      ]
    ];
    s[[1]] = 0.0;

    evalResJac[sv_, needJac_] := Module[
      {sp1L, s2L, kL, dkL, d2kL, apL, kAdsL, lam5L, fL, dfL, d2fL, vRawL, dvRawL, d2vRawL,
       dUEL, d2UEdsL, d2UEdLamL, mE2L, sqB, betaL, resL, jacL, dQds, dApds, dKadsDs, dLam5Ds, dBetaDs},
      sp1L = d1Mat . sv;
      s2L = d2Mat . sv;
      kL = kCovVec[sv, kap5, alpha];
      dkL = dkCovVec[sv, kap5, alpha];
      If[kap5 == 0.0,
        apL = ConstantArray[0.0, n];
        kAdsL = 0.0;
        lam5L = 0.0,
        apL = -kap5 (cumIntMat . (kL sp1L^2));
        kAdsL = -apL[[n]];
        lam5L = -2.0 kAdsL^2 / kap5
      ];
      fL = fCovVec[sv, alpha];
      dfL = dfCovVec[sv, alpha];
      vRawL = vCwVec[sv, eps] + lam5L;
      dvRawL = dvCwVec[sv, eps];
      dUEL = dvRawL fL^(-5.0/3.0) - (5.0/3.0) vRawL dfL fL^(-8.0/3.0);
      mE2L = d2vSb - (40.0/3.0) alpha lam5L / cwXb;
      sqB = Sqrt[4.0 kAdsL^2 + Max[mE2L, 10.0^-12]];
      betaL = -2.0 kAdsL + sqB;

      resL = kL s2L + 0.5 dkL sp1L^2 + 4.0 apL kL sp1L - dUEL;
      resL[[1]] = sv[[1]];
      resL[[n]] = sp1L[[n]] + betaL (sv[[n]] - cwSb);

      If[!needJac,
        Return[{resL, Null, apL, sp1L, kL, kAdsL, lam5L, mE2L, betaL}]
      ];

      d2kL = d2kCovVec[sv, kap5, alpha];
      d2fL = d2fCovVec[sv, alpha];
      d2vRawL = d2vCwVec[sv, eps];
      d2UEdsL = d2vRawL fL^(-5.0/3.0) - (10.0/3.0) dvRawL dfL fL^(-8.0/3.0) -
                (5.0/3.0) vRawL d2fL fL^(-8.0/3.0) + (40.0/9.0) vRawL dfL^2 fL^(-11.0/3.0);
      d2UEdLamL = -(5.0/3.0) dfL fL^(-8.0/3.0);

      jacL = kL d2Mat + DiagonalMatrix[dkL s2L + 0.5 d2kL sp1L^2 + 4.0 apL dkL sp1L - d2UEdsL] +
             (dkL sp1L + 4.0 apL kL) d1Mat;

      If[kap5 > 0.0,
        dQds = DiagonalMatrix[dkL sp1L^2] + (2.0 kL sp1L) d1Mat;
        dApds = -kap5 (cumIntMat . dQds);
        dKadsDs = -dApds[[n]];
        dLam5Ds = -(4.0 kAdsL / kap5) dKadsDs;
        jacL = jacL + (4.0 kL sp1L) dApds - Outer[Times, d2UEdLamL, dLam5Ds];
        dBetaDs = (-2.0 + 4.0 kAdsL/sqB) dKadsDs + (-(20.0/3.0) (alpha/cwXb) / sqB) dLam5Ds,
        dBetaDs = ConstantArray[0.0, n]
      ];
      jacL[[1]] = unit1;
      jacL[[n]] = d1Mat[[n]] + betaL unitN + (sv[[n]] - cwSb) dBetaDs;

      {resL, jacL, apL, sp1L, kL, kAdsL, lam5L, mE2L, betaL}
    ];

    Do[
      {res, jac, ap, sp1, kV, kAds, lam5, mE2, betaExt} = evalResJac[s, True];
      maxr = Max[Abs[res]];
      If[maxr < 10.0^-12, converged = True; Break[]];
      ds = LinearSolve[jac, -res];
      step = 1.0;
      Do[
        cand = s + step ds;
        cand[[1]] = 0.0;
        maxc = Max[Abs[evalResJac[cand, False][[1]]]];
        If[maxc < maxr || step < 10.0^-3, s = cand; Break[]];
        step *= 0.5,
        {10}
      ],
      {it, 1, 35}
    ];

    {res, jac, ap, sp1, kV, kAds, lam5, mE2, betaExt} = evalResJac[s, True];
    maxr = Max[Abs[res]];
    If[maxr < 10.0^-11, converged = True];
    aVec = cumIntMat . ap;
    fV = fCovVec[s, alpha];
    uE = (vCwVec[s, eps] + lam5) fV^(-5.0/3.0);
    ham = If[kap5 > 0.0, ap^2 - 0.5 kap5 (0.5 kV sp1^2 - uE), 0.5 sp1^2 - vCwVec[s, eps]];
    hamMax = Max[Abs[ham]];
    hamRelK2 = If[kap5 > 0.0, hamMax / Max[kAds^2, 10.0^-30], hamMax];

    e2A = Exp[2.0 aVec];
    uProf = 1.0 - s^2/cwXb;
    sigGradE = 2.0 (intW . (kV sp1^2));
    hGradE = 4.0 (intW . (w kV sp1^2)) / Max[sigGradE, 10.0^-30];
    iFJRaw = 2.0 (intW . (e2A uProf^2 / fV));
    iTotBox = 2.0 (intW . e2A);
    iTotTail = If[kap5 > 0.0, Exp[2.0 aVec[[n]]] / kAds, 0.0];
    iTot = iTotBox + iTotTail;
    iBulkBox = 2.0 (intW . (e2A / fV));
    iBulk = iBulkBox + iTotTail;
    fBulk = iBulk / iTot;

    <|
      "kap5" -> kap5, "alphaInd" -> alpha, "eps" -> eps, "nHalf" -> n,
      "converged" -> converged, "odeResid" -> maxr, "hamRelK2" -> hamRelK2,
      "hGradE" -> hGradE, "sigGradE" -> sigGradE, "iFJRaw" -> iFJRaw,
      "kAds" -> kAds, "lam5" -> lam5, "iTotBox" -> iTotBox, "iTot" -> iTot,
      "iBulk" -> iBulk, "fBulk" -> fBulk, "betaExt" -> betaExt,
      "w" -> w, "dw" -> dw, "s" -> s, "sp" -> sp1, "aVec" -> aVec, "ap" -> ap,
      "fVec" -> fV, "kVec" -> kV, "uE" -> uE, "intW" -> intW, "jacFinal" -> jac
    |>
  ];

  solveFlatEpsH[hTgt_, ops_Association] := Module[{eps = 4.0*10^-5, sol, f0, de, solP, df},
    sol = solveCovBvp4th[0.0, 0.0, eps, ops, None, hTgt];
    Do[
      f0 = sol["hGradE"] - hTgt;
      If[Abs[f0] < 10.0^-10, Break[]];
      de = Max[10.0^-8, 10.0^-4 Abs[eps]];
      solP = solveCovBvp4th[0.0, 0.0, eps + de, ops, sol["s"], hTgt];
      df = (solP["hGradE"] - sol["hGradE"]) / de;
      eps = Max[10.0^-9, eps - f0/df];
      sol = solveCovBvp4th[0.0, 0.0, eps, ops, sol["s"], hTgt],
      {15}
    ];
    sol
  ];

  solvePhotonDiracBg[solBg_Association, nDirac_Integer: 641, nKkKeep_Integer: 40, wCutEnv_: 8.0] := Module[
    {
      wH, dw, sH, aH, fH, intW, betaExt, z4H, wWeightH, iGamBox, iGamTail, iGamTot,
      wFull, wWeightFull, e2AFull, posIdx, wA, weightA, pA, nA, pMid, kd, ko, invSW,
      symMat, esys, ord, evalsRaw, evals, vecs, envP, pPh, cPhW, nKeep, psiModes,
      wF, dwF, wMid, interpS, interpA, sMid, aF, aMid, fMid, emF, emMid, mEff,
      mSz, bMat, uS, sS, vS, sv, u0, v0, rhoL, rhoR, wL, wR,
      cL, cR, qLOverG4, qROverG4, qLBoxOverG4, meanWL, meanWR, stdWL,
      xF, uRev, vRev, envL, envR, pF, cF1W, m
    },
    wH = solBg["w"]; dw = solBg["dw"]; sH = solBg["s"]; aH = solBg["aVec"];
    fH = solBg["fVec"]; intW = solBg["intW"]; betaExt = solBg["betaExt"];
    z4H = Clip[1.0 - (sH/cwSb)^2, {0.0, Infinity}];
    wWeightH = z4H fH^(-1.0/3.0);
    iGamBox = 2.0 (intW . wWeightH);
    iGamTail = 2.0 wWeightH[[-1]] / Max[betaExt, 10.0^-12];
    iGamTot = iGamBox + iGamTail;

    wFull = Join[-Reverse[Rest[wH]], wH];
    wWeightFull = Join[Reverse[Rest[wWeightH]], wWeightH];
    e2AFull = Exp[2.0 Join[Reverse[Rest[aH]], aH]];
    posIdx = Flatten[Position[wWeightFull, x_ /; x > 10.0^-14, {1}]];
    wA = wFull[[posIdx]];
    weightA = wWeightFull[[posIdx]];
    pA = weightA e2AFull[[posIdx]];
    nA = Length[wA];
    pMid = 0.5 (Most[pA] + Rest[pA]);
    kd = ConstantArray[0.0, nA];
    kd[[1 ;; nA - 1]] += pMid / dw^2;
    kd[[2 ;; nA]] += pMid / dw^2;
    ko = -pMid / dw^2;
    invSW = 1.0 / Sqrt[weightA];
    symMat = Normal[SparseArray[{
      Band[{1, 1}] -> kd invSW^2,
      Band[{1, 2}] -> ko Most[invSW] Rest[invSW],
      Band[{2, 1}] -> ko Most[invSW] Rest[invSW]
    }, {nA, nA}]];
    esys = Eigensystem[symMat];
    ord = Ordering[esys[[1]]];
    evalsRaw = esys[[1, ord]];
    evals = Clip[evalsRaw, {0.0, Infinity}];
    vecs = Transpose[esys[[2, ord]]];
    envP = slabEnvVec[wA, wCutEnv];
    pPh = envP . (vecs^2);
    cPhW = -4.0 pPh[[1]] - 3.0 Total[Rest[pPh] (If[# > 650.0, 0.0, ExpIntegralE[2, #]] & /@ Rest[evals])];

    nKeep = Min[nKkKeep + 1, nA];
    psiModes = Table[
      Module[{pm = vecs[[All, m]] invSW / Sqrt[dw]},
        If[m == 1 && pm[[Quotient[nA, 2] + 1]] < 0.0, pm = -pm];
        If[m == 2 && pm[[Quotient[3 nA, 4] + 1]] < 0.0, pm = -pm];
        pm
      ],
      {m, 1, nKeep}
    ];

    wF = N[Subdivide[-cwLBase, cwLBase, nDirac - 1]];
    dwF = (2.0 cwLBase) / (nDirac - 1.0);
    wMid = 0.5 (Most[wF] + Rest[wF]);
    interpS = Interpolation[Transpose[{wH, sH}], InterpolationOrder -> 1];
    interpA = Interpolation[Transpose[{wH, aH}], InterpolationOrder -> 1];
    sMid = Sign[wMid] (interpS /@ Abs[wMid]);
    aF = interpA /@ Abs[wF];
    aMid = interpA /@ Abs[wMid];
    fMid = fCovVec[sMid, solBg["alphaInd"]];
    emF = Exp[0.5 aF];
    emMid = Exp[0.5 aMid];
    mEff = cwDiracMb (1.0 - 2.0 (sMid/cwSb)^2) fMid^(-1.0/3.0);
    mSz = nDirac - 1;
    bMat = Normal[SparseArray[{
      Band[{1, 1}] -> emMid (-1.0/dwF + 0.5 mEff) Most[emF],
      Band[{1, 2}] -> Most[emMid] (1.0/dwF + 0.5 Most[mEff]) emF[[2 ;; -2]]
    }, {mSz, mSz}]];
    {uS, sS, vS} = SingularValueDecomposition[bMat];
    sv = Diagonal[sS];
    v0 = vS[[All, -1]];
    u0 = uS[[All, -1]];
    rhoL = v0^2 / dwF;
    rhoR = u0^2 / dwF;
    wL = Most[wF];
    wR = wMid;

    cL = Table[
      Module[{fP = Interpolation[Transpose[{wA, psiModes[[m]]}], InterpolationOrder -> 1], pmL},
        pmL = Map[If[wA[[1]] <= # <= wA[[-1]], fP[#], 0.0] &, wL];
        Total[rhoL pmL] dwF
      ],
      {m, 1, nKeep}
    ];
    cR = Table[
      Module[{fP = Interpolation[Transpose[{wA, psiModes[[m]]}], InterpolationOrder -> 1], pmR},
        pmR = Map[If[wA[[1]] <= # <= wA[[-1]], fP[#], 0.0] &, wR];
        Total[rhoR pmR] dwF
      ],
      {m, 1, nKeep}
    ];

    qLOverG4 = cL[[1]] Sqrt[iGamTot];
    qROverG4 = cR[[1]] Sqrt[iGamTot];
    qLBoxOverG4 = cL[[1]] Sqrt[iGamBox];
    meanWL = Total[wL rhoL] dwF;
    meanWR = Total[wR rhoR] dwF;
    stdWL = Sqrt[Max[Total[((wL - meanWL)^2) rhoL] dwF, 0.0]];

    xF = Reverse[sv]^2;
    uRev = uS[[All, -1 ;; 1 ;; -1]];
    vRev = vS[[All, -1 ;; 1 ;; -1]];
    envL = slabEnvVec[wL, wCutEnv];
    envR = slabEnvVec[wR, wCutEnv];
    pF = 0.5 (envL . (vRev^2) + envR . (uRev^2));
    cF1W = 2.0 Total[pF (If[# > 650.0, 0.0, ExpIntegralE[2, #]] & /@ xF)];

    <|
      "iGamBox" -> iGamBox, "iGamTail" -> iGamTail, "iGamTot" -> iGamTot,
      "g4OverG5" -> 1.0/Sqrt[iGamTot], "mGam0SqRaw" -> evalsRaw[[1]], "mGam1" -> Sqrt[Max[evalsRaw[[2]], 0.0]],
      "cPhWarped" -> cPhW, "cF1Warped" -> cF1W,
      "mD0" -> sv[[-1]], "mD1" -> sv[[-2]], "meanWL" -> meanWL, "meanWR" -> meanWR, "stdWL" -> stdWL,
      "qLOverG4" -> qLOverG4, "qROverG4" -> qROverG4, "qLBoxOverG4" -> qLBoxOverG4,
      "cL" -> cL, "cR" -> cR, "evalsKeep" -> Take[evals, nKeep]
    |>
  ];

  (* --------------------------------------------------------------------------
     B01: Live Self-Consistent Warped Arch2 H=8 CW Slab Solve (Absolute Ham Cap!)
     -------------------------------------------------------------------------- *)
  solveArch2H8[] := Module[
    {
      ops401, ops201, flat, sigFlat, iFFlat, vStar, wV, vCond, cPhi,
      specFlat, cPhCur, cF1Cur, sCur, solW, lk = 0.0, la = 0.0, le,
      archMatchMaxRes = 1.0, outerDelta = 1.0, specW, cEff, lamLoc, rhsTgt,
      lamEffG, kap5G, iTotG, alphaG, archResFn, rVec, j3, pv, sj, rP, dx, damp,
      sol201, m5OverLam, outerIt, vSym
    },
    ops401 = buildGridOps[401, cwLBase];
    ops201 = buildGridOps[201, cwLBase];
    flat = solveFlatEpsH[arch2HTarget, ops401];
    sigFlat = flat["sigGradE"];
    iFFlat = flat["iFJRaw"];
    vStar = vSym /. FindRoot[ExpIntegralE[2, vSym^2] == 8/12, {vSym, 1/2}, WorkingPrecision -> 20];
    vStar = N[vStar];
    wV = N[ExpIntegralE[2, vStar^2]];
    vCond = (arch2NY / (8.0 N[Pi]^2)) (0.5 - N[ExpIntegralE[3, vStar^2]] - vStar^2 wV);
    cPhi = 2.0 vCond / sigFlat;

    specFlat = solvePhotonDiracBg[flat, 321, 10, arch2HTarget];
    cPhCur = specFlat["cPhWarped"];
    cF1Cur = specFlat["cF1Warped"];
    sCur = flat["s"];
    solW = flat;
    le = Log[flat["eps"]];

    archResFn[lkIn_, laIn_, leIn_, sSeed_] := Module[{k5, al, ep, solT, iSlab, r1, r2, r3},
      k5 = Exp[lkIn]; al = Exp[laIn]; ep = Exp[leIn];
      solT = solveCovBvp4th[k5, al, ep, ops401, sSeed, arch2HTarget];
      iSlab = solT["iFJRaw"] / iFFlat;
      r1 = Log[solT["iTot"] / (k5 iSlab)] - Log[rhsTgt];
      r2 = Log[Max[1.0 - solT["fBulk"], 10.0^-30]] - Log[arch2FLoc];
      r3 = solT["hGradE"] - arch2HTarget;
      {{r1, r2, r3}, solT}
    ];

    Do[
      cEff = 2.0 arch2NY wV + smNGauge cPhCur + smNDiracEq cF1Cur + smNHiggsReal;
      lamLoc = Sqrt[96.0 N[Pi]^2 / cEff];
      rhsTgt = 3.0 / (cPhi arch2FLoc lamLoc^2);
      If[outerIt == 1,
        lamEffG = lamLoc Sqrt[arch2FLoc];
        kap5G = Sqrt[4.0 cPhi lamEffG^2 / (3.0 sigFlat)];
        iTotG = 4.0 / (kap5G sigFlat);
        alphaG = Max[arch2FLoc iTotG / iFFlat, 10.0^-9];
        lk = Log[kap5G]; la = Log[alphaG]; le = Log[flat["eps"] + 6.0*10^-5];
      ];

      {rVec, solW} = archResFn[lk, la, le, sCur];
      Do[
        sCur = solW["s"];
        archMatchMaxRes = Max[Abs[rVec]];
        If[archMatchMaxRes < 10.0^-11, Break[]];
        j3 = Transpose[Table[
          pv = {lk, la, le};
          sj = 10.0^-6 Max[Abs[pv[[j]]], 10.0^-3];
          pv[[j]] += sj;
          rP = archResFn[pv[[1]], pv[[2]], pv[[3]], sCur][[1]];
          (rP - rVec) / sj,
          {j, 1, 3}
        ]];
        dx = LinearSolve[j3, -rVec];
        damp = Min[1.0, 0.75 / Max[Max[Abs[dx]], 10.0^-12]];
        lk += damp dx[[1]]; la += damp dx[[2]]; le += damp dx[[3]];
        {rVec, solW} = archResFn[lk, la, le, sCur],
        {18}
      ];
      archMatchMaxRes = Max[Abs[rVec]];
      specW = solvePhotonDiracBg[solW, 641, 40, arch2HTarget];
      outerDelta = Abs[specW["cPhWarped"] - cPhCur] + Abs[specW["cF1Warped"] - cF1Cur];
      cPhCur = specW["cPhWarped"];
      cF1Cur = specW["cF1Warped"];
      If[outerIt >= 2 && outerDelta < 10.0^-8, Break[]],
      {outerIt, 1, 5}
    ];

    sol201 = solveCovBvp4th[Exp[lk], Exp[la], Exp[le], ops201, solW["s"], arch2HTarget];
    m5OverLam = (cPhi / (3.0 solW["kap5"]))^(1.0/3.0);

    <|
      "slab" -> <|
        "hTarget" -> arch2HTarget, "nHalf" -> 401, "cPhiFlat" -> cPhi,
        "kap5" -> solW["kap5"], "alphaInd" -> solW["alphaInd"], "eps" -> solW["eps"],
        "kAds" -> solW["kAds"], "lam5" -> solW["lam5"], "iTotBox" -> solW["iTotBox"], "iTot" -> solW["iTot"],
        "iBulk" -> solW["iBulk"], "iSlabJ" -> solW["iFJRaw"]/iFFlat, "fBulk" -> solW["fBulk"],
        "m5OverLamSlab" -> m5OverLam, "lamSlabOverM5" -> 1.0/m5OverLam,
        "cPhWarped" -> cPhCur, "cF1Warped" -> cF1Cur,
        "odeResid" -> solW["odeResid"], "archMatchMaxRes" -> archMatchMaxRes,
        "outerSpectralDelta" -> outerDelta,
        "hamRelK2N401" -> solW["hamRelK2"], "hamRelK2N201" -> sol201["hamRelK2"],
        "hamReduction201To401" -> sol201["hamRelK2"]/Max[solW["hamRelK2"], 10.0^-30]
      |>,
      "solW" -> solW,
      "sol201" -> sol201,
      "ops401" -> ops401,
      "ops201" -> ops201,
      "specW" -> specW
    |>
  ];

  archRes = solveArch2H8[];
  slabOut = archRes["slab"];
  slabArr = archRes["solW"];
  slabArr201 = archRes["sol201"];
  ops401Saved = archRes["ops401"];
  ops201Saved = archRes["ops201"];
  phOut = archRes["specW"];

  b01Ok = (
    slabOut["odeResid"] < 10.0^-11
    && slabOut["archMatchMaxRes"] < 10.0^-10
    && slabOut["outerSpectralDelta"] < 10.0^-8
    && slabOut["hamRelK2N401"] < 10.0^-3
    && slabOut["hamReduction201To401"] > 15.0
    && Abs[slabOut["fBulk"] - (1.0 - arch2FLoc)] < 10.0^-11
    && 0.15 < slabOut["lamSlabOverM5"] < 0.25
  );
  Global`umRecordNumeric[
    "B01", "SuiteB",
    "Independent Wolfram 4th-order warped Arch2 H=8 CW slab BVP + 3-eq match (with absolute Hamiltonian bound)",
    b01Ok,
    "Lam/M5=" <> Global`umFmtReal[slabOut["lamSlabOverM5"], 6] <>
    ", odeRes=" <> Global`umFmtReal[slabOut["odeResid"], 3] <>
    ", ham401=" <> Global`umFmtReal[slabOut["hamRelK2N401"], 3] <>
    " (" <> Global`umFmtReal[slabOut["hamReduction201To401"], 2] <> "x)",
    "Exact analytical Jacobian 4th-order BVP on nHalf=401 & 201"
  ];

  (* --------------------------------------------------------------------------
     B02: Warped Photon (Unclipped Lowest Mode!) & Dirac SVD (Honest w-Width Diagnostic!)
     -------------------------------------------------------------------------- *)
  mrDiagH8 = phOut["mD0"] phOut["stdWL"];
  mrRatioBench = mrDiagH8 / electronMrBench;
  mD0GevEst = phOut["mD0"] arch2LamGev;
  cLKeep = phOut["cL"];
  cRKeep = phOut["cR"];
  evalsKeep = phOut["evalsKeep"];
  Module[{mVals = Sqrt[evalsKeep], fForceFn, fLL30, fLL50, fSt30, fSt50},
    fForceFn[rVal_, q1_, q2_] := Total[q1 q2 (1.0 + mVals rVal) Exp[-mVals rVal]] / (4.0 N[Pi] rVal^2);
    fLL30 = fForceFn[30.0, cLKeep, cLKeep];
    fLL50 = fForceFn[50.0, cLKeep, cLKeep];
    fSt30 = fForceFn[30.0, cLKeep - cRKeep, cLKeep - cRKeep];
    fSt50 = fForceFn[50.0, cLKeep - cRKeep, cLKeep - cRKeep];
    effPowSingle = Log[fLL30 / fLL50] / Log[50.0 / 30.0];
    effPowStaple = Log[Abs[fSt30 / fSt50]] / Log[50.0 / 30.0];
    stapleZeroCancel = Abs[cLKeep[[1]] - cRKeep[[1]]];
  ];

  b02Ok = (
    Abs[phOut["mGam0SqRaw"]] < 10.0^-11
    && phOut["mGam1"] > 0.25
    && Abs[phOut["qLOverG4"] - 1.0] < 10.0^-6
    && Abs[phOut["qROverG4"] - 1.0] < 10.0^-6
    && Abs[phOut["qLBoxOverG4"] - 1.0] < 10.0^-6
    && mrRatioBench < 0.30
    && Abs[effPowSingle - 2.0] < 0.01
    && effPowStaple > 12.0
    && stapleZeroCancel < 10.0^-11
  );
  Global`umRecordNumeric[
    "B02", "SuiteB",
    "Warped H=8 unclipped photon zero mode, staggered Dirac SVD (w-width diagnostic), & R=30..50 slopes",
    b02Ok,
    "mGam0SqRaw=" <> Global`umFmtReal[phOut["mGam0SqRaw"], 2] <>
    ", mD0=" <> Global`umFmtReal[phOut["mD0"], 4] <>
    " (~" <> Global`umFmtReal[mD0GevEst, 2] <> " GeV), wDiag/bench=" <> Global`umFmtReal[mrRatioBench, 4],
    "Unclipped photon eig + 640x640 Dirac SVD; stdWL is extra-dim w-width diagnostic (not 3D EM radius)"
  ];

  (* --------------------------------------------------------------------------
     B03: 5D Bulk Induced Gravity (r0=0) Complex Cauchy Contours, Real Zero, & Off-Axis UV Zero!
     -------------------------------------------------------------------------- *)
  glNodesWeights[nPts_Integer] := Module[{beta, jMat, esys, ord, xRaw, wRaw},
    beta = Table[N[k / Sqrt[4 k^2 - 1]], {k, 1, nPts - 1}];
    jMat = Normal[SparseArray[{Band[{1, 2}] -> beta, Band[{2, 1}] -> beta}, {nPts, nPts}]];
    esys = Eigensystem[jMat];
    ord = Ordering[esys[[1]]];
    xRaw = esys[[1, ord]];
    wRaw = 2.0 (esys[[2, ord, 1]])^2;
    {0.5 (xRaw + 1.0), 0.5 wRaw}
  ];

  evalBvInducedGravity[m5OverLam_] := Module[
    {
      glX, glW, glU, pref, i70, kDiracFn, kScalFn, kMultFn, cauchyWind,
      nzD256, minD256, nzD512, nzS256, minS256, nzS512, nzM256, minM256, nzM512,
      zZeroD, qZeroD, zOffAxisD, zOffAxisAbs, kScalZ100, kMultZ10,
      i320, i520, m53D1, m53S1, m53M1, m5CubedTgt, nBDSame, nBDFiner, nBMFiner, zSym
    },
    {glX, glW} = glNodesWeights[48];
    glU = glX (1.0 - glX);
    pref = 2.0 (4.0 N[Pi])^2.5;
    i70 = iHalfComplexVec[7, {bvX0}][[1]];

    kDiracFn[z_] := Module[{a = bvX0 + z glU},
      (glW . (2.0 (iHalfComplexVec[7, a] - i70) + 0.5 z iHalfComplexVec[5, a])) / pref
    ];
    kScalFn[z_] := Module[{a = bvX0 + z glU},
      (glW . (-0.5 (iHalfComplexVec[7, a] - i70))) / pref
    ];
    kMultFn[z_] := kDiracFn[z] + 4.0 kScalFn[z];

    cauchyWind[fn_, nPts_Integer] := Module[{zs, vals, dphi},
      zs = Exp[I N[Subdivide[0.0, 2.0 N[Pi], nPts]]];
      vals = Map[fn[#]/# &, zs];
      dphi = Arg[Rest[vals] / Most[vals]];
      {Total[dphi] / (2.0 N[Pi]), Min[Abs[vals]]}
    ];

    {nzD256, minD256} = cauchyWind[kDiracFn, 256];
    nzD512 = cauchyWind[kDiracFn, 512][[1]];
    {nzS256, minS256} = cauchyWind[kScalFn, 256];
    nzS512 = cauchyWind[kScalFn, 512][[1]];
    {nzM256, minM256} = cauchyWind[kMultFn, 256];
    nzM512 = cauchyWind[kMultFn, 512][[1]];

    Module[{kDiracReal, kDiracCpx},
      kDiracReal[zr_?NumericQ] := Re[kDiracFn[zr]] / zr;
      zZeroD = zSym /. FindRoot[kDiracReal[zSym] == 0.0, {zSym, 4.5, 5.2}, AccuracyGoal -> 12, PrecisionGoal -> 12];
      (* Also explicitly locate & certify the extrapolated off-axis complex UV zero outside |z| <= 1! *)
      kDiracCpx[zc_?NumericQ] := kDiracFn[zc] / zc;
      zOffAxisD = zSym /. FindRoot[kDiracCpx[zSym] == 0.0, {zSym, 2.4 + 28.9 I, 2.5 + 29.0 I}, AccuracyGoal -> 12, PrecisionGoal -> 12];
      zOffAxisAbs = Abs[zOffAxisD];
    ];
    qZeroD = Sqrt[zZeroD];
    kScalZ100 = Re[kScalFn[100.0]] / 100.0;
    kMultZ10 = Re[kMultFn[10.0]] / 10.0;

    {i320, i520} = Take[iHalfRealVec[bvX0], 2];
    m53D1 = (1.0/3.0) i520 / (4.0 N[Pi])^2.5;
    m53S1 = (1.0/6.0) i520 / (4.0 N[Pi])^2.5;
    m53M1 = m53D1 + 4.0 m53S1;

    m5CubedTgt = m5OverLam^3;
    nBDSame = m5CubedTgt / m53D1;
    nBDFiner = m5CubedTgt / (m53D1 finerBulkRatio^3);
    nBMFiner = m5CubedTgt / (m53M1 finerBulkRatio^3);

    <|
      "nzD256" -> nzD256, "nzD512" -> nzD512, "minD256" -> minD256,
      "nzS256" -> nzS256, "nzS512" -> nzS512, "minS256" -> minS256,
      "nzM256" -> nzM256, "nzM512" -> nzM512, "minM256" -> minM256,
      "zZeroDirac" -> zZeroD, "qZeroDirac" -> qZeroD,
      "zOffAxisDiracRe" -> Re[zOffAxisD], "zOffAxisDiracIm" -> Im[zOffAxisD], "zOffAxisDiracAbs" -> zOffAxisAbs,
      "kScalZ100" -> kScalZ100, "kMultZ10" -> kMultZ10,
      "m53D1" -> m53D1, "m53S1" -> m53S1, "m53M1" -> m53M1,
      "nBDSame" -> nBDSame, "nBDFiner20x" -> nBDFiner, "nBMFiner20x" -> nBMFiner
    |>
  ];

  bvOut = evalBvInducedGravity[slabOut["m5OverLamSlab"]];
  b03Ok = (
    Abs[bvOut["nzD256"]] < 10.0^-12 && Abs[bvOut["nzD512"]] < 10.0^-12
    && Abs[bvOut["nzS256"]] < 10.0^-12 && Abs[bvOut["nzS512"]] < 10.0^-12
    && Abs[bvOut["nzM256"]] < 10.0^-12 && Abs[bvOut["nzM512"]] < 10.0^-12
    && bvOut["zZeroDirac"] > 4.8 && bvOut["zOffAxisDiracAbs"] > 25.0
    && bvOut["kScalZ100"] > 0.0 && bvOut["kMultZ10"] > 0.0
    && 90.0 < bvOut["nBDFiner20x"] < 96.0
    && 29.0 < bvOut["nBMFiner20x"] < 33.0
  );
  Global`umRecordNumeric[
    "B03", "SuiteB",
    "5D induced gravity (r0=0) TT disk N_z=0, real Dirac zero z0=4.861, off-axis UV zero |z|=29.0, & species counts",
    b03Ok,
    "Nz<=1e-16, z0=" <> Global`umFmtReal[bvOut["zZeroDirac"], 6] <>
    ", |z_off|=" <> Global`umFmtReal[bvOut["zOffAxisDiracAbs"], 3] <>
    ", N_B(20x)=" <> Global`umFmtReal[bvOut["nBDFiner20x"], 2] <> "D/" <> Global`umFmtReal[bvOut["nBMFiner20x"], 2] <> "M",
    "Flat-background 5D TT propagator: disk |z|<=1 certified + UV zeros above cutoff explicitly tracked"
  ];

  (* --------------------------------------------------------------------------
     B04: 5D Palatini EiBI Local Slab & Dense Radiation Cones (kap>0 vs kap<0)
     -------------------------------------------------------------------------- *)
  evalEibiSlabAndRad[] := Module[
    {sp1, kV, uE, k8Pos, rhoW, pBraneW, pwW, f0W, fbW, fwW, cGwBraneSq, cWSq, uT = 0.6},
    sp1 = slabArr["sp"]; kV = slabArr["kVec"]; uE = slabArr["uE"];
    k8Pos = 3.0 slabOut["kap5"];
    rhoW = 0.5 kV sp1^2 + uE;
    pBraneW = -rhoW;
    pwW = 0.5 kV sp1^2 - uE;
    f0W = 1.0 + k8Pos rhoW;
    fbW = 1.0 - k8Pos pBraneW;
    fwW = 1.0 - k8Pos pwW;
    cGwBraneSq = fbW / f0W;
    cWSq = fwW / f0W;
    <|
      "k8Pos" -> k8Pos,
      "slabMinF0" -> Min[f0W], "slabMaxF0" -> Max[f0W],
      "slabMinFw" -> Min[fwW], "slabMaxFw" -> Max[fwW],
      "slabMaxBraneDev" -> Max[Abs[cGwBraneSq - 1.0]],
      "slabMinCwSq" -> Min[cWSq], "slabMaxCwSq" -> Max[cWSq],
      "kpos4dRad" -> (1.0 - uT/3.0)/(1.0 + uT),
      "kpos4dCeil" -> (1.0 - 2.97/3.0)/(1.0 + 2.97),
      "kneg4dRad" -> (1.0 + uT/3.0)/(1.0 - uT),
      "kneg4dBlow" -> (1.0 + 0.99/3.0)/(1.0 - 0.99),
      "kpos5dRad" -> (1.0 - uT/4.0)/(1.0 + uT),
      "kpos5dCeil" -> (1.0 - 3.96/4.0)/(1.0 + 3.96),
      "kneg5dRad" -> (1.0 + uT/4.0)/(1.0 - uT),
      "kneg5dBlow" -> (1.0 + 0.99/4.0)/(1.0 - 0.99)
    |>
  ];

  eibiOut = evalEibiSlabAndRad[];
  b04Ok = (
    eibiOut["slabMaxBraneDev"] < 10.0^-15
    && 0.999 < eibiOut["slabMinCwSq"] <= eibiOut["slabMaxCwSq"] <= 1.0000001
    && 0.0 < eibiOut["kpos4dCeil"] < eibiOut["kpos4dRad"] < 1.0
    && 0.0 < eibiOut["kpos5dCeil"] < eibiOut["kpos5dRad"] < 1.0
    && eibiOut["kneg4dRad"] > 2.5 && eibiOut["kneg5dRad"] > 2.5
  );
  Global`umRecordNumeric[
    "B04", "SuiteB",
    "5D Palatini EiBI local Arch2 H=8 slab cones and 4D/5D dense radiation ceilings (kap>0 vs kap<0)",
    b04Ok,
    "c_w^2 in [" <> Global`umFmtReal[eibiOut["slabMinCwSq"], 6] <> "," <> Global`umFmtReal[eibiOut["slabMaxCwSq"], 6] <>
    "], 4D/5D rad=" <> Global`umFmtReal[eibiOut["kpos4dRad"], 4] <> "/" <> Global`umFmtReal[eibiOut["kpos5dRad"], 5],
    "Local algebraic EiBI cone evaluated on solved Einstein-scalar Arch2 H=8 slab"
  ];

  (* --------------------------------------------------------------------------
     B05: Live Nonlinear 4D vs 5D Constrained Palatini Newton Solver (Tracks ALL Perturbed Residuals!)
     -------------------------------------------------------------------------- *)
  evalPalatini4dVs5d[] := Module[
    {solveDimBg, r4b, d4bPerp, d4bPar, r4e, d4ePerp, d4ePar, r5b, d5bPerp, d5bPar, d5bWpol,
     r5e, d5ePerp, d5ePar, u5d, w5d, uSym, wSym, maxPertRes = 0.0},
    solveDimBg[dim_Integer, bVal_, eVal_] := Module[
      {gInv, idx, nV, packFn, unpackFn, solveQ, f0, bgRes, epsF = 10.0^-6, derivFn, vPerp2, vPar2, vWpol2},
      gInv = DiagonalMatrix[Join[{-1.0}, ConstantArray[1.0, dim - 1]]];
      idx = Flatten[Table[{i, j}, {i, 1, dim}, {j, i, dim}], 1];
      nV = Length[idx];
      packFn[m_] := Map[m[[#[[1]], #[[2]]]] &, idx];
      unpackFn[v_] := Module[{m = ConstantArray[0.0, {dim, dim}], k},
        Do[
          m[[idx[[k, 1]], idx[[k, 2]]]] = v[[k]];
          m[[idx[[k, 2]], idx[[k, 1]]]] = v[[k]],
          {k, 1, nV}
        ];
        m
      ];
      solveQ[fMat_] := Module[{resFn, v, r, jMat, hd = 10.0^-7, dv, qMat, sq, gOut, k},
        resFn[vv_] := Module[{qM = unpackFn[vv] + I fMat, sqV, qi},
          sqV = Sqrt[Re[-Det[qM]]];
          qi = Inverse[qM];
          packFn[sqV Re[qi] - gInv]
        ];
        v = packFn[gInv];
        Do[
          r = resFn[v];
          If[Max[Abs[r]] < 10.0^-14, Break[]];
          jMat = Transpose[Table[
            dv = ConstantArray[0.0, nV]; dv[[k]] = hd;
            (resFn[v + dv] - resFn[v - dv]) / (2.0 hd),
            {k, 1, nV}
          ]];
          v = v - LinearSolve[jMat, r],
          {25}
        ];
        r = Max[Abs[resFn[v]]];
        qMat = unpackFn[v] + I fMat;
        sq = Sqrt[Re[-Det[qMat]]];
        gOut = -sq Im[Inverse[qMat]];
        {r, gOut}
      ];
      f0 = ConstantArray[0.0, {dim, dim}];
      If[bVal != 0.0, f0[[2, 3]] = bVal; f0[[3, 2]] = -bVal];
      If[eVal != 0.0, f0[[1, 4]] = -eVal; f0[[4, 1]] = eVal];
      bgRes = solveQ[f0][[1]];
      derivFn[iF_, jF_, sgnF_, gI_, gJ_] := Module[{fp = f0, fm = f0, spOut, smOut},
        fp[[iF, jF]] += sgnF epsF; fp[[jF, iF]] -= sgnF epsF;
        fm[[iF, jF]] -= sgnF epsF; fm[[jF, iF]] += sgnF epsF;
        spOut = solveQ[fp]; smOut = solveQ[fm];
        maxPertRes = Max[maxPertRes, spOut[[1]], smOut[[1]]];
        (spOut[[2, gI, gJ]] - smOut[[2, gI, gJ]]) / (2.0 epsF)
      ];
      vPerp2 = derivFn[2, 3, 1.0, 2, 3] / derivFn[1, 3, -1.0, 1, 3];
      vPar2 = derivFn[4, 2, 1.0, 4, 2] / derivFn[1, 4, -1.0, 1, 4];
      vWpol2 = If[dim == 5, derivFn[5, 2, 1.0, 5, 2] / derivFn[1, 5, -1.0, 1, 5], vPar2];
      {bgRes, vPerp2, vPar2, vWpol2}
    ];

    {r4b, d4bPerp, d4bPar} = Take[solveDimBg[4, palB0, 0.0], 3];
    {r4e, d4ePerp, d4ePar} = Take[solveDimBg[4, 0.0, palE0], 3];
    {r5b, d5bPerp, d5bPar, d5bWpol} = solveDimBg[5, palB0, 0.0];
    {r5e, d5ePerp, d5ePar} = Take[solveDimBg[5, 0.0, palE0], 3];
    u5d = uSym /. FindRoot[uSym^4 - uSym == Rationalize[palB0]^2, {uSym, 11/10}, WorkingPrecision -> 20];
    w5d = wSym /. FindRoot[wSym^4 - wSym == -Rationalize[palE0]^2, {wSym, 9/10}, WorkingPrecision -> 20];

    <|
      "r4b" -> r4b, "d4bPerp" -> d4bPerp, "d4bPar" -> d4bPar, "d4bBiref" -> Abs[d4bPar - d4bPerp],
      "r4e" -> r4e, "d4ePerp" -> d4ePerp, "d4ePar" -> d4ePar, "d4eBiref" -> Abs[d4ePar - d4ePerp],
      "r5b" -> r5b, "d5bPerp" -> d5bPerp, "d5bPar" -> d5bPar, "d5bWpol" -> d5bWpol, "d5bBiref" -> Abs[d5bPar - d5bPerp],
      "r5e" -> r5e, "d5ePerp" -> d5ePerp, "d5ePar" -> d5ePar, "d5eBiref" -> Abs[d5ePar - d5ePerp],
      "maxPerturbedResid" -> maxPertRes, "u5d" -> N[u5d], "w5d" -> N[w5d]
    |>
  ];

  palOut = evalPalatini4dVs5d[];
  b05Ok = (
    Max[palOut["r4b"], palOut["r4e"], palOut["r5b"], palOut["r5e"], palOut["maxPerturbedResid"]] < 10.0^-13
    && palOut["d4bBiref"] < 10.0^-9 && palOut["d4eBiref"] < 10.0^-9
    && Abs[palOut["d4bPerp"] - 0.8] < 10.0^-8 && Abs[palOut["d4ePerp"] - 0.75] < 10.0^-8
    && palOut["d5bBiref"] > 0.045 && palOut["d5eBiref"] > 0.090
    && Abs[palOut["d5bPerp"] - 3.0/(4.0 palOut["u5d"]^3 - 1.0)] < 10.0^-8
    && Abs[palOut["d5bPar"] - 1.0/palOut["u5d"]^3] < 10.0^-8
  );
  Global`umRecordNumeric[
    "B05", "SuiteB",
    "Nonlinear 4D vs 5D constrained Hermitian Palatini Newton solver (all background & perturbed residuals < 1e-13)",
    b05Ok,
    "4D B0:0.8000/0.8000; 5D B0:" <> Global`umFmtReal[palOut["d5bPerp"], 4] <> "/" <> Global`umFmtReal[palOut["d5bPar"], 4] <>
    ", maxPertRes=" <> Global`umFmtReal[palOut["maxPerturbedResid"], 2],
    "Direct Newton solve of sqrt(-Q)Re(Q^-1)=g^-1 in d=4 and d=5 with every perturbed residual verified"
  ];

  (* --------------------------------------------------------------------------
     B06 (v3): Linearized Fixed-Lam5 Warped Arch2 H=8 Slab Stability
          (1) Spin-2 Graviton Sturm-Liouville Tower from A01 (-d_w(e^{4A} h') = m^2 e^{2A} h)
              on finite Neumann box [-L, L] (explicitly tracking boxNormFrac = iTotBox/iTot ~ 0.989%)
          (2) EXACT Fixed-Lam5 Gauge-Invariant Coupled Einstein-Scalar Sturm-Liouville Equation from A01:
                -d_w( (e^{-2A}/(phi0')^2) v' ) + 2 kap5 e^{-2A} v == m^2 (e^{-4A}/(phi0')^2) v
              with v = e^{2A} Psi, Phi = -2 Psi, mixed constraint dPhi = -(e^{-2A}/(kap5 phi0')) v',
              and canonical gradient phi0' = Sqrt[K(s)] s' > 0 (ZERO dLam5Ds!).
              Solved on BOTH nHalf=401 & nHalf=201 for BOTH even-v (odd breathing dPhi) and
              odd-v (even scalar dPhi) sectors!
     -------------------------------------------------------------------------- *)
  evalSlabStability[] := Module[
    {
      wH, dw, aH, nH, wFull, e2AFull, e4AFull, nF, pMidG, kdG, koG, invSWg, symG, evalsG,
      solveGaugeScalarSL, sc401, sc201, boxNormFrac, evenRelDiff, oddRelDiff
    },
    wH = slabArr["w"]; dw = slabArr["dw"]; aH = slabArr["aVec"]; nH = Length[wH];
    (* 1. Exact spin-2 graviton Sturm-Liouville spectrum on finite Neumann box [-L, L] *)
    wFull = Join[-Reverse[Rest[wH]], wH];
    e2AFull = Exp[2.0 Join[Reverse[Rest[aH]], aH]];
    e4AFull = e2AFull^2;
    nF = Length[wFull];
    pMidG = 0.5 (Most[e4AFull] + Rest[e4AFull]);
    kdG = ConstantArray[0.0, nF];
    kdG[[1 ;; nF - 1]] += pMidG / dw^2;
    kdG[[2 ;; nF]] += pMidG / dw^2;
    koG = -pMidG / dw^2;
    invSWg = 1.0 / Sqrt[e2AFull];
    symG = Normal[SparseArray[{
      Band[{1, 1}] -> kdG invSWg^2,
      Band[{1, 2}] -> koG Most[invSWg] Rest[invSWg],
      Band[{2, 1}] -> koG Most[invSWg] Rest[invSWg]
    }, {nF, nF}]];
    evalsG = Sort[Eigenvalues[symG]];
    boxNormFrac = slabOut["iTotBox"] / slabOut["iTot"];

    (* 2. Exact fixed-Lam5 gauge-invariant scalar Sturm-Liouville spectrum from A01 (Dirichlet v(+-L)=0) *)
    solveGaugeScalarSL[solLoc_Association] := Module[
      {wL, dwL, aL, kL, spL, kap5L, rL, wF, aF, rF, nFL, mInt,
       aI, aLeft, aRight, rI, rLeft, rRight, diagS, offS, sMat,
       esys, ord, evals, vecs, wInt, parList, evenIdx, oddIdx,
       evenM2, oddM2, evenCoreFrac, oddCoreFrac, apF, apI, apLeft, apRight,
       zeroModeOpRes, coreIdx},
      wL = solLoc["w"]; dwL = solLoc["dw"]; aL = solLoc["aVec"];
      kL = solLoc["kVec"]; spL = solLoc["sp"]; kap5L = solLoc["kap5"];
      rL = Sqrt[kL] spL;
      wF = Join[-Reverse[Rest[wL]], wL];
      aF = Join[Reverse[Rest[aL]], aL];
      rF = Join[Reverse[Rest[rL]], rL];
      nFL = Length[wF];
      mInt = nFL - 2;
      wInt = wF[[2 ;; nFL - 1]];
      aI = aF[[2 ;; nFL - 1]]; aLeft = aF[[1 ;; nFL - 2]]; aRight = aF[[3 ;; nFL]];
      rI = rF[[2 ;; nFL - 1]]; rLeft = rF[[1 ;; nFL - 2]]; rRight = rF[[3 ;; nFL]];

      (* Exact symmetric tridiagonal matrix S_v = W_v^{-1/2} (K_v + Q_v) W_v^{-1/2} with
         midpoint P_{j+1/2} = Sqrt[P_j P_{j+1}] -> strictly positive-definite, zero 1/r^2 overflow! *)
      diagS = (Exp[3.0 aI - aLeft] (rI / rLeft) + Exp[3.0 aI - aRight] (rI / rRight)) / dwL^2 +
              2.0 kap5L Exp[2.0 aI] rI^2;
      offS = -Exp[aF[[2 ;; nFL - 2]] + aF[[3 ;; nFL - 1]]] / dwL^2;
      sMat = Normal[SparseArray[{
        Band[{1, 1}] -> diagS,
        Band[{1, 2}] -> offS,
        Band[{2, 1}] -> offS
      }, {mInt, mInt}]];

      esys = Eigensystem[sMat];
      ord = Ordering[esys[[1]]];
      evals = esys[[1, ord]];
      vecs = esys[[2, ord]];

      parList = Table[vecs[[k]] . Reverse[vecs[[k]]], {k, 1, Min[12, mInt]}];
      evenIdx = First[Select[Range[Length[parList]], parList[[#]] > 0.0 &]];
      oddIdx = First[Select[Range[Length[parList]], parList[[#]] < 0.0 &]];
      evenM2 = evals[[evenIdx]];
      oddM2 = evals[[oddIdx]];
      coreIdx = Flatten[Position[wInt, x_ /; Abs[x] <= arch2HTarget, {1}]];
      evenCoreFrac = Total[(vecs[[evenIdx, coreIdx]])^2];
      oddCoreFrac = Total[(vecs[[oddIdx, coreIdx]])^2];

      (* Operator consistency check: A01 exact pure-gauge zero mode v0(w) = A'(w) inside |w|<=12 *)
      apF = Join[-Reverse[Rest[solLoc["ap"]]], solLoc["ap"]];
      apI = apF[[2 ;; nFL - 1]]; apLeft = apF[[1 ;; nFL - 2]]; apRight = apF[[3 ;; nFL]];
      Module[{lvOverW, midIdx},
        lvOverW = Exp[2.0 aI] (
          (Exp[aI - aLeft] (rI / rLeft) (apI - apLeft) + Exp[aI - aRight] (rI / rRight) (apI - apRight)) / dwL^2 +
          2.0 kap5L rI^2 apI
        );
        midIdx = Flatten[Position[wInt, x_ /; Abs[x] <= 12.0, {1}]];
        zeroModeOpRes = Max[Abs[lvOverW[[midIdx]]]] / Max[Abs[apF]];
      ];

      <|
        "nHalf" -> Length[wL],
        "minPhi0Prime" -> Min[rF],
        "minM2All" -> evals[[1]],
        "evenVMinM2" -> evenM2,
        "oddVMinM2" -> oddM2,
        "evenVCoreFrac" -> evenCoreFrac,
        "oddVCoreFrac" -> oddCoreFrac,
        "lowest4M2" -> Take[evals, 4],
        "zeroModeOpRes" -> zeroModeOpRes
      |>
    ];

    sc401 = solveGaugeScalarSL[slabArr];
    sc201 = solveGaugeScalarSL[slabArr201];
    evenRelDiff = Abs[sc401["evenVMinM2"] - sc201["evenVMinM2"]] / Max[Abs[sc401["evenVMinM2"]], 10.0^-30];
    oddRelDiff = Abs[sc401["oddVMinM2"] - sc201["oddVMinM2"]] / Max[Abs[sc401["oddVMinM2"]], 10.0^-30];

    <|
      "gravM0SqRaw" -> evalsG[[1]],
      "gravM1SqBoxLevel" -> evalsG[[2]],
      "gravM2SqBoxLevel" -> evalsG[[3]],
      "gravBoxNormFrac" -> boxNormFrac,
      "scalarFixedLam5N401" -> sc401,
      "scalarFixedLam5N201" -> sc201,
      "scalarEvenVGridRelDiff" -> evenRelDiff,
      "scalarOddVGridRelDiff" -> oddRelDiff,
      "scalarZeroModeResRatio201To401" -> sc201["zeroModeOpRes"] / Max[sc401["zeroModeOpRes"], 10.0^-30]
    |>
  ];

  stabOut = evalSlabStability[];
  b06Ok = (
    Abs[stabOut["gravM0SqRaw"]] < 10.0^-11
    && stabOut["gravM1SqBoxLevel"] > 0.0
    && stabOut["scalarFixedLam5N401"]["minPhi0Prime"] > 0.0
    && stabOut["scalarFixedLam5N401"]["minM2All"] > 0.0
    && stabOut["scalarFixedLam5N401"]["evenVMinM2"] > 0.0
    && stabOut["scalarFixedLam5N401"]["oddVMinM2"] > 0.0
    && stabOut["scalarFixedLam5N201"]["minM2All"] > 0.0
    && stabOut["scalarEvenVGridRelDiff"] < 0.01
    && stabOut["scalarOddVGridRelDiff"] < 0.01
    && stabOut["scalarZeroModeResRatio201To401"] > 3.5
  );
  Global`umRecordNumeric[
    "B06", "SuiteB",
    "Linearized fixed-Lam5 warped Arch2 H=8 stability: spin-2 TT zero mode + exact A01 gauge-invariant scalar SL spectrum",
    b06Ok,
    "grav m0^2=" <> Global`umFmtReal[stabOut["gravM0SqRaw"], 2] <>
    " (boxFrac=" <> Global`umFmtReal[stabOut["gravBoxNormFrac"], 4] <>
    "), fixed-Lam5 even-v=" <> Global`umFmtReal[stabOut["scalarFixedLam5N401"]["evenVMinM2"], 5] <>
    " (core=" <> Global`umFmtReal[stabOut["scalarFixedLam5N401"]["evenVCoreFrac"], 3] <>
    "), odd-v=" <> Global`umFmtReal[stabOut["scalarFixedLam5N401"]["oddVMinM2"], 5] <> " > 0",
    "Exact A01 fixed-Lam5 SL operator (zero dLam5Ds) on nHalf=401 & 201; finite-box gravM1Sq is a box level (not bulk mass gap)"
  ];

  (* --------------------------------------------------------------------------
     B07 (v3): Exact 2-Warp Anisotropic Einstein-Scalar-BI Backreaction on Arch2 H=8
          Metric from A01: ds_E^2 = e^{2(aBar-delW/2)}(-dt^2+dz^2) + e^{2(aBar+delW/2)}(dx^2+dy^2) + dw^2.
          Solves ALL FIVE Einstein equations (G^0_0=G^3_3, G^1_1=G^2_2, G^w_w) AND the scalar PDE
          simultaneously (ZERO omitted shear equation!) on w in [0, L=20] with smooth quadratic
          Z4_dyn(s)=(1-s^2/sb^2)^2 (matching F(s)-1 so s=sb stays an exact bulk vacuum; distinct from
          B02's linear Probe-43 profile) and RS flat-slice tension-matched Lam5(B0).
          Verifies all 3 converged flags, all 5 Einstein residuals, exact 2-warp Bianchi at all 3 fields,
          and 4th-order nHalf=201 -> 401 refinement at B0/b=0.5!
     -------------------------------------------------------------------------- *)
  solveCoupledBiBackreaction[] := Module[
    {
      kap5 = slabOut["kap5"], alpha = slabOut["alphaInd"], eps = slabOut["eps"],
      bScaleBi = 0.015,
      solve2WarpAtB0, res0, res02, res05, res05n201, einRefRatio, hRefDiff, delWRefRel
    },

    solve2WarpAtB0[b0Rat_, opsLoc_Association, sSeed_] := Module[
      {
        w = opsLoc["w"], n = opsLoc["nHalf"],
        d1Mat = opsLoc["d1Mat"], d2Mat = opsLoc["d2Mat"],
        d1EvenMat = opsLoc["d1EvenMat"], d2EvenMat = opsLoc["d2EvenMat"],
        cumIntMat = opsLoc["cumIntMat"], intW = opsLoc["intW"],
        unit1, unitN, s, aBarCur, delWCur,
        evalBiResJac, resV, jacV, ds, step, cand, maxr, converged = False,
        aBarp, delWp, sp1, kV, fV, kAds, lam5, rhoBi, pShift, hVal,
        d2vSb, outerIt, it
      },
      unit1 = UnitVector[n, 1];
      unitN = UnitVector[n, n];
      d2vSb = d2vCwVec[{cwSb}, eps][[1]];

      If[Length[sSeed] == n,
        s = N[sSeed],
        Module[{wOld = N[Subdivide[0.0, cwLBase, Length[sSeed] - 1]], interp},
          interp = Interpolation[Transpose[{wOld, N[sSeed]}], InterpolationOrder -> 1];
          s = interp /@ w
        ]
      ];
      s[[1]] = 0.0;
      aBarCur = cumIntMat . (-kap5 (cumIntMat . (kCovVec[s, kap5, alpha] (d1Mat . s)^2)));
      delWCur = ConstantArray[0.0, n];

      evalBiResJac[sv_, aBarFix_, delWFix_, needJac_] := Module[
        {sp1L, s2L, kL, dkL, d2kL, fL, dfL, d2fL, uL, z4L, dz4L, d2z4L,
         aPerpFix, qB, radL, gBi, dgBiDf, d2gBiDf2, rhoBiL, dRhoDsL, d2RhoDs2L, pShiftL, dPShiftDsL,
         e4ABar, delWpL, aBarpL, kAdsL, lam5L, vRawL, dvRawL, d2vRawL, dUEL, d2UEdsL, d2UEdLamL,
         mE2L, sqB, betaL, resL, jacL, dDelWpDs, dABarpDs, dKadsDs, dLam5Ds, dBetaDs},
        sp1L = d1Mat . sv;
        s2L = d2Mat . sv;
        kL = kCovVec[sv, kap5, alpha];
        dkL = dkCovVec[sv, kap5, alpha];
        fL = fCovVec[sv, alpha];
        dfL = dfCovVec[sv, alpha];
        uL = 1.0 - sv^2/cwXb;
        z4L = uL^2;
        dz4L = -4.0 (sv/cwXb) uL;

        (* Transverse metric factor e^{-4 A_perp} = e^{-4(aBar + delW/2)} for F_{12} = B_0! *)
        aPerpFix = aBarFix + 0.5 delWFix;
        qB = (b0Rat^2) Exp[-4.0 aPerpFix];
        radL = Sqrt[1.0 + qB fL^(4.0/3.0)];
        gBi = fL^(-5.0/3.0) (radL - 1.0);
        dgBiDf = -(5.0/3.0) fL^(-8.0/3.0) (radL - 1.0) + (2.0/3.0) qB fL^(-4.0/3.0) / radL;
        rhoBiL = (bScaleBi^2) z4L gBi;
        dRhoDsL = (bScaleBi^2) (dz4L gBi + z4L dgBiDf dfL);
        pShiftL = (bScaleBi^2) z4L qB fL^(-1.0/3.0) / radL;

        (* Exact 2-warp A01 Einstein equations:
           (1) Shear: delW' = -3 kap5 e^{-4 aBar} int_0^w e^{4 aBar} p_shift dw
           (2) Mean-warp: aBar'' = -kap5 K s'^2 - (1/3)(delW')^2 + (kap5/2) p_shift
           (3) Outer Hamiltonian RS matching: 6 aBar'(L)^2 - (1/2) delW'(L)^2 = -3 kap5 Lam5! *)
        e4ABar = Exp[4.0 aBarFix];
        delWpL = -3.0 kap5 (cumIntMat . (e4ABar pShiftL)) / e4ABar;
        aBarpL = cumIntMat . (-kap5 kL sp1L^2 - (1.0/3.0) delWpL^2 + 0.5 kap5 pShiftL);
        kAdsL = -aBarpL[[n]];
        lam5L = -(2.0 / kap5) aBarpL[[n]]^2 + (1.0 / (6.0 kap5)) delWpL[[n]]^2;

        vRawL = vCwVec[sv, eps] + lam5L;
        dvRawL = dvCwVec[sv, eps];
        dUEL = dvRawL fL^(-5.0/3.0) - (5.0/3.0) vRawL dfL fL^(-8.0/3.0);
        (* Asymptotic bulk mass^2 at s=sb (F(sb)=1, Z4(sb)=Z4'(sb)=0, Z4''(sb)=8/cwXb): independent of sv! *)
        mE2L = d2vSb - (40.0/3.0) alpha lam5L / cwXb + (bScaleBi^2) (8.0/cwXb) (Sqrt[1.0 + qB[[n]]] - 1.0);
        sqB = Sqrt[4.0 kAdsL^2 + Max[mE2L, 10.0^-12]];
        betaL = -2.0 kAdsL + sqB;

        resL = kL s2L + 0.5 dkL sp1L^2 + 4.0 aBarpL kL sp1L - dUEL - dRhoDsL;
        resL[[1]] = sv[[1]];
        resL[[n]] = sp1L[[n]] + betaL (sv[[n]] - cwSb);

        If[!needJac, Return[{resL, Null, aBarpL, delWpL, sp1L, kL, fL, kAdsL, lam5L, rhoBiL, pShiftL}]];

        d2kL = d2kCovVec[sv, kap5, alpha];
        d2fL = d2fCovVec[sv, alpha];
        d2vRawL = d2vCwVec[sv, eps];
        d2z4L = -(4.0/cwXb) (1.0 - 3.0 sv^2/cwXb);
        d2gBiDf2 = (40.0/9.0) fL^(-11.0/3.0) (radL - 1.0) - 2.0 qB fL^(-7.0/3.0) / radL - (4.0/9.0) qB^2 fL^(-1.0) / radL^3;
        d2RhoDs2L = (bScaleBi^2) (d2z4L gBi + 2.0 dz4L dgBiDf dfL + z4L (d2gBiDf2 dfL^2 + dgBiDf d2fL));
        dPShiftDsL = (bScaleBi^2) qB (dz4L fL^(-1.0/3.0)/radL + z4L dfL (-(1.0/3.0) fL^(-4.0/3.0)/radL - (2.0/3.0) qB / radL^3));

        d2UEdsL = d2vRawL fL^(-5.0/3.0) - (10.0/3.0) dvRawL dfL fL^(-8.0/3.0) -
                  (5.0/3.0) vRawL d2fL fL^(-8.0/3.0) + (40.0/9.0) vRawL dfL^2 fL^(-11.0/3.0);
        d2UEdLamL = -(5.0/3.0) dfL fL^(-8.0/3.0);

        (* 100% exact analytical inner-Newton Jacobian d(resL)/d(sv) at fixed (aBarFix, delWFix)! *)
        dDelWpDs = (-3.0 kap5 / e4ABar) (cumIntMat . DiagonalMatrix[e4ABar dPShiftDsL]);
        dABarpDs = cumIntMat . (
          DiagonalMatrix[-kap5 dkL sp1L^2 + 0.5 kap5 dPShiftDsL] -
          (2.0 kap5 kL sp1L) d1Mat -
          (2.0/3.0) (delWpL dDelWpDs)
        );
        dKadsDs = -dABarpDs[[n]];
        dLam5Ds = -(4.0 / kap5) aBarpL[[n]] dABarpDs[[n]] + (1.0 / (3.0 kap5)) delWpL[[n]] dDelWpDs[[n]];
        dBetaDs = (-2.0 + 4.0 kAdsL/sqB) dKadsDs + (-(20.0/3.0) (alpha/cwXb) / sqB) dLam5Ds;

        jacL = kL d2Mat + DiagonalMatrix[dkL s2L + 0.5 d2kL sp1L^2 + 4.0 aBarpL dkL sp1L - d2UEdsL - d2RhoDs2L] +
               (dkL sp1L + 4.0 aBarpL kL) d1Mat + (4.0 kL sp1L) dABarpDs - Outer[Times, d2UEdLamL, dLam5Ds];
        jacL[[1]] = unit1;
        jacL[[n]] = d1Mat[[n]] + betaL unitN + (sv[[n]] - cwSb) dBetaDs;

        {resL, jacL, aBarpL, delWpL, sp1L, kL, fL, kAdsL, lam5L, rhoBiL, pShiftL}
      ];

      (* Outer Picard update on (aBar, delW) + exact analytical-Jacobian inner Newton on s *)
      Do[
        Do[
          {resV, jacV} = Take[evalBiResJac[s, aBarCur, delWCur, True], 2];
          maxr = Max[Abs[resV]];
          If[maxr < 10.0^-12, Break[]];
          ds = LinearSolve[jacV, -resV];
          step = 1.0;
          Do[
            cand = s + step ds; cand[[1]] = 0.0;
            If[Max[Abs[evalBiResJac[cand, aBarCur, delWCur, False][[1]]]] < maxr || step < 10.0^-3, s = cand; Break[]];
            step *= 0.5,
            {10}
          ],
          {it, 1, 20}
        ];
        Module[{st = evalBiResJac[s, aBarCur, delWCur, False], aBarNew, delWNew},
          aBarNew = cumIntMat . st[[3]];
          delWNew = cumIntMat . st[[4]];
          If[Max[Abs[aBarNew - aBarCur]] < 10.0^-12 && Max[Abs[delWNew - delWCur]] < 10.0^-12 && Max[Abs[st[[1]]]] < 10.0^-11,
            aBarCur = aBarNew; delWCur = delWNew; converged = True; Break[]
          ];
          aBarCur = aBarNew; delWCur = delWNew;
        ],
        {outerIt, 1, 20}
      ];

      (* Post-solve independent verification of ALL FIVE 5D Einstein equations + 2-warp Bianchi! *)
      Module[{st = evalBiResJac[s, aBarCur, delWCur, False], uTot, tww, t00, t11,
              aBarP, aBarPP, delWP, delWPP, aParP, aPerpP, gww, g00, g11,
              ein00RelK2, ein11RelK2, einwwRelK2, einMaxRelK2,
              ein00RelPeak, ein11RelPeak, einwwRel6K2,
              shearSrcMax, shearAbsMax, shearRelMax, bianchiVec, bianchiMaxErr, sigE},
        {resV, jacV, aBarp, delWp, sp1, kV, fV, kAds, lam5, rhoBi, pShift} = st;
        maxr = Max[Abs[resV]];
        sigE = 2.0 (intW . (kV sp1^2));
        hVal = 4.0 (intW . (w kV sp1^2)) / Max[sigE, 10.0^-30];

        (* Differentiate solved even metric functions (aBar, delW) using exact 4th-order even stencils! *)
        aBarP = d1EvenMat . aBarCur;
        aBarPP = d2EvenMat . aBarCur;
        delWP = d1EvenMat . delWCur;
        delWPP = d2EvenMat . delWCur;
        aParP = aBarP - 0.5 delWP;
        aPerpP = aBarP + 0.5 delWP;

        (* Raw 5D Einstein tensor components from A01 *)
        gww = 6.0 aBarP^2 - 0.5 delWP^2;
        g00 = 3.0 aBarPP + 6.0 aBarP^2 + 0.5 delWPP + 2.0 aBarP delWP + 0.5 delWP^2;
        g11 = 3.0 aBarPP + 6.0 aBarP^2 - 0.5 delWPP - 2.0 aBarP delWP + 0.5 delWP^2;

        uTot = (vCwVec[s, eps] + lam5) fV^(-5.0/3.0);
        tww = 0.5 kV sp1^2 - uTot - rhoBi;
        t00 = -0.5 kV sp1^2 - uTot - rhoBi;
        t11 = t00 + pShift;

        ein00RelK2 = Max[Abs[g00 - 3.0 kap5 t00]] / kAds^2;
        ein11RelK2 = Max[Abs[g11 - 3.0 kap5 t11]] / kAds^2;
        einwwRelK2 = Max[Abs[gww - 3.0 kap5 tww]] / kAds^2;
        einMaxRelK2 = Max[ein00RelK2, ein11RelK2, einwwRelK2];
        ein00RelPeak = Max[Abs[g00 - 3.0 kap5 t00]] / Max[Max[Abs[3.0 kap5 t00]], 10.0^-30];
        ein11RelPeak = Max[Abs[g11 - 3.0 kap5 t11]] / Max[Max[Abs[3.0 kap5 t11]], 10.0^-30];
        einwwRel6K2 = einwwRelK2 / 6.0;

        shearSrcMax = Max[Abs[3.0 kap5 pShift]];
        shearAbsMax = Max[Abs[(g11 - g00) - 3.0 kap5 pShift]];
        shearRelMax = If[b0Rat == 0.0, 0.0, shearAbsMax / Max[shearSrcMax, 10.0^-30]];

        bianchiVec = d1EvenMat . tww + 4.0 aBarP tww - (2.0 aParP t00 + 2.0 aPerpP t11);
        bianchiMaxErr = Max[Abs[bianchiVec]];

        <|
          "b0OverB" -> b0Rat, "nHalf" -> n, "converged" -> converged, "odeResid" -> maxr,
          "hGradE" -> hVal, "kAds" -> kAds, "lam5" -> lam5,
          "delWEnd" -> delWCur[[n]], "delWpEnd" -> delWP[[n]],
          "rhoBiCenter" -> rhoBi[[1]], "pShiftCenter" -> pShift[[1]],
          "ein00RelK2" -> ein00RelK2, "ein11RelK2" -> ein11RelK2, "einwwRelK2" -> einwwRelK2,
          "einMaxRelK2" -> einMaxRelK2,
          "ein00RelPeak" -> ein00RelPeak, "ein11RelPeak" -> ein11RelPeak, "einwwRel6K2" -> einwwRel6K2,
          "shearSrcMax" -> shearSrcMax, "shearAbsMax" -> shearAbsMax, "shearRelMax" -> shearRelMax,
          "bianchiMaxErr" -> bianchiMaxErr
        |>
      ]
    ];

    res0 = solve2WarpAtB0[0.0, ops401Saved, slabArr["s"]];
    res02 = solve2WarpAtB0[0.2, ops401Saved, slabArr["s"]];
    res05 = solve2WarpAtB0[0.5, ops401Saved, slabArr["s"]];
    res05n201 = solve2WarpAtB0[0.5, ops201Saved, slabArr201["s"]];
    einRefRatio = res05n201["einMaxRelK2"] / Max[res05["einMaxRelK2"], 10.0^-30];
    hRefDiff = Abs[res05["hGradE"] - res05n201["hGradE"]];
    delWRefRel = Abs[res05["delWEnd"] - res05n201["delWEnd"]] / Max[Abs[res05["delWEnd"]], 10.0^-30];

    <|
      "bScaleBi" -> bScaleBi,
      "b0_0p0" -> res0,
      "b0_0p2" -> res02,
      "b0_0p5" -> res05,
      "b0_0p5_n201" -> res05n201,
      "deltaH_0p2" -> res02["hGradE"] - res0["hGradE"],
      "deltaH_0p5" -> res05["hGradE"] - res0["hGradE"],
      "deltaKAds_0p5" -> res05["kAds"] - res0["kAds"],
      "deltaLam5_0p5" -> res05["lam5"] - res0["lam5"],
      "einRefinement201To401" -> einRefRatio,
      "shearRefinement201To401" -> res05n201["shearRelMax"] / Max[res05["shearRelMax"], 10.0^-30],
      "hRefinementDiff201To401" -> hRefDiff,
      "delWRefinementRel201To401" -> delWRefRel
    |>
  ];

  biBackOut = solveCoupledBiBackreaction[];
  b07Ok = (
    biBackOut["b0_0p0"]["converged"] === True
    && biBackOut["b0_0p2"]["converged"] === True
    && biBackOut["b0_0p5"]["converged"] === True
    && biBackOut["b0_0p5_n201"]["converged"] === True
    && biBackOut["b0_0p0"]["odeResid"] < 10.0^-11
    && biBackOut["b0_0p2"]["odeResid"] < 10.0^-11
    && biBackOut["b0_0p5"]["odeResid"] < 10.0^-11
    && biBackOut["b0_0p0"]["einwwRel6K2"] < 10.0^-3
    && biBackOut["b0_0p2"]["einwwRel6K2"] < 10.0^-3
    && biBackOut["b0_0p5"]["einwwRel6K2"] < 10.0^-3
    && biBackOut["b0_0p0"]["ein00RelPeak"] < 10.0^-5
    && biBackOut["b0_0p2"]["ein00RelPeak"] < 10.0^-5
    && biBackOut["b0_0p5"]["ein00RelPeak"] < 10.0^-5
    && biBackOut["b0_0p0"]["ein11RelPeak"] < 10.0^-5
    && biBackOut["b0_0p2"]["ein11RelPeak"] < 10.0^-5
    && biBackOut["b0_0p5"]["ein11RelPeak"] < 10.0^-5
    && biBackOut["b0_0p2"]["shearRelMax"] < 10.0^-5
    && biBackOut["b0_0p5"]["shearRelMax"] < 10.0^-5
    && biBackOut["b0_0p0"]["bianchiMaxErr"] < 10.0^-7
    && biBackOut["b0_0p2"]["bianchiMaxErr"] < 10.0^-7
    && biBackOut["b0_0p5"]["bianchiMaxErr"] < 10.0^-7
    && biBackOut["einRefinement201To401"] > 12.0
    && biBackOut["shearRefinement201To401"] > 12.0
    && biBackOut["hRefinementDiff201To401"] < 10.0^-4
    && biBackOut["deltaH_0p5"] < biBackOut["deltaH_0p2"] < -10.0^-3
    && biBackOut["b0_0p5"]["delWEnd"] < -10.0^-6
    && biBackOut["b0_0p5"]["hGradE"] > 2.0
  );
  Global`umRecordNumeric[
    "B07", "SuiteB",
    "Exact 2-warp anisotropic Einstein-scalar-BI BVP on Arch2 H=8 (all 5 Einstein eqs + Bianchi + 201->401 grid refinement)",
    b07Ok,
    "H(0/0.2/0.5)=" <> Global`umFmtReal[biBackOut["b0_0p0"]["hGradE"], 4] <> "/" <>
    Global`umFmtReal[biBackOut["b0_0p2"]["hGradE"], 4] <> "/" <>
    Global`umFmtReal[biBackOut["b0_0p5"]["hGradE"], 4] <>
    ", einPeak=" <> Global`umFmtReal[biBackOut["b0_0p5"]["ein00RelPeak"], 2] <>
    " (" <> Global`umFmtReal[biBackOut["einRefinement201To401"], 1] <> "x), shearRel=" <>
    Global`umFmtReal[biBackOut["b0_0p5"]["shearRelMax"], 2],
    "Full 2-warp (aBar,delW,s) BVP from A01 with RS-matched Lam5(B0) & smooth Z4_dyn=u^2 (distinct from B02 linear Z4)"
  ];

  (* --------------------------------------------------------------------------
     B08: Independent Cross-Check Against Committed Python Probe 43 & 44 JSONs + Hash Provenance!
     -------------------------------------------------------------------------- *)
  p43Path = FileNameJoin[{repoRoot, "research", "substructure_gates", "results",
    "probe43_3d_stage3_gear1_em_charge_origin_and_saturation_results.json"}];
  p44Path = FileNameJoin[{repoRoot, "research", "substructure_gates", "results",
    "probe44_3d_stage3_gear2_emergent_gravity_and_master_tank_results.json"}];
  p43Sha = Global`umFileSha256[p43Path];
  p44Sha = Global`umFileSha256[p44Path];
  p43Json = Import[p43Path, "RawJSON"];
  p44Json = Import[p44Path, "RawJSON"];
  p43Slab = p43Json["modules"]["P43A"]["warped_subm5_slab_arch2_H8"];
  p44Slab = p44Json["modules"]["P44A"]["warped_subm5_slab_arch2_H8"];
  p44Bv = p44Json["modules"]["P44B"]["cand_2a_5d_bulk_induced_gravity"];
  p44Eibi = p44Json["modules"]["P44B"]["cand_2b_5d_palatini_eibi"];
  p44Pal = p44Json["modules"]["P44B"]["cand_2d1_single_det_palatini"];

  crossChecks = {
    {"kap5", slabOut["kap5"], p44Slab["kap5"]},
    {"alphaInd", slabOut["alphaInd"], p44Slab["alpha_ind"]},
    {"eps", slabOut["eps"], p44Slab["eps"]},
    {"kAds", slabOut["kAds"], p44Slab["k_ads"]},
    {"lamSlabOverM5", slabOut["lamSlabOverM5"], p44Slab["lam_slab_over_m5"]},
    {"cPhWarped", slabOut["cPhWarped"], p44Slab["c_ph_warped"]},
    {"cF1Warped", slabOut["cF1Warped"], p44Slab["c_f1_warped"]},
    {"iGamTot", phOut["iGamTot"], p43Slab["warped_3c_photon"]["I_gamma_g5_eq_1"]},
    {"mD0", phOut["mD0"], p43Slab["warped_geo3_dirac"]["m_D0_tunneling"]},
    {"stdWL", phOut["stdWL"], p43Slab["warped_geo3_dirac"]["std_w_L"]},
    {"qLOverG4", phOut["qLOverG4"], p43Slab["warped_geo3_dirac"]["q_L_over_g4"]},
    {"zZeroDirac", bvOut["zZeroDirac"], p44Bv["dirac_first_euclid_zero_z"]},
    {"nBDFiner20x", bvOut["nBDFiner20x"], p44Bv["nB_dirac_needed_finer_20x"]},
    {"nBMFiner20x", bvOut["nBMFiner20x"], p44Bv["nB_eqdof_multiplet_needed_finer_20x"]},
    {"slabMinCwSq", eibiOut["slabMinCwSq"], p44Eibi["slab_min_c_w_sq"]},
    {"d5bPerp", palOut["d5bPerp"], p44Pal["d5_B0_v_perp_sq"]},
    {"d5bPar", palOut["d5bPar"], p44Pal["d5_B0_v_par_sq"]},
    {"d5ePerp", palOut["d5ePerp"], p44Pal["d5_E0_v_perp_sq"]},
    {"d5ePar", palOut["d5ePar"], p44Pal["d5_E0_v_par_sq"]}
  };
  maxCrossRelErr = Max[Map[Abs[#[[2]] - #[[3]]] / Max[Abs[#[[3]]], 10.0^-30] &, crossChecks]];
  b08Ok = (Length[crossChecks] == 19 && maxCrossRelErr < 10.0^-6);
  Global`umRecordNumeric[
    "B08", "SuiteB",
    "Independent Wolfram-vs-Python cross-check across 19 Arch2 H=8, BV, EiBI, & Palatini observables",
    b08Ok,
    ToString[Count[crossChecks, c_ /; Abs[c[[2]] - c[[3]]]/Max[Abs[c[[3]]], 10.0^-30] < 10.0^-6]] <>
    "/" <> ToString[Length[crossChecks]] <> " matched, maxRelErr=" <> Global`umFmtReal[maxCrossRelErr, 3],
    "Cross-check against committed probe43 & probe44 JSONs (hashed in provenance, read only here)"
  ];

  <|
    "slab" -> slabOut,
    "photonDirac" -> KeyDrop[phOut, {"cL", "cR", "evalsKeep"}],
    "mrDiagH8" -> mrDiagH8,
    "mrRatioBench" -> mrRatioBench,
    "mD0GevEst" -> mD0GevEst,
    "effPowSingleFace" -> effPowSingle,
    "effPowStaple" -> effPowStaple,
    "bv" -> bvOut,
    "eibi" -> eibiOut,
    "palatini" -> palOut,
    "stability" -> stabOut,
    "biBackreaction" -> biBackOut,
    "maxCrossRelErrVsPython" -> maxCrossRelErr,
    "refJsonSha256" -> <|
      "probe43_results_json" -> p43Sha,
      "probe44_results_json" -> p44Sha
    |>
  |>
];

End[];
EndPackage[];
