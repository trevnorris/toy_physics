(* ============================================================================
   Suite B (v4, Stage C) -- Unified-Z4 Warped Arch2 H=8 Slab, Bulk-Grain BV,
   5D Palatini EiBI, 4D vs 5D Constrained Palatini, Fixed-Lam5 Gauge-Invariant
   Linearized Slab Stability, Exact 2-Warp Anisotropic BI Backreaction,
   Python Stage A + Legacy Cross-Checks (B08), and Published Thick-Brane
   Literature Benchmarks (B09: DFGK 2000, Gremm 2000, Giovannini 2001, RDS 2000).
   All primary model sectors (B01, B02, B06, B07) use ONE unified smooth photon
   kinetic profile Z4(sig) = (1 - sig^2/sb^2)^2 matching A00/A01.
   Private context, strict camelCase identifiers.
   ============================================================================ *)

BeginPackage["umSuiteB`"];
Begin["`Private`"];

Global`runSuiteB[repoRoot_String, resA_Association] := Module[
  {
    (* Constants *)
    cwCf = 1.0, cwCb = 0.2, cwY = 3.0, cwXb = 0.4, cwLBase = 20.0, cwDiracMb = 2.0,
    arch2HTarget = 8.0, arch2NY = 385.0, arch2FLoc = 10.0^-6,
    smNGauge = 12.0, smNDiracEq = 22.5, smNHiggsReal = 4.0,
    electronMrBench = 2.5896050756169176*10^-7,
    arch2LamGev = 3.459*10^15,
    bvX0 = 0.5, finerBulkRatio = 20.0, palB0 = 0.5, palE0 = 0.5,
    (* Helper functions *)
    iHalfRealVec, iHalfComplexVec, cwA2, cwA4, cwSb,
    vCwVec, dvCwVec, d2vCwVec, fCovVec, dfCovVec, d2fCovVec, d3fCovVec,
    kCovVec, dkCovVec, d2kCovVec, slabEnvVec,
    buildGridOps, solveGenericCanonicalBvp, solveCovBvp4th, solveFlatEpsH, solvePhotonDiracBg, solveArch2H8,
    evalStageAMinimalSlab,
    glNodesWeights, evalBvInducedGravity, evalEibiSlabAndRad, evalPalatini4dVs5d,
    solveGaugeScalarSL, evalSlabStability, solveCoupledBiBackreaction, evalLiteratureBenchmarks,
    (* Outputs *)
    archRes, slabOut, slabArr, slabArr201, ops401Saved, ops201Saved, phOut, phOut201, stageASlabOut, b01Ok,
    mrDiagH8, mrRatioBench, mD0GevEst, cLKeep, cRKeep, evalsKeep,
    effPowSingle, effPowStaple, stapleZeroCancel, chargeUnivDiff,
    dtnOut, diracConvOut, quarticConvOut, b02Ok,
    bvOut, maxNzAbs, b03Ok, eibiOut, b04Ok, palOut, b05Ok,
    stabOut, b06Ok, biBackOut, b07Ok,
    legArchRes, legSlabOut, legPhOut,
    p43Path, p44Path, p49Path, p50Path, p43Sha, p44Sha, p49Sha, p50Sha,
    p43Json, p44Json, p49Json, p43Slab, p44Slab, p44Bv, p44Eibi, p44Pal, p49B, p49Cands, p49C025, p49C050,
    legacyChecks, stageAChecks, quadZ4ConvChecks, stageACompList, legacyCompList, quadZ4CompList,
    maxLegacyRelErr, maxStageARelErr, maxQuadZ4RelDiff, b08Ok,
    litOut, b09Ok
  },

  Global`umSubBanner["SUITE B: Unified-Z4 Arch2 H=8, BV, Palatini, Stability, BI, & Literature Benchmarks"];

  (* --------------------------------------------------------------------------
     5D Proper-Time Integrals and CW Triple-Well Coefficients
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
     4th-Order Differential and Cumulative-Integral Matrix Operators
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
     Shared Canonical Minimal-EH Einstein-Scalar 4th-Order BVP Solver
     (Used directly by both the Stage-A J_{7/2} minimal slab in B01 and the
      published DFGK/Gremm thick-brane literature benchmarks in B09.)
     -------------------------------------------------------------------------- *)
  solveGenericCanonicalBvp[kapVal_, phiInf_, uFn_, duFn_, d2uFn_, opsL_Association, sSeed_] := Module[
    {w = opsL["w"], n = opsL["nHalf"], d1 = opsL["d1Mat"], d2 = opsL["d2Mat"],
     ci = opsL["cumIntMat"], iw = opsL["intW"], u1, uN, s, evalRJ, res, jac, maxr, ds, step, cand,
     ap, sp1, kAds, lam5, aVec, mE2, betaExt, iTotBox, iTotTail, iTot, uInf, ham, hamRelK2,
     sigGradE, hGradE, maxAbsSOverPhiInf, it},
    u1 = UnitVector[n, 1]; uN = UnitVector[n, n];
    s = N[sSeed]; s[[1]] = 0.0;
    mE2 = d2uFn[{phiInf}][[1]];
    uInf = uFn[{phiInf}][[1]];
    evalRJ[sv_, needJ_] := Module[{spL, s2L, apL, kAL, lamL, sqB, betaL, resL, jacL, dQ, dAp, dK, dBeta},
      spL = d1 . sv; s2L = d2 . sv;
      apL = -kapVal (ci . (spL^2));
      kAL = -apL[[n]];
      lamL = -2.0 kAL^2 / kapVal;
      sqB = Sqrt[4.0 kAL^2 + Max[mE2, 10.0^-12]];
      betaL = -2.0 kAL + sqB;
      resL = s2L + 4.0 apL spL - duFn[sv];
      resL[[1]] = sv[[1]];
      resL[[n]] = spL[[n]] + betaL (sv[[n]] - phiInf);
      If[!needJ, Return[{resL, Null, apL, spL, kAL, lamL, betaL}]];
      jacL = d2 + DiagonalMatrix[-d2uFn[sv]] + (4.0 apL) d1;
      dQ = (2.0 spL) d1;
      dAp = -kapVal (ci . dQ);
      dK = -dAp[[n]];
      dBeta = (-2.0 + 4.0 kAL / sqB) dK;
      jacL = jacL + (4.0 spL) dAp;
      jacL[[1]] = u1;
      jacL[[n]] = d1[[n]] + betaL uN + (sv[[n]] - phiInf) dBeta;
      {resL, jacL, apL, spL, kAL, lamL, betaL}
    ];
    Do[
      {res, jac, ap, sp1, kAds, lam5, betaExt} = evalRJ[s, True];
      maxr = Max[Abs[res]];
      If[maxr < 10.0^-12, Break[]];
      ds = LinearSolve[jac, -res];
      step = 1.0;
      Do[
        cand = s + step ds; cand[[1]] = 0.0;
        If[Max[Abs[evalRJ[cand, False][[1]]]] < maxr || step < 10.0^-3, s = cand; Break[]];
        step *= 0.5,
        {10}
      ],
      {it, 1, 35}
    ];
    {res, jac, ap, sp1, kAds, lam5, betaExt} = evalRJ[s, False];
    aVec = ci . ap;
    ham = ap^2 - 0.5 kapVal (0.5 sp1^2 - (uFn[s] - uInf + lam5));
    hamRelK2 = Max[Abs[ham]] / Max[kAds^2, 10.0^-30];
    sigGradE = 2.0 (iw . (sp1^2));
    hGradE = 4.0 (iw . (w sp1^2)) / Max[sigGradE, 10.0^-30];
    maxAbsSOverPhiInf = Max[Abs[s]] / phiInf;
    iTotBox = 2.0 (iw . Exp[2.0 aVec]);
    iTotTail = Exp[2.0 aVec[[n]]] / kAds;
    iTot = iTotBox + iTotTail;
    <|"w" -> w, "dw" -> opsL["dw"], "s" -> s, "sp" -> sp1, "aVec" -> aVec, "ap" -> ap,
      "kAds" -> kAds, "lam5" -> lam5, "odeResid" -> Max[Abs[res]], "hamRelK2" -> hamRelK2,
      "sigGradE" -> sigGradE, "hGradE" -> hGradE, "maxAbsSOverPhiInf" -> maxAbsSOverPhiInf,
      "iTotBox" -> iTotBox, "iTotTail" -> iTotTail, "iTot" -> iTot|>
  ];

  (* --------------------------------------------------------------------------
     Shared Fixed-Lam5 Gauge-Invariant Scalar SL Helper (used by B01 Stage-A, B06, and B09)
     -------------------------------------------------------------------------- *)
  solveGaugeScalarSL[wL_, dwL_, aL_, apL_, rL_, kap5L_, coreCut_: 8.0, zeroModeCut_: 12.0] := Module[
    {wF, aF, rF, nFL, mInt, aI, aLeft, aRight, rI, rLeft, rRight, diagS, offS, sMat,
     esys, ord, evals, vecs, wInt, parList, evenIdx, oddIdx,
     evenM2, oddM2, evenCoreFrac, oddCoreFrac, apF, apI, apLeft, apRight,
     zeroModeOpRes, coreIdx},
    wF = Join[-Reverse[Rest[wL]], wL];
    aF = Join[Reverse[Rest[aL]], aL];
    rF = Join[Reverse[Rest[rL]], rL];
    nFL = Length[wF];
    mInt = nFL - 2;
    wInt = wF[[2 ;; nFL - 1]];
    aI = aF[[2 ;; nFL - 1]]; aLeft = aF[[1 ;; nFL - 2]]; aRight = aF[[3 ;; nFL]];
    rI = rF[[2 ;; nFL - 1]]; rLeft = rF[[1 ;; nFL - 2]]; rRight = rF[[3 ;; nFL]];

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
    coreIdx = Flatten[Position[wInt, x_ /; Abs[x] <= coreCut, {1}]];
    evenCoreFrac = Total[(vecs[[evenIdx, coreIdx]])^2];
    oddCoreFrac = Total[(vecs[[oddIdx, coreIdx]])^2];

    apF = Join[-Reverse[Rest[apL]], apL];
    apI = apF[[2 ;; nFL - 1]]; apLeft = apF[[1 ;; nFL - 2]]; apRight = apF[[3 ;; nFL]];
    Module[{lvOverW, midIdx},
      lvOverW = Exp[2.0 aI] (
        (Exp[aI - aLeft] (rI / rLeft) (apI - apLeft) + Exp[aI - aRight] (rI / rRight) (apI - apRight)) / dwL^2 +
        2.0 kap5L rI^2 apI
      );
      midIdx = Flatten[Position[wInt, x_ /; Abs[x] <= zeroModeCut, {1}]];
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
      "maxAbsSOverSb" -> Max[Abs[s]] / cwSb,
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

  (* Unified Z4(s) = (1 - s^2/sb^2)^z4Power; primary unified master action uses z4Power = 2. *)
  solvePhotonDiracBg[solBg_Association, nDirac_Integer: 641, nKkKeep_Integer: 40, wCutEnv_: 8.0, z4Power_Integer: 2] := Module[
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
    (* Unclipped smooth polynomial (1 - s^2/sb^2)^2 for the unified z4Power = 2 master action;
       clipping is restricted solely to the legacy linear-Z4 (z4Power = 1) Probe 43/44 cross-check. *)
    z4H = If[z4Power == 2,
      (1.0 - (sH/cwSb)^2)^2,
      Clip[1.0 - (sH/cwSb)^2, {0.0, Infinity}]^z4Power
    ];
    wWeightH = z4H fH^(-1.0/3.0);
    iGamBox = 2.0 (intW . wWeightH);
    iGamTail = 2.0 wWeightH[[-1]] / Max[z4Power betaExt, 10.0^-12];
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
      "z4Power" -> z4Power,
      "iGamBox" -> iGamBox, "iGamTail" -> iGamTail, "iGamTot" -> iGamTot,
      "g4OverG5" -> 1.0/Sqrt[iGamTot], "mGam0SqRaw" -> evalsRaw[[1]], "mGam1" -> Sqrt[Max[evalsRaw[[2]], 0.0]],
      "cPhWarped" -> cPhW, "cF1Warped" -> cF1W,
      "mD0" -> sv[[-1]], "mD1" -> sv[[-2]], "meanWL" -> meanWL, "meanWR" -> meanWR, "stdWL" -> stdWL,
      "qLOverG4" -> qLOverG4, "qROverG4" -> qROverG4, "qLBoxOverG4" -> qLBoxOverG4,
      "cL" -> cL, "cR" -> cR, "evalsKeep" -> Take[evals, nKeep],
      "diracWL" -> wL, "diracWR" -> wR, "diracRhoL" -> rhoL, "diracRhoR" -> rhoR, "diracDw" -> dwF
    |>
  ];

  (* --------------------------------------------------------------------------
     B01: Live Self-Consistent Warped Arch2 H=8 CW Slab Solve (Unified Z4 = u^2)
     -------------------------------------------------------------------------- *)
  solveArch2H8[z4Power_Integer: 2] := Module[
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

    specFlat = solvePhotonDiracBg[flat, 321, 10, arch2HTarget, z4Power];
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
          Module[{pvP = {lk, la, le}, pvM = {lk, la, le}, rM},
            sj = 10.0^-5 Max[Abs[pvP[[j]]], 10.0^-3];
            pvP[[j]] += sj; pvM[[j]] -= sj;
            rP = archResFn[pvP[[1]], pvP[[2]], pvP[[3]], sCur][[1]];
            rM = archResFn[pvM[[1]], pvM[[2]], pvM[[3]], sCur][[1]];
            (rP - rM) / (2.0 sj)
          ],
          {j, 1, 3}
        ]];
        dx = LinearSolve[j3, -rVec];
        damp = Min[1.0, 0.75 / Max[Max[Abs[dx]], 10.0^-12]];
        lk += damp dx[[1]]; la += damp dx[[2]]; le += damp dx[[3]];
        {rVec, solW} = archResFn[lk, la, le, sCur],
        {25}
      ];
      archMatchMaxRes = Max[Abs[rVec]];
      specW = solvePhotonDiracBg[solW, 641, 40, arch2HTarget, z4Power];
      outerDelta = Abs[specW["cPhWarped"] - cPhCur] + Abs[specW["cF1Warped"] - cF1Cur];
      cPhCur = specW["cPhWarped"];
      cF1Cur = specW["cF1Warped"];
      If[outerIt >= 2 && outerDelta < 10.0^-8 && archMatchMaxRes < 10.0^-11, Break[]],
      {outerIt, 1, 8}
    ];

    sol201 = solveCovBvp4th[Exp[lk], Exp[la], Exp[le], ops201, solW["s"], arch2HTarget];
    m5OverLam = (cPhi / (3.0 solW["kap5"]))^(1.0/3.0);

    <|
      "slab" -> <|
        "z4Power" -> z4Power,
        "hTarget" -> arch2HTarget, "nHalf" -> 401, "cPhiFlat" -> cPhi,
        "arch2ActionNormFactorCPhi" -> cPhi,
        "m5CubedOverLam3Arch2" -> cPhi / (3.0 solW["kap5"]),
        "m5CubedOverLam3Canon" -> 1.0 / (3.0 solW["kap5"]),
        "kap5" -> solW["kap5"], "alphaInd" -> solW["alphaInd"], "eps" -> solW["eps"],
        "kAds" -> solW["kAds"], "lam5" -> solW["lam5"], "iTotBox" -> solW["iTotBox"], "iTot" -> solW["iTot"],
        "iBulk" -> solW["iBulk"], "iSlabJ" -> solW["iFJRaw"]/iFFlat, "fBulk" -> solW["fBulk"],
        "m5OverLamSlab" -> m5OverLam, "lamSlabOverM5" -> 1.0/m5OverLam,
        "cPhWarped" -> cPhCur, "cF1Warped" -> cF1Cur,
        "odeResid" -> solW["odeResid"], "archMatchMaxRes" -> archMatchMaxRes,
        "outerSpectralDelta" -> outerDelta,
        "maxAbsSOverSb" -> solW["maxAbsSOverSb"],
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

  (* Live Stage-A equal-DOF J_{7/2} minimal-EH warped thick-brane slab (direct physical bridge from A13).
     Solved directly in physical units (Lambda_slab = 1) with the common 5D 1-loop factor (4 pi)^{-5/2}
     included consistently across BOTH gravity and scalar sectors:
       - Canonical scalar kinetic term -(1/2) (d sig / dw_phys)^2
       - Physical 1-loop CW potential V_phys(sig) = (N_slab / (4 pi)^{5/2}) V_red(sig) with N_slab = 1
       - Physical slab-interior tension eps_phys = eps_red / (4 pi)^{5/2} balancing AdS_5 bulk curvature
       - Physical 5D Planck stiffness M5_phys^3 = N_bulk (Lambda_B / Lambda_slab)^3 (J_{5/2}(x0) / (4 pi)^{5/2})
         with literal N_bulk = 35 bulk multiplets at finerBulkRatio = Lambda_B / Lambda_slab = 20 (matching B03),
         yielding kap5_phys = 1 / (3 M5_phys^3) directly with zero unnormalized loop-factor omission. *)
  evalStageAMinimalSlab[] := Module[
    {
      x0A = 0.25, yBA = 2.0, yFA = 1.0, xbA = 0.4, sbA = Sqrt[0.4],
      loopPref5D, scaleWPhys, lDomPhysA, nSlabA = 1.0, nBulkA = 35.0,
      epsRedA = 2.5*10^-3, epsPhysA, m5PhysTot, kap5PhysA,
      opsA201, opsA401,
      j72A, j52A, j32A, v1A, dv1A, d2v1A, c4A, c2A,
      uPhysA, duPhysA, d2uPhysA, seed201, seed401, solA201, solA401, slA201, slA401
    },
    loopPref5D = (4.0 N[Pi])^(-2.5);
    scaleWPhys = (4.0 N[Pi])^(1.25);
    lDomPhysA = 10.0 scaleWPhys;
    epsPhysA = epsRedA loopPref5D;
    opsA201 = buildGridOps[201, lDomPhysA];
    opsA401 = buildGridOps[401, lDomPhysA];
    j72A[a_] := Sqrt[N[Pi]] Exp[-2.0 Sqrt[a]] (0.75 + 1.5 Sqrt[a] + a);
    j52A[a_] := Sqrt[N[Pi]] Exp[-2.0 Sqrt[a]] (0.5 + Sqrt[a]);
    j32A[a_] := Sqrt[N[Pi]] Exp[-2.0 Sqrt[a]];
    v1A[u_] := -2.0 (j72A[x0A + yBA^2 u] - j72A[x0A]) + 2.0 (j72A[x0A + yFA^2 u] - j72A[x0A]);
    dv1A[u_] := 2.0 yBA^2 j52A[x0A + yBA^2 u] - 2.0 yFA^2 j52A[x0A + yFA^2 u];
    d2v1A[u_] := -2.0 yBA^4 j32A[x0A + yBA^2 u] + 2.0 yFA^4 j32A[x0A + yFA^2 u];
    c4A = (v1A[xbA] - xbA dv1A[xbA]) / xbA^2;
    c2A = (xbA dv1A[xbA] - 2.0 v1A[xbA]) / xbA;

    uPhysA[s_] := Module[{u = s^2}, nSlabA loopPref5D (v1A[u] + c2A u + c4A u^2) + epsPhysA (1.0 - u/xbA)^2];
    duPhysA[s_] := Module[{u = s^2}, 2.0 s (nSlabA loopPref5D (dv1A[u] + c2A + 2.0 c4A u) - (2.0 epsPhysA/xbA) (1.0 - u/xbA))];
    d2uPhysA[s_] := Module[{u = s^2, duV, d2uV},
      duV = nSlabA loopPref5D (dv1A[u] + c2A + 2.0 c4A u) - (2.0 epsPhysA/xbA) (1.0 - u/xbA);
      d2uV = nSlabA loopPref5D (d2v1A[u] + 2.0 c4A) + 2.0 epsPhysA/xbA^2;
      2.0 duV + 4.0 u d2uV
    ];

    m5PhysTot = nBulkA (finerBulkRatio^3) resA["stageAM5Physx025"];
    kap5PhysA = 1.0 / (3.0 m5PhysTot);
    seed201 = sbA 0.5 (Tanh[0.8 (opsA201["w"]/scaleWPhys - 2.0)] + Tanh[0.8 (opsA201["w"]/scaleWPhys + 2.0)]);
    seed401 = sbA 0.5 (Tanh[0.8 (opsA401["w"]/scaleWPhys - 2.0)] + Tanh[0.8 (opsA401["w"]/scaleWPhys + 2.0)]);
    solA201 = solveGenericCanonicalBvp[kap5PhysA, sbA, uPhysA, duPhysA, d2uPhysA, opsA201, seed201];
    solA401 = solveGenericCanonicalBvp[kap5PhysA, sbA, uPhysA, duPhysA, d2uPhysA, opsA401, seed401];
    slA201 = solveGaugeScalarSL[solA201["w"], solA201["dw"], solA201["aVec"], solA201["ap"], solA201["sp"], kap5PhysA, 4.0 scaleWPhys, 6.0 scaleWPhys];
    slA401 = solveGaugeScalarSL[solA401["w"], solA401["dw"], solA401["aVec"], solA401["ap"], solA401["sp"], kap5PhysA, 4.0 scaleWPhys, 6.0 scaleWPhys];

    <|
      "x0" -> x0A, "yB" -> yBA, "yF" -> yFA, "xb" -> xbA,
      "loopPref5D" -> loopPref5D, "lDomPhys" -> lDomPhysA,
      "nSlab" -> nSlabA, "nBulk" -> nBulkA, "finerBulkRatio" -> finerBulkRatio,
      "epsLiftRed" -> epsRedA, "epsLiftPhys" -> epsPhysA,
      "m5PhysCubed" -> m5PhysTot, "kap5Phys" -> kap5PhysA,
      "c4Red" -> c4A, "c4MatchErrVsA13" -> Abs[c4A - resA["stageAC4x025"]],
      "hGradEPhys" -> solA401["hGradE"], "hGradERed" -> solA401["hGradE"] / scaleWPhys,
      "hGradEPhysN201" -> solA201["hGradE"], "kAdsPhysN201" -> solA201["kAds"],
      "kAdsPhys" -> solA401["kAds"], "lam5Phys" -> solA401["lam5"],
      "iTotPhys" -> solA401["iTot"], "odeResid" -> solA401["odeResid"],
      "maxAbsSOverSb" -> solA401["maxAbsSOverPhiInf"],
      "hamRelK2N401" -> solA401["hamRelK2"], "hamRelK2N201" -> solA201["hamRelK2"],
      "hamReduction201To401" -> solA201["hamRelK2"] / Max[solA401["hamRelK2"], 10.0^-30],
      "scalarMinM2PhysN401" -> slA401["minM2All"], "scalarMinM2PhysN201" -> slA201["minM2All"],
      "scalarMinPhiPrime" -> slA401["minPhi0Prime"],
      "scalarZeroModeResRatio201To401" -> slA201["zeroModeOpRes"] / Max[slA401["zeroModeOpRes"], 10.0^-30]
    |>
  ];

  (* Primary unified phenomenological Arch2 H=8 solve (Z4 = u^2) + direct physical Stage-A J_{7/2} minimal-EH slab *)
  archRes = solveArch2H8[2];
  slabOut = archRes["slab"];
  slabArr = archRes["solW"];
  slabArr201 = archRes["sol201"];
  ops401Saved = archRes["ops401"];
  ops201Saved = archRes["ops201"];
  phOut = archRes["specW"];
  stageASlabOut = evalStageAMinimalSlab[];

  b01Ok = (
    slabOut["odeResid"] < 10.0^-11
    && slabOut["archMatchMaxRes"] < 10.0^-10
    && slabOut["outerSpectralDelta"] < 10.0^-8
    && slabOut["maxAbsSOverSb"] <= 1.0 + 10.0^-12
    && slabOut["hamRelK2N401"] < 10.0^-3
    && slabOut["hamReduction201To401"] > 15.0
    && Abs[slabOut["fBulk"] - (1.0 - arch2FLoc)] < 10.0^-11
    && 0.15 < slabOut["lamSlabOverM5"] < 0.25
    && stageASlabOut["c4MatchErrVsA13"] < 10.0^-12
    && stageASlabOut["odeResid"] < 10.0^-11
    && stageASlabOut["maxAbsSOverSb"] <= 1.0 + 10.0^-12
    && stageASlabOut["hamRelK2N401"] < 10.0^-3
    && stageASlabOut["hamReduction201To401"] > 15.0
    && stageASlabOut["kAdsPhys"] > 0.0
    && stageASlabOut["iTotPhys"] > 0.0
    && stageASlabOut["scalarMinPhiPrime"] > 0.0
    && stageASlabOut["scalarMinM2PhysN401"] > 0.0
    && stageASlabOut["scalarMinM2PhysN201"] > 0.0
    && stageASlabOut["scalarZeroModeResRatio201To401"] > 3.5
  );
  Global`umRecordNumeric[
    "B01", "SuiteB",
    "Warped Arch2 H=8 phenomenological slab (Z4=u^2) + physical Stage-A J_{7/2} minimal-EH warped slab & SL stability",
    b01Ok,
    "Arch2 Lam/M5=" <> Global`umFmtReal[slabOut["lamSlabOverM5"], 6] <>
    " (cPhi=" <> Global`umFmtReal[slabOut["cPhiFlat"], 4] <> ", |s|/sb<=" <> Global`umFmtReal[slabOut["maxAbsSOverSb"], 6] <> ")" <>
    "; StageA_phys H=" <> Global`umFmtReal[stageASlabOut["hGradEPhys"], 4] <>
    ", ham401=" <> Global`umFmtReal[stageASlabOut["hamRelK2N401"], 2] <>
    " (" <> Global`umFmtReal[stageASlabOut["hamReduction201To401"], 1] <> "x), m_phys^2=" <>
    Global`umFmtReal[stageASlabOut["scalarMinM2PhysN401"], 3],
    "Arch2 uses phenomenological hard-cutoff CW + F(s) + Z4=u^2 with overall action normalization M5^3/Lam^3=cPhi/(3 kap5); StageA_phys uses canonical 1/(3 kap5) with (4pi)^{-5/2} consistently (N_slab=1, N_bulk=35 at 20x)"
  ];

  (* --------------------------------------------------------------------------
     B02: Warped Photon (Unified Z4=u^2), Quartic Convergence, Infinite-Exterior
          x^nu K_nu(x) Bessel DtN Test, & Dirac Grid Refinement (stdWL diagnostic only)
     -------------------------------------------------------------------------- *)
  mrDiagH8 = phOut["mD0"] phOut["stdWL"];
  mrRatioBench = mrDiagH8 / electronMrBench;
  mD0GevEst = phOut["mD0"] arch2LamGev;
  chargeUnivDiff = Abs[phOut["qLOverG4"] - phOut["qROverG4"]];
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

  (* Quartic photon zero-mode integral I4 = int Z4 F e^{-4A} dw on infinite zero-field Arch2 tail *)
  Module[{sH = slabArr["s"], aH = slabArr["aVec"], fH = slabArr["fVec"], iw = slabArr["intW"],
          z4H, i4Box, tailExp, i4Tail},
    z4H = (1.0 - (sH/cwSb)^2)^2;
    i4Box = 2.0 (iw . (z4H fH Exp[-4.0 aH]));
    tailExp = 2.0 slabArr["betaExt"] - 4.0 slabArr["kAds"];
    i4Tail = 2.0 z4H[[-1]] fH[[-1]] Exp[-4.0 aH[[-1]]] / Max[tailExp, 10.0^-12];
    quarticConvOut = <|
      "i2Box" -> phOut["iGamBox"], "i2Tot" -> phOut["iGamTot"],
      "i4Box" -> i4Box, "i4TailEst" -> i4Tail, "i4Tot" -> i4Box + i4Tail,
      "tailExponent2BetaMinus4k" -> tailExp
    |>;
  ];

  (* Live infinite-exterior x^nu K_nu(x) Bessel DtN photon response (varying L = 14, 16, 20):
     Even though the infinite warped tail has continuous spectrum down to m^2 = 0^+ (so mGam1 = 0.3669 is
     a finite-box level / resonance, not a strict positive mass gap), nu = 1 + beta/k ~ 4180.7 suppresses
     continuum leakage onto brane sources as O(q^{2 nu}), preserving cutoff-independent 4D 1/q^2 Coulomb force. *)
  Module[{kAdsD = slabArr["kAds"], betaD = slabArr["betaExt"], alphaD = slabArr["alphaInd"],
          nuD, knuRatioDebye, maxDebyeErr, interpSD, interpAD,
          wLD = phOut["diracWL"], wRD = phOut["diracWR"],
          rLD = phOut["diracRhoL"] phOut["diracDw"], rRD = phOut["diracRhoR"] phOut["diracDw"],
          solveDtnAt, qList = {10.0^-4, 10.0^-2, 0.05, 0.1, 0.3, 1.0},
          dtn14, dtn16, dtn20, neum20, dir20, i2Inf = phOut["iGamTot"],
          relDiff16vs20, relDiff14vs20, relDiffDtnVsNeum20, relDiffDtnVsDir20, kIrDtn20},
    nuD = 1.0 + betaD / kAdsD;
    (* Zero-cancellation 5-order Riccati-Debye expansion for K_{nu-1}(x) / K_nu(x) *)
    knuRatioDebye[nuV_, xV_] := Module[{sq, t, t2, c1, c2, c3, c4, c5},
      sq = Sqrt[1.0 + (xV / nuV)^2];
      t = 1.0 / sq;
      t2 = t^2;
      c1 = 0.5;
      c2 = t (5.0 t2 - 1.0) / (8.0 nuV);
      c3 = t2 (15.0 t2^2 - 12.0 t2 + 1.0) / (8.0 nuV^2);
      c4 = (t t2) (1105.0 t2^3 - 1547.0 t2^2 + 531.0 t2 - 25.0) / (128.0 nuV^3);
      c5 = (t2^2) (1695.0 t2^4 - 3390.0 t2^3 + 2124.0 t2^2 - 426.0 t2 + 13.0) / (32.0 nuV^4);
      xV / (nuV (sq + 1.0)) + (xV t2 / nuV^2) (c1 + c2 + c3 + c4 + c5)
    ];
    (* Verify Debye formula directly against 50-digit Wolfram BesselK across the full production x range (up to x ~ 4113.1 at L=20, q=1) *)
    Module[{xMaxProd = 1.0 Exp[-slabArr["aVec"][[-1]]] / kAdsD},
      maxDebyeErr = Max[Table[
        Module[{nuExact = SetPrecision[nuD, 50], xExact = SetPrecision[xT, 50], refR, gotR},
          refR = N[BesselK[nuExact - 1, xExact] / BesselK[nuExact, xExact], 20];
          gotR = knuRatioDebye[nuD, xT];
          Abs[gotR - refR] / Max[Abs[refR], 10.0^-30]
        ],
        {xT, {10.0^-6, 10.0^-2, 1.0, 100.0, xMaxProd, 5000.0}}
      ]];
    ];

    interpSD = Interpolation[Transpose[{slabArr["w"], slabArr["s"]}], InterpolationOrder -> 3];
    interpAD = Interpolation[Transpose[{slabArr["w"], slabArr["aVec"]}], InterpolationOrder -> 3];

    solveDtnAt[lBox_, qVal_, bcMode_String] := Module[
      {nH = Round[20 lBox], xG, dxG, nG, sG, aG, zG, wG, pG,
       xH, sH2, aH2, zH2, wH2, pMid, wts, diag, off, xL, gamR, spMat,
       depositFn, rhoLVec, rhoRVec, rhoNeuVec, solL, solNeu},
      xG = N[Subdivide[-lBox, lBox, 2 nH]];
      dxG = (2.0 lBox) / (2 nH);
      nG = Length[xG];
      sG = interpSD /@ Abs[xG];
      aG = interpAD /@ Abs[xG];
      zG = (1.0 - (sG/cwSb)^2)^2;
      wG = zG (1.0 + alphaD zG)^(-1.0/3.0);
      pG = wG Exp[2.0 aG];
      xH = 0.5 (Most[xG] + Rest[xG]);
      sH2 = interpSD /@ Abs[xH];
      aH2 = interpAD /@ Abs[xH];
      zH2 = (1.0 - (sH2/cwSb)^2)^2;
      wH2 = zH2 (1.0 + alphaD zH2)^(-1.0/3.0);
      pMid = wH2 Exp[2.0 aH2];

      wts = ConstantArray[dxG, nG];
      wts[[1]] = 0.5 dxG; wts[[-1]] = 0.5 dxG;
      diag = ConstantArray[0.0, nG];
      diag[[1 ;; nG - 1]] += pMid / dxG;
      diag[[2 ;; nG]] += pMid / dxG;
      diag += (qVal^2) wG wts;
      off = -pMid / dxG;
      Which[
        bcMode === "dtn",
        xL = qVal Exp[-aG[[-1]]] / kAdsD;
        gamR = kAdsD xL knuRatioDebye[nuD, xL];
        diag[[1]] += pG[[1]] gamR;
        diag[[-1]] += pG[[-1]] gamR,
        bcMode === "dirichlet",
        diag[[1]] += 10.0^30;
        diag[[-1]] += 10.0^30
      ];
      spMat = SparseArray[{Band[{1, 1}] -> diag, Band[{1, 2}] -> off, Band[{2, 1}] -> off}, {nG, nG}];
      depositFn[wf_, rf_] := Module[{rhs = ConstantArray[0.0, nG], iK, idx, frac},
        Do[
          If[Abs[wf[[iK]]] <= lBox,
            idx = Clip[Floor[(wf[[iK]] - xG[[1]]) / dxG] + 1, {1, nG - 1}];
            frac = (wf[[iK]] - xG[[idx]]) / dxG;
            rhs[[idx]] += rf[[iK]] (1.0 - frac);
            rhs[[idx + 1]] += rf[[iK]] frac;
          ],
          {iK, 1, Length[wf]}
        ];
        rhs
      ];
      rhoLVec = depositFn[wLD, rLD];
      rhoRVec = depositFn[wRD, rRD];
      rhoNeuVec = rhoLVec - rhoRVec;
      solL = LinearSolve[spMat, rhoLVec];
      solNeu = LinearSolve[spMat, rhoNeuVec];
      {rhoLVec . solL, rhoNeuVec . solNeu}
    ];

    dtn14 = Map[solveDtnAt[14.0, #, "dtn"] &, qList];
    dtn16 = Map[solveDtnAt[16.0, #, "dtn"] &, qList];
    dtn20 = Map[solveDtnAt[20.0, #, "dtn"] &, qList];
    neum20 = Map[solveDtnAt[20.0, #, "neumann"] &, qList];
    dir20 = Map[solveDtnAt[20.0, #, "dirichlet"] &, qList];

    Module[{relMaxElem, band14, band16, band20, bandN20, bandD20},
      relMaxElem[aL_, bL_] := Max[MapThread[Abs[#1 - #2] / Max[Abs[#2], 10.0^-30] &, {Flatten[aL], Flatten[bL]}]];
      (* Physical well-conditioned band q in {0.01, 0.05, 0.1, 0.3, 1.0}; q = 1e-4 tests IR 1/(I2 q^2) pole *)
      band14 = Rest[dtn14]; band16 = Rest[dtn16]; band20 = Rest[dtn20]; bandN20 = Rest[neum20]; bandD20 = Rest[dir20];
      relDiff16vs20 = relMaxElem[band16, band20];
      relDiff14vs20 = relMaxElem[band14, band20];
      relDiffDtnVsNeum20 = relMaxElem[band20, bandN20];
      relDiffDtnVsDir20 = relMaxElem[band20, bandD20];
      kIrDtn20 = (qList[[1]]^2) dtn20[[1, 1]] i2Inf;
      dtnOut = <|
        "nuExterior" -> nuD,
        "xMaxProdL20Q1" -> 1.0 Exp[-slabArr["aVec"][[-1]]] / kAdsD,
        "maxDebyeRelErrVsBesselK50" -> maxDebyeErr,
        "qGrid" -> qList,
        "kIrAtQ1eMinus4" -> kIrDtn20,
        "relDiffL16VsL20AtQ1eMinus4" -> relMaxElem[dtn16[[1]], dtn20[[1]]],
        "gLLAtQ0p1L20Dtn" -> dtn20[[4, 1]],
        "gNeuAtQ0p1L20Dtn" -> dtn20[[4, 2]],
        "maxRelDiffL14VsL20Dtn" -> relDiff14vs20,
        "maxRelDiffL16VsL20Dtn" -> relDiff16vs20,
        "maxRelDiffDtnVsNeumL20" -> relDiffDtnVsNeum20,
        "maxRelDiffDtnVsDirL20" -> relDiffDtnVsDir20
      |>;
    ];
  ];

  (* Dirac staggered-grid convergence check (n = 640, 1280, 2560) via exact bidiagonal inverse iteration *)
  Module[{evalDiracMassN, m640, m1280, m2560},
    evalDiracMassN[nInt_Integer] := Module[
      {wH = slabArr["w"], sH = slabArr["s"], aH = slabArr["aVec"],
       wF, dwF, wMid, iS, iA, sMid, aF, aMid, fMid, emF, emMid, mEff,
       dVec, bVec, bSp, btSp, lfU, lfL, uV, vV, sigM, resU, resV},
      wF = N[Subdivide[-cwLBase, cwLBase, nInt]];
      dwF = (2.0 cwLBase) / nInt;
      wMid = 0.5 (Most[wF] + Rest[wF]);
      iS = Interpolation[Transpose[{wH, sH}], InterpolationOrder -> 1];
      iA = Interpolation[Transpose[{wH, aH}], InterpolationOrder -> 1];
      sMid = Sign[wMid] (iS /@ Abs[wMid]);
      aF = iA /@ Abs[wF];
      aMid = iA /@ Abs[wMid];
      fMid = fCovVec[sMid, slabArr["alphaInd"]];
      emF = Exp[0.5 aF]; emMid = Exp[0.5 aMid];
      mEff = cwDiracMb (1.0 - 2.0 (sMid/cwSb)^2) fMid^(-1.0/3.0);
      dVec = emMid (-1.0/dwF + 0.5 mEff) Most[emF];
      bVec = Most[emMid] (1.0/dwF + 0.5 Most[mEff]) emF[[2 ;; -2]];
      bSp = SparseArray[{Band[{1, 1}] -> dVec, Band[{1, 2}] -> bVec}, {nInt, nInt}];
      btSp = Transpose[bSp];
      lfU = LinearSolve[bSp]; lfL = LinearSolve[btSp];
      uV = ConstantArray[1.0 / Sqrt[N[nInt]], nInt];
      Do[
        vV = lfU[uV]; vV = vV / Norm[vV];
        uV = lfL[vV]; uV = uV / Norm[uV],
        {8}
      ];
      sigM = 1.0 / Norm[lfU[uV]];
      resU = Norm[bSp . vV - sigM uV];
      resV = Norm[btSp . uV - sigM vV];
      <|"nIntervals" -> nInt, "mD0" -> sigM, "maxSvdResid" -> Max[resU, resV]|>
    ];
    m640 = evalDiracMassN[640];
    m1280 = evalDiracMassN[1280];
    m2560 = evalDiracMassN[2560];
    diracConvOut = <|
      "n640" -> m640, "n1280" -> m1280, "n2560" -> m2560,
      "relShift640To1280" -> Abs[m1280["mD0"] - m640["mD0"]] / m1280["mD0"],
      "relShift1280To2560" -> Abs[m2560["mD0"] - m1280["mD0"]] / m2560["mD0"],
      "convRatioStepHalf" -> Abs[m1280["mD0"] - m640["mD0"]] / Max[Abs[m2560["mD0"] - m1280["mD0"]], 10.0^-30]
    |>;
  ];

  (* Consistent with E03: stdWL is reported strictly as an ungated w-localization diagnostic.
     mGam1 = 0.3669 is reported as a finite-box level / brane resonance (no strict positive gap on infinite tail). *)
  b02Ok = (
    Abs[phOut["mGam0SqRaw"]] < 10.0^-11
    && phOut["mGam1"] > 0.25
    && Abs[phOut["qLOverG4"] - 1.0] < 10.0^-6
    && Abs[phOut["qROverG4"] - 1.0] < 10.0^-6
    && chargeUnivDiff < 10.0^-11
    && Abs[phOut["qLBoxOverG4"] - 1.0] < 10.0^-6
    && quarticConvOut["tailExponent2BetaMinus4k"] > 2.0
    && quarticConvOut["i4TailEst"] < 10.0^-12
    && dtnOut["maxDebyeRelErrVsBesselK50"] < 10.0^-14
    && Abs[dtnOut["kIrAtQ1eMinus4"] - 1.0] < 10.0^-5
    && dtnOut["maxRelDiffL14VsL20Dtn"] < 10.0^-9
    && dtnOut["maxRelDiffL16VsL20Dtn"] < 10.0^-10
    && dtnOut["maxRelDiffDtnVsNeumL20"] < 10.0^-14
    && dtnOut["maxRelDiffDtnVsDirL20"] < 10.0^-9
    && 0.0 < phOut["mD0"] < 10.0^-5
    && diracConvOut["n640"]["maxSvdResid"] < 10.0^-12
    && diracConvOut["n1280"]["maxSvdResid"] < 10.0^-12
    && diracConvOut["n2560"]["maxSvdResid"] < 10.0^-12
    && Abs[diracConvOut["n640"]["mD0"] - phOut["mD0"]] / phOut["mD0"] < 10.0^-6
    && diracConvOut["relShift1280To2560"] < 0.01
    && diracConvOut["convRatioStepHalf"] > 3.0
    && Abs[effPowSingle - 2.0] < 0.01
    && effPowStaple > 12.0
    && stapleZeroCancel < 10.0^-11
  );
  Global`umRecordNumeric[
    "B02", "SuiteB",
    "Warped H=8 unified-Z4 photon zero mode (I4 conv + infinite-exterior Bessel DtN), Dirac grid conv, & R=30..50 slopes",
    b02Ok,
    "mGam1_box=" <> Global`umFmtReal[phOut["mGam1"], 4] <>
    ", I4=" <> Global`umFmtReal[quarticConvOut["i4Box"], 5] <>
    ", DtN_L16v20=" <> Global`umFmtReal[dtnOut["maxRelDiffL16VsL20Dtn"], 2] <>
    ", DtNvNeum=" <> Global`umFmtReal[dtnOut["maxRelDiffDtnVsNeumL20"], 2] <>
    ", mD0(640->2560)=" <> Global`umFmtReal[diracConvOut["n640"]["mD0"], 4] <> "->" <> Global`umFmtReal[diracConvOut["n2560"]["mD0"], 4],
    "Infinite warped tail has no strict mass gap (mGam1 is a finite-box excitation level); on the asymptotic exponential continuation, exact x^nu K_nu(x) DtN (nu~4181, Debye checked to x=5000) numerically verifies cutoff-independent 4D Coulomb response across L=14..20 and Neumann/Dirichlet BCs; stdWL diagnostic only (E03)"
  ];

  (* --------------------------------------------------------------------------
     B03: 5D Bulk Induced Gravity (r0=0) Complex Cauchy Contours & UV Zeros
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
      glX, glW, glU, pref, i70, kDiracFn, kDiracPrimeFn, kScalFn, kMultFn, cauchyWind,
      nzD256, minD256, nzD512, nzS256, minS256, nzS512, nzM256, minM256, nzM512,
      zZeroD, qZeroD, zOffAxisD, zOffAxisAbs, kScalZ100, kMultZ10,
      realScanMinBeforeZ0, lipBoundF1, lipBoundF2, fAt480, fAt490, fpMaxWin,
      fHighPrec480, fHighPrec490, peanoErr480, peanoErr490, peanoLower480, peanoUpper490,
      quadDiff48vs96, analyticUniqOk, firstRealZeroCertified,
      i120, i320, i520, m53D1, m53S1, m53M1, m5CubedTgt, nBDSame, nBDFiner, nBMFiner, zSym
    },
    {glX, glW} = glNodesWeights[48];
    glU = glX (1.0 - glX);
    pref = 2.0 (4.0 N[Pi])^2.5;
    i70 = iHalfComplexVec[7, {bvX0}][[1]];

    kDiracFn[z_] := Module[{a = bvX0 + z glU},
      (glW . (2.0 (iHalfComplexVec[7, a] - i70) + 0.5 z iHalfComplexVec[5, a])) / pref
    ];
    kDiracPrimeFn[z_] := Module[{a = bvX0 + z glU},
      (glW . ((0.5 - 2.0 glU) iHalfComplexVec[5, a] - 0.5 z glU iHalfComplexVec[3, a])) / pref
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

    {i320, i520} = Take[iHalfRealVec[bvX0], 2];
    i120 = Sqrt[N[Pi] / bvX0] Erfc[Sqrt[bvX0]];
    m53D1 = (1.0/3.0) i520 / (4.0 N[Pi])^2.5;
    m53S1 = (1.0/6.0) i520 / (4.0 N[Pi])^2.5;
    m53M1 = m53D1 + 4.0 m53S1;

    (* Continuum-certified uniqueness + rigorous Peano-remainder midpoint sign enclosure + L1/L2 Lipschitz scan:
       1. Symbolic IBP on u = xi(1-xi) converts K_Dirac(z)/z into int_0^1 (4u - 1/2) I_{5/2}(x0 + z u) dxi / pref.
       2. Exact symbolic identity d/da [a I_{3/2}(a)/I_{5/2}(a)] = e^{-a} (I_{3/2}(a) - I_{5/2}(a)) / I_{5/2}(a)^2 > 0
          implies psi(u) = u I_{3/2}(x0 + z u)/I_{5/2}(x0 + z u) is strictly increasing in u for all z >= 0,
          so d/dz [f(z) / I_{5/2}(x0 + z/8)] < 0 strictly on [0, Infinity) => AT MOST ONE positive real root globally.
       3. Exact symbolic 2nd derivative g''(xi) gives analytical sup bound M2(z) = 8 I_{5/2}(1/2) + 9 z I_{3/2}(1/2) + (1/2) z^2 I_{1/2}(1/2);
          composite midpoint rule on M = 2000 subintervals at 30-digit precision satisfies the exact Peano remainder
          |int_0^1 g(xi) dxi - S_M(g)| <= M2(z) / (24 M^2 pref), rigorously enclosing f(4.80) > 0 > f(4.90). *)
    Module[{xiA, zA, x0A, aA, i12S, i32S, i52S, i72S, ibpIdentOk, monoRatOk, g2DerivOk,
            i52HP, midRuleHP, m2BoundFn, mSub = 2000, glX96, glW96, glU96, kDirac96},
      i12S[a_] := Sqrt[Pi / a] Erfc[Sqrt[a]];
      i32S[a_] := 2 (Exp[-a] - Sqrt[Pi a] Erfc[Sqrt[a]]);
      i52S[a_] := (2/3) (Exp[-a] - a i32S[a]);
      i72S[a_] := (2/5) (Exp[-a] - a i52S[a]);
      ibpIdentOk = (
        Global`umExactZeroQ[
          D[(xiA - 1/2) (i72S[x0A + zA xiA (1 - xiA)] - i72S[x0A]), xiA] -
          ((i72S[x0A + zA xiA (1 - xiA)] - i72S[x0A]) + 2 zA (1/4 - xiA (1 - xiA)) i52S[x0A + zA xiA (1 - xiA)]),
          {x0A > 0, zA > 0, 0 < xiA < 1}
        ]
        && Global`umExactZeroQ[2 (-2 zA (1/4 - xiA (1 - xiA))) + (1/2) zA - zA (4 xiA (1 - xiA) - 1/2)]
      );
      monoRatOk = Global`umExactZeroQ[
        Together[D[aA i32S[aA] / i52S[aA], aA] - Exp[-aA] (i32S[aA] - i52S[aA]) / i52S[aA]^2],
        aA > 0
      ];
      g2DerivOk = Global`umExactZeroQ[
        D[(4 xiA (1 - xiA) - 1/2) i52S[1/2 + zA xiA (1 - xiA)], {xiA, 2}] -
        (
          -8 i52S[1/2 + zA xiA (1 - xiA)]
          - zA (9 - 40 xiA + 40 xiA^2) i32S[1/2 + zA xiA (1 - xiA)]
          + (4 xiA (1 - xiA) - 1/2) zA^2 (1 - 2 xiA)^2 i12S[1/2 + zA xiA (1 - xiA)]
        ),
        {zA > 0, 0 < xiA < 1}
      ];
      analyticUniqOk = ibpIdentOk && monoRatOk && g2DerivOk;

      i52HP[a_] := (2/3) (Exp[-a] - 2 a (Exp[-a] - Sqrt[Pi a] Erfc[Sqrt[a]]));
      midRuleHP[zr_] := Module[{pts = N[(Range[mSub] - 1/2) / mSub, 30], uPts},
        uPts = pts (1 - pts);
        N[Total[(4 uPts - 1/2) i52HP[1/2 + zr uPts]] / (mSub 2 (4 Pi)^(5/2)), 20]
      ];
      m2BoundFn[zr_] := N[(8 i52S[1/2] + 9 zr i32S[1/2] + (1/2) zr^2 i12S[1/2]) / (24 mSub^2 2 (4 Pi)^(5/2)), 20];
      fHighPrec480 = N[midRuleHP[48/10], 16];
      fHighPrec490 = N[midRuleHP[49/10], 16];
      peanoErr480 = N[m2BoundFn[48/10], 16];
      peanoErr490 = N[m2BoundFn[49/10], 16];
      peanoLower480 = fHighPrec480 - peanoErr480;
      peanoUpper490 = fHighPrec490 + peanoErr490;

      {glX96, glW96} = glNodesWeights[96];
      glU96 = glX96 (1.0 - glX96);
      kDirac96[zr_] := Module[{a = bvX0 + zr glU96},
        (glW96 . (2.0 (iHalfComplexVec[7, a] - i70) + 0.5 zr iHalfComplexVec[5, a])) / (pref zr)
      ];
      quadDiff48vs96 = Max[Map[Abs[Re[kDiracFn[#]]/# - Re[kDirac96[#]]] &, {0.5, 1.0, 2.5, 4.80, 4.90}]];
    ];

    lipBoundF1 = ((7.0/60.0) i320) / pref;
    lipBoundF2 = ((3.0/140.0) i120) / pref;

    Module[{kDiracReal, fPrimeReal, kDiracCpx, zGrid1, zGrid2, zGridWin,
            min1, min2, dz1, dz2, dzWin, pos1Ok, pos2Ok, monoWinOk},
      kDiracReal[zr_?NumericQ] := If[zr == 0.0, 0.25 m53D1, Re[kDiracFn[zr]] / zr];
      fPrimeReal[zr_?NumericQ] := (zr Re[kDiracPrimeFn[zr]] - Re[kDiracFn[zr]]) / zr^2;
      zGrid1 = N[Subdivide[0.0, 4.50, 900]];
      dz1 = 4.50 / 900.0;
      zGrid2 = N[Subdivide[4.50, 4.80, 600]];
      dz2 = 0.30 / 600.0;
      min1 = Min[Map[kDiracReal, zGrid1]];
      min2 = Min[Map[kDiracReal, zGrid2]];
      realScanMinBeforeZ0 = Min[min1, min2];
      pos1Ok = (min1 > 0.5 lipBoundF1 dz1 + 10.0 quadDiff48vs96);
      pos2Ok = (min2 > 0.5 lipBoundF1 dz2 + 10.0 quadDiff48vs96);

      zGridWin = N[Subdivide[4.80, 4.90, 200]];
      dzWin = 0.10 / 200.0;
      fpMaxWin = Max[Map[fPrimeReal, zGridWin]];
      fAt480 = kDiracReal[4.80];
      fAt490 = kDiracReal[4.90];
      monoWinOk = (fpMaxWin < -0.5 lipBoundF2 dzWin) && (fAt480 > 0.0) && (fAt490 < 0.0);
      firstRealZeroCertified = (
        analyticUniqOk && quadDiff48vs96 < 10.0^-15
        && peanoLower480 > 0.0 && peanoUpper490 < 0.0
        && pos1Ok && pos2Ok && monoWinOk
      );

      zZeroD = zSym /. FindRoot[kDiracReal[zSym] == 0.0, {zSym, 4.80, 4.90}, AccuracyGoal -> 12, PrecisionGoal -> 12];
      kDiracCpx[zc_?NumericQ] := kDiracFn[zc] / zc;
      zOffAxisD = zSym /. FindRoot[kDiracCpx[zSym] == 0.0, {zSym, 2.4 + 28.9 I, 2.5 + 29.0 I}, AccuracyGoal -> 12, PrecisionGoal -> 12];
      zOffAxisAbs = Abs[zOffAxisD];
    ];
    qZeroD = Sqrt[zZeroD];
    kScalZ100 = Re[kScalFn[100.0]] / 100.0;
    kMultZ10 = Re[kMultFn[10.0]] / 10.0;

    m5CubedTgt = m5OverLam^3;
    nBDSame = m5CubedTgt / m53D1;
    nBDFiner = m5CubedTgt / (m53D1 finerBulkRatio^3);
    nBMFiner = m5CubedTgt / (m53M1 finerBulkRatio^3);

    <|
      "nzD256" -> nzD256, "nzD512" -> nzD512, "minD256" -> minD256,
      "nzS256" -> nzS256, "nzS512" -> nzS512, "minS256" -> minS256,
      "nzM256" -> nzM256, "nzM512" -> nzM512, "minM256" -> minM256,
      "realScanMinBeforeZ0" -> realScanMinBeforeZ0,
      "lipBoundF1" -> lipBoundF1, "lipBoundF2" -> lipBoundF2,
      "fAt480" -> fAt480, "fAt490" -> fAt490, "fpMaxWin480To490" -> fpMaxWin,
      "fHighPrec480" -> fHighPrec480, "fHighPrec490" -> fHighPrec490,
      "peanoErrBound480" -> peanoErr480, "peanoErrBound490" -> peanoErr490,
      "peanoLowerBound480" -> peanoLower480, "peanoUpperBound490" -> peanoUpper490,
      "quadDiff48vs96" -> quadDiff48vs96, "analyticUniquenessProved" -> analyticUniqOk,
      "firstRealZeroCertified" -> firstRealZeroCertified,
      "zZeroDirac" -> zZeroD, "qZeroDirac" -> qZeroD,
      "zOffAxisDiracRe" -> Re[zOffAxisD], "zOffAxisDiracIm" -> Im[zOffAxisD], "zOffAxisDiracAbs" -> zOffAxisAbs,
      "kScalZ100" -> kScalZ100, "kMultZ10" -> kMultZ10,
      "m53D1" -> m53D1, "m53S1" -> m53S1, "m53M1" -> m53M1,
      "nBDSame" -> nBDSame, "nBDFiner20x" -> nBDFiner, "nBMFiner20x" -> nBMFiner
    |>
  ];

  bvOut = evalBvInducedGravity[slabOut["m5OverLamSlab"]];
  maxNzAbs = Max[Abs[{bvOut["nzD256"], bvOut["nzD512"], bvOut["nzS256"], bvOut["nzS512"], bvOut["nzM256"], bvOut["nzM512"]}]];
  bvOut = Append[bvOut, "maxNzAbs" -> maxNzAbs];
  b03Ok = (
    maxNzAbs < 10.0^-12
    && bvOut["firstRealZeroCertified"] === True
    && bvOut["realScanMinBeforeZ0"] > 0.0
    && 4.80 < bvOut["zZeroDirac"] < 4.90 && bvOut["zOffAxisDiracAbs"] > 25.0
    && bvOut["kScalZ100"] > 0.0 && bvOut["kMultZ10"] > 0.0
    && 80.0 < bvOut["nBDFiner20x"] < 110.0
    && 25.0 < bvOut["nBMFiner20x"] < 40.0
  );
  Global`umRecordNumeric[
    "B03", "SuiteB",
    "5D induced gravity (r0=0, hard-cutoff x0=0.5) TT disk max|Nz|<1e-12, certified first real Dirac-only zero z0=4.861",
    b03Ok,
    "max|Nz|=" <> Global`umFmtReal[maxNzAbs, 2] <> " (tol 1e-12), z0=" <> Global`umFmtReal[bvOut["zZeroDirac"], 6] <>
    " (cert=" <> ToString[bvOut["firstRealZeroCertified"]] <>
    "), |z_off|=" <> Global`umFmtReal[bvOut["zOffAxisDiracAbs"], 3] <>
    ", N_B(20x)=" <> Global`umFmtReal[bvOut["nBDFiner20x"], 2] <> "D/" <> Global`umFmtReal[bvOut["nBMFiner20x"], 2] <> "M",
    "Hard-cutoff x0=0.5 flat-background 5D TT propagator (distinct from A13 smooth x0=0.25); z0=4.861 is Dirac-only"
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
    "Local algebraic EiBI cone evaluated on solved unified-Z4 Einstein-scalar Arch2 H=8 slab"
  ];

  (* --------------------------------------------------------------------------
     B05: Live Nonlinear 4D vs 5D Constrained Palatini Newton Solver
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
     B06: Linearized Fixed-Lam5 Warped Arch2 H=8 Slab Stability
     -------------------------------------------------------------------------- *)
  evalSlabStability[] := Module[
    {
      wH, dw, aH, wFull, e2AFull, e4AFull, nF, pMidG, kdG, koG, invSWg, symG, evalsG,
      sc401, sc201, boxNormFrac, evenRelDiff, oddRelDiff
    },
    wH = slabArr["w"]; dw = slabArr["dw"]; aH = slabArr["aVec"];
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

    sc401 = solveGaugeScalarSL[
      slabArr["w"], slabArr["dw"], slabArr["aVec"], slabArr["ap"],
      Sqrt[slabArr["kVec"]] slabArr["sp"], slabArr["kap5"], arch2HTarget, 12.0
    ];
    sc201 = solveGaugeScalarSL[
      slabArr201["w"], slabArr201["dw"], slabArr201["aVec"], slabArr201["ap"],
      Sqrt[slabArr201["kVec"]] slabArr201["sp"], slabArr201["kap5"], arch2HTarget, 12.0
    ];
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
    "Linearized fixed-Lam5 unified-Z4 Arch2 H=8 stability: spin-2 TT zero mode and Giovannini gauge-invariant scalar SL",
    b06Ok,
    "grav m0^2=" <> Global`umFmtReal[stabOut["gravM0SqRaw"], 2] <>
    " (boxFrac=" <> Global`umFmtReal[stabOut["gravBoxNormFrac"], 4] <>
    "), even-v=" <> Global`umFmtReal[stabOut["scalarFixedLam5N401"]["evenVMinM2"], 5] <>
    " (core=" <> Global`umFmtReal[stabOut["scalarFixedLam5N401"]["evenVCoreFrac"], 3] <>
    "), odd-v=" <> Global`umFmtReal[stabOut["scalarFixedLam5N401"]["oddVMinM2"], 5] <> " > 0",
    "Fixed-Lam5 SL operator (zero dLam5Ds) on nHalf=401 & 201; finite-box gravM1Sq is a box level"
  ];

  (* --------------------------------------------------------------------------
     B07: Exact 2-Warp Anisotropic Einstein-Scalar-BI Finite-Slab BVP on Arch2 H=8
          Uses the identical unified Z4(s) = (1 - s^2/sb^2)^2 as A00/A01/B01/B02.
          Explicitly tracks conserved exterior shear flux J_shear(L) = e^{4 aBar(L)} delW'(L)
          (noting that uniform infinite-extent B0 produces nonzero exterior shear flux
          which requires 3D field localization or compensating bulk stress for a regular
          isotropic RS exterior).
     -------------------------------------------------------------------------- *)
  solveCoupledBiBackreaction[] := Module[
    {
      kap5 = slabOut["kap5"], alpha = slabOut["alphaInd"], eps = slabOut["eps"],
      bScaleBi = 0.015,
      solve2WarpAtB0, res0, res02, res05, res05n201, res05FixedLam5, res05FixedLam5n201,
      einRefRatio, hRefDiff, delWRefRel, fixedLam5DeltaH, fixedLam5GridDiff, fixedLam5DeltaH201
    },

    solve2WarpAtB0[b0Rat_, opsLoc_Association, sSeed_, fixedLam5_: None] := Module[
      {
        w = opsLoc["w"], n = opsLoc["nHalf"],
        d1Mat = opsLoc["d1Mat"], d2Mat = opsLoc["d2Mat"],
        d1EvenMat = opsLoc["d1EvenMat"], d2EvenMat = opsLoc["d2EvenMat"],
        cumIntMat = opsLoc["cumIntMat"], intW = opsLoc["intW"],
        unit1, unitN, s, aBarCur, delWCur, isFixedLam = NumericQ[fixedLam5],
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

        aPerpFix = aBarFix + 0.5 delWFix;
        qB = (b0Rat^2) Exp[-4.0 aPerpFix];
        radL = Sqrt[1.0 + qB fL^(4.0/3.0)];
        gBi = fL^(-5.0/3.0) (radL - 1.0);
        dgBiDf = -(5.0/3.0) fL^(-8.0/3.0) (radL - 1.0) + (2.0/3.0) qB fL^(-4.0/3.0) / radL;
        rhoBiL = (bScaleBi^2) z4L gBi;
        dRhoDsL = (bScaleBi^2) (dz4L gBi + z4L dgBiDf dfL);
        pShiftL = (bScaleBi^2) z4L qB fL^(-1.0/3.0) / radL;

        e4ABar = Exp[4.0 aBarFix];
        delWpL = -3.0 kap5 (cumIntMat . (e4ABar pShiftL)) / e4ABar;
        aBarpL = cumIntMat . (-kap5 kL sp1L^2 - (1.0/3.0) delWpL^2 + 0.5 kap5 pShiftL);
        kAdsL = -aBarpL[[n]];
        lam5L = If[isFixedLam, fixedLam5, -(2.0 / kap5) aBarpL[[n]]^2 + (1.0 / (6.0 kap5)) delWpL[[n]]^2];

        vRawL = vCwVec[sv, eps] + lam5L;
        dvRawL = dvCwVec[sv, eps];
        dUEL = dvRawL fL^(-5.0/3.0) - (5.0/3.0) vRawL dfL fL^(-8.0/3.0);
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

        dDelWpDs = (-3.0 kap5 / e4ABar) (cumIntMat . DiagonalMatrix[e4ABar dPShiftDsL]);
        dABarpDs = cumIntMat . (
          DiagonalMatrix[-kap5 dkL sp1L^2 + 0.5 kap5 dPShiftDsL] -
          (2.0 kap5 kL sp1L) d1Mat -
          (2.0/3.0) (delWpL dDelWpDs)
        );
        dKadsDs = -dABarpDs[[n]];
        dLam5Ds = If[isFixedLam,
          ConstantArray[0.0, n],
          -(4.0 / kap5) aBarpL[[n]] dABarpDs[[n]] + (1.0 / (3.0 kap5)) delWpL[[n]] dDelWpDs[[n]]
        ];
        dBetaDs = (-2.0 + 4.0 kAdsL/sqB) dKadsDs + (-(20.0/3.0) (alpha/cwXb) / sqB) dLam5Ds;

        jacL = kL d2Mat + DiagonalMatrix[dkL s2L + 0.5 d2kL sp1L^2 + 4.0 aBarpL dkL sp1L - d2UEdsL - d2RhoDs2L] +
               (dkL sp1L + 4.0 aBarpL kL) d1Mat + (4.0 kL sp1L) dABarpDs - Outer[Times, d2UEdLamL, dLam5Ds];
        jacL[[1]] = unit1;
        jacL[[n]] = d1Mat[[n]] + betaL unitN + (sv[[n]] - cwSb) dBetaDs;

        {resL, jacL, aBarpL, delWpL, sp1L, kL, fL, kAdsL, lam5L, rhoBiL, pShiftL}
      ];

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

      Module[{st = evalBiResJac[s, aBarCur, delWCur, False], uTot, tww, t00, t11,
              aBarP, aBarPP, delWP, delWPP, aParP, aPerpP, gww, g00, g11,
              ein00RelK2, ein11RelK2, einwwRelK2, einMaxRelK2,
              ein00RelPeak, ein11RelPeak, einwwRel6K2,
              shearSrcMax, shearAbsMax, shearRelMax, shearFluxEnd, shearGrowthDeltaW,
              bianchiVec, bianchiMaxErr, sigE},
        {resV, jacV, aBarp, delWp, sp1, kV, fV, kAds, lam5, rhoBi, pShift} = st;
        maxr = Max[Abs[resV]];
        sigE = 2.0 (intW . (kV sp1^2));
        hVal = 4.0 (intW . (w kV sp1^2)) / Max[sigE, 10.0^-30];

        aBarP = d1EvenMat . aBarCur;
        aBarPP = d2EvenMat . aBarCur;
        delWP = d1EvenMat . delWCur;
        delWPP = d2EvenMat . delWCur;
        aParP = aBarP - 0.5 delWP;
        aPerpP = aBarP + 0.5 delWP;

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
        shearFluxEnd = Exp[4.0 aBarCur[[n]]] delWP[[n]];
        shearGrowthDeltaW = If[Abs[delWP[[n]]] > 10.0^-30, Log[1.0 / Abs[delWP[[n]]]] / (4.0 kAds), 0.0];

        bianchiVec = d1EvenMat . tww + 4.0 aBarP tww - (2.0 aParP t00 + 2.0 aPerpP t11);
        bianchiMaxErr = Max[Abs[bianchiVec]];

        Module[{endDenom = 2.0 aBarp[[n]]^2 - delWp[[n]]^2 / 6.0, endConstraintMismatch},
          endConstraintMismatch = Abs[1.0 + kap5 lam5 / endDenom];
          <|
            "b0OverB" -> b0Rat, "nHalf" -> n, "fixedLam5Mode" -> isFixedLam, "converged" -> converged, "odeResid" -> maxr,
            "maxAbsSOverSb" -> Max[Abs[s]] / cwSb,
            "hGradE" -> hVal, "kAds" -> kAds, "lam5" -> lam5,
            "endpointConstraintRelMismatch" -> endConstraintMismatch,
            "delWEnd" -> delWCur[[n]], "delWpEnd" -> delWP[[n]],
            "shearFluxEnd" -> shearFluxEnd, "shearGrowthDeltaW" -> shearGrowthDeltaW,
            "rhoBiCenter" -> rhoBi[[1]], "pShiftCenter" -> pShift[[1]],
            "ein00RelK2" -> ein00RelK2, "ein11RelK2" -> ein11RelK2, "einwwRelK2" -> einwwRelK2,
            "einMaxRelK2" -> einMaxRelK2,
            "ein00RelPeak" -> ein00RelPeak, "ein11RelPeak" -> ein11RelPeak, "einwwRel6K2" -> einwwRel6K2,
            "shearSrcMax" -> shearSrcMax, "shearAbsMax" -> shearAbsMax, "shearRelMax" -> shearRelMax,
            "bianchiMaxErr" -> bianchiMaxErr
          |>
        ]
      ]
    ];

    res0 = solve2WarpAtB0[0.0, ops401Saved, slabArr["s"]];
    res02 = solve2WarpAtB0[0.2, ops401Saved, slabArr["s"]];
    res05 = solve2WarpAtB0[0.5, ops401Saved, slabArr["s"]];
    res05n201 = solve2WarpAtB0[0.5, ops201Saved, slabArr201["s"]];
    res05FixedLam5 = solve2WarpAtB0[0.5, ops401Saved, slabArr["s"], res0["lam5"]];
    res05FixedLam5n201 = solve2WarpAtB0[0.5, ops201Saved, slabArr201["s"], slabArr201["lam5"]];
    einRefRatio = res05n201["einMaxRelK2"] / Max[res05["einMaxRelK2"], 10.0^-30];
    hRefDiff = Abs[res05["hGradE"] - res05n201["hGradE"]];
    delWRefRel = Abs[res05["delWEnd"] - res05n201["delWEnd"]] / Max[Abs[res05["delWEnd"]], 10.0^-30];
    fixedLam5DeltaH = Abs[res05FixedLam5["hGradE"] - res05["hGradE"]];
    fixedLam5DeltaH201 = Abs[res05FixedLam5n201["hGradE"] - res05n201["hGradE"]];
    fixedLam5GridDiff = Abs[res05FixedLam5["hGradE"] - res05FixedLam5n201["hGradE"]];

    <|
      "bScaleBi" -> bScaleBi,
      "b0_0p0" -> res0,
      "b0_0p2" -> res02,
      "b0_0p5" -> res05,
      "b0_0p5_n201" -> res05n201,
      "b0_0p5_fixedLam5Diag" -> res05FixedLam5,
      "b0_0p5_fixedLam5Diag_n201" -> res05FixedLam5n201,
      "deltaH_0p2" -> res02["hGradE"] - res0["hGradE"],
      "deltaH_0p5" -> res05["hGradE"] - res0["hGradE"],
      "deltaKAds_0p5" -> res05["kAds"] - res0["kAds"],
      "deltaLam5_0p5" -> res05["lam5"] - res0["lam5"],
      "deltaLam5Rel_0p5" -> Abs[res05["lam5"] - res0["lam5"]] / Max[Abs[res0["lam5"]], 10.0^-30],
      "fixedLam5DeltaH_0p5" -> fixedLam5DeltaH,
      "fixedLam5DeltaH_0p5_n201" -> fixedLam5DeltaH201,
      "fixedLam5GridDiff201To401" -> fixedLam5GridDiff,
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
    && biBackOut["b0_0p5_fixedLam5Diag"]["converged"] === True
    && biBackOut["b0_0p5_fixedLam5Diag_n201"]["converged"] === True
    && biBackOut["b0_0p0"]["odeResid"] < 10.0^-11
    && biBackOut["b0_0p2"]["odeResid"] < 10.0^-11
    && biBackOut["b0_0p5"]["odeResid"] < 10.0^-11
    && biBackOut["b0_0p5_fixedLam5Diag"]["odeResid"] < 10.0^-11
    && biBackOut["b0_0p0"]["maxAbsSOverSb"] <= 1.0 + 10.0^-12
    && biBackOut["b0_0p2"]["maxAbsSOverSb"] <= 1.0 + 10.0^-12
    && biBackOut["b0_0p5"]["maxAbsSOverSb"] <= 1.0 + 10.0^-12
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
    && biBackOut["fixedLam5DeltaH_0p5"] < 10.0^-5
    && 10.0^-5 < biBackOut["b0_0p5_fixedLam5Diag"]["endpointConstraintRelMismatch"] < 10.0^-2
    && biBackOut["deltaH_0p5"] < biBackOut["deltaH_0p2"] < -10.0^-3
    && biBackOut["b0_0p5"]["delWEnd"] < -10.0^-6
    && biBackOut["b0_0p5"]["shearFluxEnd"] < 0.0
    && biBackOut["b0_0p5"]["hGradE"] > 2.0
  );
  Global`umRecordNumeric[
    "B07", "SuiteB",
    "2-warp anisotropic Einstein-scalar-BI finite-slab BVP on unified-Z4 Arch2 H=8 + fixed-Lam5 diagnostic",
    b07Ok,
    "H(0/0.2/0.5)=" <> Global`umFmtReal[biBackOut["b0_0p0"]["hGradE"], 4] <> "/" <>
    Global`umFmtReal[biBackOut["b0_0p2"]["hGradE"], 4] <> "/" <>
    Global`umFmtReal[biBackOut["b0_0p5"]["hGradE"], 4] <>
    ", fixedLam5 |dH|=" <> Global`umFmtReal[biBackOut["fixedLam5DeltaH_0p5"], 2] <>
    " (endMismatch=" <> Global`umFmtReal[biBackOut["b0_0p5_fixedLam5Diag"]["endpointConstraintRelMismatch"], 3] <>
    "), J_shear=" <> Global`umFmtReal[biBackOut["b0_0p5"]["shearFluxEnd"], 2],
    "Endpoint-matched finite-slab [0,20] BVP plus fixed-Lam5 diagnostic confirming thinning robustness and ~1.9e-4 uniform-B0 exterior constraint mismatch"
  ];

  (* --------------------------------------------------------------------------
     B08: Wolfram-vs-Python Cross-Checks (Stage A Probe 49 + Legacy Linear-Z4 Probe 43/44)
     -------------------------------------------------------------------------- *)
  p43Path = FileNameJoin[{repoRoot, "research", "substructure_gates", "results",
    "probe43_3d_stage3_gear1_em_charge_origin_and_saturation_results.json"}];
  p44Path = FileNameJoin[{repoRoot, "research", "substructure_gates", "results",
    "probe44_3d_stage3_gear2_emergent_gravity_and_master_tank_results.json"}];
  p49Path = FileNameJoin[{repoRoot, "research", "substructure_gates", "results",
    "probe49_3d_stage3_stageA_single_operator_eh_maxwell_results.json"}];
  p50Path = FileNameJoin[{repoRoot, "research", "substructure_gates", "results",
    "probe50_3d_stage3_stageB_finite_grain_graphs_results.json"}];
  p43Sha = Global`umFileSha256[p43Path];
  p44Sha = Global`umFileSha256[p44Path];
  p49Sha = Global`umFileSha256[p49Path];
  p50Sha = Global`umFileSha256[p50Path];
  p43Json = Import[p43Path, "RawJSON"];
  p44Json = Import[p44Path, "RawJSON"];
  p49Json = Import[p49Path, "RawJSON"];
  p43Slab = p43Json["modules"]["P43A"]["warped_subm5_slab_arch2_H8"];
  p44Slab = p44Json["modules"]["P44A"]["warped_subm5_slab_arch2_H8"];
  p44Bv = p44Json["modules"]["P44B"]["cand_2a_5d_bulk_induced_gravity"];
  p44Eibi = p44Json["modules"]["P44B"]["cand_2b_5d_palatini_eibi"];
  p44Pal = p44Json["modules"]["P44B"]["cand_2d1_single_det_palatini"];
  p49B = p49Json["modules"]["P49B"];
  p49Cands = p49B["candidates"];
  p49C025 = p49Cands["Viable_PureEH_SubThreshold_x0_0p25"];
  p49C050 = p49Cands["Viable_HealthyScalaron_x0_0p50"];

  (* Direct Stage A Wolfram-vs-Python cross-check (8 observables from A13 vs probe49) *)
  stageAChecks = {
    {"stageAX0Crit", resA["stageAX0Crit"], p49B["scalaron_detachment_threshold"]["x0_crit"]},
    {"stageAM5x025", resA["stageAM5x025"], p49C025["gravity_ir"]["M53_coeff"]},
    {"stageAZemx025", resA["stageAZemx025"], p49C025["maxwell"]["Z_EM_coeff"]},
    {"stageAC4x025", resA["stageAC4x025"], p49C025["cw"]["c4"]},
    {"stageAM5x050", resA["stageAM5x050"], p49C050["gravity_ir"]["M53_coeff"]},
    {"stageAZemx050", resA["stageAZemx050"], p49C050["maxwell"]["Z_EM_coeff"]},
    {"stageAC4x050", resA["stageAC4x050"], p49C050["cw"]["c4"]},
    {"stageAQUnitx025", resA["stageAQUnitx025"], p49B["continuum_proxy_uv_boundaries"]["maxwell_lorentzian_cut"]["x0_0p25"]["Q_unit_ceiling"]}
  };
  stageACompList = Map[
    <|"name" -> #[[1]], "wl" -> #[[2]], "py" -> #[[3]],
      "relErr" -> Abs[#[[2]] - #[[3]]] / Max[Abs[#[[3]]], 10.0^-30]|> &,
    stageAChecks
  ];
  maxStageARelErr = Max[Map[#["relErr"] &, stageACompList]];

  (* Legacy linear-Z4 (z4Power = 1) cross-check against committed Probe 43/44 JSONs *)
  legArchRes = solveArch2H8[1];
  legSlabOut = legArchRes["slab"];
  legPhOut = legArchRes["specW"];
  Module[{legBvOut = evalBvInducedGravity[legSlabOut["m5OverLamSlab"]],
          legSp1 = legArchRes["solW"]["sp"], legKV = legArchRes["solW"]["kVec"], legUE = legArchRes["solW"]["uE"],
          legK8, legRho, legPw, legMinCwSq},
    legK8 = 3.0 legSlabOut["kap5"];
    legRho = 0.5 legKV legSp1^2 + legUE;
    legPw = 0.5 legKV legSp1^2 - legUE;
    legMinCwSq = Min[(1.0 - legK8 legPw) / (1.0 + legK8 legRho)];
    legacyChecks = {
      {"kap5", legSlabOut["kap5"], p44Slab["kap5"]},
      {"alphaInd", legSlabOut["alphaInd"], p44Slab["alpha_ind"]},
      {"eps", legSlabOut["eps"], p44Slab["eps"]},
      {"kAds", legSlabOut["kAds"], p44Slab["k_ads"]},
      {"lamSlabOverM5", legSlabOut["lamSlabOverM5"], p44Slab["lam_slab_over_m5"]},
      {"cPhWarped", legSlabOut["cPhWarped"], p44Slab["c_ph_warped"]},
      {"cF1Warped", legSlabOut["cF1Warped"], p44Slab["c_f1_warped"]},
      {"iGamTot", legPhOut["iGamTot"], p43Slab["warped_3c_photon"]["I_gamma_g5_eq_1"]},
      {"mD0", legPhOut["mD0"], p43Slab["warped_geo3_dirac"]["m_D0_tunneling"]},
      {"stdWL", legPhOut["stdWL"], p43Slab["warped_geo3_dirac"]["std_w_L"]},
      {"qLOverG4", legPhOut["qLOverG4"], p43Slab["warped_geo3_dirac"]["q_L_over_g4"]},
      {"zZeroDirac", legBvOut["zZeroDirac"], p44Bv["dirac_first_euclid_zero_z"]},
      {"nBDFiner20x", legBvOut["nBDFiner20x"], p44Bv["nB_dirac_needed_finer_20x"]},
      {"nBMFiner20x", legBvOut["nBMFiner20x"], p44Bv["nB_eqdof_multiplet_needed_finer_20x"]},
      {"slabMinCwSq", legMinCwSq, p44Eibi["slab_min_c_w_sq"]},
      {"d5bPerp", palOut["d5bPerp"], p44Pal["d5_B0_v_perp_sq"]},
      {"d5bPar", palOut["d5bPar"], p44Pal["d5_B0_v_par_sq"]},
      {"d5ePerp", palOut["d5ePerp"], p44Pal["d5_E0_v_perp_sq"]},
      {"d5ePar", palOut["d5ePar"], p44Pal["d5_E0_v_par_sq"]}
    };
  ];
  legacyCompList = Map[
    <|"name" -> #[[1]], "wl" -> #[[2]], "py" -> #[[3]],
      "relErr" -> Abs[#[[2]] - #[[3]]] / Max[Abs[#[[3]]], 10.0^-30]|> &,
    legacyChecks
  ];
  maxLegacyRelErr = Max[Map[#["relErr"] &, legacyCompList]];

  (* Unified quadratic-Z4 (z4Power = 2) & physical Stage-A internal convergence check (nHalf = 201 vs 401):
     directly verifies the primary quadratic-Z4 spectrum, R=30..50 slopes, and physical Stage-A width
     independent of the legacy linear-Z4 Probe 43/44 cross-checks. *)
  phOut201 = solvePhotonDiracBg[slabArr201, 641, 40, arch2HTarget, 2];
  Module[{mVals201 = Sqrt[phOut201["evalsKeep"]], cL201 = phOut201["cL"], cR201 = phOut201["cR"],
          fFn201, effSingle201, effStaple201},
    fFn201[rVal_, q1_, q2_] := Total[q1 q2 (1.0 + mVals201 rVal) Exp[-mVals201 rVal]] / (4.0 N[Pi] rVal^2);
    effSingle201 = Log[fFn201[30.0, cL201, cL201] / fFn201[50.0, cL201, cL201]] / Log[50.0 / 30.0];
    effStaple201 = Log[Abs[fFn201[30.0, cL201 - cR201, cL201 - cR201] / fFn201[50.0, cL201 - cR201, cL201 - cR201]]] / Log[50.0 / 30.0];
    quadZ4ConvChecks = {
      {"arch2QuadZ4HGradE", slabArr["hGradE"], slabArr201["hGradE"]},
      {"arch2QuadZ4KAds", slabArr["kAds"], slabArr201["kAds"]},
      {"arch2QuadZ4IGamTot", phOut["iGamTot"], phOut201["iGamTot"]},
      {"arch2QuadZ4MGam1Box", phOut["mGam1"], phOut201["mGam1"]},
      {"arch2QuadZ4EffPowSingle", effPowSingle, effSingle201},
      {"arch2QuadZ4EffPowStaple", effPowStaple, effStaple201},
      {"stageAPhysHGradE", stageASlabOut["hGradEPhys"], stageASlabOut["hGradEPhysN201"]},
      {"stageAPhysKAds", stageASlabOut["kAdsPhys"], stageASlabOut["kAdsPhysN201"]}
    };
  ];
  quadZ4CompList = Map[
    <|"name" -> #[[1]], "n401" -> #[[2]], "n201" -> #[[3]],
      "relDiff" -> Abs[#[[2]] - #[[3]]] / Max[Abs[#[[2]]], 10.0^-30]|> &,
    quadZ4ConvChecks
  ];
  maxQuadZ4RelDiff = Max[Map[#["relDiff"] &, quadZ4CompList]];

  b08Ok = (
    Length[stageAChecks] == 8 && maxStageARelErr < 10.0^-10
    && Length[legacyChecks] == 19 && maxLegacyRelErr < 10.0^-6
    && Length[quadZ4ConvChecks] == 8 && maxQuadZ4RelDiff < 5.0*10^-3
  );
  Global`umRecordNumeric[
    "B08", "SuiteB",
    "Cross-checks: 8 Stage-A (Probe 49), 19 legacy linear-Z4 (Probes 43/44), & 8 unified quad-Z4/Stage-A grid checks",
    b08Ok,
    "StageA 8/8 maxRelErr=" <> Global`umFmtReal[maxStageARelErr, 2] <>
    ", LegacyLinZ4 19/19 maxRelErr=" <> Global`umFmtReal[maxLegacyRelErr, 3] <>
    ", QuadZ4+StageAPhys 8/8 maxDiff(201v401)=" <> Global`umFmtReal[maxQuadZ4RelDiff, 2],
    "Stage-A coefficients vs probe49; legacy linear-Z4 vs probe43/44; unified quadratic-Z4 spectrum/slopes & physical Stage-A width verified via N=201 vs N=401 grid refinement",
    <|"evidence_role" -> "BENCHMARK_REPRODUCTION"|>
  ];

  (* --------------------------------------------------------------------------
     B09: Independent Published Thick-Brane Literature Benchmarks (Claude Fix #4)
          Tests the exact Suite B 4th-order BVP, Dirac SVD, and Giovannini scalar SL
          solvers against exact analytical solutions from the peer-reviewed literature:
            1. DeWolfe-Freedman-Gubser-Karch (PRD 62, 046008, 2000) phi^4 thick brane
            2. Gremm (PLB 478, 434, 2000) sine-Gordon thick brane, exact Beta-function
               graviton normalization, and exact conformal volcano potential V_grav(z)
            3. Giovannini (PRD 64, 064023, 2001) gauge-invariant scalar SL stability
               on Gremm's exact background (reusing solveGaugeScalarSL)
            4. Randjbar-Daemi & Shaposhnikov (PLB 492, 361, 2000) chiral Dirac zero
               mode on Gremm's warp (reusing the staggered Dirac SVD matrix)
     -------------------------------------------------------------------------- *)
  evalLiteratureBenchmarks[] := Module[
    {
      lLit = 12.0, ops201L, ops401L,
      (* 1. DFGK 2000 phi^4 thick brane *)
      kapD = 0.5, a0D = 1.0, vD = 1.0,
      uDfgk, duDfgk, d2uDfgk, phiDfgkEx, aDfgkEx, kAdsDfgkEx, lam5DfgkEx,
      dfgk201, dfgk401, dfgkPhiErr401, dfgkAErr401, dfgkPhiErr201, dfgkRefRatio, dfgkKAdsErr,
      (* 2. Gremm 2000 sine-Gordon thick brane *)
      kapG = 0.5, bG = 1.0, cG = 1.0, vG,
      uGremm, duGremm, d2uGremm, phiGremmEx, aGremmEx, kAdsGremmEx,
      gremm201, gremm401, gremmPhiErr401, gremmAErr401, gremmPhiErr201, gremmRefRatio,
      gremmNormExact, gremmNormErr, gremmVolcanoOk,
      (* 3. Giovannini 2001 scalar stability on Gremm background *)
      gio201, gio401, gioZeroRefRatio,
      (* 4. Randjbar-Daemi & Shaposhnikov 2000 chiral Dirac zero mode on Gremm *)
      rdsEta = 2.0, rdsN = 641, wF, dwF, wMid, aF, aMid, emF, emMid, mEffR,
      mR, diagR, supR, bMatR, invBR, iR,
      uR, sR, vR, svR, rhoLR, wLR, rhoExactR,
      rdsSvdRaw, rdsSigmaMinExact, rdsFrobLower, rdsInvRelResid, rdsRhoMaxErr, rdsCenterErr
    },
    ops201L = buildGridOps[251, lLit];
    ops401L = buildGridOps[501, lLit];

    (* 1. DFGK (PRD 62, 046008, 2000) phi^4 thick brane: W(phi) = a0 (v^2 phi - phi^3/3) *)
    uDfgk[p_] := 0.5 a0D^2 (vD^2 - p^2)^2 - 2.0 kapD a0D^2 p^2 (vD^2 - p^2/3.0)^2;
    duDfgk[p_] := -2.0 a0D^2 p (vD^2 - p^2) - 4.0 kapD a0D^2 p (vD^2 - p^2/3.0) (vD^2 - p^2);
    d2uDfgk[p_] := a0D^2 (-2.0 vD^2 + 6.0 p^2) - 4.0 kapD a0D^2 (vD^4 - 4.0 vD^2 p^2 + (5.0/3.0) p^4);
    phiDfgkEx[wV_] := vD Tanh[a0D vD wV];
    aDfgkEx[wV_] := -(kapD vD^2 / 3.0) (2.0 Log[Cosh[a0D vD wV]] + 0.5 Tanh[a0D vD wV]^2);
    kAdsDfgkEx = (2.0/3.0) kapD a0D vD^3;
    lam5DfgkEx = -(8.0/9.0) kapD a0D^2 vD^6;

    dfgk201 = solveGenericCanonicalBvp[kapD, vD, uDfgk, duDfgk, d2uDfgk, ops201L, 0.7 vD Tanh[0.6 ops201L["w"]]];
    dfgk401 = solveGenericCanonicalBvp[kapD, vD, uDfgk, duDfgk, d2uDfgk, ops401L, 0.7 vD Tanh[0.6 ops401L["w"]]];
    dfgkPhiErr201 = Max[Abs[dfgk201["s"] - phiDfgkEx[ops201L["w"]]]];
    dfgkPhiErr401 = Max[Abs[dfgk401["s"] - phiDfgkEx[ops401L["w"]]]];
    dfgkAErr401 = Max[Abs[dfgk401["aVec"] - aDfgkEx[ops401L["w"]]]];
    dfgkRefRatio = dfgkPhiErr201 / Max[dfgkPhiErr401, 10.0^-30];
    dfgkKAdsErr = Abs[dfgk401["kAds"] - kAdsDfgkEx];

    (* 2. Gremm (PLB 478, 434, 2000) sine-Gordon thick brane: A(w) = -b Log[Cosh[c w]] *)
    vG = Sqrt[bG / kapG] (N[Pi] / 2.0);
    uGremm[p_] := (bG cG^2 / (2.0 kapG)) (Cos[Sqrt[kapG/bG] p]^2 - 4.0 bG Sin[Sqrt[kapG/bG] p]^2);
    duGremm[p_] := -(bG cG^2 / (2.0 kapG)) (1.0 + 4.0 bG) Sqrt[kapG/bG] Sin[2.0 Sqrt[kapG/bG] p];
    d2uGremm[p_] := -cG^2 (1.0 + 4.0 bG) Cos[2.0 Sqrt[kapG/bG] p];
    phiGremmEx[wV_] := Sqrt[bG / kapG] ArcTan[Sinh[cG wV]];
    aGremmEx[wV_] := -bG Log[Cosh[cG wV]];
    kAdsGremmEx = bG cG;

    gremm201 = solveGenericCanonicalBvp[kapG, vG, uGremm, duGremm, d2uGremm, ops201L, 0.7 vG Tanh[0.6 ops201L["w"]]];
    gremm401 = solveGenericCanonicalBvp[kapG, vG, uGremm, duGremm, d2uGremm, ops401L, 0.7 vG Tanh[0.6 ops401L["w"]]];
    gremmPhiErr201 = Max[Abs[gremm201["s"] - phiGremmEx[ops201L["w"]]]];
    gremmPhiErr401 = Max[Abs[gremm401["s"] - phiGremmEx[ops401L["w"]]]];
    gremmAErr401 = Max[Abs[gremm401["aVec"] - aGremmEx[ops401L["w"]]]];
    gremmRefRatio = gremmPhiErr201 / Max[gremmPhiErr401, 10.0^-30];
    gremmNormExact = N[Sqrt[Pi] Gamma[bG] / (cG Gamma[bG + 1/2])];
    gremmNormErr = Abs[gremm401["iTot"] - gremmNormExact] / gremmNormExact;

    (* Exact symbolic check of Gremm (2000) eq. (16) conformal graviton volcano potential at b = 1 *)
    Module[{zV, cSym, aZ, vGravZ, vGravTgt},
      aZ = -(1/2) Log[1 + cSym^2 zV^2];
      vGravZ = Simplify[(3/2) D[aZ, {zV, 2}] + (9/4) D[aZ, zV]^2];
      vGravTgt = (3 cSym^2 (5 cSym^2 zV^2 - 2)) / (4 (1 + cSym^2 zV^2)^2);
      gremmVolcanoOk = Global`umExactZeroQ[vGravZ - vGravTgt];
    ];

    (* 3. Giovannini (PRD 64, 064023, 2001) gauge-invariant scalar stability on Gremm's solved background *)
    gio201 = solveGaugeScalarSL[gremm201["w"], gremm201["dw"], gremm201["aVec"], gremm201["ap"], gremm201["sp"], kapG, 4.0, 6.0];
    gio401 = solveGaugeScalarSL[gremm401["w"], gremm401["dw"], gremm401["aVec"], gremm401["ap"], gremm401["sp"], kapG, 4.0, 6.0];
    gioZeroRefRatio = gio201["zeroModeOpRes"] / Max[gio401["zeroModeOpRes"], 10.0^-30];

    (* 4. Randjbar-Daemi & Shaposhnikov (PLB 492, 361, 2000) chiral Dirac zero mode on Gremm b=1, c=1, eta=2 *)
    wF = N[Subdivide[-lLit, lLit, rdsN - 1]];
    dwF = (2.0 lLit) / (rdsN - 1.0);
    wMid = 0.5 (Most[wF] + Rest[wF]);
    aF = -Log[Cosh[wF]];
    aMid = -Log[Cosh[wMid]];
    emF = Exp[0.5 aF];
    emMid = Exp[0.5 aMid];
    mEffR = rdsEta Tanh[wMid];
    mR = rdsN - 1;
    diagR = emMid (-1.0/dwF + 0.5 mEffR) Most[emF];
    supR = Most[emMid] (1.0/dwF + 0.5 Most[mEffR]) emF[[2 ;; -2]];
    bMatR = Normal[SparseArray[{
      Band[{1, 1}] -> diagR,
      Band[{1, 2}] -> supR
    }, {mR, mR}]];
    {uR, sR, vR} = SingularValueDecomposition[bMatR];
    svR = Diagonal[sR];
    rdsSvdRaw = svR[[-1]];
    (* Exact upper-bidiagonal inverse recurrence avoids double-precision SVD loss of precision on small sigma_min *)
    invBR = ConstantArray[0.0, {mR, mR}];
    invBR[[mR, mR]] = 1.0 / diagR[[mR]];
    Do[
      invBR[[iR]] = -(supR[[iR]] / diagR[[iR]]) invBR[[iR + 1]];
      invBR[[iR, iR]] = 1.0 / diagR[[iR]],
      {iR, mR - 1, 1, -1}
    ];
    rdsSigmaMinExact = 1.0 / First[SingularValueList[invBR, 1]];
    rdsFrobLower = 1.0 / Norm[invBR, "Frobenius"];
    rdsInvRelResid = Max[Abs[bMatR . invBR - IdentityMatrix[mR]]] / (Norm[bMatR, Infinity] Norm[invBR, Infinity]);
    wLR = Most[wF];
    rhoLR = (vR[[All, -1]])^2 / dwF;
    (* Exact analytical zero-mode density: |tChi_L(w)|^2 = Sech[w]^{2 eta - 1} / (Pi/2) for eta = 2 *)
    rhoExactR = (2.0 / N[Pi]) / Cosh[wLR]^3;
    rdsRhoMaxErr = Max[Abs[rhoLR - rhoExactR]];
    rdsCenterErr = Abs[Max[rhoLR] - 2.0/N[Pi]] / (2.0/N[Pi]);

    <|
      "nCoarse" -> 251, "nFine" -> 501, "lDomLit" -> lLit,
      "dfgkPhiErrFine" -> dfgkPhiErr401, "dfgkAErrFine" -> dfgkAErr401,
      "dfgkRefRatioCoarseToFine" -> dfgkRefRatio, "dfgkKAdsErr" -> dfgkKAdsErr,
      "gremmPhiErrFine" -> gremmPhiErr401, "gremmAErrFine" -> gremmAErr401,
      "gremmRefRatioCoarseToFine" -> gremmRefRatio, "gremmNormExact" -> gremmNormExact,
      "gremmNormErr" -> gremmNormErr, "gremmVolcanoOk" -> gremmVolcanoOk,
      "giovanniniMinM2Fine" -> gio401["minM2All"], "giovanniniZeroModeResFine" -> gio401["zeroModeOpRes"],
      "giovanniniZeroRefRatioCoarseToFine" -> gioZeroRefRatio,
      "rdsSigmaMinExact" -> rdsSigmaMinExact, "rdsFrobLower" -> rdsFrobLower,
      "rdsInvRelResid" -> rdsInvRelResid, "rdsSvdRaw" -> rdsSvdRaw,
      "rdsRhoMaxErr" -> rdsRhoMaxErr, "rdsCenterRelErr" -> rdsCenterErr
    |>
  ];

  litOut = evalLiteratureBenchmarks[];
  b09Ok = (
    litOut["dfgkPhiErrFine"] < 10.0^-7
    && litOut["dfgkAErrFine"] < 10.0^-7
    && litOut["dfgkRefRatioCoarseToFine"] > 12.0
    && litOut["dfgkKAdsErr"] < 10.0^-7
    && litOut["gremmPhiErrFine"] < 10.0^-7
    && litOut["gremmAErrFine"] < 10.0^-7
    && litOut["gremmRefRatioCoarseToFine"] > 12.0
    && litOut["gremmNormErr"] < 10.0^-7
    && litOut["gremmVolcanoOk"] === True
    && litOut["giovanniniMinM2Fine"] > 0.0
    && litOut["giovanniniZeroRefRatioCoarseToFine"] > 3.5
    && 0.0 < litOut["rdsFrobLower"] <= litOut["rdsSigmaMinExact"] < 10.0^-11
    && litOut["rdsInvRelResid"] < 10.0^-14
    && litOut["rdsRhoMaxErr"] < 10.0^-3
    && litOut["rdsCenterRelErr"] < 10.0^-3
  );
  Global`umRecordNumeric[
    "B09", "SuiteB",
    "Published thick-brane analytical solutions (DFGK 2000, Gremm 2000) & published-operator local tests (Giovannini 2001, RDS 2000)",
    b09Ok,
    "DFGK err=" <> Global`umFmtReal[litOut["dfgkPhiErrFine"], 2] <> " (" <> Global`umFmtReal[litOut["dfgkRefRatioCoarseToFine"], 1] <>
    "x), Gremm normErr=" <> Global`umFmtReal[litOut["gremmNormErr"], 2] <>
    ", Giovannini m^2=" <> Global`umFmtReal[litOut["giovanniniMinM2Fine"], 4] <>
    ", RDS sigMin=" <> Global`umFmtReal[litOut["rdsSigmaMinExact"], 4],
    "DFGK/Gremm analytical BVP benchmarks (n=251->501); Giovannini/RDS apply published operator structures to local finite-box preparations (exact bidiagonal inverse for RDS sigma_min)",
    <|"evidence_role" -> "BENCHMARK_REPRODUCTION"|>
  ];

  <|
    "slab" -> slabOut,
    "stageASlab" -> stageASlabOut,
    "photonDirac" -> KeyDrop[phOut, {"cL", "cR", "evalsKeep", "diracWL", "diracWR", "diracRhoL", "diracRhoR", "diracDw"}],
    "photonQuarticConv" -> quarticConvOut,
    "photonInfiniteDtn" -> dtnOut,
    "diracGridConv" -> diracConvOut,
    "mrDiagH8" -> mrDiagH8,
    "mrRatioBench" -> mrRatioBench,
    "mD0GevEst" -> mD0GevEst,
    "chargeUnivDiff" -> chargeUnivDiff,
    "effPowSingleFace" -> effPowSingle,
    "effPowStaple" -> effPowStaple,
    "bv" -> bvOut,
    "eibi" -> eibiOut,
    "palatini" -> palOut,
    "stability" -> stabOut,
    "biBackreaction" -> biBackOut,
    "maxStageARelErrVsPython" -> maxStageARelErr,
    "maxLegacyRelErrVsPython" -> maxLegacyRelErr,
    "maxQuadZ4RelDiff201Vs401" -> maxQuadZ4RelDiff,
    "stageAComparisons" -> stageACompList,
    "legacyComparisons" -> legacyCompList,
    "quadZ4ConvComparisons" -> quadZ4CompList,
    "literatureBenchmarks" -> litOut,
    "matchedD07Input" -> <|
      "w" -> slabArr["w"], "s" -> slabArr["s"], "aVec" -> slabArr["aVec"],
      "apEnd" -> slabArr["ap"][[-1]], "alphaInd" -> slabArr["alphaInd"],
      "cwSb" -> cwSb, "lBase" -> cwLBase,
      "diracWL" -> phOut["diracWL"], "diracWR" -> phOut["diracWR"],
      "diracRhoL" -> phOut["diracRhoL"], "diracRhoR" -> phOut["diracRhoR"],
      "diracDw" -> phOut["diracDw"]
    |>,
    "refJsonSha256" -> <|
      "probe43_results_json" -> p43Sha,
      "probe44_results_json" -> p44Sha,
      "probe49_results_json" -> p49Sha,
      "probe50_results_json" -> p50Sha
    |>
  |>
];

End[];
EndPackage[];
