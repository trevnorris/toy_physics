(* ============================================================================
   Step 5 (Stage C2, v3) -- Minimal-Axiom Colliding-Bulk 5D PDE Formalization
   Suite B (W01-W07): Independent Native Wolfram Numerical Verification &
   Cross-Engine Wolfram-vs-Python Audit
     - W01: Independent 7-point Vandermonde FD (6th-order centered interior,
            5th-order boundary second-derivative) mixed analytic/FD Newton BVP
            solver for V2B_ZeroEps_AsymLocked (coarse/fine/box2), V2B_Arch2Match,
            and the 4-point zero-lift asymmetry continuation curve (asym 0.80->0.35),
            verifying independent vacuum-potential sum rule & stronger concavity bounds.
     - W02: Independent 3-level gauge-invariant scalar Sturm-Liouville stability
            (799/1599 on hw=9, 1999 on hw=13) verifying m0^2>0, 3-level Dirichlet
            decrease, and O(h^2) gauge-mode residual refinement.
     - W03: Independent bulk-vacuum-aligned Maxwell zero mode, independent 1-loop
            Schwinger constitutive matching diagnostic, and two-sided asymmetric
            infinite-exterior x^{nu_s} K_{nu_s}(x) Bessel DtN photon test with
            common-node truncated-box discrimination & Schur-complement verification.
     - W04: Independent single square (N-2)x(N-2) mutually-adjoint 4th-order
            Wilson-stabilized Dirac SVD (coarse/fine/box2) + edge/smoothness
            diagnostics + <1e-11 4D universality + chiral short-range TT Green.
     - W05: High-working-precision (WP=24, PG=14, AG=16; WP=24 vs 36 verified at
            ZeroEps r/lEff=1,1000) imaginary-axis spectral integral for asymmetric RS2.
     - W06: Triple upstream SHA-256 provenance audit (6 frozen v4d sources +
            Step 4 v4d, Probe 53 v6, Probe 54 v4 JSONs) + 16-observable
            Wolfram-vs-Python cross-engine verification against Probe 54 v4.
     - W07: Independent unclipped single-pass 5-ODE inward wall shooter, cross-solver
            BVP-vs-shooter & reconstructed-s(w) kinetic verifications, independent
            shooter Virial integrals, barrier inequality, sensitivity integral, &
            exact Wolfram-derived analytic benchmark.
   BeginPackage $ContextPath isolation, strict camelCase identifiers.
   ============================================================================ *)

BeginPackage["v2bSuiteB`"];
Begin["`Private`"];

(* --------------------------------------------------------------------------
   Shared Stage-A Proper-Time Integrals & 7-Point Vandermonde Full-Line BVP
   (6th-order centered interior / 5th-order boundary 2nd-derivative; exported
   under v2bSuiteB`Private` and exposed via helper association to Suite C)
   -------------------------------------------------------------------------- *)
j32Fn[x_] := Sqrt[N[Pi]] Exp[-2.0 Sqrt[Max[x, 0.0]]];
j52Fn[x_] := Module[{sx = Sqrt[Max[x, 0.0]]}, Sqrt[N[Pi]] Exp[-2.0 sx] (0.5 + sx)];
j72Fn[x_] := Module[{sx = Sqrt[Max[x, 0.0]]}, Sqrt[N[Pi]] Exp[-2.0 sx] (0.75 + 1.5 sx + Max[x, 0.0])];
dj32Fn[x_] := Module[{sx = Sqrt[Max[x, 10.0^-30]]}, -Sqrt[N[Pi]] Exp[-2.0 sx] / sx];
jm12Fn[x_] := Module[{sx = Sqrt[Max[x, 10.0^-30]]}, Sqrt[N[Pi]] Exp[-2.0 sx] (1.0 + 2.0 sx) / (2.0 sx^3)];

(* Vectorized versions for fast array evaluation *)
j32Vec[xArr_] := Sqrt[N[Pi]] Exp[-2.0 Sqrt[Clip[xArr, {0.0, Infinity}]]];
j52Vec[xArr_] := Module[{xc = Clip[xArr, {0.0, Infinity}], sx}, sx = Sqrt[xc]; Sqrt[N[Pi]] Exp[-2.0 sx] (0.5 + sx)];
j72Vec[xArr_] := Module[{xc = Clip[xArr, {0.0, Infinity}], sx}, sx = Sqrt[xc]; Sqrt[N[Pi]] Exp[-2.0 sx] (0.75 + 1.5 sx + xc)];
dj32Vec[xArr_] := Module[{sx = Sqrt[Clip[xArr, {10.0^-30, Infinity}]]}, -Sqrt[N[Pi]] Exp[-2.0 sx] / sx];
jm12Vec[xArr_] := Module[{sx = Sqrt[Clip[xArr, {10.0^-30, Infinity}]]}, Sqrt[N[Pi]] Exp[-2.0 sx] (1.0 + 2.0 sx) / (2.0 sx^3)];

(* 7-point Vandermonde (6th-order centered interior / 5th-order boundary 2nd-deriv)
   full-line derivative & cumulative integral operators on [-L, +L] *)
buildFullLineOps[nHalf_Integer, lDom_] := Module[
  {nTot = 2 nHalf - 1, wGrid, dw, fdWts, cellWts, d1Mat, d2Mat, cellMat, cumFwd, cumBack, intW,
   wD1Int, wD2Int, wCellInt, i, idxPts, relPts, wRow},
  wGrid = N[Subdivide[-lDom, lDom, nTot - 1]];
  dw = (2.0 lDom) / (nTot - 1.0);

  fdWts[offs_List, ord_Integer] := Module[{m = Length[offs], vMat, rhs},
    vMat = Table[If[p == 0, 1, offs[[k]]^p], {p, 0, m - 1}, {k, 1, m}];
    rhs = Table[If[p == ord, Factorial[ord], 0], {p, 0, m - 1}];
    N[LinearSolve[vMat, rhs]]
  ];
  cellWts[offs_List, aEnd_, bEnd_] := Module[{m = Length[offs], vMat, rhs},
    vMat = Table[If[p == 0, 1, offs[[k]]^p], {p, 0, m - 1}, {k, 1, m}];
    rhs = Table[(bEnd^(p + 1) - aEnd^(p + 1)) / (p + 1), {p, 0, m - 1}];
    N[LinearSolve[vMat, rhs]]
  ];

  wD1Int = fdWts[Range[-3, 3], 1] / dw;
  wD2Int = fdWts[Range[-3, 3], 2] / dw^2;
  d1Mat = ConstantArray[0.0, {nTot, nTot}];
  d2Mat = ConstantArray[0.0, {nTot, nTot}];
  Do[
    Which[
      i <= 3,
        idxPts = Range[1, 7];
        d1Mat[[i, idxPts]] = fdWts[idxPts - i, 1] / dw;
        d2Mat[[i, idxPts]] = fdWts[idxPts - i, 2] / dw^2;,
      i >= nTot - 2,
        idxPts = Range[nTot - 6, nTot];
        d1Mat[[i, idxPts]] = fdWts[idxPts - i, 1] / dw;
        d2Mat[[i, idxPts]] = fdWts[idxPts - i, 2] / dw^2;,
      True,
        idxPts = Range[i - 3, i + 3];
        d1Mat[[i, idxPts]] = wD1Int;
        d2Mat[[i, idxPts]] = wD2Int;
    ],
    {i, 1, nTot}
  ];

  (* Exact 7-point (6th/7th-order) cell-by-cell cumulative quadrature *)
  wCellInt = cellWts[Range[-3, 3], 0, 1] * dw;
  cellMat = ConstantArray[0.0, {nTot, nTot}];
  Do[
    Which[
      i <= 3,
        idxPts = Range[1, 7];
        cellMat[[i + 1, idxPts]] = cellWts[idxPts - i, 0, 1] * dw;,
      i >= nTot - 3,
        idxPts = Range[nTot - 6, nTot];
        cellMat[[i + 1, idxPts]] = cellWts[idxPts - i, 0, 1] * dw;,
      True,
        idxPts = Range[i - 3, i + 3];
        cellMat[[i + 1, idxPts]] = wCellInt;
    ],
    {i, 1, nTot - 1}
  ];
  cumFwd = Accumulate[cellMat];
  intW = cumFwd[[nTot]];
  cumBack = ConstantArray[intW, nTot] - cumFwd;

  <|
    "w" -> wGrid, "dw" -> dw, "lDom" -> N[lDom], "nHalf" -> nHalf, "nTot" -> nTot, "iMid" -> nHalf,
    "d1Mat" -> d1Mat, "d2Mat" -> d2Mat, "cumFwd" -> cumFwd, "cumBack" -> cumBack, "intW" -> intW
  |>
];

trapzVec[yArr_, dw_] := dw (Total[yArr] - 0.5 (First[yArr] + Last[yArr]));

Global`runV2BSuiteB[repoRoot_String] := Module[
  {
    (* First-principles Stage-A & V2B model constants (Lambda_slab = 1 units) *)
    x0 = 0.25, ybCw = 2.0, yfCw = 1.0, xB = 0.4, sB,
    loopPref, scaleWPhys, nBulk = 35.0, finerRatio = 20.0, nCw = 1.0, nSp = 1.0,
    wBulkGrav, wTotV2B, j520, j720, m50V2B, c2Cw, c4Cw,
    diracMb = 1.5, diracWilsonR = 2.5, ttUvPRed = 0.25,
    k1Sc = 7.0/45.0, k2Sc = 1.0/45.0, k1Di = 8.0/45.0, k2Di = 14.0/45.0,
    v1CwFn, dv1CwFn, makeV2BModel, findVacuaModel, solveV2BFullLineBvp,
    solvePhotonAndDtnOnBvp, solveDiracAndTtOnBvp, evalRs2SpectralIntegral,
    (* W01 outputs *)
    mZeroEps, mArch2, bvpZeroCoarse, bvpZeroFine, bvpZeroBox2, bvpArch2Fine,
    asymList = {0.80, 0.65, 0.50, 0.35}, asymCurve, asymSlopeFit, asymSlopePred, asymInvSpread,
    w01Ok,
    (* W02 outputs *)
    slCoarse, slFine, slExt, slGaugeRef, slM0GridDiff, slM0ExtDiff, slMono3Ok, w02Ok,
    (* W03 outputs *)
    phRes, w03Ok,
    (* W04 outputs *)
    dirCoarse, dirFine, dirBox2, mD0GridDiff, mD0BoxDiff, dGGridShift, dGBoxShift, w04Ok,
    (* W05 outputs *)
    rs2Zero, rs2Arch2, rs2PrecRefDiffR1, rs2PrecRefDiffR1000, rs2PrecRefDiff, w05Ok,
    (* W06 outputs *)
    v4dScripts, v4dExpectedHashes, v4dActualHashes, v4dScriptsOk,
    step4Path, p53Path, p54Path,
    step4FileSha, p53FileSha, p54FileSha,
    step4Json, p53Json, p54Json,
    upstreamPinsOk, p54Zero, p54ZeroFine, p54ZeroSl, p54ZeroModes, p54ZeroRs2, p54AsymCurve,
    crossChecks, maxCrossRelErr, w06Ok,
    (* W07 outputs *)
    w07Metrics, w07Ok,
    sharedHelpers
  },

  Global`umSubBanner["SUITE B (W01-W07): Independent Wolfram Colliding-Bulk BVP, Modes, DtN, RS2, Cross-Checks, & Inward Shooter"];

  sB = Sqrt[xB];
  loopPref = (4.0 N[Pi])^(-2.5);
  scaleWPhys = (4.0 N[Pi])^1.25;
  wBulkGrav = nBulk * finerRatio^3;
  wTotV2B = wBulkGrav + nCw + nSp;
  j520 = j52Fn[x0];
  j720 = j72Fn[x0];
  m50V2B = wTotV2B * loopPref * j520;

  v1CwFn[u_] := -2.0 (j72Vec[x0 + ybCw^2 u] - j720) + 2.0 (j72Vec[x0 + yfCw^2 u] - j720);
  dv1CwFn[u_] := 2.0 ybCw^2 j52Vec[x0 + ybCw^2 u] - 2.0 yfCw^2 j52Vec[x0 + yfCw^2 u];

  Module[{vXb, dvXb},
    vXb = v1CwFn[{xB}][[1]];
    dvXb = dv1CwFn[{xB}][[1]];
    c4Cw = (vXb - xB dvXb) / xB^2;
    c2Cw = (xB dvXb - 2.0 vXb) / xB;
  ];

  (* Consistent 3-sector V2B model builder (bareLam5=0, c4=0) *)
  makeV2BModel[etaB_, asymRatio_, epsCore_] := Module[
    {fDerivs, kDerivs, vjDerivs, ueDerivs, splitMasses, sG, fG, kG, vG, uG, sigEst,
     fm0, fp0, cM, cP, deltaInit},
    fDerivs[sArr_, delta0_] := Module[
      {sh = sArr / sB, xbB, dxbB, d2xbB, fB, dfB, d2fB,
       xbCw, xfCw, dxbCw, dxfCw, fCw, dfCw, d2fCw,
       xfSp, dxfSp, d2xfSp, fSp, dfSp, d2fSp, norm = wTotV2B j520},
      xbB = x0 (1.0 + etaB sh)^2;
      dxbB = 2.0 x0 (etaB / sB) (1.0 + etaB sh);
      d2xbB = ConstantArray[2.0 x0 (etaB / sB)^2, Length[sArr]];
      fB = j52Vec[xbB];
      dfB = -j32Vec[xbB] dxbB;
      d2fB = -dj32Vec[xbB] dxbB^2 - j32Vec[xbB] d2xbB;

      xbCw = x0 + ybCw^2 sArr^2;
      xfCw = x0 + yfCw^2 sArr^2;
      dxbCw = 2.0 ybCw^2 sArr;
      dxfCw = 2.0 yfCw^2 sArr;
      fCw = (2.0/3.0) j52Vec[xbCw] + (1.0/3.0) j52Vec[xfCw];
      dfCw = (2.0/3.0) (-j32Vec[xbCw]) dxbCw + (1.0/3.0) (-j32Vec[xfCw]) dxfCw;
      d2fCw = (2.0/3.0) (-dj32Vec[xbCw] dxbCw^2 - j32Vec[xbCw] (2.0 ybCw^2))
            + (1.0/3.0) (-dj32Vec[xfCw] dxfCw^2 - j32Vec[xfCw] (2.0 yfCw^2));

      xfSp = x0 + delta0 sh^2 (1.0 - asymRatio sh);
      dxfSp = (delta0 / sB) (2.0 sh - 3.0 asymRatio sh^2);
      d2xfSp = (delta0 / xB) (2.0 - 6.0 asymRatio sh);
      fSp = (2.0/3.0) j520 + (1.0/3.0) j52Vec[xfSp];
      dfSp = (1.0/3.0) (-j32Vec[xfSp]) dxfSp;
      d2fSp = (1.0/3.0) (-dj32Vec[xfSp] dxfSp^2 - j32Vec[xfSp] d2xfSp);

      {
        (wBulkGrav fB + nCw fCw + nSp fSp) / norm,
        (wBulkGrav dfB + nCw dfCw + nSp dfSp) / norm,
        (wBulkGrav d2fB + nCw d2fCw + nSp d2fSp) / norm
      }
    ];

    kDerivs[sArr_, delta0_] := Module[{fV, dfV, d2fV, kV, dkV},
      {fV, dfV, d2fV} = fDerivs[sArr, delta0];
      kV = 1.0/fV + (4.0/3.0) m50V2B (dfV/fV)^2;
      dkV = -dfV/fV^2 + (8.0/3.0) m50V2B (dfV/fV) ((d2fV fV - dfV^2)/fV^2);
      {fV, dfV, kV, dkV}
    ];

    vjDerivs[sArr_, delta0_] := Module[{u = sArr^2, vCw, dvCw, vEps, dvEps, sh = sArr / sB, xfSp, dxfSp, vSp, dvSp},
      vCw = v1CwFn[u] + c2Cw u + c4Cw u^2;
      dvCw = 2.0 sArr (dv1CwFn[u] + c2Cw + 2.0 c4Cw u);
      vEps = epsCore (1.0 - u/xB)^2;
      dvEps = epsCore (-4.0 sArr / xB) (1.0 - u/xB);
      xfSp = x0 + delta0 sh^2 (1.0 - asymRatio sh);
      dxfSp = (delta0 / sB) (2.0 sh - 3.0 asymRatio sh^2);
      vSp = 2.0 (-j720 + j72Vec[xfSp]);
      dvSp = 2.0 (-j52Vec[xfSp]) dxfSp;
      {vCw + vEps + vSp, dvCw + dvEps + dvSp}
    ];

    ueDerivs[sArr_, delta0_] := Module[{fV, dfV, d2fV, vJ, dvJ, fm53},
      {fV, dfV, d2fV} = fDerivs[sArr, delta0];
      {vJ, dvJ} = vjDerivs[sArr, delta0];
      fm53 = fV^(-5.0/3.0);
      {fm53 vJ, fm53 dvJ - (5.0/3.0) fV^(-8.0/3.0) dfV vJ}
    ];

    splitMasses[sArr_, delta0_] := Module[{sh = sArr / sB},
      {ConstantArray[x0, Length[sArr]], x0 + delta0 sh^2 (1.0 - asymRatio sh)}
    ];

    sG = N[Subdivide[-sB, sB, 1000]];
    {fG, kG} = kDerivs[sG, 0.0][[{1, 3}]];
    vG = vjDerivs[sG, 0.0][[1]];
    uG = Clip[fG^(-5.0/3.0) vG, {0.0, Infinity}];
    sigEst = trapzVec[Sqrt[2.0 kG uG], sG[[2]] - sG[[1]]];
    fm0 = First[fG]; fp0 = Last[fG];
    cM = Sqrt[fm0^(-5.0/3.0) 2.0 j520 (1.0 + asymRatio)];
    cP = Sqrt[fp0^(-5.0/3.0) 2.0 j520 (1.0 - asymRatio)];
    deltaInit = ((sigEst Sqrt[2.0 / (3.0 m50V2B)]) / (cM + cP))^2;

    <|
      "etaB" -> etaB, "asymRatio" -> asymRatio, "epsCore" -> epsCore, "m50" -> m50V2B,
      "fDerivs" -> fDerivs, "kDerivs" -> kDerivs, "vjDerivs" -> vjDerivs,
      "ueDerivs" -> ueDerivs, "splitMasses" -> splitMasses, "deltaInit" -> deltaInit
    |>
  ];

  findVacuaModel[mod_Association, par_] := Module[{ueFn = mod["ueDerivs"], findOne},
    findOne[sCent_, sLo_, sHi_] := Module[{g = N[Subdivide[sLo, sHi, 80]], vals, best = Null, i, rVar, root},
      vals = ueFn[g, par][[2]];
      Do[
        If[vals[[i]] <= 0.0 && vals[[i + 1]] >= 0.0,
          root = rVar /. FindRoot[ueFn[{rVar}, par][[2, 1]] == 0.0, {rVar, g[[i]], g[[i + 1]]},
            Method -> "Brent", AccuracyGoal -> 13, PrecisionGoal -> 13];
          If[best === Null || Abs[root - sCent] < Abs[best - sCent], best = N[root]];
        ],
        {i, 1, Length[g] - 1}
      ];
      best
    ];
    {findOne[-sB, -1.6 sB, -0.55 sB], findOne[sB, 0.55 sB, 1.6 sB]}
  ];

  (* Full-line 7-point Vandermonde FD (6th-order centered interior, 5th-order boundary 2nd-deriv)
     coupled Einstein-scalar Newton solver on [-L, +L] with mixed analytic/FD Jacobian *)
  solveV2BFullLineBvp[mod_Association, nHalf_Integer, lDom_, prevSol_: Null] := Module[
    {ops, w, dw, nTot, iMid, d1, d2, cBack, intW, m50 = mod["m50"],
     kFn = mod["kDerivs"], ueFn = mod["ueDerivs"], deltaInit = mod["deltaInit"],
     sVec, pLog, evalRes, res, jac, maxR, stepVec, alpha, candS, candP, resCand,
     parSol, sMin, sPls, kM, kP, betaM, betaP, fV, dfV, kV, dkV, ueV, dueV,
     spV, s2V, apEndR, apV, aV, aPeak, idxPeak, wPeak, e2A, e4A,
     mplBox, mplTail, mplTot, sigWall, hGrad, wallCent, hamV, hamScale, hamRelMax,
     kEff, kAvg, lAdSOverH, srErr, drErr, coreHamRel,
     kVacM, kVacP, sigTrapz, sigTailExt, indepVacSrErr,
     boxLb, totLb, it, converged = False, newtonFailCount = 0, lmFallbackCount = 0},

    ops = buildFullLineOps[nHalf, lDom];
    w = ops["w"]; dw = ops["dw"]; nTot = ops["nTot"]; iMid = ops["iMid"];
    d1 = ops["d1Mat"]; d2 = ops["d2Mat"]; cBack = ops["cumBack"]; intW = ops["intW"];

    If[prevSol === Null,
      Module[{kEst = Sqrt[kFn[{0.0}, deltaInit][[3, 1]]], hSeed = 7.0},
        sVec = sB * 0.5 (Tanh[(0.8 / kEst) (w - 0.5 hSeed)] + Tanh[(0.8 / kEst) (w + 0.5 hSeed)]);
        sVec[[iMid]] = 0.0;
        pLog = 0.0;
      ],
      Module[{interpPrev},
        interpPrev = Interpolation[Transpose[{prevSol["w"], prevSol["s"]}], InterpolationOrder -> 3];
        sVec = Table[
          Which[
            w[[k]] <= First[prevSol["w"]], First[prevSol["s"]],
            w[[k]] >= Last[prevSol["w"]], Last[prevSol["s"]],
            True, interpPrev[w[[k]]]
          ],
          {k, 1, nTot}
        ];
        sVec[[iMid]] = 0.0;
        pLog = Log[Max[prevSol["eqParam"] / deltaInit, 10.0^-12]];
      ]
    ];

    evalRes[sv_, pl_, needJac_] := Module[
      {par = deltaInit Exp[Clip[pl, {-15.0, 15.0}]], sM, sP, ueM, ueP, d2M, d2P, kM0, kP0,
       kmL, kpL, bmL, bpL, fL, dfL, kL, dkL, ueL, dueL, spL, s2L, radR, apR, qDens, apL,
       rVec, jacM, epsFd = 10.0^-6, dkDs, d2ueDs, dApDs, dRadRDs, dApRDs, rPlus, rMinus, dp = 10.0^-6},
      {sM, sP} = findVacuaModel[mod, par];
      ueM = ueFn[{sM}, par][[1, 1]];
      ueP = ueFn[{sP}, par][[1, 1]];
      d2M = (ueFn[{sM + epsFd}, par][[2, 1]] - ueFn[{sM - epsFd}, par][[2, 1]]) / (2.0 epsFd);
      d2P = (ueFn[{sP + epsFd}, par][[2, 1]] - ueFn[{sP - epsFd}, par][[2, 1]]) / (2.0 epsFd);
      kM0 = kFn[{sM}, par][[3, 1]];
      kP0 = kFn[{sP}, par][[3, 1]];
      kmL = Sqrt[Max[-ueM / (6.0 m50), 10.0^-30]];
      kpL = Sqrt[Max[-ueP / (6.0 m50), 10.0^-30]];
      bmL = -2.0 kmL + Sqrt[4.0 kmL^2 + Max[d2M / kM0, 10.0^-12]];
      bpL = -2.0 kpL + Sqrt[4.0 kpL^2 + Max[d2P / kP0, 10.0^-12]];

      {fL, dfL, kL, dkL} = kFn[sv, par];
      {ueL, dueL} = ueFn[sv, par];
      spL = d1 . sv;
      s2L = d2 . sv;
      radR = Max[(0.5 kL[[nTot]] spL[[nTot]]^2 - ueL[[nTot]]) / (6.0 m50), 10.0^-30];
      apR = -Sqrt[radR];
      qDens = kL * spL^2 / (3.0 m50);
      apL = apR + cBack . qDens;

      rVec = ConstantArray[0.0, nTot + 1];
      rVec[[1 ;; nTot]] = kL * s2L + 0.5 dkL * spL^2 + 4.0 apL * kL * spL - dueL;
      rVec[[1]] = spL[[1]] - bmL (sv[[1]] - sM);
      rVec[[nTot]] = spL[[nTot]] + bpL (sv[[nTot]] - sP);
      rVec[[nTot + 1]] = sv[[iMid]];

      If[!needJac,
        Return[{rVec, Null, par, sM, sP, kmL, kpL, bmL, bpL, fL, dfL, kL, dkL, ueL, dueL, spL, s2L, apL}]
      ];

      (* Exact analytical N x N Jacobian wrt s + centered 2-eval column wrt pLog *)
      dkDs = (kFn[sv + epsFd, par][[4]] - kFn[sv - epsFd, par][[4]]) / (2.0 epsFd);
      d2ueDs = (ueFn[sv + epsFd, par][[2]] - ueFn[sv - epsFd, par][[2]]) / (2.0 epsFd);

      (* d(qDens)/ds = diag(dkL spL^2 / (3 m50)) + diag(2 kL spL / (3 m50)) . d1 *)
      dRadRDs = ConstantArray[0.0, nTot];
      dRadRDs[[nTot]] += (0.5 dkL[[nTot]] spL[[nTot]]^2 - dueL[[nTot]]) / (6.0 m50);
      dRadRDs += (kL[[nTot]] spL[[nTot]] / (6.0 m50)) * d1[[nTot]];
      dApRDs = -(1.0 / (2.0 Sqrt[radR])) dRadRDs;

      dApDs = ConstantArray[dApRDs, nTot]
            + cBack . (DiagonalMatrix[dkL * spL^2 / (3.0 m50)] + (2.0 kL * spL / (3.0 m50)) * d1);

      jacM = ConstantArray[0.0, {nTot + 1, nTot + 1}];
      jacM[[1 ;; nTot, 1 ;; nTot]] =
        kL * d2
        + (dkL * spL + 4.0 apL * kL) * d1
        + DiagonalMatrix[dkL * s2L + 0.5 dkDs * spL^2 + 4.0 apL * dkL * spL - d2ueDs]
        + (4.0 kL * spL) * dApDs;

      (* Row 1: left Robin BC; Row nTot: right Robin BC; Row nTot+1: s[iMid] = 0 *)
      jacM[[1, 1 ;; nTot]] = d1[[1]];
      jacM[[1, 1]] -= bmL;
      jacM[[nTot, 1 ;; nTot]] = d1[[nTot]];
      jacM[[nTot, nTot]] += bpL;
      jacM[[nTot + 1, iMid]] = 1.0;

      rPlus = evalRes[sv, pl + dp, False][[1]];
      rMinus = evalRes[sv, pl - dp, False][[1]];
      jacM[[All, nTot + 1]] = (rPlus - rMinus) / (2.0 dp);

      {rVec, jacM, par, sM, sP, kmL, kpL, bmL, bpL, fL, dfL, kL, dkL, ueL, dueL, spL, s2L, apL}
    ];

    Module[{normR, normCand, accepted, lamLm, jtJ, jtR, stepS, stepP, sScale},
      Do[
        {res, jac, parSol, sMin, sPls, kM, kP, betaM, betaP, fV, dfV, kV, dkV, ueV, dueV, spV, s2V, apV} =
          evalRes[sVec, pLog, True];
        maxR = Max[Abs[res]];
        normR = Norm[res];
        If[maxR < 10.0^-11, converged = True; Break[]];
        stepVec = Quiet[Check[LinearSolve[jac, -res], $Failed]];
        If[stepVec === $Failed || !VectorQ[stepVec, NumericQ], newtonFailCount++];
        accepted = False;
        If[stepVec =!= $Failed && VectorQ[stepVec, NumericQ],
          stepS = stepVec[[1 ;; nTot]];
          stepP = stepVec[[nTot + 1]];
          (* Trust-region step clamp prevents tanh kink overshoots past bulk vacua *)
          sScale = Min[1.0, 0.25 / Max[Max[Abs[stepS]], 10.0^-12], 0.6 / Max[Abs[stepP], 10.0^-12]];
          alpha = sScale;
          While[alpha >= 10.0^-5 * sScale,
            candS = sVec + alpha stepS;
            candP = pLog + alpha stepP;
            resCand = evalRes[candS, candP, False][[1]];
            normCand = Norm[resCand];
            If[normCand < normR * (1.0 - 10.0^-4 (alpha / sScale)) || Max[Abs[resCand]] < 10.0^-11,
              sVec = candS; pLog = candP; accepted = True; Break[]
            ];
            alpha *= 0.5;
          ];
        ];
        If[!accepted,
          lmFallbackCount++;
          (* Smooth Levenberg-Marquardt damping fallback if pure Newton line search stalls *)
          jtJ = Transpose[jac] . jac;
          jtR = Transpose[jac] . res;
          lamLm = 10.0^-6;
          While[lamLm <= 10.0^2 && !accepted,
            stepVec = Quiet[Check[LinearSolve[jtJ + lamLm IdentityMatrix[nTot + 1], -jtR], $Failed]];
            If[stepVec =!= $Failed && VectorQ[stepVec, NumericQ],
              stepS = stepVec[[1 ;; nTot]];
              stepP = stepVec[[nTot + 1]];
              sScale = Min[1.0, 0.15 / Max[Max[Abs[stepS]], 10.0^-12], 0.5 / Max[Abs[stepP], 10.0^-12]];
              candS = sVec + sScale stepS;
              candP = pLog + sScale stepP;
              resCand = evalRes[candS, candP, False][[1]];
              If[Norm[resCand] < normR,
                sVec = candS; pLog = candP; accepted = True; Break[]
              ];
            ];
            lamLm *= 10.0;
          ];
        ];
        If[!accepted, Break[]];
        ,
        {it, 1, 120}
      ];
    ];

    {res, jac, parSol, sMin, sPls, kM, kP, betaM, betaP, fV, dfV, kV, dkV, ueV, dueV, spV, s2V, apV} =
      evalRes[sVec, pLog, False];
    maxR = Max[Abs[res]];
    If[maxR < 10.0^-11, converged = True];

    (* Reconstruct warp profile A(w) normalized at A_max = 0 via 6th-order cumulative integration *)
    aV = ops["cumFwd"] . apV;
    idxPeak = First[Ordering[aV, -1]];
    aPeak = aV[[idxPeak]];
    aV = aV - aPeak;
    wPeak = w[[idxPeak]];
    e2A = Exp[2.0 aV];
    e4A = Exp[4.0 aV];

    (* Exact physical observables & invariants using 6th-order intW quadrature *)
    kM = apV[[1]];
    kP = -apV[[nTot]];
    kAvg = 0.5 (kM + kP);
    kEff = If[kM > 0.0 && kP > 0.0, 2.0 kM kP / (kM + kP), Null];
    sigWall = intW . (kV * spV^2);
    hGrad = 2.0 (intW . (Abs[w] * kV * spV^2)) / Max[sigWall, 10.0^-30];
    wallCent = (intW . (w * e2A * kV * spV^2)) / Max[intW . (e2A * kV * spV^2), 10.0^-30];
    mplBox = intW . e2A;
    mplTail = If[kM > 0.0 && kP > 0.0, e2A[[1]] / (2.0 kM) + e2A[[nTot]] / (2.0 kP), Null];
    mplTot = If[mplTail =!= Null, mplBox + mplTail, Null];
    lAdSOverH = If[kM > 0.0 && kP > 0.0, (1.0 / kAvg) / hGrad, Null];

    hamV = 6.0 m50 apV^2 - 0.5 kV spV^2 + ueV;
    hamScale = Max[6.0 m50 Max[Abs[kM], Abs[kP]]^2, Max[0.5 kV spV^2], 10.0^-12];
    hamRelMax = Max[Abs[hamV]] / hamScale;
    coreHamRel = Abs[hamV[[iMid]]] / hamScale;
    srErr = Abs[(kM + kP) - sigWall / (3.0 m50)] / Max[Abs[sigWall / (3.0 m50)], 10.0^-30];
    (* Independent vacuum-potential sum rule using Sqrt[-U_E(s_pm)/(6 M)] & composite trapezoid + analytic exterior tail (R2-M2) *)
    kVacM = Sqrt[Max[-ueFn[{sMin}, parSol][[1, 1]] / (6.0 m50), 10.0^-30]];
    kVacP = Sqrt[Max[-ueFn[{sPls}, parSol][[1, 1]] / (6.0 m50), 10.0^-30]];
    sigTailExt = 0.5 (kV[[1]] betaM (sVec[[1]] - sMin)^2 + kV[[nTot]] betaP (sVec[[nTot]] - sPls)^2);
    sigTrapz = trapzVec[kV * spV^2, dw] + sigTailExt;
    indepVacSrErr = Abs[(kVacM + kVacP) - sigTrapz / (3.0 m50)] / Max[kVacM + kVacP, 10.0^-30];
    drErr = Abs[(kM - kP) - ((-ueFn[{sMin}, parSol][[1, 1]]) - (-ueFn[{sPls}, parSol][[1, 1]])) / (2.0 sigWall)] / Max[Abs[kM + kP], 10.0^-30];

    (* Stronger R4-C1 concavity Planck lower bounds *)
    boxLb = If[kM > 0.0 && kP > 0.0,
      (1.0 - Exp[-2.0 kM (lDom + wPeak)]) / (2.0 kM) + (1.0 - Exp[-2.0 kP (lDom - wPeak)]) / (2.0 kP),
      Null
    ];
    totLb = If[kEff =!= Null, 1.0 / kEff, Null];

    <|
      "converged" -> converged, "maxResidual" -> maxR,
      "newtonFailCount" -> newtonFailCount, "lmFallbackCount" -> lmFallbackCount,
      "nHalf" -> nHalf, "nTot" -> nTot, "lDom" -> N[lDom], "dw" -> dw,
      "eqParam" -> parSol, "sMin" -> sMin, "sPls" -> sPls, "betaMin" -> betaM, "betaPls" -> betaP,
      "kMinus" -> kM, "kPlus" -> kP, "kAvg" -> kAvg, "kEff" -> kEff, "kPlusOverKMinus" -> kP / kM,
      "fMinus" -> fV[[1]], "fPlus" -> fV[[nTot]], "fMinusOverFPlus" -> fV[[1]] / fV[[nTot]],
      "kAt0" -> kV[[iMid]], "ueAt0" -> ueV[[iMid]], "apAt0" -> apV[[iMid]], "spAt0" -> spV[[iMid]],
      "sigWall" -> sigWall, "sigWallTrapzPlusTail" -> sigTrapz,
      "hGradRed" -> hGrad, "hGradPhys" -> hGrad * scaleWPhys,
      "lAdSOverH" -> lAdSOverH, "wWarpPeak" -> wPeak, "wallCentroid" -> wallCent,
      "mplBox" -> mplBox, "mplTot" -> mplTot, "mplBoxLb" -> boxLb, "mplTotLb" -> totLb,
      "concavBoxOk" -> If[boxLb =!= Null, mplBox >= boxLb, True],
      "concavTotOk" -> If[totLb =!= Null, mplTot >= totLb, True],
      "hamRelMax" -> hamRelMax, "coreHamRel" -> coreHamRel,
      "sumRuleReconRelErr" -> srErr, "indepVacSumRuleRelErr" -> indepVacSrErr, "diffRuleRelErr" -> drErr,
      "w" -> w, "s" -> sVec, "sp" -> spV, "a" -> aV, "ap" -> apV, "f" -> fV, "k" -> kV, "cumFwd" -> ops["cumFwd"]
    |>
  ];

  (* Bulk-vacuum-aligned photon zero mode, quartic O(F^4), & NEW two-sided asymmetric Bessel DtN test *)
  solvePhotonAndDtnOnBvp[bvp_Association, mod_Association, runDtn_: True] := Module[
    {w = bvp["w"], dw = bvp["dw"], nTot = bvp["nTot"], s = bvp["s"], a = bvp["a"], f = bvp["f"],
     sM = bvp["sMin"], sP = bvp["sPls"], bM = bvp["betaMin"], bP = bvp["betaPls"],
     kM = bvp["kMinus"], kP = bvp["kPlus"],
     z4V, wGam, iGamBox, iGamTail, iGamTot, posIdx, wA, waA, e2AA, pA, pAh, nA,
     diagPh, offPh, wmPh, invSph, hPhSym, esPh, evPh, psiRaw, psiPhA, psiPh,
     xBv, xFv, jBv, jFv, wQuart, cFq4, cGq4, ratioQ4, absDevQ4,
     wQuad, cFQuad, cGQuad, ratioQuad, xFMax, jFMin, schLowBound,
     nuM, nuP, dtnImpedanceFn, debyeCheckErr, solveDtnGreenSpan, solveDtnGreen,
     qList = {10.0^-4, 10.0^-3, 10.0^-2, 10.0^-1},
     gDtnL36, gDtnL28, gNeumL36, gDirL36, kIrPole, diffL28v36, diffNeumHi, diffDirHi,
     lDisc = 9.5, qDisc = 0.1, wCutLeft, wCutRight, tailFracDisc,
     errDtnDisc, errNeumDisc, errDirDisc, errWrongSignDisc,
     schurFluxLRelErr, schurFluxRRelErr, schurGreenReconRelErr},

    z4V = (((s - sM) (sP - s)) / (-sM sP))^2;
    wGam = z4V * f^(-1.0/3.0);
    iGamBox = trapzVec[wGam, dw];
    iGamTail = First[wGam] / (2.0 bM) + Last[wGam] / (2.0 bP);
    iGamTot = iGamBox + iGamTail;

    posIdx = Flatten[Position[wGam, v_ /; v > 10.0^-14]];
    wA = w[[posIdx]]; waA = wGam[[posIdx]]; e2AA = Exp[2.0 a[[posIdx]]];
    pA = e2AA * waA;
    pAh = 0.5 (Most[pA] + Rest[pA]);
    nA = Length[wA];
    diagPh = ConstantArray[0.0, nA];
    diagPh[[1 ;; -2]] += pAh / dw^2;
    diagPh[[2 ;; -1]] += pAh / dw^2;
    offPh = -pAh / dw^2;
    wmPh = waA;
    wmPh[[1]] *= 0.5; wmPh[[-1]] *= 0.5;
    invSph = 1.0 / Sqrt[wmPh];
    hPhSym = SparseArray[
      {
        Band[{1, 1}] -> diagPh * invSph^2,
        Band[{1, 2}] -> offPh * Most[invSph] * Rest[invSph],
        Band[{2, 1}] -> offPh * Most[invSph] * Rest[invSph]
      },
      {nA, nA}
    ];
    {esPh, evPh} = Eigensystem[Normal[hPhSym]];
    Module[{idx0 = First[Ordering[esPh, 1]]},
      psiRaw = evPh[[idx0]] * invSph;
      If[psiRaw[[Ceiling[nA / 2]]] < 0.0, psiRaw = -psiRaw];
      psiPhA = psiRaw / Sqrt[trapzVec[waA * psiRaw^2, dw]];
      psiPh = ConstantArray[0.0, nTot];
      psiPh[[posIdx]] = psiPhA;
      esPh = esPh[[idx0]];
    ];

    (* Exact Stage-C physical quartic EM projection W_4 = Z_4 F e^{-4A} psi_0^4 *)
    {xBv, xFv} = mod["splitMasses"][s, bvp["eqParam"]];
    jBv = jm12Vec[xBv];
    jFv = jm12Vec[xFv];
    wQuart = z4V * f * Exp[-4.0 a] * psiPh^4;
    cFq4 = trapzVec[wQuart * (k1Sc jBv + k1Di jFv), dw];
    cGq4 = trapzVec[wQuart * (k2Sc jBv + k2Di jFv), dw];
    ratioQ4 = cGq4 / cFq4;
    absDevQ4 = Abs[ratioQ4 - 1.0];

    wQuad = wGam * psiPh^2;
    cFQuad = trapzVec[wQuad * (k1Sc jBv + k1Di jFv), dw];
    cGQuad = trapzVec[wQuad * (k2Sc jBv + k2Di jFv), dw];
    ratioQuad = cGQuad / cFQuad;

    (* Exact preparation-specific V2B Schwinger lower bound on [sMin, sPls] *)
    xFMax = Max[xFv];
    jFMin = jm12Fn[xFMax];
    schLowBound = (jm12Fn[x0] + 14.0 jFMin) / (7.0 jm12Fn[x0] + 8.0 jFMin);

    (* Exact two-sided asymmetric infinite-exterior x^{nu_s} K_{nu_s}(x) Bessel DtN photon test:
       nu_- = 1 + beta_-/k_- != nu_+ = 1 + beta_+/k_+, evaluated directly with 50-digit Wolfram BesselK. *)
    nuM = 1.0 + bM / kM;
    nuP = 1.0 + bP / kP;

    dtnImpedanceFn[qVal_, kSide_, nuSide_, aEnd_] := Module[
      {qH = SetPrecision[qVal, 50], kH = SetPrecision[kSide, 50],
       nuH = SetPrecision[nuSide, 50], eNegA = Exp[-SetPrecision[aEnd, 50]], xH, ratH},
      (* On the physical warp A(w) ~ aEnd - kSide (|w| - L), x = (q / kSide) Exp[-A(w)] *)
      xH = (qH / kH) * eNegA;
      ratH = BesselK[nuH - 1, xH] / BesselK[nuH, xH];
      N[qH * eNegA * ratH]
    ];

    (* Verify 50-digit BesselK ratio identity K_{nu-1}/K_{nu} against exact recurrence across 4 (nu, x) pairs *)
    debyeCheckErr = Max[Table[
      Module[{nuH = SetPrecision[pair[[1]], 50], xH = SetPrecision[pair[[2]], 50], r1, r2},
        r1 = BesselK[nuH - 1, xH] / BesselK[nuH, xH];
        r2 = BesselK[nuH + 1, xH] / BesselK[nuH, xH] - 2 nuH / xH;
        N[Abs[r1 - r2] / Abs[r1]]
      ],
      {pair, {{nuM, 0.1 / kM}, {nuM, 0.01 / kM}, {nuP, 0.1 / kP}, {nuP, 0.01 / kP}}}
    ]];

    solveDtnGreenSpan[iLo_Integer, iHi_Integer, bcType_String, qVal_, customFlux_: Null] := Module[
      {idxC = Range[iLo, iHi], wC, aC, wgC, pC, pCh, nC, dV, oV, wmV, matA, rhsV, gSol, iCent, impL, impR},
      wC = w[[idxC]]; aC = a[[idxC]]; wgC = wGam[[idxC]];
      pC = Exp[2.0 aC] * wgC;
      pCh = 0.5 (Most[pC] + Rest[pC]);
      nC = Length[wC];
      dV = ConstantArray[0.0, nC];
      dV[[1 ;; -2]] += pCh / dw;
      dV[[2 ;; -1]] += pCh / dw;
      oV = -pCh / dw;
      wmV = wgC * dw;
      wmV[[1]] *= 0.5; wmV[[-1]] *= 0.5;
      dV += qVal^2 * wmV;
      Which[
        bcType === "DtN",
          impL = dtnImpedanceFn[qVal, kM, nuM, First[aC]];
          impR = dtnImpedanceFn[qVal, kP, nuP, Last[aC]];
          dV[[1]] += First[pC] * impL;
          dV[[-1]] += Last[pC] * impR;,
        bcType === "WrongSignDtN",
          impL = dtnImpedanceFn[qVal, kM, nuM, First[aC]];
          impR = dtnImpedanceFn[qVal, kP, nuP, Last[aC]];
          dV[[1]] -= First[pC] * impL;
          dV[[-1]] -= Last[pC] * impR;,
        bcType === "CustomFlux",
          dV[[1]] += customFlux[[1]];
          dV[[-1]] += customFlux[[2]];,
        bcType === "Dirichlet",
          dV[[1]] = 1.0; dV[[-1]] = 1.0;
          oV[[1]] = 0.0; oV[[-1]] = 0.0;
      ];
      matA = SparseArray[{Band[{1, 1}] -> dV, Band[{1, 2}] -> oV, Band[{2, 1}] -> oV}, {nC, nC}];
      (* Unit-normalized core source localized at w = 0 *)
      iCent = First[Ordering[Abs[wC], 1]];
      rhsV = ConstantArray[0.0, nC];
      rhsV[[iCent]] = 1.0;
      gSol = LinearSolve[matA, rhsV];
      iGamTot * qVal^2 * gSol[[iCent]]
    ];

    solveDtnGreen[lCut_, bcType_String, qVal_] := Module[{iLo, iHi},
      iLo = First[Ordering[Abs[w + lCut], 1]];
      iHi = First[Ordering[Abs[w - lCut], 1]];
      solveDtnGreenSpan[iLo, iHi, bcType, qVal]
    ];

    If[runDtn,
      gDtnL36 = Table[solveDtnGreen[36.0, "DtN", qv], {qv, qList}];
      gDtnL28 = Table[solveDtnGreen[28.0, "DtN", qv], {qv, qList}];
      gNeumL36 = Table[solveDtnGreen[36.0, "Neumann", qv], {qv, qList}];
      gDirL36 = Table[solveDtnGreen[36.0, "Dirichlet", qv], {qv, qList}];

      kIrPole = gDtnL36[[1]];
      diffL28v36 = Max[Abs[gDtnL28 - gDtnL36] / Abs[gDtnL36]];
      diffNeumHi = Max[Abs[gNeumL36[[3 ;; 4]] - gDtnL36[[3 ;; 4]]] / Abs[gDtnL36[[3 ;; 4]]]];
      diffDirHi = Max[Abs[gDirL36[[3 ;; 4]] - gDtnL36[[3 ;; 4]]] / Abs[gDtnL36[[3 ;; 4]]]];

      (* Common-node truncated-box DtN discrimination test (resolving R2-M1): pick ONE exact grid node
         index per side (iCutL, iCutR -> realized wCutLeft, wCutRight) shared identically by the truncated
         Green-function solve AND the exterior Schur-complement flux calculation on [1..iCutL] and [iCutR..nTot]. *)
      Module[{iCutL, iCutR, idxD, gRefD, gDtnD, gNeumD, gDirD, gWrongD, gSchurD, idxL, idxR,
              extFluxFn, schurL, schurR, bessL, bessR},
        iCutL = First[Ordering[Abs[w + lDisc], 1]];
        iCutR = First[Ordering[Abs[w - lDisc], 1]];
        wCutLeft = w[[iCutL]];
        wCutRight = w[[iCutR]];
        idxD = Range[iCutL, iCutR];
        tailFracDisc = 1.0 - trapzVec[wGam[[idxD]], dw] / iGamTot;
        gRefD = gDtnL36[[4]];
        gDtnD = solveDtnGreenSpan[iCutL, iCutR, "DtN", qDisc];
        gNeumD = solveDtnGreenSpan[iCutL, iCutR, "Neumann", qDisc];
        gDirD = solveDtnGreenSpan[iCutL, iCutR, "Dirichlet", qDisc];
        gWrongD = solveDtnGreenSpan[iCutL, iCutR, "WrongSignDtN", qDisc];
        errDtnDisc = Abs[gDtnD - gRefD] / Abs[gRefD];
        errNeumDisc = Abs[gNeumD - gRefD] / Abs[gRefD];
        errDirDisc = Abs[gDirD - gRefD] / Abs[gRefD];
        errWrongSignDisc = Abs[gWrongD - gRefD] / Abs[gRefD];

        (* Independent exterior Schur-complement flux at exact shared boundary node (iCutL / iCutR) *)
        extFluxFn[idxExt_List, bdyAtEnd_] := Module[
          {aE = a[[idxExt]], wgE = wGam[[idxExt]], pE, pEh, nE, dE, oE, wmE,
           intRange, dInt, oInt, matInt, rhsInt, uInt, uFull, impOut},
          pE = Exp[2.0 aE] * wgE;
          pEh = 0.5 (Most[pE] + Rest[pE]);
          nE = Length[idxExt];
          dE = ConstantArray[0.0, nE];
          dE[[1 ;; -2]] += pEh / dw;
          dE[[2 ;; -1]] += pEh / dw;
          oE = -pEh / dw;
          wmE = wgE * dw;
          wmE[[1]] *= 0.5; wmE[[-1]] *= 0.5;
          dE += qDisc^2 * wmE;
          (* Include outer L=36 DtN impedance so Schur complement matches full-box gDtnL36 identically *)
          If[bdyAtEnd,
            impOut = dtnImpedanceFn[qDisc, kM, nuM, First[aE]];
            dE[[1]] += First[pE] * impOut;,
            impOut = dtnImpedanceFn[qDisc, kP, nuP, Last[aE]];
            dE[[nE]] += Last[pE] * impOut;
          ];
          (* Eliminate all exterior nodes (1..nE-1 if bdyAtEnd, or 2..nE if !bdyAtEnd) with u(cut)=1 *)
          If[bdyAtEnd,
            intRange = Range[1, nE - 1];
            dInt = dE[[intRange]];
            oInt = oE[[1 ;; nE - 2]];
            matInt = SparseArray[{Band[{1, 1}] -> dInt, Band[{1, 2}] -> oInt, Band[{2, 1}] -> oInt}, {nE - 1, nE - 1}];
            rhsInt = ConstantArray[0.0, nE - 1];
            rhsInt[[-1]] = -oE[[nE - 1]];
            uInt = LinearSolve[matInt, rhsInt];
            uFull = Append[uInt, 1.0];
            dE[[nE]] * uFull[[nE]] + oE[[nE - 1]] * uFull[[nE - 1]],
            intRange = Range[2, nE];
            dInt = dE[[intRange]];
            oInt = oE[[2 ;; nE - 1]];
            matInt = SparseArray[{Band[{1, 1}] -> dInt, Band[{1, 2}] -> oInt, Band[{2, 1}] -> oInt}, {nE - 1, nE - 1}];
            rhsInt = ConstantArray[0.0, nE - 1];
            rhsInt[[1]] = -oE[[1]];
            uInt = LinearSolve[matInt, rhsInt];
            uFull = Prepend[uInt, 1.0];
            dE[[1]] * uFull[[1]] + oE[[1]] * uFull[[2]]
          ]
        ];
        idxL = Range[1, iCutL];
        idxR = Range[iCutR, nTot];
        schurL = extFluxFn[idxL, True];
        schurR = extFluxFn[idxR, False];
        gSchurD = solveDtnGreenSpan[iCutL, iCutR, "CustomFlux", qDisc, {schurL, schurR}];
        schurGreenReconRelErr = Abs[gSchurD - gRefD] / Abs[gRefD];
        bessL = Exp[2.0 a[[iCutL]]] * wGam[[iCutL]] * dtnImpedanceFn[qDisc, kM, nuM, a[[iCutL]]];
        bessR = Exp[2.0 a[[iCutR]]] * wGam[[iCutR]] * dtnImpedanceFn[qDisc, kP, nuP, a[[iCutR]]];
        schurFluxLRelErr = Abs[bessL - schurL] / Abs[schurL];
        schurFluxRRelErr = Abs[bessR - schurR] / Abs[schurR];
      ];,
      gDtnL36 = {}; gDtnL28 = {}; kIrPole = Null; diffL28v36 = Null; diffNeumHi = Null; diffDirHi = Null;
      wCutLeft = Null; wCutRight = Null; tailFracDisc = Null;
      errDtnDisc = Null; errNeumDisc = Null; errDirDisc = Null; errWrongSignDisc = Null;
      schurFluxLRelErr = Null; schurFluxRRelErr = Null; schurGreenReconRelErr = Null;
    ];

    Module[{epsCurv = 10.0^-6, parCurv = bvp["eqParam"], d2UM, d2UP, kM0, kP0,
            d2ChiM, d2ChiP, ratCurvM, ratCurvP},
      d2UM = (mod["ueDerivs"][{sM + epsCurv}, parCurv][[2, 1]] - mod["ueDerivs"][{sM - epsCurv}, parCurv][[2, 1]]) / (2.0 epsCurv);
      d2UP = (mod["ueDerivs"][{sP + epsCurv}, parCurv][[2, 1]] - mod["ueDerivs"][{sP - epsCurv}, parCurv][[2, 1]]) / (2.0 epsCurv);
      kM0 = mod["kDerivs"][{sM}, parCurv][[3, 1]];
      kP0 = mod["kDerivs"][{sP}, parCurv][[3, 1]];
      d2ChiM = d2UM / kM0;
      d2ChiP = d2UP / kP0;
      ratCurvM = d2ChiM / (12.0 kM^2);
      ratCurvP = d2ChiP / (12.0 kP^2);

      <|
        "phM0Sq" -> esPh, "iGamBox" -> iGamBox, "iGamTail" -> iGamTail, "iGamTot" -> iGamTot,
        "minQuarticExp" -> Min[2.0 bM - 4.0 kM, 2.0 bP - 4.0 kP],
        "d2UEdChi2Minus" -> d2ChiM, "d2UEdChi2Plus" -> d2ChiP,
        "quarticCurvRatioMinus" -> ratCurvM, "quarticCurvRatioPlus" -> ratCurvP,
        "cGOverCFQuartic" -> ratioQ4, "absQuarticDev" -> absDevQ4,
        "cGOverCFQuadDiag" -> ratioQuad, "schLowBoundV2B" -> schLowBound,
        "nuMinus" -> nuM, "nuPlus" -> nuP, "besselRecCheckErr" -> debyeCheckErr,
        "qList" -> qList, "dtnL36" -> gDtnL36, "dtnL28" -> gDtnL28,
        "kIrAtQ1eMinus4" -> kIrPole, "dtnL28VsL36MaxRel" -> diffL28v36,
        "dtnVsNeumHiQRel" -> diffNeumHi, "dtnVsDirHiQRel" -> diffDirHi,
        "lDiscCut" -> lDisc, "wCutLeft" -> wCutLeft, "wCutRight" -> wCutRight,
        "qDiscTest" -> qDisc, "tailFracAtLDisc" -> tailFracDisc,
        "dtnErrAtLDisc" -> errDtnDisc, "neumErrAtLDisc" -> errNeumDisc,
        "dirErrAtLDisc" -> errDirDisc, "wrongSignErrAtLDisc" -> errWrongSignDisc,
        "schurFluxLeftRelErr" -> schurFluxLRelErr, "schurFluxRightRelErr" -> schurFluxRRelErr,
        "schurGreenReconRelErr" -> schurGreenReconRelErr,
        "psiPh0" -> psiPh
      |>
    ]
  ];

  (* Single square (N-2)x(N-2) mutually-adjoint 4th-order Wilson-Dirac SVD + chiral TT Green *)
  solveDiracAndTtOnBvp[bvp_Association, psiPh0_] := Module[
    {w = bvp["w"], dw = bvp["dw"], nTot = bvp["nTot"], s = bvp["s"], a = bvp["a"], f = bvp["f"],
     e4A, e2A, e4Ah, diagTt, offTt, wmTt, invStt, hTtSym, esTt, evTt, h0Raw, h0,
     mV, mInt, mI, eA2I, d1O4, l1Dir, w4Wil, dMat, uSvd, sSvd, vSvd,
     mD0, mD1, vLRaw, vRRaw, resLR, resRL, chiL, chiR,
     edgeMask, edgeL, edgeR, smoothL, smoothR, poincareLb,
     wLMean, wRMean, qL, qR, g0L, g0R, rhsL, rhsR, gTtRatio, gIr, gUv, ttBound},

    e4A = Exp[4.0 a]; e2A = Exp[2.0 a];
    e4Ah = 0.5 (Most[e4A] + Rest[e4A]);
    diagTt = ConstantArray[0.0, nTot];
    diagTt[[1 ;; -2]] += e4Ah / dw^2;
    diagTt[[2 ;; -1]] += e4Ah / dw^2;
    offTt = -e4Ah / dw^2;
    wmTt = e2A; wmTt[[1]] *= 0.5; wmTt[[-1]] *= 0.5;
    invStt = 1.0 / Sqrt[wmTt];
    hTtSym = SparseArray[
      {Band[{1, 1}] -> diagTt * invStt^2,
       Band[{1, 2}] -> offTt * Most[invStt] * Rest[invStt],
       Band[{2, 1}] -> offTt * Most[invStt] * Rest[invStt]},
      {nTot, nTot}
    ];
    {esTt, evTt} = Eigensystem[Normal[hTtSym]];
    Module[{idx0 = First[Ordering[esTt, 1]]},
      h0Raw = evTt[[idx0]] * invStt;
      If[h0Raw[[Ceiling[nTot / 2]]] < 0.0, h0Raw = -h0Raw];
      h0 = h0Raw / Sqrt[trapzVec[e2A * h0Raw^2, dw]];
      esTt = esTt[[idx0]];
    ];

    mV = diracMb * (1.0 - 2.0 (s / sB)^2) * f^(-1.0/3.0);
    mInt = nTot - 2;
    mI = mV[[2 ;; -2]];
    eA2I = Exp[0.5 a[[2 ;; -2]]];
    d1O4 = Normal[SparseArray[
      {Band[{1, 2}] -> 8.0 / (12.0 dw), Band[{2, 1}] -> -8.0 / (12.0 dw),
       Band[{1, 3}] -> -1.0 / (12.0 dw), Band[{3, 1}] -> 1.0 / (12.0 dw)},
      {mInt, mInt}
    ]];
    l1Dir = Normal[SparseArray[
      {Band[{1, 1}] -> -2.0, Band[{1, 2}] -> 1.0, Band[{2, 1}] -> 1.0},
      {mInt, mInt}
    ]];
    w4Wil = -(diracWilsonR / 8.0) (l1Dir . l1Dir);
    dMat = Outer[Times, eA2I, eA2I] * (d1O4 + DiagonalMatrix[mI] + w4Wil);

    {uSvd, sSvd, vSvd} = SingularValueDecomposition[dMat];
    mD0 = sSvd[[mInt, mInt]];
    mD1 = sSvd[[mInt - 1, mInt - 1]];
    vLRaw = vSvd[[All, mInt]];
    vRRaw = uSvd[[All, mInt]];
    resLR = Norm[dMat . vLRaw - mD0 * vRRaw];
    resRL = Norm[Transpose[dMat] . vRRaw - mD0 * vLRaw];

    chiL = Join[{0.0}, vLRaw, {0.0}];
    chiR = Join[{0.0}, vRRaw, {0.0}];
    If[chiL[[First[Ordering[Abs[chiL], -1]]]] < 0.0, chiL = -chiL; chiR = -chiR];
    chiL = chiL / Sqrt[trapzVec[chiL^2, dw]];
    chiR = chiR / Sqrt[trapzVec[chiR^2, dw]];

    edgeMask = Boole[Abs[#] >= 0.9 bvp["lDom"]] & /@ w;
    edgeL = trapzVec[chiL^2 * edgeMask, dw];
    edgeR = trapzVec[chiR^2 * edgeMask, dw];
    smoothL = Norm[Differences[chiL]] / Max[Norm[chiL], 10.0^-30];
    smoothR = Norm[Differences[chiR]] / Max[Norm[chiR], 10.0^-30];
    poincareLb = 2.0 Sin[N[Pi] / (2.0 (mInt + 1.0))];

    wLMean = trapzVec[w * chiL^2, dw];
    wRMean = trapzVec[w * chiR^2, dw];
    qL = trapzVec[chiL^2 * psiPh0, dw];
    qR = trapzVec[chiR^2 * psiPh0, dw];
    g0L = trapzVec[chiL^2 * h0, dw];
    g0R = trapzVec[chiR^2 * h0, dw];

    rhsL = chiL^2; rhsL[[1]] *= 0.5; rhsL[[-1]] *= 0.5;
    rhsR = chiR^2; rhsR[[1]] *= 0.5; rhsR[[-1]] *= 0.5;
    gTtRatio[pMom_] := Module[{matT, gLf, gRf, gLL, gRR},
      matT = SparseArray[
        {Band[{1, 1}] -> diagTt + pMom^2 * wmTt, Band[{1, 2}] -> offTt, Band[{2, 1}] -> offTt},
        {nTot, nTot}
      ];
      gLf = LinearSolve[matT, rhsL];
      gRf = LinearSolve[matT, rhsR];
      gLL = trapzVec[chiL^2 * gLf, dw];
      gRR = trapzVec[chiR^2 * gRf, dw];
      gLL / gRR
    ];
    gIr = gTtRatio[10.0^-6];
    gUv = gTtRatio[ttUvPRed];
    ttBound = nTot * Exp[4.0 bvp["lDom"] * Max[bvp["kMinus"], bvp["kPlus"]]];

    <|
      "ttM0Sq" -> esTt, "mD0" -> mD0, "mD1" -> mD1,
      "diracResLR" -> resLR, "diracResRL" -> resRL,
      "edgeWeightL" -> edgeL, "edgeWeightR" -> edgeR,
      "smoothnessL" -> smoothL, "smoothnessR" -> smoothR, "poincareLb" -> poincareLb,
      "wLMean" -> wLMean, "wRMean" -> wRMean,
      "qLOverQR" -> qL / qR, "gLOverGR" -> g0L / g0R,
      "gTtIR" -> gIr, "gTtUV" -> gUv, "deltaGTTUV" -> gUv - 1.0,
      "ttSourceBound" -> ttBound
    |>
  ];

  (* High-working-precision imaginary-axis spectral integral for asymmetric two-sided RS2 crossover *)
  evalRs2SpectralIntegral[kM_, kP_, wpVal_: 24, customRatios_: Automatic, returnHpGam_: False] := Module[
    {kMH = SetPrecision[kM, wpVal + 8], kPH = SetPrecision[kP, wpVal + 8], kEffH, lEffH,
     ratios = If[customRatios === Automatic, {1/100, 1/10, 1, 10, 100, 1000}, customRatios],
     pgVal = Min[wpVal - 10, 22], agVal = Min[wpVal - 8, 24], rows, gamHpList, rBessC},
    kEffH = 2 kMH kPH / (kMH + kPH);
    lEffH = 1 / kEffH;
    rBessC[z_] := BesselK[1, z] / BesselK[2, z];
    gamHpList = {};
    rows = Table[
      Module[{rH = SetPrecision[rat, wpVal + 8] * lEffH, g4H, kkOverG4, kkH, g5H, phiH, psiH, gamH, xInt},
        g4H = kEffH / (2 Pi rH);
        kkOverG4 = (2 / (Pi rH kEffH)) * NIntegrate[
          Exp[-xInt] * Re[1 / (rBessC[I xInt / (rH kMH)] + rBessC[I xInt / (rH kPH)])],
          {xInt, 0, Infinity},
          WorkingPrecision -> wpVal, PrecisionGoal -> pgVal, AccuracyGoal -> agVal, MaxRecursion -> 20
        ];
        kkH = g4H * kkOverG4;
        g5H = g4H + kkH;
        phiH = -(4/3) g5H + (1/3) g4H;
        psiH = -(2/3) g5H - (1/3) g4H;
        gamH = psiH / phiH;
        AppendTo[gamHpList, gamH];
        <|
          "r_over_l_eff" -> N[rat], "r" -> N[rH],
          "g4_term" -> N[g4H], "kk_term" -> N[kkH], "phi_pot" -> N[phiH], "psi_pot" -> N[psiH],
          "gamma_ppn" -> N[gamH]
        |>
      ],
      {rat, ratios}
    ];
    If[returnHpGam, Return[gamHpList]];
    <|
      "working_precision" -> wpVal, "precision_goal" -> pgVal, "accuracy_goal" -> agVal,
      "k_minus" -> N[kM], "k_plus" -> N[kP], "k_eff" -> N[kEffH], "l_eff" -> N[lEffH],
      "gamma_uv_0p01" -> First[rows]["gamma_ppn"],
      "gamma_mid_1p0" -> rows[[Min[3, Length[rows]], "gamma_ppn"]],
      "gamma_ir_1000" -> Last[rows]["gamma_ppn"],
      "radii" -> rows
    |>
  ];

  (* ==========================================================================
     W01: Independent Wolfram Coupled 5D BVP & 4-Point Zero-Lift Continuation
     ========================================================================== *)
  mZeroEps = makeV2BModel[0.08, 0.80, 0.0];
  mArch2 = makeV2BModel[0.10, 0.50, 2.5*10.0^-3];

  (* Warm-start V2B_ZeroEps_AsymLocked via eps continuation 2.5e-3 -> 0.0 on resolved coarse grid (dw=0.12) *)
  Module[{solTmp = Null, epsSeq = {2.5*10.0^-3, 1.0*10.0^-3, 4.0*10.0^-4, 1.0*10.0^-4, 2.0*10.0^-5, 5.0*10.0^-6, 1.0*10.0^-6, 0.0}, ev},
    Do[
      solTmp = solveV2BFullLineBvp[makeV2BModel[0.08, 0.80, ev], 301, 36.0, solTmp],
      {ev, epsSeq}
    ];
    bvpZeroCoarse = solTmp;
  ];
  bvpZeroFine = solveV2BFullLineBvp[mZeroEps, 451, 36.0, bvpZeroCoarse];
  bvpZeroBox2 = solveV2BFullLineBvp[mZeroEps, 551, 44.0, bvpZeroFine];
  bvpArch2Fine = solveV2BFullLineBvp[mArch2, 451, 36.0, Null];

  (* 4-point zero-lift asymmetry continuation at L=44, nHalf=361 (dw=0.122) with smooth intermediate steps *)
  Module[{prevA = bvpZeroBox2, curA, mA, d2U0, m0SqC, invVals, xLogA, yH,
          asymFull = {0.80, 0.725, 0.65, 0.575, 0.50, 0.425, 0.35}, recA = <||>, aVal},
    Do[
      mA = makeV2BModel[0.08, aVal, 0.0];
      curA = solveV2BFullLineBvp[mA, 361, 44.0, prevA];
      prevA = curA;
      If[MemberQ[asymList, aVal],
        d2U0 = (mA["ueDerivs"][{10.0^-6}, curA["eqParam"]][[2, 1]] - mA["ueDerivs"][{-10.0^-6}, curA["eqParam"]][[2, 1]]) / (2.0*10.0^-6);
        m0SqC = d2U0 / curA["kAt0"];
        recA[aVal] = <|
          "asym_ratio" -> aVal, "converged" -> curA["converged"],
          "eq_param" -> curA["eqParam"], "h_grad_red" -> curA["hGradRed"],
          "l_ads_over_h" -> curA["lAdSOverH"], "ap_at_0" -> curA["apAt0"],
          "sp_at_0" -> curA["spAt0"], "m0_sq_core" -> m0SqC, "ham_rel_max" -> curA["hamRelMax"]
        |>;
      ],
      {aVal, asymFull}
    ];
    asymCurve = Table[recA[aVal], {aVal, asymList}];
    xLogA = Log[Abs[#["ap_at_0"]]] & /@ asymCurve;
    yH = #["h_grad_red"] & /@ asymCurve;
    asymSlopePred = -2.0 / Sqrt[asymCurve[[1, "m0_sq_core"]]];
    asymSlopeFit = Covariance[xLogA, yH] / Variance[xLogA];
    invVals = yH + (2.0 / Sqrt[asymCurve[[1, "m0_sq_core"]]]) * xLogA;
    asymInvSpread = Max[invVals] - Min[invVals];
  ];

  w01Ok = (
    bvpZeroCoarse["converged"] && bvpZeroFine["converged"] && bvpZeroBox2["converged"] && bvpArch2Fine["converged"]
    && bvpZeroFine["hamRelMax"] < 10.0^-7 && bvpZeroFine["coreHamRel"] < 10.0^-8
    && bvpZeroFine["sumRuleReconRelErr"] < 10.0^-7 && bvpZeroFine["indepVacSumRuleRelErr"] < 10.0^-6
    && bvpZeroFine["diffRuleRelErr"] < 10.0^-7
    && bvpZeroFine["concavBoxOk"] && bvpZeroFine["concavTotOk"]
    && bvpArch2Fine["concavBoxOk"] && bvpArch2Fine["concavTotOk"]
    && Abs[bvpZeroFine["hGradRed"] - bvpZeroCoarse["hGradRed"]] / bvpZeroFine["hGradRed"] < 10.0^-4
    && Abs[bvpZeroBox2["hGradRed"] - bvpZeroFine["hGradRed"]] / bvpZeroFine["hGradRed"] < 10.0^-5
    && Abs[bvpZeroBox2["mplTot"] / bvpZeroFine["mplTot"] - 1.0] < 10.0^-4
    && And @@ (#["converged"] & /@ asymCurve)
    && Abs[asymSlopeFit / asymSlopePred - 1.0] < 0.01
    && asymInvSpread < 0.02
  );

  Global`umRecordNumeric[
    "W01", "B",
    "Independent Wolfram 7-point Vandermonde FD (6th-order interior / 5th-order boundary) coupled 5D BVP for V2B_ZeroEps_AsymLocked, V2B_Arch2Match, & 4-point zero-lift continuation",
    w01Ok,
    "ZeroEps H=" <> Global`umFmtReal[bvpZeroFine["hGradRed"], 5]
      <> " l/H=" <> Global`umFmtReal[bvpZeroFine["lAdSOverH"], 5]
      <> " ham=" <> Global`umFmtReal[bvpZeroFine["hamRelMax"], 3]
      <> " vacSR=" <> Global`umFmtReal[bvpZeroFine["indepVacSumRuleRelErr"], 3]
      <> " MplTot=" <> Global`umFmtReal[bvpZeroFine["mplTot"], 5]
      <> " (>lb " <> Global`umFmtReal[bvpZeroFine["mplTotLb"], 5] <> ")"
      <> " slope=" <> Global`umFmtReal[asymSlopeFit, 4] <> " vs " <> Global`umFmtReal[asymSlopePred, 4],
    "Independent native Wolfram 7-point Vandermonde FD (6th-order centered interior, 5th-order boundary 2nd-derivative) mixed analytic/FD Newton BVP (bareLam5=0, c4=0, epsCore=0); verifies independent vacuum-potential sum rule (trapezoid + tail vs Sqrt[-U_E(s_pm)/(6M)]) alongside cBack reconstruction consistency and stronger concavity bounds."
  ];

  (* ==========================================================================
     W02: Independent 3-Level Scalar Sturm-Liouville Stability
     ========================================================================== *)
  Module[{evalSlExactGauge},
    evalSlExactGauge[bvp_, mod_, hw_, nNodes_] := Module[
      {wB = bvp["w"], sIntp, spIntp, aIntp, apIntp, wG, dwG, wMid,
       sG, spG, aG, apG, kG, sMid, spMid, aMid, kMid, r2G, r2Mid, pHalf, qInt,
       diagV, offV, invSw, hSym, evs, vg, lv, denom, gRes},
      sIntp = Interpolation[Transpose[{wB, bvp["s"]}], Method -> "Spline", InterpolationOrder -> 5];
      spIntp = Interpolation[Transpose[{wB, bvp["sp"]}], Method -> "Spline", InterpolationOrder -> 5];
      aIntp = Interpolation[Transpose[{wB, bvp["a"]}], Method -> "Spline", InterpolationOrder -> 5];
      apIntp = Interpolation[Transpose[{wB, bvp["ap"]}], Method -> "Spline", InterpolationOrder -> 5];

      wG = N[Subdivide[-hw, hw, nNodes - 1]];
      dwG = wG[[2]] - wG[[1]];
      wMid = 0.5 (Most[wG] + Rest[wG]);
      sG = sIntp[wG]; spG = spIntp[wG]; aG = aIntp[wG]; apG = apIntp[wG];
      kG = mod["kDerivs"][sG, bvp["eqParam"]][[3]];
      sMid = sIntp[wMid]; spMid = spIntp[wMid]; aMid = aIntp[wMid];
      kMid = mod["kDerivs"][sMid, bvp["eqParam"]][[3]];

      r2G = kG * spG^2; r2Mid = kMid * spMid^2;
      (* Exact Giovannini gauge-invariant SL operator:
           -d_w(P(w) d_w v) + (2/(3 m50)) e^{-2A} v = m^2 Q(w) v,
         with P(w) = e^{-2A}/(K s'^2), Q(w) = e^{-4A}/(K s'^2), exact zero mode v_g = A'(w) *)
      pHalf = Exp[-2.0 aMid] / r2Mid;
      qInt = Exp[-4.0 aG[[2 ;; -2]]] / r2G[[2 ;; -2]];
      diagV = (pHalf[[1 ;; -2]] + pHalf[[2 ;; -1]]) / dwG^2 + (2.0 / (3.0 mod["m50"])) * Exp[-2.0 aG[[2 ;; -2]]];
      offV = -pHalf[[2 ;; -2]] / dwG^2;
      invSw = 1.0 / Sqrt[qInt];
      hSym = SparseArray[
        {Band[{1, 1}] -> diagV * invSw^2,
         Band[{1, 2}] -> offV * Most[invSw] * Rest[invSw],
         Band[{2, 1}] -> offV * Most[invSw] * Rest[invSw]},
        {nNodes - 2, nNodes - 2}
      ];
      evs = Sort[Eigenvalues[Normal[hSym]]];
      vg = apG;
      lv = -(pHalf[[2 ;; -1]] * (vg[[3 ;; -1]] - vg[[2 ;; -2]]) - pHalf[[1 ;; -2]] * (vg[[2 ;; -2]] - vg[[1 ;; -3]])) / dwG^2
           + (2.0 / (3.0 mod["m50"])) * Exp[-2.0 aG[[2 ;; -2]]] * vg[[2 ;; -2]];
      denom = Max[Norm[(2.0 / (3.0 mod["m50"])) * Exp[-2.0 aG[[2 ;; -2]]] * vg[[2 ;; -2]]], 10.0^-30];
      gRes = Norm[lv] / denom;
      <|
        "hw" -> N[hw], "nInterior" -> nNodes - 2, "dw" -> dwG, "minR2" -> Min[r2G],
        "m0Sq" -> evs[[1]], "m1Sq" -> evs[[2]], "m2Sq" -> evs[[3]],
        "gaugeRes" -> gRes
      |>
    ];
    slCoarse = evalSlExactGauge[bvpZeroFine, mZeroEps, 9.0, 801];
    slFine = evalSlExactGauge[bvpZeroFine, mZeroEps, 9.0, 1601];
    slExt = evalSlExactGauge[bvpZeroFine, mZeroEps, 13.0, 2001];
  ];

  slGaugeRef = slCoarse["gaugeRes"] / Max[slFine["gaugeRes"], 10.0^-30];
  slM0GridDiff = Abs[slFine["m0Sq"] - slCoarse["m0Sq"]] / Max[Abs[slFine["m0Sq"]], 10.0^-30];
  slM0ExtDiff = Abs[slExt["m0Sq"] - slFine["m0Sq"]] / Max[Abs[slFine["m0Sq"]], 10.0^-30];
  slMono3Ok = (slExt["m0Sq"] <= slFine["m0Sq"] && slExt["m1Sq"] <= slFine["m1Sq"] && slExt["m2Sq"] <= slFine["m2Sq"]);
  w02Ok = (slCoarse["m0Sq"] > 0.0 && slFine["m0Sq"] > 0.0 && slExt["m0Sq"] > 0.0
    && slMono3Ok && slM0GridDiff < 0.02 && slM0ExtDiff < 0.05
    && slFine["gaugeRes"] < 0.05 && slExt["gaugeRes"] < 0.05 && slGaugeRef > 3.5);

  Global`umRecordNumeric[
    "W02", "B",
    "Independent 3-level gauge-invariant scalar Sturm-Liouville stability on V2B_ZeroEps_AsymLocked (799/1599 hw=9, 1999 hw=13)",
    w02Ok,
    "m0^2(fine/ext)=" <> Global`umFmtReal[slFine["m0Sq"], 5] <> "/" <> Global`umFmtReal[slExt["m0Sq"], 5]
      <> " gRes=" <> Global`umFmtReal[slFine["gaugeRes"], 3] <> " (ref=" <> Global`umFmtReal[slGaugeRef, 3] <> "x)"
      <> " extShift=" <> Global`umFmtReal[slM0ExtDiff, 4] <> " mono3=" <> ToString[slMono3Ok],
    "Finite Dirichlet domains [-9,9] and [-13,13] on the Wolfram-solved V2B_ZeroEps background; infinite-domain scalar spectral gap remains open (S04)."
  ];

  (* ==========================================================================
     W03: Photon Zero Mode, Independent Schwinger Diagnostic, & Asymmetric DtN
     ========================================================================== *)
  phRes = solvePhotonAndDtnOnBvp[bvpZeroFine, mZeroEps];
  w03Ok = (
    Abs[phRes["phM0Sq"]] < 10.0^-10
    && phRes["iGamBox"] > 0.0 && phRes["iGamTail"] < 10.0^-20
    && phRes["minQuarticExp"] > 1.0
    && phRes["quarticCurvRatioMinus"] > 1.0 && phRes["quarticCurvRatioPlus"] > 1.0
    && phRes["absQuarticDev"] < 10.0^-4
    && phRes["schLowBoundV2B"] <= phRes["cGOverCFQuartic"] <= 1.0
    && phRes["besselRecCheckErr"] < 10.0^-15
    && Abs[phRes["kIrAtQ1eMinus4"] - 1.0] < 10.0^-5
    && phRes["dtnL28VsL36MaxRel"] < 10.0^-10
    && phRes["dtnVsNeumHiQRel"] < 10.0^-10
    && phRes["dtnVsDirHiQRel"] < 10.0^-10
    (* Common-node truncated-box DtN discrimination & Schur-complement verification (R2-M1) *)
    && phRes["tailFracAtLDisc"] > 10.0^-5
    && phRes["schurGreenReconRelErr"] < 10.0^-12
    && phRes["schurFluxLeftRelErr"] < 0.05 && phRes["schurFluxRightRelErr"] < 0.05
    && phRes["neumErrAtLDisc"] > 10.0^-6 && phRes["dirErrAtLDisc"] > 10.0^-6 && phRes["wrongSignErrAtLDisc"] > 10.0^-6
    && phRes["dtnErrAtLDisc"] < 0.25 * Min[phRes["neumErrAtLDisc"], phRes["dirErrAtLDisc"], phRes["wrongSignErrAtLDisc"]]
  );
  Global`umRecordNumeric[
    "W03", "B",
    "Independent Maxwell zero mode, independent 1-loop Schwinger matching diagnostic, & asymmetric x^{nu_s} K_{nu_s}(x) Bessel DtN photon test with common-node truncated-box discrimination",
    w03Ok,
    "I_gam=" <> Global`umFmtReal[phRes["iGamBox"], 5]
      <> " |cG/cF_Sch-1|=" <> Global`umFmtReal[phRes["absQuarticDev"], 3]
      <> " nu(-/+)=" <> Global`umFmtReal[phRes["nuMinus"], 5] <> "/" <> Global`umFmtReal[phRes["nuPlus"], 5]
      <> " kIr(1e-4)=" <> Global`umFmtReal[phRes["kIrAtQ1eMinus4"], 7]
      <> " cut(" <> Global`umFmtReal[phRes["wCutRight"], 4] <> ")_DtN/Wrong="
      <> Global`umFmtReal[phRes["dtnErrAtLDisc"], 2] <> "/" <> Global`umFmtReal[phRes["wrongSignErrAtLDisc"], 2]
      <> " schurRec=" <> Global`umFmtReal[phRes["schurGreenReconRelErr"], 2],
    "Classical determinant BI gives exact cG_BI/cF_BI=1 (V01); the Schwinger |cG/cF-1|=1.232e-5 is an independent 1-loop wall-mass constitutive diagnostic. BesselK evaluated internally at WP=50 on machine-precision background parameters (4-pair recurrence <1e-15); common-node cut wCut=+-9.52 confirms exact Schur-complement Green reconstruction (<1e-12), two-sided exterior flux match (<5% incl. subleading kink tail), and clean separation of true DtN from Neumann, Dirichlet, and flipped-sign impedances."
  ];

  (* ==========================================================================
     W04: Independent Mutually-Adjoint Square Dirac SVD & Chiral TT Green
     ========================================================================== *)
  Module[{phCoarse, phBox2},
    phCoarse = solvePhotonAndDtnOnBvp[bvpZeroCoarse, mZeroEps, False]["psiPh0"];
    phBox2 = solvePhotonAndDtnOnBvp[bvpZeroBox2, mZeroEps, False]["psiPh0"];
    dirCoarse = solveDiracAndTtOnBvp[bvpZeroCoarse, phCoarse];
    dirFine = solveDiracAndTtOnBvp[bvpZeroFine, phRes["psiPh0"]];
    dirBox2 = solveDiracAndTtOnBvp[bvpZeroBox2, phBox2];
  ];
  mD0GridDiff = Abs[dirFine["mD0"] - dirCoarse["mD0"]] / Max[Abs[dirFine["mD0"]], 10.0^-30];
  mD0BoxDiff = Abs[dirBox2["mD0"] - dirFine["mD0"]] / Max[Abs[dirFine["mD0"]], 10.0^-30];
  dGGridShift = Abs[dirFine["deltaGTTUV"] - dirCoarse["deltaGTTUV"]] / Max[Abs[dirFine["deltaGTTUV"]], 10.0^-12];
  dGBoxShift = Abs[dirBox2["deltaGTTUV"] - dirFine["deltaGTTUV"]] / Max[Abs[dirFine["deltaGTTUV"]], 10.0^-12];

  w04Ok = (
    Abs[dirFine["ttM0Sq"]] < 10.0^-10
    && dirFine["diracResLR"] < 10.0^-12 && dirFine["diracResRL"] < 10.0^-12
    && dirFine["edgeWeightL"] < 10.0^-15 && dirFine["edgeWeightR"] < 10.0^-15
    && dirFine["poincareLb"] < dirFine["smoothnessL"] < 0.5
    && dirFine["poincareLb"] < dirFine["smoothnessR"] < 0.5
    && dirFine["mD0"] < 10.0^-2 dirFine["mD1"]
    && mD0GridDiff < 0.05 && mD0BoxDiff < 10.0^-2
    && Abs[dirFine["qLOverQR"] - 1.0] < 10.0^-11 && Abs[dirFine["gLOverGR"] - 1.0] < 10.0^-11
    && Abs[dirFine["gTtIR"] - 1.0] < 10.0^-6
    && Abs[dirFine["deltaGTTUV"]] > 10.0^-3 && dGGridShift < 0.01 && dGBoxShift < 10.0^-3
    && (1.0 / dirFine["ttSourceBound"]) <= dirFine["gTtUV"] <= dirFine["ttSourceBound"]
  );
  Global`umRecordNumeric[
    "W04", "B",
    "Independent single square mutually-adjoint Dirac SVD (599/899/1099), edge/smoothness diagnostics, machine-precision universality (<1e-11 gate), & chiral TT Green",
    w04Ok,
    "mD0=" <> Global`umFmtReal[dirFine["mD0"], 4]
      <> " res=" <> Global`umFmtReal[Max[dirFine["diracResLR"], dirFine["diracResRL"]], 3]
      <> " edge=" <> Global`umFmtReal[Max[dirFine["edgeWeightL"], dirFine["edgeWeightR"]], 3]
      <> " dG_UV=" <> Global`umFmtReal[dirFine["deltaGTTUV"], 4]
      <> " (boxSh=" <> Global`umFmtReal[dGBoxShift, 3] <> ")",
    "Finite-box coupled mutually-adjoint pair (4th-order interior, truncated Dirichlet closure, negative Wilson r_W=2.5); universality gated at <1e-11 (archived <1e-12); infinite-exterior Dirac resonance interpretation remains open (S04)."
  ];

  (* ==========================================================================
     W05: High-Working-Precision Imaginary-Axis Asymmetric RS2 Spectral Integral
     ========================================================================== *)
  rs2Zero = evalRs2SpectralIntegral[bvpZeroFine["kMinus"], bvpZeroFine["kPlus"], 24];
  rs2Arch2 = evalRs2SpectralIntegral[bvpArch2Fine["kMinus"], bvpArch2Fine["kPlus"], 24];
  (* Explicit arbitrary-precision subtraction (WP=24 vs WP=36 before N[...]) on ZeroEps at r/lEff=1, 1000 (R2-L5) *)
  Module[{kmEx = Rationalize[bvpZeroFine["kMinus"], 0], kpEx = Rationalize[bvpZeroFine["kPlus"], 0],
          gHp24, gHp36},
    gHp24 = evalRs2SpectralIntegral[kmEx, kpEx, 24, {1, 1000}, True];
    gHp36 = evalRs2SpectralIntegral[kmEx, kpEx, 36, {1, 1000}, True];
    rs2PrecRefDiffR1 = N[Abs[gHp24[[1]] - gHp36[[1]]], 16];
    rs2PrecRefDiffR1000 = N[Abs[gHp24[[2]] - gHp36[[2]]], 16];
    rs2PrecRefDiff = Max[rs2PrecRefDiffR1, rs2PrecRefDiffR1000];
  ];
  w05Ok = (
    And @@ (#["kk_term"] > 0.0 & /@ rs2Zero["radii"])
    && And @@ (#["kk_term"] > 0.0 & /@ rs2Arch2["radii"])
    && rs2PrecRefDiff < 10.0^-11
    && rs2Zero["gamma_uv_0p01"] < 0.52 && 0.85 < rs2Zero["gamma_mid_1p0"] < 0.90 && rs2Zero["gamma_ir_1000"] > 0.99999
    && rs2Arch2["gamma_uv_0p01"] < 0.52 && 0.87 < rs2Arch2["gamma_mid_1p0"] < 0.91 && rs2Arch2["gamma_ir_1000"] > 0.99999
  );
  Global`umRecordNumeric[
    "W05", "B",
    "High-working-precision (WP=24, PG=14, AG=16; WP=24 vs 36 verified at ZeroEps r/lEff=1,1000) imaginary-axis spectral integral for asymmetric two-sided RS2 crossover",
    w05Ok,
    "ZeroEps gamma(0.01/1/1000)=" <> Global`umFmtReal[rs2Zero["gamma_uv_0p01"], 5] <> "/"
      <> Global`umFmtReal[rs2Zero["gamma_mid_1p0"], 5] <> "/" <> Global`umFmtReal[rs2Zero["gamma_ir_1000"], 7]
      <> "; Arch2=" <> Global`umFmtReal[rs2Arch2["gamma_mid_1p0"], 5] <> "/" <> Global`umFmtReal[rs2Arch2["gamma_ir_1000"], 7]
      <> "; WP24v36(r=1,1000)=" <> Global`umFmtReal[rs2PrecRefDiffR1, 2] <> "/" <> Global`umFmtReal[rs2PrecRefDiffR1000, 2],
    "Decaying imaginary-axis continuum integral evaluated at WP=24 on machine-precision BVP curvature inputs; arbitrary-precision subtraction against WP=36 verified at ZeroEps r/lEff=1 and 1000 (<1e-11); thin-wall exterior surrogate."
  ];

  (* ==========================================================================
     W06: Triple Upstream Provenance Audit & 16-Observable Wolfram-vs-Python Check
     ========================================================================== *)
  v4dExpectedHashes = <|
    "unified_model_common.wl" -> "362007c5165054ce6c3dea8eacb6bf932e0115eb7dd2e9df3e5500e9fd6a82f7",
    "suiteA0_master_action_and_coupled_pdes.wl" -> "ed1c29828399499db52747e8e26abcb4c5e5544a548884da236a8166ce80ed82",
    "suiteA_symbolic_action_and_theorems.wl" -> "697d588a4b9714f31532f14f3b964503a2514f2b8a9a5cbf99abcfd9489bfb6a",
    "suiteB_warped_arch2_h8_numerical.wl" -> "d2b7e0ce63ca6bf6837d3f30c6e4bff6a5bd9c8eb45e07664843d182ff1dfae9",
    "suiteC_waves_and_controls.wl" -> "679985465de838e9273026ee2115c89bbfd6cd5b2e6d5da9b0093e79df469285",
    "run_unified_mathematica_formalization.wl" -> "5639a8acdcec1b4576ae8fa99611d0d8242d0a75521c18cc6c9beccbe2e9f523"
  |>;
  v4dActualHashes = AssociationMap[
    Global`umFileSha256[FileNameJoin[{repoRoot, "research", "substructure_gates", "mathematica", #}]] &,
    Keys[v4dExpectedHashes]
  ];
  v4dScriptsOk = (v4dActualHashes === v4dExpectedHashes);

  step4Path = FileNameJoin[{repoRoot, "research", "substructure_gates", "results", "step4_unified_5d_mathematica_formalization_results.json"}];
  p53Path = FileNameJoin[{repoRoot, "research", "substructure_gates", "results", "probe53_3d_stage3_m_g1_grain_graph_backreaction_results.json"}];
  p54Path = FileNameJoin[{repoRoot, "research", "substructure_gates", "results", "probe54_3d_stage3_m_g2_colliding_asymmetric_bulks_results.json"}];

  step4FileSha = Global`umFileSha256[step4Path];
  p53FileSha = Global`umFileSha256[p53Path];
  p54FileSha = Global`umFileSha256[p54Path];

  step4Json = Import[step4Path, "RawJSON"];
  p53Json = Import[p53Path, "RawJSON"];
  p54Json = Import[p54Path, "RawJSON"];

  upstreamPinsOk = (
    v4dScriptsOk
    && step4FileSha === "d66026987c052cfa26e79d06890e0a8ea801f821f3a863451d6d57768c315c9f"
    && step4Json["payload_sha256"] === "5af18433b4d8304c6f6bcd394a2edff95225762f2e82d79fb97ea61730de5a1c"
    && p53FileSha === "6ca968013d67d969a0e20d0646fbbc0387b7c98ab659a95271db3ddfaf36b390"
    && p53Json["payload_sha256"] === "9be96d820a5e4926ed607cf335ea54d6f69a9a936417eebb308050f74cd24d8f"
    && p54FileSha === "7f205fe697b02fcf77ce5533689f42b8b364f018f1121a295841d30a91fec702"
    && p54Json["payload_sha256"] === "d484dc8bd16cec455c4125b969ab139c3ff5f9fd7015f884d2a73c6cb7488b0a"
  );

  p54Zero = p54Json["modules", "P54B", "contenders", "V2B_ZeroEps_AsymLocked"];
  p54ZeroFine = p54Zero["bvp_fine"];
  p54ZeroSl = p54Zero["sl_fine"];
  p54ZeroModes = p54Zero["modes_fine"];
  p54ZeroRs2 = p54Zero["rs2_crossover"];
  p54AsymCurve = p54Json["modules", "P54B", "v2b_zero_eps_asym_curve"];

  crossChecks = {
    <|"name" -> "ZeroEps_eqParam", "wl" -> bvpZeroFine["eqParam"], "py" -> p54ZeroFine["eq_param"], "tol" -> 10.0^-5|>,
    <|"name" -> "ZeroEps_H_grad_red", "wl" -> bvpZeroFine["hGradRed"], "py" -> p54ZeroFine["H_grad_red"], "tol" -> 10.0^-5|>,
    <|"name" -> "ZeroEps_k_minus", "wl" -> bvpZeroFine["kMinus"], "py" -> p54ZeroFine["k_minus"], "tol" -> 10.0^-5|>,
    <|"name" -> "ZeroEps_k_plus", "wl" -> bvpZeroFine["kPlus"], "py" -> p54ZeroFine["k_plus"], "tol" -> 10.0^-5|>,
    <|"name" -> "ZeroEps_F_ratio", "wl" -> bvpZeroFine["fMinusOverFPlus"], "py" -> p54ZeroFine["F_minus_over_F_plus"], "tol" -> 10.0^-6|>,
    <|"name" -> "ZeroEps_l_AdS_over_H", "wl" -> bvpZeroFine["lAdSOverH"], "py" -> p54ZeroFine["l_AdS_over_H"], "tol" -> 10.0^-5|>,
    <|"name" -> "ZeroEps_Mpl4_tot", "wl" -> bvpZeroFine["mplTot"], "py" -> p54ZeroFine["Mpl4_geom_tot"], "tol" -> 10.0^-5|>,
    <|"name" -> "ZeroEps_ap_at_0", "wl" -> bvpZeroFine["apAt0"], "py" -> p54ZeroFine["A_prime_at_0"], "tol" -> 10.0^-5|>,
    <|"name" -> "ZeroEps_SL_m0_sq", "wl" -> slFine["m0Sq"], "py" -> p54ZeroSl["m0_sq"], "tol" -> 10.0^-4|>,
    <|"name" -> "ZeroEps_I_gam_box", "wl" -> phRes["iGamBox"], "py" -> p54ZeroModes["I_gam_box"], "tol" -> 10.0^-5|>,
    <|"name" -> "ZeroEps_cG_over_cF_q4", "wl" -> phRes["cGOverCFQuartic"], "py" -> p54ZeroModes["cG_over_cF_quartic_proj"], "tol" -> 10.0^-6|>,
    <|"name" -> "ZeroEps_Dirac_mD0", "wl" -> dirFine["mD0"], "py" -> p54ZeroModes["mD0"], "tol" -> 10.0^-3|>,
    <|"name" -> "ZeroEps_delta_G_UV", "wl" -> dirFine["deltaGTTUV"], "py" -> p54ZeroModes["delta_G_TT_UV"], "tol" -> 10.0^-3|>,
    <|"name" -> "ZeroEps_RS2_gamma_mid", "wl" -> rs2Zero["gamma_mid_1p0"], "py" -> p54ZeroRs2["gamma_mid_1p0"], "tol" -> 10.0^-5|>,
    <|"name" -> "ZeroEps_RS2_gamma_ir", "wl" -> rs2Zero["gamma_ir_1000"], "py" -> p54ZeroRs2["gamma_ir_1000"], "tol" -> 10.0^-6|>,
    <|"name" -> "AsymCurve_asym0p35_H", "wl" -> asymCurve[[4, "h_grad_red"]], "py" -> p54AsymCurve[[4, "H_grad_red"]], "tol" -> 10.0^-4|>
  };
  crossChecks = Map[
    Module[{rel = Abs[#["wl"] - #["py"]] / Max[Abs[#["py"]], 10.0^-30]},
      Join[#, <|"rel_err" -> rel, "passed" -> (rel <= #["tol"])|>]
    ] &,
    crossChecks
  ];
  maxCrossRelErr = Max[#["rel_err"] & /@ crossChecks];
  w06Ok = upstreamPinsOk && (And @@ (#["passed"] & /@ crossChecks));

  Global`umRecordNumeric[
    "W06", "B",
    "Triple upstream SHA-256 provenance audit (6 frozen v4d sources + Step 4 v4d, Probe 53 v6, Probe 54 v4) & 16-observable Wolfram-vs-Python cross-check",
    w06Ok,
    "upstreamPins=" <> ToString[upstreamPinsOk]
      <> " | 16/16 Wolfram-vs-Python maxRelErr=" <> Global`umFmtReal[maxCrossRelErr, 4],
    "Independent cross-engine reproduction between Wolfram 7-point Vandermonde FD Newton/spectral solvers and Probe 54 v4 SciPy BVP/GL solvers; preserves all 6 frozen v4d sources untouched.",
    <|"evidence_role" -> "BENCHMARK_REPRODUCTION"|>
  ];

  (* ==========================================================================
     W07: Independent First-Order Inward-Shooting Wall Matcher, Global Virial
          & Barrier Identities, Sensitivity Integral, & Analytic Benchmark
     ========================================================================== *)
  Module[
    {(* Part 1: Closed-form analytic benchmark K=1, M=4/3 & +alpha chi^4(1-chi^2)^2 control *)
     fAnNum, wAnNum, uAnNum, wAnExact, wAnWidthErr, anMaxImSeen = 0.0, anMinRadSeen = Infinity,
     shootAnalytic, dAn0, dAnCtrl, wAnWidth,
     epsAnSens = 10^-5, dAnFdSens, dAnIntSens, anSensRelErr, anBenchOk,
     (* Part 2: Actual V2B_ZeroEps_AsymLocked wall checks *)
     parStar, wGrid = bvpZeroFine["w"], dwF = bvpZeroFine["dw"],
     sGrid = bvpZeroFine["s"], spGrid = bvpZeroFine["sp"], aGrid = bvpZeroFine["a"], apGrid = bvpZeroFine["ap"],
     kGrid = bvpZeroFine["k"], iMidF = bvpZeroFine["nHalf"], iPeakF,
     ueGrid, e4AGrid, e4A0Grid, kinDens,
     virialInt, virialBdy, virialScale, virialRelErr,
     kinLeft, kinLeftTgt, kinLeftRelErr, kinRight, kinRightTgt, kinRightRelErr,
     virLeft, virLeftTgt, virLeftRelErr, virRight, virRightTgt, virRightRelErr,
     kinPeak, kinPeakTgt, kinPeakRelErr,
     shootKinLeft, shootKinLeftTgt, shootKinLeftRelErr,
     shootKinRight, shootKinRightTgt, shootKinRightRelErr,
     shootKinPeak, shootKinPeakTgt, shootKinPeakRelErr,
     shootVirLeft, shootVirLeftTgt, shootVirLeftRelErr,
     shootVirRight, shootVirRightTgt, shootVirRightRelErr,
     fiveOdeMismatch, fiveOdeRelMismatch, fiveOdeDomainsOk,
     shootRecKinInt, shootRecKinTgt, shootRecKinRelErr,
     bvpW12KinInt, shootVsBvpW12KinRelErr, shootVsBvpSMaxDiff,
     crossKinLeftTgt, crossKinLeftRelErr, crossKinRightTgt, crossKinRightRelErr,
     wPeakContBvp, kinPeakContBvp, crossKinPeakTgt, crossKinPeakRelErr,
     coreSpLhs, coreSpRhs, coreSpRelErr, coreAppLhs, coreAppRhs, coreAppRelErr,
     m50FromMinus, m50FromPlus, m50SidesRelErr,
     sVacM, sVacP, ueVacM, ueVacP, d2U0Val, m0SqCoreVal,
     sBarGrid, kBarGrid, uBarGrid, barInt, barRhs, barRatio,
     v2bMaxImSeen = 0.0, v2bMinRadSeen = Infinity,
     shootV2B, dLo, dStar, dHi, parShoot, parShootRelDiff, wLStar, wRStar,
     widthShoot, widthBvp, widthRelDiff,
     dEpsPar, uePlus, ueMinus, kPlusP, kMinusP, dUeDp, dKDp, aZeroShifted,
     sensBoxV2B, sensTailV2B, sensIntV2B, sensFdV2B, sensRelErrV2B, v2bShootOk},

    (* Exact analytic benchmark: K=1, M=4/3, f(c)=(1-c^2)(1-c+10 c^2), W(-1)=-13/4, W(+1)=3/4 *)
    fAnNum[c_] := (1 - c^2) (1 - c + 10 c^2);
    wAnNum[c_] := -1 + c - c^2/2 + 3 c^3 + c^4/4 - 2 c^5;
    uAnNum[c_, alp_] := (fAnNum[c]^2 - wAnNum[c]^2) / 2 + alp c^4 (1 - c^2)^2;
    wAnExact = Module[{cVar}, N[Integrate[1 / fAnNum[cVar], {cVar, -1/2, 1/2}], 25]];

    shootAnalytic[alp_] := Module[
      {alpH = SetPrecision[alp, 30], epsT = SetPrecision[10^-6, 30],
       d2UM, d2UP, bMAn, bPAn, wL0, wR0, solL, solR,
       cVar, uVar, wVar, wHalfWidth, gL, gR, rads, ims},
      (* Exact quadratic Taylor starts derived directly from U''(+-1, alp); NO Max[...,0] radicand clipping *)
      d2UM = 654 + 8 alpH;
      d2UP = 415 + 8 alpH;
      bMAn = -(13/8) + Sqrt[(13/8)^2 + d2UM];
      bPAn = -(3/8) + Sqrt[(3/8)^2 + d2UP];
      wL0 = -(13/4) + (bMAn / 2) epsT^2;
      wR0 = (3/4) - (bPAn / 2) epsT^2;
      solL = NDSolveValue[
        {wVar'[cVar] == Sqrt[2 uAnNum[cVar, alpH] + wVar[cVar]^2], wVar[-1 + epsT] == wL0},
        wVar, {cVar, -1 + epsT, 0}, WorkingPrecision -> 25, AccuracyGoal -> 16, PrecisionGoal -> 16,
        InterpolationOrder -> All
      ];
      solR = NDSolveValue[
        {wVar'[uVar] == -Sqrt[2 uAnNum[1 - uVar, alpH] + wVar[uVar]^2], wVar[epsT] == wR0},
        wVar, {uVar, epsT, 1}, WorkingPrecision -> 25, AccuracyGoal -> 16, PrecisionGoal -> 16,
        InterpolationOrder -> All
      ];
      gL = N[Subdivide[-1 + 10^-6, 0, 1000]];
      gR = N[Subdivide[10^-6, 1, 1000]];
      rads = Join[
        Table[N[Re[2 uAnNum[cv, alpH] + solL[cv]^2]], {cv, gL}],
        Table[N[Re[2 uAnNum[1 - uv, alpH] + solR[uv]^2]], {uv, gR}]
      ];
      ims = Join[
        Table[N[Abs[Im[solL[cv]]]], {cv, gL}],
        Table[N[Abs[Im[solR[uv]]]], {uv, gR}]
      ];
      anMinRadSeen = Min[anMinRadSeen, Min[rads]];
      anMaxImSeen = Max[anMaxImSeen, Max[ims]];
      wHalfWidth = If[alp == 0,
        NIntegrate[1 / Sqrt[2 uAnNum[cVar, 0] + solL[cVar]^2], {cVar, -1/2, 0},
          WorkingPrecision -> 22, PrecisionGoal -> 14, AccuracyGoal -> 14, MaxRecursion -> 20]
        + NIntegrate[1 / Sqrt[2 uAnNum[1 - uVar, 0] + solR[uVar]^2], {uVar, 1/2, 1},
          WorkingPrecision -> 22, PrecisionGoal -> 14, AccuracyGoal -> 14, MaxRecursion -> 20],
        0.0
      ];
      <|"wL0" -> N[Re[solL[0]], 16], "wR0" -> N[Re[solR[1]], 16],
        "mismatch" -> N[Re[solL[0] - solR[1]], 16], "widthHalf" -> N[Re[wHalfWidth], 16]|>
    ];

    Module[{r0 = shootAnalytic[0], rCtrl = shootAnalytic[1/10], rP = shootAnalytic[epsAnSens], rM = shootAnalytic[-epsAnSens]},
      dAn0 = r0["mismatch"];
      wAnWidth = r0["widthHalf"];
      wAnWidthErr = Abs[wAnWidth - N[wAnExact, 16]];
      dAnCtrl = rCtrl["mismatch"];
      dAnFdSens = (rP["mismatch"] - rM["mismatch"]) / (2 epsAnSens);
      (* Exact sensitivity integral with A(0)=0: A'(w) = -W/4, dA/dchi = -W/(4 f), dw = dchi/f *)
      Module[{aOfChi, aFun, cVar},
        aOfChi = NDSolveValue[
          {aFun'[cVar] == -wAnNum[cVar] / (4 fAnNum[cVar]), aFun[0] == 0},
          aFun, {cVar, -1 + 10^-6, 1 - 10^-6}, WorkingPrecision -> 25, AccuracyGoal -> 16, PrecisionGoal -> 16,
          InterpolationOrder -> All
        ];
        dAnIntSens = N[NIntegrate[
          Exp[4 aOfChi[cVar]] cVar^4 (1 - cVar^2)^2 / fAnNum[cVar],
          {cVar, -1 + 10^-6, 1 - 10^-6}, WorkingPrecision -> 20, AccuracyGoal -> 12, PrecisionGoal -> 12, MaxRecursion -> 20
        ], 16];
      ];
      anSensRelErr = Abs[dAnIntSens - dAnFdSens] / Abs[dAnIntSens];
      anBenchOk = (
        anMaxImSeen == 0.0 && anMinRadSeen > 0.0
        && Abs[dAn0] < 10.0^-11
        && wAnWidthErr < 10.0^-12
        && dAnCtrl > 10.0^-3 && Abs[dAnCtrl] > 10.0^8 * Max[Abs[dAn0], 10.0^-16]
        && anSensRelErr < 10.0^-8
      );
    ];

    (* Part 2: Actual V2B_ZeroEps_AsymLocked BVP Virial & reconstruction checks + independent single-pass 5-ODE shooter *)
    Module[{cF = bvpZeroFine["cumFwd"], intW6 = Last[bvpZeroFine["cumFwd"]], e4U},
      parStar = bvpZeroFine["eqParam"];
      ueGrid = mZeroEps["ueDerivs"][sGrid, parStar][[1]];
      e4AGrid = Exp[4.0 aGrid];
      e4A0Grid = Exp[4.0 (aGrid - aGrid[[iMidF]])];
      e4U = e4A0Grid * ueGrid;
      kinDens = kGrid * spGrid^2;
      iPeakF = First[Ordering[aGrid, -1]];

      virialInt = intW6 . (e4AGrid * ueGrid);
      virialBdy = (1.5 m50V2B) * (Last[e4AGrid] * Last[apGrid] - First[e4AGrid] * First[apGrid]);
      virialScale = Max[intW6 . (e4AGrid * Abs[ueGrid]), 10.0^-30];
      virialRelErr = Abs[virialInt + virialBdy] / virialScale;

      (* BVP cumulative-quadrature reconstruction consistency checks (reuses cBack quadrature; see independent shooter checks below) *)
      kinLeft = cF[[iMidF]] . kinDens;
      kinLeftTgt = 3.0 m50V2B (apGrid[[1]] - apGrid[[iMidF]]);
      kinLeftRelErr = Abs[kinLeft - kinLeftTgt] / Abs[kinLeftTgt];
      kinRight = (intW6 - cF[[iMidF]]) . kinDens;
      kinRightTgt = 3.0 m50V2B (apGrid[[iMidF]] - apGrid[[-1]]);
      kinRightRelErr = Abs[kinRight - kinRightTgt] / Abs[kinRightTgt];

      virLeft = cF[[iMidF]] . e4U;
      virLeftTgt = 1.5 m50V2B (e4A0Grid[[1]] apGrid[[1]] - e4A0Grid[[iMidF]] apGrid[[iMidF]]);
      virLeftRelErr = Abs[virLeft - virLeftTgt] / Max[Abs[virLeftTgt], 10.0^-30];
      virRight = (intW6 - cF[[iMidF]]) . e4U;
      virRightTgt = 1.5 m50V2B (e4A0Grid[[iMidF]] apGrid[[iMidF]] - e4A0Grid[[-1]] apGrid[[-1]]);
      virRightRelErr = Abs[virRight - virRightTgt] / Max[Abs[virRightTgt], 10.0^-30];

      kinPeak = (cF[[iPeakF]] - cF[[iMidF]]) . kinDens;
      kinPeakTgt = 3.0 m50V2B (apGrid[[iMidF]] - apGrid[[iPeakF]]);
      kinPeakRelErr = Abs[kinPeak - kinPeakTgt] / Max[Abs[kinPeakTgt], 10.0^-30];
    ];

    coreSpLhs = Sqrt[bvpZeroFine["kAt0"]] * Abs[bvpZeroFine["spAt0"]];
    coreSpRhs = Sqrt[12.0 m50V2B] * Abs[bvpZeroFine["apAt0"]];
    coreSpRelErr = Abs[coreSpLhs - coreSpRhs] / coreSpRhs;
    coreAppLhs = -bvpZeroFine["kAt0"] * bvpZeroFine["spAt0"]^2 / (3.0 m50V2B);
    coreAppRhs = -4.0 * bvpZeroFine["apAt0"]^2;
    coreAppRelErr = Abs[coreAppLhs - coreAppRhs] / Abs[coreAppRhs];

    {sVacM, sVacP} = findVacuaModel[mZeroEps, parStar];
    ueVacM = mZeroEps["ueDerivs"][{sVacM}, parStar][[1, 1]];
    ueVacP = mZeroEps["ueDerivs"][{sVacP}, parStar][[1, 1]];
    m50FromMinus = -ueVacM / (6.0 bvpZeroFine["kMinus"]^2);
    m50FromPlus = -ueVacP / (6.0 bvpZeroFine["kPlus"]^2);
    m50SidesRelErr = Max[Abs[m50FromMinus - m50V2B], Abs[m50FromPlus - m50V2B]] / m50V2B;
    d2U0Val = (mZeroEps["ueDerivs"][{10.0^-6}, parStar][[2, 1]] - mZeroEps["ueDerivs"][{-10.0^-6}, parStar][[2, 1]]) / (2.0*10.0^-6);
    m0SqCoreVal = d2U0Val / bvpZeroFine["kAt0"];

    (* Necessary barrier inequality: int_{s_-}^{s_+} Sqrt[2 K max(U_E, 0)] ds <= 3 M (k_- + k_+) *)
    sBarGrid = N[Subdivide[sVacM, sVacP, 2000]];
    kBarGrid = mZeroEps["kDerivs"][sBarGrid, parStar][[3]];
    uBarGrid = Clip[mZeroEps["ueDerivs"][sBarGrid, parStar][[1]], {0.0, Infinity}];
    barInt = trapzVec[Sqrt[2.0 kBarGrid uBarGrid], sBarGrid[[2]] - sBarGrid[[1]]];
    barRhs = 3.0 m50V2B (bvpZeroFine["kMinus"] + bvpZeroFine["kPlus"]);
    barRatio = barInt / barRhs;

    (* Independent unclipped first-order inward shooter on V2B_ZeroEps_AsymLocked (single-pass 5-ODE when fullQuad=True) *)
    shootV2B[parVal_?NumericQ, fullQuad_: False] := Module[
      {sm, sp, uem, uep, km, kp, d2m, d2p, km0, kp0, bm, bp, epsT = 10.0^-5,
       wLInit, wRInit, kScalar, ueScalar, wSig, solL, solR, wFunL, wFunR,
       sVar, uVar, wVar, aVar, kiVar, viVar, xVar, gL, gR, rads, ims},
      {sm, sp} = findVacuaModel[mZeroEps, parVal];
      uem = mZeroEps["ueDerivs"][{sm}, parVal][[1, 1]];
      uep = mZeroEps["ueDerivs"][{sp}, parVal][[1, 1]];
      km = Sqrt[-uem / (6.0 m50V2B)];
      kp = Sqrt[-uep / (6.0 m50V2B)];
      d2m = (mZeroEps["ueDerivs"][{sm + 10.0^-6}, parVal][[2, 1]] - mZeroEps["ueDerivs"][{sm - 10.0^-6}, parVal][[2, 1]]) / (2.0*10.0^-6);
      d2p = (mZeroEps["ueDerivs"][{sp + 10.0^-6}, parVal][[2, 1]] - mZeroEps["ueDerivs"][{sp - 10.0^-6}, parVal][[2, 1]]) / (2.0*10.0^-6);
      km0 = mZeroEps["kDerivs"][{sm}, parVal][[3, 1]];
      kp0 = mZeroEps["kDerivs"][{sp}, parVal][[3, 1]];
      bm = -2.0 km + Sqrt[4.0 km^2 + d2m / km0];
      bp = -2.0 kp + Sqrt[4.0 kp^2 + d2p / kp0];

      wLInit = -3.0 m50V2B km + 0.5 km0 bm epsT^2;
      wRInit = +3.0 m50V2B kp - 0.5 kp0 bp epsT^2;
      kScalar[sv_?NumericQ] := mZeroEps["kDerivs"][{sv}, parVal][[3, 1]];
      ueScalar[sv_?NumericQ] := mZeroEps["ueDerivs"][{sv}, parVal][[1, 1]];
      (* Strictly unclipped radicand: any negative value immediately turns complex and fails v2bMaxImSeen == 0 *)
      wSig[sv_?NumericQ, wv_?NumericQ] := Sqrt[kScalar[sv] * (2.0 ueScalar[sv] + 4.0 wv^2 / (3.0 m50V2B))];

      If[!fullQuad,
        solL = NDSolveValue[
          {wVar'[sVar] == wSig[sVar, wVar[sVar]], wVar[sm + epsT] == wLInit},
          wVar, {sVar, sm + epsT, 0.0}, AccuracyGoal -> 11, PrecisionGoal -> 11, MaxSteps -> 25000
        ];
        solR = NDSolveValue[
          {wVar'[uVar] == -wSig[sp - uVar, wVar[uVar]], wVar[epsT] == wRInit},
          wVar, {uVar, epsT, sp}, AccuracyGoal -> 11, PrecisionGoal -> 11, MaxSteps -> 25000
        ];
        wFunL = solL; wFunR = solR;,
        solL = NDSolveValue[
          {
            wVar'[sVar] == wSig[sVar, wVar[sVar]],
            aVar'[sVar] == -(wVar[sVar] / (3.0 m50V2B)) * (kScalar[sVar] / wSig[sVar, wVar[sVar]]),
            kiVar'[sVar] == wSig[sVar, wVar[sVar]],
            viVar'[sVar] == Exp[4.0 aVar[sVar]] * ueScalar[sVar] * (kScalar[sVar] / wSig[sVar, wVar[sVar]]),
            xVar'[sVar] == kScalar[sVar] / wSig[sVar, wVar[sVar]],
            wVar[sm + epsT] == wLInit, aVar[sm + epsT] == 0.0, kiVar[sm + epsT] == 0.0,
            viVar[sm + epsT] == 0.0, xVar[sm + epsT] == 0.0
          },
          {wVar, aVar, kiVar, viVar, xVar}, {sVar, sm + epsT, 0.0},
          AccuracyGoal -> 11, PrecisionGoal -> 11, MaxSteps -> 25000
        ];
        solR = NDSolveValue[
          {
            wVar'[uVar] == -wSig[sp - uVar, wVar[uVar]],
            aVar'[uVar] == +(wVar[uVar] / (3.0 m50V2B)) * (kScalar[sp - uVar] / wSig[sp - uVar, wVar[uVar]]),
            kiVar'[uVar] == wSig[sp - uVar, wVar[uVar]],
            viVar'[uVar] == Exp[4.0 aVar[uVar]] * ueScalar[sp - uVar] * (kScalar[sp - uVar] / wSig[sp - uVar, wVar[uVar]]),
            xVar'[uVar] == kScalar[sp - uVar] / wSig[sp - uVar, wVar[uVar]],
            wVar[epsT] == wRInit, aVar[epsT] == 0.0, kiVar[epsT] == 0.0,
            viVar[epsT] == 0.0, xVar[epsT] == 0.0
          },
          {wVar, aVar, kiVar, viVar, xVar}, {uVar, epsT, sp},
          AccuracyGoal -> 11, PrecisionGoal -> 11, MaxSteps -> 25000
        ];
        wFunL = solL[[1]]; wFunR = solR[[1]];
      ];
      gL = N[Subdivide[sm + epsT, 0.0, 1000]];
      gR = N[Subdivide[epsT, sp, 1000]];
      rads = Join[
        Table[Re[2.0 ueScalar[sv] + 4.0 wFunL[sv]^2 / (3.0 m50V2B)], {sv, gL}],
        Table[Re[2.0 ueScalar[sp - uv] + 4.0 wFunR[uv]^2 / (3.0 m50V2B)], {uv, gR}]
      ];
      ims = Join[
        Table[Abs[Im[wFunL[sv]]], {sv, gL}],
        Table[Abs[Im[wFunR[uv]]], {uv, gR}]
      ];
      v2bMinRadSeen = Min[v2bMinRadSeen, Min[rads]];
      v2bMaxImSeen = Max[v2bMaxImSeen, Max[ims]];
      <|
        "wL0" -> Re[wFunL[0.0]], "wR0" -> Re[wFunR[sp]], "mismatch" -> Re[wFunL[0.0] - wFunR[sp]],
        "minRad" -> Min[rads], "maxIm" -> Max[ims],
        "solL" -> solL, "solR" -> solR, "sm" -> sm, "sp" -> sp
      |>
    ];

    Module[{rLo = shootV2B[0.95 parStar, False], rSt = shootV2B[parStar, False], rHi = shootV2B[1.05 parStar, False], rRoot, sRootVar},
      dLo = rLo["mismatch"];
      dStar = rSt["mismatch"];
      dHi = rHi["mismatch"];
      wLStar = rSt["wL0"];
      wRStar = rSt["wR0"];
      parShoot = sRootVar /. FindRoot[shootV2B[sRootVar, False]["mismatch"] == 0.0, {sRootVar, 0.98 parStar, 1.02 parStar},
        Method -> "Brent", AccuracyGoal -> 9, PrecisionGoal -> 9];
      parShootRelDiff = Abs[parShoot - parStar] / parStar;

      (* Single-pass 5-ODE inward-matched width, domain/mismatch gates, & independent kinetic/Virial checks (R2-H1, R2-M4) *)
      rRoot = shootV2B[parShoot, True];
      fiveOdeMismatch = Abs[rRoot["mismatch"]];
      fiveOdeRelMismatch = fiveOdeMismatch / Max[Abs[rRoot["wL0"]], 10.0^-30];
      Module[{sHalf = 0.5 sB, epsV = 10.0^-3, sL = rRoot["solL"], sR = rRoot["solR"],
              smR = rRoot["sm"], spR = rRoot["sp"], uPeakRoot, sIntpW, wMinusHalf, wPlusHalf, sFind,
              hAtSmV, hAtSpV, hAt0L, hAt0R, h0Shoot, domL, domR, xL0, xR0,
              refineKnots, sKnotsL, wKnotsL, uKnotsR, sKnotsR, wKnotsR, wAllKnots, sAllKnots,
              sShootOfW, wRecGrid, dwRec = 0.08, nRec, sRec, dsRecDw, kRec,
              hShootAtM12, hShootAtP12, bvpW12Idx, kVacMShoot, kVacPShoot, kinTailL, kinTailR},
        domL = sL[[1]]["Domain"][[1]];
        domR = sR[[1]]["Domain"][[1]];
        xL0 = Re[sL[[5]][0.0]];
        xR0 = Re[sR[[5]][spR]];

        refineKnots[ks_List] := Join[
          Flatten[Table[
            ks[[i]] + (ks[[i + 1]] - ks[[i]]) * {0.0, 0.25, 0.5, 0.75},
            {i, 1, Length[ks] - 1}
          ]],
          {Last[ks]}
        ];
        sKnotsL = refineKnots[sL[[5]]["Coordinates"][[1]]];
        wKnotsL = (Re[sL[[5]][#]] - xL0) & /@ sKnotsL;
        uKnotsR = Reverse[refineKnots[sR[[5]]["Coordinates"][[1]]]];
        sKnotsR = spR - uKnotsR;
        wKnotsR = (xR0 - Re[sR[[5]][#]]) & /@ uKnotsR;
        wAllKnots = Join[wKnotsL, Rest[wKnotsR]];
        sAllKnots = Join[sKnotsL, Rest[sKnotsR]];

        fiveOdeDomainsOk = (
          Abs[domL[[1]] - (smR + 10.0^-5)] < 10.0^-12
          && Abs[domL[[2]] - 0.0] < 10.0^-12
          && Abs[domR[[1]] - 10.0^-5] < 10.0^-12
          && Abs[domR[[2]] - spR] < 10.0^-12
          && xL0 > 12.5 && xR0 > 12.5
          && Min[Differences[wAllKnots]] > 0.0
        );

        widthShoot = (sL[[5]][0.0] - sL[[5]][-sHalf]) + (sR[[5]][spR] - sR[[5]][spR - sHalf]);
        sIntpW = Interpolation[Transpose[{wGrid, sGrid}], InterpolationOrder -> 3];
        wMinusHalf = sFind /. FindRoot[sIntpW[sFind] == -sHalf, {sFind, -6.0}];
        wPlusHalf = sFind /. FindRoot[sIntpW[sFind] == sHalf, {sFind, 6.0}];
        widthBvp = wPlusHalf - wMinusHalf;
        widthRelDiff = Abs[widthShoot - widthBvp] / widthBvp;

        (* Reclassified 5-ODE kinetic accumulator (integration consistency only: I_kin' = +-W') + independent Virial *)
        uPeakRoot = sFind /. FindRoot[sR[[1]][sFind] == 0.0, {sFind, epsV, spR}, Method -> "Brent", AccuracyGoal -> 11];
        hAtSmV = -sL[[1]][smR + epsV] / (3.0 m50V2B);
        hAtSpV = -sR[[1]][epsV] / (3.0 m50V2B);
        hAt0L = -sL[[1]][0.0] / (3.0 m50V2B);
        hAt0R = -sR[[1]][spR] / (3.0 m50V2B);
        h0Shoot = 0.5 (hAt0L + hAt0R);

        shootKinLeft = sL[[3]][0.0] - sL[[3]][smR + epsV];
        shootKinLeftTgt = 3.0 m50V2B (hAtSmV - hAt0L);
        shootKinLeftRelErr = Abs[shootKinLeft - shootKinLeftTgt] / Abs[shootKinLeftTgt];

        shootKinRight = sR[[3]][spR] - sR[[3]][epsV];
        shootKinRightTgt = 3.0 m50V2B (hAt0R - hAtSpV);
        shootKinRightRelErr = Abs[shootKinRight - shootKinRightTgt] / Abs[shootKinRightTgt];

        shootKinPeak = sR[[3]][spR] - sR[[3]][uPeakRoot];
        shootKinPeakTgt = 3.0 m50V2B * hAt0R;
        shootKinPeakRelErr = Abs[shootKinPeak - shootKinPeakTgt] / Abs[shootKinPeakTgt];

        shootVirLeft = Exp[-4.0 sL[[2]][0.0]] * (sL[[4]][0.0] - sL[[4]][smR + epsV]);
        shootVirLeftTgt = 1.5 m50V2B (Exp[4.0 (sL[[2]][smR + epsV] - sL[[2]][0.0])] * hAtSmV - hAt0L);
        shootVirLeftRelErr = Abs[shootVirLeft - shootVirLeftTgt] / Abs[shootVirLeftTgt];

        shootVirRight = Exp[-4.0 sR[[2]][spR]] * (sR[[4]][spR] - sR[[4]][epsV]);
        shootVirRightTgt = 1.5 m50V2B (hAt0R - Exp[4.0 (sR[[2]][epsV] - sR[[2]][spR])] * hAtSpV);
        shootVirRightRelErr = Abs[shootVirRight - shootVirRightTgt] / Abs[shootVirRightTgt];

        (* Independent Kinetic Check 1 (R2-H1): invert x(s) -> s_shoot(w) on [-12,12], 4th-order FD ds/dw, trapz K(s)(ds/dw)^2 *)
        sShootOfW = Interpolation[Transpose[{wAllKnots, sAllKnots}], InterpolationOrder -> 3];
        nRec = 301;
        wRecGrid = N[Subdivide[-12.0, 12.0, nRec - 1]];
        sRec = sShootOfW[wRecGrid];
        dsRecDw = ConstantArray[0.0, nRec];
        dsRecDw[[1]] = (-25.0 sRec[[1]] + 48.0 sRec[[2]] - 36.0 sRec[[3]] + 16.0 sRec[[4]] - 3.0 sRec[[5]]) / (12.0 dwRec);
        dsRecDw[[2]] = (-3.0 sRec[[1]] - 10.0 sRec[[2]] + 18.0 sRec[[3]] - 6.0 sRec[[4]] + sRec[[5]]) / (12.0 dwRec);
        dsRecDw[[3 ;; nRec - 2]] = (sRec[[1 ;; nRec - 4]] - 8.0 sRec[[2 ;; nRec - 3]] + 8.0 sRec[[4 ;; nRec - 1]] - sRec[[5 ;; nRec]]) / (12.0 dwRec);
        dsRecDw[[nRec - 1]] = (-sRec[[nRec - 4]] + 6.0 sRec[[nRec - 3]] - 18.0 sRec[[nRec - 2]] + 10.0 sRec[[nRec - 1]] + 3.0 sRec[[nRec]]) / (12.0 dwRec);
        dsRecDw[[nRec]] = (3.0 sRec[[nRec - 4]] - 16.0 sRec[[nRec - 3]] + 36.0 sRec[[nRec - 2]] - 48.0 sRec[[nRec - 1]] + 25.0 sRec[[nRec]]) / (12.0 dwRec);
        kRec = mZeroEps["kDerivs"][sRec, parShoot][[3]];
        shootRecKinInt = trapzVec[kRec * dsRecDw^2, dwRec];
        hShootAtM12 = -Re[sL[[1]][First[sRec]]] / (3.0 m50V2B);
        hShootAtP12 = -Re[sR[[1]][spR - Last[sRec]]] / (3.0 m50V2B);
        shootRecKinTgt = 3.0 m50V2B (hShootAtM12 - hShootAtP12);
        shootRecKinRelErr = Abs[shootRecKinInt - shootRecKinTgt] / Abs[shootRecKinTgt];

        (* Independent Kinetic Check 2 (R2-H1): matched-interval [-12,12] & split-half BVP vs shooter/vacuum targets *)
        bvpW12Idx = Range[iMidF - 150, iMidF + 150];
        bvpW12KinInt = trapzVec[kinDens[[bvpW12Idx]], dwF];
        shootVsBvpW12KinRelErr = Abs[shootRecKinInt - bvpW12KinInt] / Abs[bvpW12KinInt];
        shootVsBvpSMaxDiff = Max[Abs[sRec - sGrid[[bvpW12Idx]]]];

        kVacMShoot = Sqrt[-mZeroEps["ueDerivs"][{smR}, parShoot][[1, 1]] / (6.0 m50V2B)];
        kVacPShoot = Sqrt[-mZeroEps["ueDerivs"][{spR}, parShoot][[1, 1]] / (6.0 m50V2B)];
        kinTailL = 0.5 kGrid[[1]] bvpZeroFine["betaMin"] (sGrid[[1]] - sVacM)^2;
        kinTailR = 0.5 kGrid[[-1]] bvpZeroFine["betaPls"] (sGrid[[-1]] - sVacP)^2;
        crossKinLeftTgt = 3.0 m50V2B (kVacMShoot - h0Shoot);
        crossKinLeftRelErr = Abs[(kinLeft + kinTailL) - crossKinLeftTgt] / Abs[crossKinLeftTgt];
        crossKinRightTgt = 3.0 m50V2B (h0Shoot + kVacPShoot);
        crossKinRightRelErr = Abs[(kinRight + kinTailR) - crossKinRightTgt] / Abs[crossKinRightTgt];
        (* Continuous warp peak wPeakCont where A'(wPeakCont) = 0 on the BVP spline, matched to shooter 3 M h0Shoot *)
        Module[{apIntpW, kinIntpW, wSub, dwSub, ySub},
          apIntpW = Interpolation[Transpose[{wGrid, apGrid}], Method -> "Spline", InterpolationOrder -> 5];
          kinIntpW = Interpolation[Transpose[{wGrid, kinDens}], Method -> "Spline", InterpolationOrder -> 5];
          wPeakContBvp = sFind /. FindRoot[apIntpW[sFind] == 0.0, {sFind, 6.1, 6.5}, Method -> "Brent", AccuracyGoal -> 12];
          wSub = N[Subdivide[0.0, wPeakContBvp, 2000]];
          dwSub = wPeakContBvp / 2000.0;
          ySub = kinIntpW[wSub];
          kinPeakContBvp = (dwSub / 3.0) * (First[ySub] + Last[ySub] + 4.0 Total[ySub[[2 ;; -2 ;; 2]]] + 2.0 Total[ySub[[3 ;; -3 ;; 2]]]);
        ];
        crossKinPeakTgt = 3.0 m50V2B * h0Shoot;
        crossKinPeakRelErr = Abs[kinPeakContBvp - crossKinPeakTgt] / Abs[crossKinPeakTgt];
      ];

      (* Sensitivity integral dD/d(delta0) on (-inf, +inf) with A(0) = 0 (interior box + exact exterior AdS tails) *)
      dEpsPar = 10.0^-3 * parStar;
      uePlus = mZeroEps["ueDerivs"][sGrid, parStar + dEpsPar][[1]];
      ueMinus = mZeroEps["ueDerivs"][sGrid, parStar - dEpsPar][[1]];
      kPlusP = mZeroEps["kDerivs"][sGrid, parStar + dEpsPar][[3]];
      kMinusP = mZeroEps["kDerivs"][sGrid, parStar - dEpsPar][[3]];
      dUeDp = (uePlus - ueMinus) / (2.0 dEpsPar);
      dKDp = (kPlusP - kMinusP) / (2.0 dEpsPar);
      aZeroShifted = aGrid - aGrid[[bvpZeroFine["nHalf"]]];
      Module[{dUeVacM, dUeVacP},
        dUeVacM = (mZeroEps["ueDerivs"][{sVacM}, parStar + dEpsPar][[1, 1]] - mZeroEps["ueDerivs"][{sVacM}, parStar - dEpsPar][[1, 1]]) / (2.0 dEpsPar);
        dUeVacP = (mZeroEps["ueDerivs"][{sVacP}, parStar + dEpsPar][[1, 1]] - mZeroEps["ueDerivs"][{sVacP}, parStar - dEpsPar][[1, 1]]) / (2.0 dEpsPar);
        sensBoxV2B = Last[bvpZeroFine["cumFwd"]] . (Exp[4.0 aZeroShifted] * (dUeDp + 0.5 spGrid^2 * dKDp));
        sensTailV2B = (Exp[4.0 First[aZeroShifted]] / (4.0 bvpZeroFine["kMinus"])) * dUeVacM
                    + (Exp[4.0 Last[aZeroShifted]] / (4.0 bvpZeroFine["kPlus"])) * dUeVacP;
        sensIntV2B = sensBoxV2B + sensTailV2B;
      ];
      sensFdV2B = (shootV2B[parStar + dEpsPar, False]["mismatch"] - shootV2B[parStar - dEpsPar, False]["mismatch"]) / (2.0 dEpsPar);
      sensRelErrV2B = Abs[sensIntV2B - sensFdV2B] / Abs[sensIntV2B];

      v2bShootOk = (
        ueVacM < 0.0 && ueVacP < 0.0 && m0SqCoreVal > 0.5
        && v2bMaxImSeen == 0.0 && v2bMinRadSeen > 0.0
        && fiveOdeDomainsOk && fiveOdeMismatch < 10.0^-7 && fiveOdeRelMismatch < 10.0^-6
        && virialRelErr < 10.0^-7
        && kinLeftRelErr < 10.0^-5 && kinRightRelErr < 10.0^-5 && kinPeakRelErr < 10.0^-5
        && virLeftRelErr < 10.0^-5 && virRightRelErr < 10.0^-5
        && shootKinLeftRelErr < 10.0^-10 && shootKinRightRelErr < 10.0^-10 && shootKinPeakRelErr < 10.0^-10
        && shootVirLeftRelErr < 10.0^-10 && shootVirRightRelErr < 10.0^-10
        && shootRecKinRelErr < 10.0^-4 && shootVsBvpW12KinRelErr < 10.0^-4 && shootVsBvpSMaxDiff < 10.0^-5
        && crossKinLeftRelErr < 10.0^-5 && crossKinRightRelErr < 10.0^-5 && crossKinPeakRelErr < 10.0^-5
        && coreSpRelErr < 10.0^-5 && coreAppRelErr < 10.0^-5
        && m50SidesRelErr < 10.0^-6
        && barRatio < 1.0 && barRatio > 0.0
        && dLo > 0.0 && dHi < 0.0
        && Abs[wLStar] > 0.05 && Abs[dStar] / Abs[wLStar] < 10.0^-5
        && parShootRelDiff < 10.0^-6
        && widthRelDiff < 10.0^-5
        && sensRelErrV2B < 10.0^-4
      );
    ];

    w07Ok = anBenchOk && v2bShootOk;
    w07Metrics = <|
      "radicand_check_method" -> "unclipped_sqrt_sampled_1001_pts_per_branch",
      "analytic_d0" -> dAn0, "analytic_width_half" -> wAnWidth, "analytic_width_exact" -> N[wAnExact, 16],
      "analytic_width_abs_err" -> wAnWidthErr, "analytic_ctrl_mismatch" -> dAnCtrl,
      "analytic_sens_integral" -> dAnIntSens, "analytic_sens_fd" -> dAnFdSens,
      "analytic_sens_rel_err" -> anSensRelErr,
      "analytic_radicand_clipped" -> False, "analytic_max_im_sampled" -> anMaxImSeen, "analytic_min_radicand_sampled" -> anMinRadSeen,
      "v2b_radicand_clipped" -> False, "v2b_max_im_sampled" -> v2bMaxImSeen, "v2b_min_radicand_sampled" -> v2bMinRadSeen,
      "v2b_five_ode_domains_ok" -> fiveOdeDomainsOk,
      "v2b_five_ode_mismatch" -> fiveOdeMismatch, "v2b_five_ode_rel_mismatch" -> fiveOdeRelMismatch,
      "v2b_s_vac_minus" -> sVacM, "v2b_s_vac_plus" -> sVacP,
      "v2b_ue_vac_minus" -> ueVacM, "v2b_ue_vac_plus" -> ueVacP,
      "v2b_m50_from_minus" -> m50FromMinus, "v2b_m50_from_plus" -> m50FromPlus,
      "v2b_m50_sides_rel_err" -> m50SidesRelErr,
      "v2b_m0_sq_core" -> m0SqCoreVal,
      "v2b_virial_rel_err" -> virialRelErr,
      "bvp_recon_kin_left" -> kinLeft, "bvp_recon_kin_left_tgt" -> kinLeftTgt, "bvp_recon_kin_left_rel_err" -> kinLeftRelErr,
      "bvp_recon_kin_right" -> kinRight, "bvp_recon_kin_right_tgt" -> kinRightTgt, "bvp_recon_kin_right_rel_err" -> kinRightRelErr,
      "bvp_recon_kin_0_to_peak" -> kinPeak, "bvp_recon_kin_0_to_peak_tgt" -> kinPeakTgt, "bvp_recon_kin_0_to_peak_rel_err" -> kinPeakRelErr,
      "bvp_vir_left" -> virLeft, "bvp_vir_left_tgt" -> virLeftTgt, "bvp_vir_left_rel_err" -> virLeftRelErr,
      "bvp_vir_right" -> virRight, "bvp_vir_right_tgt" -> virRightTgt, "bvp_vir_right_rel_err" -> virRightRelErr,
      "shoot_ode_consistency_kin_left" -> shootKinLeft, "shoot_ode_consistency_kin_left_tgt" -> shootKinLeftTgt, "shoot_ode_consistency_kin_left_rel_err" -> shootKinLeftRelErr,
      "shoot_ode_consistency_kin_right" -> shootKinRight, "shoot_ode_consistency_kin_right_tgt" -> shootKinRightTgt, "shoot_ode_consistency_kin_right_rel_err" -> shootKinRightRelErr,
      "shoot_ode_consistency_kin_0_to_peak" -> shootKinPeak, "shoot_ode_consistency_kin_0_to_peak_tgt" -> shootKinPeakTgt, "shoot_ode_consistency_kin_0_to_peak_rel_err" -> shootKinPeakRelErr,
      "shoot_indep_vir_left" -> shootVirLeft, "shoot_indep_vir_left_tgt" -> shootVirLeftTgt, "shoot_indep_vir_left_rel_err" -> shootVirLeftRelErr,
      "shoot_indep_vir_right" -> shootVirRight, "shoot_indep_vir_right_tgt" -> shootVirRightTgt, "shoot_indep_vir_right_rel_err" -> shootVirRightRelErr,
      "shoot_reconstructed_sw_kin_w12" -> shootRecKinInt, "shoot_reconstructed_sw_kin_w12_tgt" -> shootRecKinTgt, "shoot_reconstructed_sw_kin_rel_err" -> shootRecKinRelErr,
      "bvp_kin_w12" -> bvpW12KinInt, "cross_shoot_vs_bvp_w12_kin_rel_err" -> shootVsBvpW12KinRelErr, "cross_shoot_vs_bvp_s_max_diff_w12" -> shootVsBvpSMaxDiff,
      "cross_bvp_vs_shoot_kin_left_tgt" -> crossKinLeftTgt, "cross_bvp_vs_shoot_kin_left_rel_err" -> crossKinLeftRelErr,
      "cross_bvp_vs_shoot_kin_right_tgt" -> crossKinRightTgt, "cross_bvp_vs_shoot_kin_right_rel_err" -> crossKinRightRelErr,
      "bvp_w_peak_cont" -> wPeakContBvp, "bvp_kin_0_to_cont_peak" -> kinPeakContBvp,
      "cross_bvp_vs_shoot_kin_peak_tgt" -> crossKinPeakTgt, "cross_bvp_vs_shoot_kin_peak_rel_err" -> crossKinPeakRelErr,
      "v2b_core_sqrtK_sp" -> coreSpLhs, "v2b_core_app" -> coreAppLhs,
      "v2b_core_sp_rel_err" -> coreSpRelErr, "v2b_core_app_rel_err" -> coreAppRelErr,
      "v2b_barrier_int" -> barInt, "v2b_barrier_rhs" -> barRhs, "v2b_barrier_ratio" -> barRatio,
      "v2b_d_0p95" -> dLo, "v2b_d_star" -> dStar, "v2b_d_1p05" -> dHi,
      "v2b_wL0_star" -> wLStar, "v2b_wR0_star" -> wRStar,
      "v2b_delta0_shoot" -> parShoot, "v2b_delta0_bvp" -> parStar, "v2b_delta0_rel_diff" -> parShootRelDiff,
      "v2b_width_half_shoot" -> widthShoot, "v2b_width_half_bvp" -> widthBvp, "v2b_width_rel_diff" -> widthRelDiff,
      "v2b_sens_box" -> sensBoxV2B, "v2b_sens_tail" -> sensTailV2B,
      "v2b_sens_integral" -> sensIntV2B, "v2b_sens_fd" -> sensFdV2B, "v2b_sens_rel_err" -> sensRelErrV2B
    |>;
  ];

  Global`umRecordNumeric[
    "W07", "B",
    "Independent unclipped first-order 5-ODE inward shooter (W_L(0)-W_R(0)), reconstructed-s(w) & cross-solver kinetic checks, independent Virial integrals, barrier inequality, sensitivity, & analytic benchmark",
    w07Ok,
    "AnBench D0=" <> Global`umFmtReal[w07Metrics["analytic_d0"], 3]
      <> " wErr=" <> Global`umFmtReal[w07Metrics["analytic_width_abs_err"], 2]
      <> " | V2B 5ODE_mis=" <> Global`umFmtReal[w07Metrics["v2b_five_ode_mismatch"], 2]
      <> " recKinErr=" <> Global`umFmtReal[w07Metrics["shoot_reconstructed_sw_kin_rel_err"], 2]
      <> " crossW12=" <> Global`umFmtReal[w07Metrics["cross_shoot_vs_bvp_w12_kin_rel_err"], 2]
      <> " vir<" <> Global`umFmtReal[Max[w07Metrics["shoot_indep_vir_left_rel_err"], w07Metrics["shoot_indep_vir_right_rel_err"]], 2]
      <> " d0Diff=" <> Global`umFmtReal[w07Metrics["v2b_delta0_rel_diff"], 3]
      <> " sensErr=" <> Global`umFmtReal[w07Metrics["v2b_sens_rel_err"], 3],
    "Independent field-space unclipped single-pass 5-ODE NDSolve inward shooter verifying V2B_ZeroEps (endpoints & 5-ODE mismatch gated; radicand positivity & Im==0 sampled at 1,001 points per branch on each unclipped interpolating solution). Reclassifies 5-ODE I_kin as ODE integration consistency and adds two independent kinetic checks: inverted s_shoot(w) 4th-order FD quadrature on [-12,12] and cross-solver BVP-vs-shooter comparisons on [-12,12] and split halves."
  ];

  sharedHelpers = <|
    "x0" -> x0, "xB" -> xB, "sB" -> sB, "m50V2B" -> m50V2B, "j520" -> j520, "j720" -> j720,
    "j52Fn" -> j52Fn, "j72Fn" -> j72Fn, "makeV2BModel" -> makeV2BModel,
    "solveV2BFullLineBvp" -> solveV2BFullLineBvp,
    "solveDiracAndTtOnBvp" -> solveDiracAndTtOnBvp,
    "solvePhotonAndDtnOnBvp" -> solvePhotonAndDtnOnBvp,
    "evalRs2SpectralIntegral" -> evalRs2SpectralIntegral,
    "bvpZeroFine" -> bvpZeroFine, "bvpZeroBox2" -> bvpZeroBox2,
    "trapzVec" -> trapzVec
  |>;

  <|
    "w01_ok" -> w01Ok, "w02_ok" -> w02Ok, "w03_ok" -> w03Ok,
    "w04_ok" -> w04Ok, "w05_ok" -> w05Ok, "w06_ok" -> w06Ok, "w07_ok" -> w07Ok,
    "bvp_zero_coarse" -> KeyDrop[bvpZeroCoarse, {"w", "s", "sp", "a", "ap", "f", "k", "cumFwd"}],
    "bvp_zero_fine" -> KeyDrop[bvpZeroFine, {"w", "s", "sp", "a", "ap", "f", "k", "cumFwd"}],
    "bvp_zero_box2" -> KeyDrop[bvpZeroBox2, {"w", "s", "sp", "a", "ap", "f", "k", "cumFwd"}],
    "bvp_arch2_fine" -> KeyDrop[bvpArch2Fine, {"w", "s", "sp", "a", "ap", "f", "k", "cumFwd"}],
    "asym_curve" -> asymCurve,
    "asym_slope_fit" -> asymSlopeFit,
    "asym_slope_pred" -> asymSlopePred,
    "asym_inv_spread" -> asymInvSpread,
    "sl_coarse" -> slCoarse, "sl_fine" -> slFine, "sl_ext" -> slExt,
    "sl_m0_grid_diff" -> slM0GridDiff, "sl_m0_ext_diff" -> slM0ExtDiff,
    "photon_dtn" -> KeyDrop[phRes, {"psiPh0"}],
    "dirac_tt_coarse" -> dirCoarse, "dirac_tt_fine" -> dirFine, "dirac_tt_box2" -> dirBox2,
    "dirac_mD0_grid_diff" -> mD0GridDiff, "dirac_mD0_box_diff" -> mD0BoxDiff,
    "delta_G_UV_grid_shift" -> dGGridShift, "delta_G_UV_box_shift" -> dGBoxShift,
    "rs2_zero_eps" -> rs2Zero, "rs2_arch2" -> rs2Arch2,
    "rs2_prec_ref_diff_wp24_vs_wp36" -> rs2PrecRefDiff,
    "rs2_prec_ref_diff_r1" -> rs2PrecRefDiffR1,
    "rs2_prec_ref_diff_r1000" -> rs2PrecRefDiffR1000,
    "upstream_v4d_script_sha256" -> v4dActualHashes,
    "upstream_ref_json_sha256" -> <|
      "step4_v4d_file" -> step4FileSha, "step4_v4d_payload" -> step4Json["payload_sha256"],
      "probe53_v6_file" -> p53FileSha, "probe53_v6_payload" -> p53Json["payload_sha256"],
      "probe54_v4_file" -> p54FileSha, "probe54_v4_payload" -> p54Json["payload_sha256"]
    |>,
    "cross_checks" -> crossChecks, "max_cross_rel_err" -> maxCrossRelErr,
    "inward_wall_matcher" -> w07Metrics,
    "sharedHelpers" -> sharedHelpers
  |>
];

End[];
EndPackage[];
