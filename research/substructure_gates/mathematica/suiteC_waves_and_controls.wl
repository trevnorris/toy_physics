(* ============================================================================
   Suites C & D (v3) — Live 1+1D Wave PDEs & 8 Paired MUST-FAIL Kill-Controls
   Private context (zero Global leaks), exact nonlinear BI Hamiltonian centroid
   weighting (C03), true well-crossing 700-step reversal check (C01, T=7.0 > 6.525
   with verified xEmTurn > 0), BOTH fixed-c1 and A05 species-matched O(F^4) checks
   (C06), exact A11-matched magnetic cosine Lagrangian (D06), and explicit two-radius
   slope framing (D07/D08).
   Strictly camelCase identifiers (zero underscores in symbol names!).
   ============================================================================ *)

BeginPackage["umSuiteC`"];
Begin["`Private`"];

Global`runSuitesCAndD[resB_Association] := Module[
  {
    pdeNx = 512, pdeDx = 0.1, pdeDt = 0.01, pdeNSteps = 1200,
    pdeX0 = -6.0, pdeSig = 0.7,
    wellPhi0 = 0.12, wellWidth = 2.0,
    biBMax = 1.0, biWidth = 2.0,
    gertEps = 0.15, gertK0 = 2.5,
    blueK0 = 8.0, viscGamma = 0.3,
    ehNx = 512, ehDx = 0.05, ehDt = 0.01, ehT1 = 2.0, ehT2 = 4.0,
    ehB0 = 0.8, ehAlpha = 0.002,
    d1Per4th, runTwoTierPde, runOf4BirefPde, runSupercritBiVsCos, evalGertHessMinEig, evalTwoFormHessLive,
    flatRes, wellRes, blueRes, biRes, gertRes, revRes, viscRes, nordRes,
    wkbWellPred, shapiroEm, shapiroGw, shapiroRatio, c01Ok,
    kRatioMeas, kRatioPred, freqObsPred, c02Ok,
    wkbBiPred, biDelayEm, biDelayGw, biSupRes, c03Ok,
    gertMinEig, gertConvMeas, gertConvWkb, gertEnergyDrift, c04Ok,
    revEnergyRatio, viscEnergyRatio, viscEnergyPred, c05Ok,
    ehDirac, ehEqDofFixedC1, ehEqDofMatchedSpecies, c06Ok,
    d01Killed, d02Killed, d03Killed, twoFormRes, d04Killed, d05Killed,
    cosSupRes, d06Killed, unconfR10, unconfR20, unconfPow, d07Killed, d08Killed
  },

  Global`umSubBanner["SUITE C: Live 1+1D Wave PDEs (Shapiro, Blueshift, BI, Gertsenshtein, O(F^4))"];

  d1Per4th[y_, dx_] := (-RotateLeft[y, 2] + 8.0 RotateLeft[y, 1] - 8.0 RotateRight[y, 1] + RotateRight[y, 2]) / (12.0 dx);

  (* --------------------------------------------------------------------------
     Master 1+1D 4-Channel Hamiltonian RK4 Wave PDE Solver
     -------------------------------------------------------------------------- *)
  runTwoTierPde[mode_String] := Module[
    {
      x, sech2W, sech2B, phiX, nX, aX, cMf, naGw, nOverA3, b0X, gcX, gamV,
      useBi, useGert, env, amp = 10.0^-3, dy0, dbz0, h0, pi0,
      rhsFn, stepRk4, centEnergy, st0, st, xEm0, xGw0, eEm0, eGw0, eTot0,
      xEmF, xGwF, eEmF, eGwF, eTotF, kInWell = 0.0, blueCap = False,
      stepI, xEmC, win, sigW, spec, ks, kIdx, stRev, refN, revErr = 0.0, revSteps = 700, xEmTurn = 0.0, posIdx
    },
    x = (Range[0, pdeNx - 1] - 0.5 pdeNx) pdeDx;
    posIdx = Flatten[Position[x, v_ /; v > 0.0, {1}]];
    sech2W = 1.0 / Cosh[x / wellWidth]^2;
    sech2B = 1.0 / Cosh[x / biWidth]^2;

    Which[
      mode === "masterWell" || mode === "blueshift",
      phiX = wellPhi0 sech2W; nX = Sqrt[1.0 - 2.0 phiX]; aX = Sqrt[1.0 + 2.0 phiX],
      mode === "nordstromKill",
      phiX = wellPhi0 sech2W; nX = Exp[phiX]; aX = Exp[phiX],
      True,
      nX = ConstantArray[1.0, pdeNx]; aX = ConstantArray[1.0, pdeNx]
    ];

    cMf = nX / aX;
    naGw = nX aX;
    nOverA3 = nX / aX^3;
    b0X = If[mode === "biBarrier", biBMax sech2B, ConstantArray[0.0, pdeNx]];
    gcX = If[mode === "gertsenshtein", gertEps sech2B, ConstantArray[0.0, pdeNx]];
    gamV = If[mode === "viscousKill", viscGamma, 0.0];
    useBi = (mode === "biBarrier");
    useGert = (mode === "gertsenshtein");

    env = Exp[-0.5 ((x - pdeX0) / pdeSig)^2];
    Which[
      mode === "blueshift",
      dy0 = amp env Cos[blueK0 (x - pdeX0)]; dbz0 = dy0;
      h0 = ConstantArray[0.0, pdeNx]; pi0 = ConstantArray[0.0, pdeNx],
      mode === "gertsenshtein",
      dy0 = ConstantArray[0.0, pdeNx]; dbz0 = ConstantArray[0.0, pdeNx];
      h0 = amp env Cos[gertK0 (x - pdeX0)]; pi0 = -d1Per4th[h0, pdeDx],
      mode === "reversibleGw" || mode === "viscousKill",
      dy0 = ConstantArray[0.0, pdeNx]; dbz0 = ConstantArray[0.0, pdeNx];
      h0 = amp env Cos[4.0 (x - pdeX0)]; pi0 = -(aX^3 / nX) d1Per4th[h0, pdeDx],
      True,
      dy0 = amp env; dbz0 = amp env;
      h0 = amp env; pi0 = -(aX^3 / nX) d1Per4th[h0, pdeDx]
    ];

    rhsFn[stIn_] := Module[{dy = stIn[[1]], dbz = stIn[[2]], hp = stIn[[3]], pip = stIn[[4]], bz, rBi, rBg, ey, hz, dHp, dPip},
      Which[
        useBi,
        bz = b0X + dbz;
        rBi = Sqrt[1.0 + dy^2 + bz^2 + (dy bz)^2];
        rBg = Sqrt[1.0 + b0X^2];
        ey = cMf (dy (1.0 + bz^2) / rBi);
        hz = cMf (bz (1.0 + dy^2) / rBi - b0X / rBg);
        dHp = nOverA3 pip;
        dPip = d1Per4th[naGw d1Per4th[hp, pdeDx], pdeDx] - gamV pip,
        useGert,
        ey = dy;
        hz = dbz - gcX hp;
        dHp = pip;
        dPip = d1Per4th[d1Per4th[hp, pdeDx], pdeDx] + gcX hz,
        True,
        ey = cMf dy;
        hz = cMf dbz;
        dHp = nOverA3 pip;
        dPip = d1Per4th[naGw d1Per4th[hp, pdeDx], pdeDx] - gamV pip
      ];
      {-d1Per4th[hz, pdeDx], -d1Per4th[ey, pdeDx], dHp, dPip}
    ];

    stepRk4[stIn_, dtS_] := Module[{k1, k2, k3, k4},
      k1 = rhsFn[stIn];
      k2 = rhsFn[stIn + 0.5 dtS k1];
      k3 = rhsFn[stIn + 0.5 dtS k2];
      k4 = rhsFn[stIn + dtS k3];
      stIn + (dtS/6.0) (k1 + 2.0 k2 + 2.0 k3 + k4)
    ];

    centEnergy[stIn_, transOnly_] := Module[
      {dy = stIn[[1]], dbz = stIn[[2]], hp = stIn[[3]], pip = stIn[[4]],
       uEmFree, hzInt, uEmInt, hx, uGw, eEm, eGw, eTot, xEm, xGw, bz, rBi, rBg},
      (* For BI barrier, use EXACT nonlinear BI perturbation Hamiltonian energy density! *)
      If[useBi,
        bz = b0X + dbz;
        rBi = Sqrt[1.0 + dy^2 + bz^2 + (dy bz)^2];
        rBg = Sqrt[1.0 + b0X^2];
        uEmFree = Clip[cMf (rBi - rBg - (b0X / rBg) dbz), {0.0, Infinity}],
        uEmFree = 0.5 cMf (dy^2 + dbz^2)
      ];
      hzInt = If[useGert, dbz - gcX hp, dbz];
      uEmInt = If[useBi, uEmFree, 0.5 cMf (dy^2 + hzInt^2)];
      hx = d1Per4th[hp, pdeDx];
      uGw = 0.5 (nOverA3 pip^2 + naGw hx^2);
      eEm = Total[uEmFree] pdeDx;
      eGw = Total[uGw] pdeDx;
      eTot = Total[uEmInt + uGw] pdeDx;
      If[transOnly,
        Module[{uEmC = uEmFree[[posIdx]], uGwC = uGw[[posIdx]], xC = x[[posIdx]], eEmC, eGwC},
          eEmC = Total[uEmC] pdeDx;
          eGwC = Total[uGwC] pdeDx;
          xEm = If[eEmC > 10.0^-30, (Total[xC uEmC] pdeDx) / eEmC, 0.0];
          xGw = If[eGwC > 10.0^-30, (Total[xC uGwC] pdeDx) / eGwC, 0.0];
        ],
        xEm = If[eEm > 10.0^-30, (Total[x uEmFree] pdeDx) / eEm, 0.0];
        xGw = If[eGw > 10.0^-30, (Total[x uGw] pdeDx) / eGw, 0.0];
      ];
      {xEm, xGw, eEm, eGw, eTot}
    ];

    st0 = {dy0, dbz0, h0, pi0};
    {xEm0, xGw0, eEm0, eGw0, eTot0} = centEnergy[st0, False];
    st = st0;

    Do[
      st = stepRk4[st, pdeDt];
      If[mode === "blueshift" && !blueCap,
        xEmC = centEnergy[st, False][[1]];
        If[xEmC >= 0.0,
          win = UnitStep[2.5 - Abs[x]];
          sigW = st[[1]] win;
          spec = Abs[Take[Fourier[sigW, FourierParameters -> {1, -1}], pdeNx/2 + 1]]^2;
          ks = (2.0 N[Pi] / (pdeNx pdeDx)) Range[0, pdeNx/2];
          kIdx = Flatten[Position[ks, kv_ /; kv > 2.0, {1}]];
          kInWell = Total[ks[[kIdx]] spec[[kIdx]]] / Max[Total[spec[[kIdx]]], 10.0^-30];
          blueCap = True;
        ]
      ],
      {stepI, 1, pdeNSteps}
    ];
    {xEmF, xGwF, eEmF, eGwF, eTotF} = centEnergy[st, True];

    (* True well-crossing reversal check: 700 steps forward (T=7.0 > 6.525 crosses x=0 well center!) + 700 backward! *)
    If[MemberQ[{"flat", "masterWell", "gertsenshtein", "reversibleGw"}, mode],
      stRev = st0;
      Do[stRev = stepRk4[stRev, pdeDt], {revSteps}];
      xEmTurn = centEnergy[stRev, False][[1]];
      Do[stRev = stepRk4[stRev, -pdeDt], {revSteps}];
      refN = Max[Norm[dy0], Norm[h0], 10.0^-30];
      revErr = Max[Table[Norm[stRev[[i]] - st0[[i]]] / refN, {i, 1, 4}]];
    ];

    <|
      "xEmEnd" -> xEmF, "xGwEnd" -> xGwF,
      "eEm0" -> eEm0, "eEmEnd" -> eEmF,
      "eGw0" -> eGw0, "eGwEnd" -> eGwF,
      "eTot0" -> eTot0, "eTotEnd" -> eTotF,
      "thetaG" -> Total[gcX] pdeDx,
      "maxCmfDev" -> Max[Abs[cMf - 1.0]],
      "kInWell" -> kInWell,
      "xEmTurn700" -> xEmTurn,
      "revErr700" -> revErr
    |>
  ];

  (* C01: Shared Master-Floor Gravity Well (Transmitted Centroid Displacement + True Well-Crossing Reversal) *)
  flatRes = runTwoTierPde["flat"];
  wellRes = runTwoTierPde["masterWell"];
  wkbWellPred = NIntegrate[Sqrt[(1.0 + 2.0 wellPhi0 Sech[xv/wellWidth]^2) / (1.0 - 2.0 wellPhi0 Sech[xv/wellWidth]^2)] - 1.0,
    {xv, -0.5 pdeNx pdeDx, 0.5 pdeNx pdeDx}];
  shapiroEm = flatRes["xEmEnd"] - wellRes["xEmEnd"];
  shapiroGw = flatRes["xGwEnd"] - wellRes["xGwEnd"];
  shapiroRatio = shapiroGw / shapiroEm;
  c01Ok = (
    Abs[shapiroEm - wkbWellPred] / wkbWellPred < 0.015
    && Abs[shapiroRatio - 1.0] < 0.005
    && wellRes["xEmTurn700"] > 0.0
    && wellRes["revErr700"] < 10.0^-7
  );
  Global`umRecordNumeric[
    "C01", "SuiteC",
    "1+1D Master-Floor well: transmitted centroid displacement (EM vs GW ~ WKB) + 700-step well-crossing reversal",
    c01Ok,
    "dx_EM=" <> Global`umFmtReal[shapiroEm, 5] <> ", dx_GW=" <> Global`umFmtReal[shapiroGw, 5] <>
    ", ratio=" <> Global`umFmtReal[shapiroRatio, 5] <> ", xTurn=" <> Global`umFmtReal[wellRes["xEmTurn700"], 3] <>
    ", rev700=" <> Global`umFmtReal[wellRes["revErr700"], 2],
    "4th-order RK4 512-pt two-channel wave PDE (T=7.0 > 6.525 genuinely crosses x=0 before reversing)"
  ];

  (* C02: Photon Coordinate-Wavenumber Compression a/N *)
  blueRes = runTwoTierPde["blueshift"];
  kRatioMeas = blueRes["kInWell"] / blueK0;
  kRatioPred = Sqrt[(1.0 + 2.0 wellPhi0) / (1.0 - 2.0 wellPhi0)];
  freqObsPred = 1.0 / Sqrt[1.0 - 2.0 wellPhi0];
  c02Ok = (Abs[kRatioMeas - kRatioPred] / kRatioPred < 0.02);
  Global`umRecordNumeric[
    "C02", "SuiteC",
    "Live photon coordinate-wavenumber compression k_in/k_out = a/N inside gravity well (static 1/N reported separately)",
    c02Ok,
    "k_in/k0=" <> Global`umFmtReal[kRatioMeas, 5] <> " vs a/N=" <> Global`umFmtReal[kRatioPred, 5] <>
    " (static 1/N=" <> Global`umFmtReal[freqObsPred, 5] <> ")",
    "k0=8.0 windowed FFT at well bottom (GW initialized to zero)"
  ];

  (* C03: Uncoupled BI Magnetic Barrier (Exact Nonlinear BI Hamiltonian Energy Weighting!) & Supercritical Stability *)
  biRes = runTwoTierPde["biBarrier"];
  wkbBiPred = NIntegrate[Sqrt[1.0 + (biBMax Sech[xv/biWidth]^2)^2] - 1.0,
    {xv, -0.5 pdeNx pdeDx, 0.5 pdeNx pdeDx}];
  biDelayEm = flatRes["xEmEnd"] - biRes["xEmEnd"];
  biDelayGw = flatRes["xGwEnd"] - biRes["xGwEnd"];

  runSupercritBiVsCos[kind_String, b0Val_] := Module[
    {nx = 512, dx = 0.05, dt = 0.01, x, posIdx, xPos, st, constitFn, rhsFn, stepRk4, n1 = 300, n2 = 500,
     x1 = 0.0, x2 = 0.0, initMax, maxAmp = 0.0, blewUp = False, steps = 0, sI, centFn},
    x = (Range[0, nx - 1] - 0.5 nx) dx;
    posIdx = Flatten[Position[x, v_ /; v > 0.0, {1}]];
    xPos = x[[posIdx]];
    st = {10.0^-3 Exp[-0.5 (x/0.45)^2], ConstantArray[0.0, nx]};
    initMax = Max[Abs[st[[1]]]];

    (* kind==="cos" matches A11's EXACT magnetic cosine plaquette Lagrangian L=(1/2)E^2 + b^2(Cos[By/b]+Cos[Bz/b]-2):
       D = E -> Ey = Dy identically, Hz = Sin[Bz] - Sin[B0]! *)
    constitFn[stIn_] := Module[{dy = stIn[[1]], dbz = stIn[[2]], bz = b0Val + stIn[[2]], rBi, rBg},
      If[kind === "bi",
        rBi = Sqrt[1.0 + dy^2 + bz^2 + (dy bz)^2];
        rBg = Sqrt[1.0 + b0Val^2];
        {dy (1.0 + bz^2) / rBi, bz (1.0 + dy^2) / rBi - b0Val / rBg},
        {dy, Sin[bz] - Sin[b0Val]}
      ]
    ];
    rhsFn[stIn_] := Module[{eh = constitFn[stIn]},
      {-d1Per4th[eh[[2]], dx], -d1Per4th[eh[[1]], dx]}
    ];
    stepRk4[stIn_] := Module[{k1, k2, k3, k4},
      k1 = rhsFn[stIn];
      k2 = rhsFn[stIn + 0.5 dt k1];
      k3 = rhsFn[stIn + 0.5 dt k2];
      k4 = rhsFn[stIn + dt k3];
      stIn + (dt/6.0) (k1 + 2.0 k2 + 2.0 k3 + k4)
    ];
    centFn[stIn_] := Module[{dy = stIn[[1]], dbz = stIn[[2]], bz = b0Val + stIn[[2]], rBi, rBg, u, up},
      If[kind === "bi",
        rBi = Sqrt[1.0 + dy^2 + bz^2 + (dy bz)^2];
        rBg = Sqrt[1.0 + b0Val^2];
        u = rBi - rBg - (b0Val / rBg) dbz,
        u = 0.5 (dy^2 + dbz^2)
      ];
      up = Clip[u[[posIdx]], {0.0, Infinity}];
      Total[xPos up] / Max[Total[up], 10.0^-30]
    ];

    Do[
      st = stepRk4[st];
      steps = sI;
      maxAmp = Max[maxAmp, Max[Abs[st[[1]]]], Max[Abs[st[[2]]]]];
      If[!NumberQ[maxAmp] || maxAmp / initMax > 10000.0, blewUp = True; Break[]];
      If[sI == n1, x1 = centFn[st]],
      {sI, 1, n2}
    ];
    x2 = If[blewUp, 0.0, centFn[st]];
    <|"blewUp" -> blewUp, "maxGrowth" -> maxAmp/initMax, "steps" -> steps, "vMeas" -> (x2 - x1)/((n2 - n1) dt)|>
  ];

  biSupRes = runSupercritBiVsCos["bi", 1.7];
  c03Ok = (
    Abs[biDelayEm - wkbBiPred] / wkbBiPred < 0.01
    && Abs[biDelayGw] < 10.0^-12
    && !biSupRes["blewUp"]
    && Abs[biSupRes["vMeas"] - 1.0/Sqrt[1.0 + 1.7^2]] < 0.005
  );
  Global`umRecordNumeric[
    "C03", "SuiteC",
    "Uncoupled BI barrier (exact BI Hamiltonian centroid: dx_EM~WKB, dx_GW==0) & supercritical B0/b=1.70 stability",
    c03Ok,
    "dx_EM=" <> Global`umFmtReal[biDelayEm, 5] <> " (WKB=" <> Global`umFmtReal[wkbBiPred, 5] <>
    "), dx_GW=0, v_BI(1.7)=" <> Global`umFmtReal[biSupRes["vMeas"], 4],
    "Nonlinear BI PDE weighted with exact nonlinear BI perturbation Hamiltonian energy"
  ];

  (* C04: Positive-Semidefinite Completed-Square Gertsenshtein Conversion & 128-pt Hessian Eigenvalues *)
  evalGertHessMinEig[nPts_Integer: 128] := Module[{dxN, xN, gcN, dN, gN, hPot, j},
    dxN = (pdeNx pdeDx) / nPts;
    xN = (Range[0, nPts - 1] - 0.5 nPts) dxN;
    gcN = gertEps / Cosh[xN / biWidth]^2;
    dN = ConstantArray[0.0, {nPts, nPts}];
    Do[
      dN[[j, Mod[j, nPts] + 1]] = 8.0 / (12.0 dxN);
      dN[[j, Mod[j + 1, nPts] + 1]] = -1.0 / (12.0 dxN);
      dN[[j, Mod[j - 2, nPts] + 1]] = -8.0 / (12.0 dxN);
      dN[[j, Mod[j - 3, nPts] + 1]] = 1.0 / (12.0 dxN),
      {j, 1, nPts}
    ];
    gN = DiagonalMatrix[gcN];
    hPot = ArrayFlatten[{{IdentityMatrix[nPts], -gN}, {-gN, gN . gN + Transpose[dN] . dN}}];
    Min[Eigenvalues[hPot]]
  ];

  gertMinEig = evalGertHessMinEig[128];
  gertRes = runTwoTierPde["gertsenshtein"];
  gertConvMeas = gertRes["eEmEnd"] / gertRes["eTot0"];
  gertConvWkb = Sin[0.5 gertRes["thetaG"]]^2;
  gertEnergyDrift = Abs[gertRes["eTotEnd"] - gertRes["eTot0"]] / gertRes["eTot0"];
  c04Ok = (
    gertMinEig > -10.0^-13
    && Abs[gertConvMeas - gertConvWkb] / gertConvWkb < 0.015
    && gertEnergyDrift < 10.0^-6
    && gertRes["revErr700"] < 10.0^-6
  );
  Global`umRecordNumeric[
    "C04", "SuiteC",
    "Completed-square Gertsenshtein GW->EM conversion (N=128 minHessEig>=0, P_conv~sin^2(Th/2), |dE/E|<1e-6)",
    c04Ok,
    "minEig(N=128)=" <> Global`umFmtReal[gertMinEig, 2] <> ", P_conv=" <> Global`umFmtReal[gertConvMeas, 5] <>
    " (WKB=" <> Global`umFmtReal[gertConvWkb, 5] <> "), dE/E=" <> Global`umFmtReal[gertEnergyDrift, 2],
    "Chosen positive-semidefinite completed-square Hamiltonian H_Gert >= 0 + 700-step reversal"
  ];

  (* C05: Matched-Spectrum k0=4 Reversible vs Imposed-Gamma Viscous GW PDE *)
  revRes = runTwoTierPde["reversibleGw"];
  viscRes = runTwoTierPde["viscousKill"];
  revEnergyRatio = revRes["eGwEnd"] / revRes["eGw0"];
  viscEnergyRatio = viscRes["eGwEnd"] / viscRes["eGw0"];
  viscEnergyPred = Exp[-viscGamma pdeNSteps pdeDt];
  c05Ok = (
    Abs[revEnergyRatio - 1.0] < 10.0^-4
    && revRes["revErr700"] < 10.0^-5
    && Abs[viscEnergyRatio - viscEnergyPred] / viscEnergyPred < 0.01
  );
  Global`umRecordNumeric[
    "C05", "SuiteC",
    "Matched-spectrum k0=4 GW propagation: reversible conservation vs imposed-gamma viscous damping",
    c05Ok,
    "E_rev/E0=" <> Global`umFmtReal[revEnergyRatio, 7] <> ", E_visc/E0=" <> Global`umFmtReal[viscEnergyRatio, 5] <>
    " (pred=" <> Global`umFmtReal[viscEnergyPred, 5] <> ")",
    "Identical k0=4.0 initial spectrum, gamma=0 vs gamma=0.30"
  ];

  (* C06: Live O(F^4) 4-Component Nonlinear EM PDE — BOTH Fixed-c1 AND A05 Species-Matched Normalizations! *)
  runOf4BirefPde[c1Val_, c2Val_] := Module[
    {x, posIdx, xPos, h0z, n1, n2, constitFn, measPol, vPerp, vPar, vPerpPred, vParPred},
    x = (Range[0, ehNx - 1] - 0.5 ehNx) ehDx;
    posIdx = Flatten[Position[x, v_ /; v > 0.0, {1}]];
    xPos = x[[posIdx]];
    h0z = ehB0 - 4.0 c1Val ehB0^3;
    n1 = Round[ehT1 / ehDt]; n2 = Round[ehT2 / ehDt];

    constitFn[stIn_] := Module[{dy = stIn[[1]], dz = stIn[[2]], by = stIn[[3]], bz = ehB0 + stIn[[4]], sInv, pInv},
      sInv = dy^2 + dz^2 - by^2 - bz^2;
      pInv = 2.0 (dy by + dz bz);
      {
        dy - 4.0 c1Val sInv dy - 4.0 c2Val pInv by,
        dz - 4.0 c1Val sInv dz - 4.0 c2Val pInv bz,
        by + 4.0 c1Val sInv by - 4.0 c2Val pInv dy,
        bz + 4.0 c1Val sInv bz - 4.0 c2Val pInv dz
      }
    ];

    measPol[pol_String] := Module[{pulse, z0, st, rhsFn, centFn, x1 = 0.0, x2, sI, k1, k2, k3, k4},
      pulse = 10.0^-3 Exp[-0.5 (x/0.6)^2];
      z0 = ConstantArray[0.0, ehNx];
      st = If[pol === "perp", {pulse, z0, z0, z0}, {z0, pulse, z0, z0}];
      rhsFn[s_] := Module[{c = constitFn[s]},
        {-d1Per4th[c[[4]], ehDx], d1Per4th[c[[3]], ehDx], d1Per4th[c[[2]], ehDx], -d1Per4th[c[[1]], ehDx]}
      ];
      centFn[s_] := Module[{c = constitFn[s], u, up},
        u = 0.5 (s[[1]] c[[1]] + s[[2]] c[[2]] + s[[3]] c[[3]] + s[[4]] (c[[4]] - h0z));
        up = Clip[u[[posIdx]], {0.0, Infinity}];
        Total[xPos up] / Max[Total[up], 10.0^-30]
      ];
      Do[
        k1 = rhsFn[st];
        k2 = rhsFn[st + 0.5 ehDt k1];
        k3 = rhsFn[st + 0.5 ehDt k2];
        k4 = rhsFn[st + ehDt k3];
        st = st + (ehDt/6.0) (k1 + 2.0 k2 + 2.0 k3 + k4);
        If[sI == n1, x1 = centFn[st]],
        {sI, 1, n2}
      ];
      x2 = centFn[st];
      (x2 - x1) / (ehT2 - ehT1)
    ];

    vPerp = measPol["perp"];
    vPar = measPol["par"];
    vPerpPred = Sqrt[(1.0 + 4.0 c1Val ehB0^2) (1.0 - 12.0 c1Val ehB0^2)];
    vParPred = Sqrt[(1.0 + 4.0 c1Val ehB0^2 - 8.0 c2Val ehB0^2) (1.0 - 4.0 c1Val ehB0^2)];
    <|"vPerp" -> vPerp, "vPar" -> vPar, "vPerpPred" -> vPerpPred, "vParPred" -> vParPred, "biref" -> Abs[vPar - vPerp]|>
  ];

  (* Dirac baseline: c1 = ehAlpha, c2 = (7/4) ehAlpha *)
  ehDirac = runOf4BirefPde[ehAlpha, (7.0/4.0) ehAlpha];
  (* 1. Fixed-c1 ratio isolation: c1 = ehAlpha, c2 = ehAlpha *)
  ehEqDofFixedC1 = runOf4BirefPde[ehAlpha, ehAlpha];
  (* 2. Exact A05 species-matched normalization (1 Dirac + 2 complex scalars -> 7.5/4 = 1.875x c1!):
        leading O(F^4) cancels identically; residual ~1.86e-4 is uncontrolled O((c1 B0^2)^2) truncation term! *)
  ehEqDofMatchedSpecies = runOf4BirefPde[(15.0/8.0) ehAlpha, (15.0/8.0) ehAlpha];
  c06Ok = (
    ehDirac["biref"] > 0.003
    && ehEqDofFixedC1["biref"] < 0.0001
    && ehEqDofMatchedSpecies["biref"] < 0.00025
    && ehDirac["biref"] / Max[ehEqDofFixedC1["biref"], 10.0^-12] > 40.0
    && ehDirac["biref"] / Max[ehEqDofMatchedSpecies["biref"], 10.0^-12] > 15.0
    && Abs[ehDirac["vPerp"] - ehDirac["vPerpPred"]] < 0.0005
    && Abs[ehDirac["vPar"] - ehDirac["vParPred"]] < 0.0005
  );
  Global`umRecordNumeric[
    "C06", "SuiteC",
    "Live O(F^4) EM PDE: Dirac (7/4) vs equal-d.o.f. multiplet (both fixed-c1 & A05 species-matched normalizations)",
    c06Ok,
    "Dirac=" <> Global`umFmtReal[ehDirac["biref"], 5] <>
    ", fixedC1=" <> Global`umFmtReal[ehEqDofFixedC1["biref"], 2] <>
    " (" <> Global`umFmtReal[ehDirac["biref"]/ehEqDofFixedC1["biref"], 1] <> "x), matchedSpec=" <>
    Global`umFmtReal[ehEqDofMatchedSpecies["biref"], 2] <> " (" <>
    Global`umFmtReal[ehDirac["biref"]/ehEqDofMatchedSpecies["biref"], 1] <> "x)",
    "Perturbative O(F^4) Legendre Hamiltonian PDE in B0=0.80; O((c1 B0^2)^2) truncation residual explicit"
  ];

  (* ==========================================================================
     SUITE D: 8 PAIRED MUST-FAIL KILL-CONTROLS
     ========================================================================== *)
  Global`umSubBanner["SUITE D: 8 Paired MUST-FAIL Kill-Controls (Positive Falsification Verification)"];

  (* D01: Scalar Nordstrom Conformal Gravity *)
  nordRes = runTwoTierPde["nordstromKill"];
  d01Killed = (nordRes["maxCmfDev"] < 10.0^-14 && Abs[flatRes["xEmEnd"] - nordRes["xEmEnd"]] < 10.0^-12);
  Global`umRecordKillControl[
    "D01", "SuiteD",
    "Kill_Scalar_Nordstrom: exact 4D Maxwell Weyl invariance produces ZERO Shapiro light delay",
    d01Killed,
    "max|c_mf-1|=" <> Global`umFmtReal[nordRes["maxCmfDev"], 2] <> ", dx_EM=" <> Global`umFmtReal[Abs[flatRes["xEmEnd"] - nordRes["xEmEnd"]], 2],
    "Exact same 1+1D PDE with N=a=Exp[Phi]"
  ];

  (* D02: Wrong-Sign kap < 0 Palatini EiBI *)
  d02Killed = (resB["eibi"]["kneg4dRad"] > 2.5 && resB["eibi"]["kneg5dRad"] > 2.5 && resB["eibi"]["kneg5dBlow"] > 100.0);
  Global`umRecordKillControl[
    "D02", "SuiteD",
    "Kill_EiBI_KappaNeg: superluminal c_GW^2 > 1 and finite-density blowup in 4D & 5D radiation (from B04)",
    d02Killed,
    "4D/5D c_GW^2(0.6)=" <> Global`umFmtReal[resB["eibi"]["kneg4dRad"], 3] <> "/" <> Global`umFmtReal[resB["eibi"]["kneg5dRad"], 3] <>
    ", blowup(0.99)=" <> Global`umFmtReal[resB["eibi"]["kneg5dBlow"], 2],
    "Local algebraic 5D/4D EiBI cone at kap < 0 (evaluated in B04)"
  ];

  (* D03: Imposed Viscous Bulk Damping *)
  d03Killed = (viscEnergyRatio < 0.05 && Abs[viscEnergyRatio - viscEnergyPred] / viscEnergyPred < 0.01);
  Global`umRecordKillControl[
    "D03", "SuiteD",
    "Kill_Viscous_Bulk: imposed gamma=0.30 wipes out >97% of matched-spectrum k0=4 GW energy (from C05)",
    d03Killed,
    "E_visc/E0=" <> Global`umFmtReal[viscEnergyRatio, 5] <> " vs Exp[-gamma T]=" <> Global`umFmtReal[viscEnergyPred, 5],
    "Exact same k0=4.0 GW PDE with imposed damping gamma=0.30 (run in C05)"
  ];

  (* D04: Gauge-Broken 2-Form Connection Ghost *)
  evalTwoFormHessLive[] := Module[
    {g4 = DiagonalMatrix[{-1.0, 1.0, 1.0, 1.0}], pairs = {{1, 2}, {1, 3}, {1, 4}, {2, 3}, {2, 4}, {3, 4}},
     evalLags, eVecs = IdentityMatrix[6], singKr, singNs, hKr, hNs, evKr, evNs, i, j, lk, ln},
    evalLags[v_] := Module[{bDot = ConstantArray[0.0, {4, 4}], h2 = 0.0, db2 = 0.0, k, m, n, r, val},
      Do[bDot[[pairs[[k, 1]], pairs[[k, 2]]]] = v[[k]]; bDot[[pairs[[k, 2]], pairs[[k, 1]]]] = -v[[k]], {k, 1, 6}];
      Do[
        val = If[m == 1, bDot[[n, r]], 0.0] + If[n == 1, bDot[[r, m]], 0.0] + If[r == 1, bDot[[m, n]], 0.0];
        h2 += g4[[m, m]] g4[[n, n]] g4[[r, r]] val^2,
        {m, 1, 4}, {n, 1, 4}, {r, 1, 4}
      ];
      Do[db2 += g4[[1, 1]] g4[[m, m]] g4[[n, n]] bDot[[m, n]]^2, {m, 1, 4}, {n, 1, 4}];
      {-h2/12.0, -db2/4.0}
    ];
    singKr = Table[evalLags[eVecs[[i]]][[1]], {i, 1, 6}];
    singNs = Table[evalLags[eVecs[[i]]][[2]], {i, 1, 6}];
    hKr = ConstantArray[0.0, {6, 6}]; hNs = ConstantArray[0.0, {6, 6}];
    Do[
      hKr[[i, i]] = 2.0 singKr[[i]]; hNs[[i, i]] = 2.0 singNs[[i]];
      Do[
        {lk, ln} = evalLags[eVecs[[i]] + eVecs[[j]]];
        hKr[[i, j]] = hKr[[j, i]] = lk - singKr[[i]] - singKr[[j]];
        hNs[[i, j]] = hNs[[j, i]] = ln - singNs[[i]] - singNs[[j]],
        {j, i + 1, 6}
      ],
      {i, 1, 6}
    ];
    evKr = Sort[Eigenvalues[hKr]];
    evNs = Sort[Eigenvalues[hNs]];
    <|
      "krNeg" -> Count[evKr, x_ /; x < -10.0^-10],
      "nsNeg" -> Count[evNs, x_ /; x < -10.0^-10],
      "krMin" -> First[evKr], "nsMin" -> First[evNs]
    |>
  ];
  twoFormRes = evalTwoFormHessLive[];
  d04Killed = (twoFormRes["krNeg"] == 0 && twoFormRes["nsNeg"] == 3 && Abs[twoFormRes["nsMin"] + 1.0] < 10.0^-12);
  Global`umRecordKillControl[
    "D04", "SuiteD",
    "Kill_2Form_Connection_Ghost: breaking Kalb-Ramond gauge symmetry creates 3 temporal ghosts (eig=-1)",
    d04Killed,
    "KR negEigs=" <> ToString[twoFormRes["krNeg"]] <> " vs Nonsym negEigs=" <> ToString[twoFormRes["nsNeg"]] <>
    " (minEig=" <> Global`umFmtReal[twoFormRes["nsMin"], 2] <> ")",
    "Live 6x6 symmetric-polarization kinetic Hessian eigenvalues"
  ];

  (* D05: 5D Single-Determinant Palatini Unification *)
  d05Killed = (resB["palatini"]["d5bBiref"] > 0.045 && resB["palatini"]["d5eBiref"] > 0.090 && resB["palatini"]["d4bBiref"] < 10.0^-9);
  Global`umRecordKillControl[
    "D05", "SuiteD",
    "Kill_5D_SingleDet_Palatini: 5D conformal trace breaks BI zero-birefringence on both B0 & E0 (from B05)",
    d05Killed,
    "5D d(v^2): B0=" <> Global`umFmtReal[resB["palatini"]["d5bBiref"], 5] <>
    ", E0=" <> Global`umFmtReal[resB["palatini"]["d5eBiref"], 5] <> " (vs 4D < 1e-9)",
    "Live nonlinear Newton solve of constrained Hermitian Palatini in d=5 vs d=4 (run in B05)"
  ];

  (* D06: Supercritical Magnetic Cosine Plaquette Hadamard Blowup (Exact A11 Lagrangian!) *)
  cosSupRes = runSupercritBiVsCos["cos", 1.7];
  d06Killed = (cosSupRes["blewUp"] && cosSupRes["maxGrowth"] > 1000.0 && !biSupRes["blewUp"]);
  Global`umRecordKillControl[
    "D06", "SuiteD",
    "Kill_Supercritical_MagCosine_Hadamard: A11-matched L=(1/2)E^2+b^2(Cos[B/b]-1) blows up at B0/b=1.70",
    d06Killed,
    "blewUp=" <> ToString[cosSupRes["blewUp"]] <> ", growth=" <> Global`umFmtReal[cosSupRes["maxGrowth"], 2] <>
    "x at step " <> ToString[cosSupRes["steps"]] <> " (BI stable!)",
    "Exact same 1+1D EM PDE evolving A11's magnetic cosine vs Born-Infeld at B0/b=1.70"
  ];

  (* D07: Unconfined 4D Bulk Photon Z4 = 1 (Finite-Range R=10..20 Two-Radius Slope ~ 3.0!) *)
  Module[{lBulk = 100.0, nModes = 400, fBulkFn, ms},
    ms = (N[Pi] / lBulk) Range[1, nModes];
    fBulkFn[rVal_] := (1.0 / (4.0 N[Pi] rVal^2)) (1.0/(2.0 lBulk) + (1.0/lBulk) Total[(1.0 + ms rVal) Exp[-ms rVal]]);
    unconfR10 = fBulkFn[10.0];
    unconfR20 = fBulkFn[20.0];
    unconfPow = Log[unconfR10 / unconfR20] / Log[2.0];
  ];
  d07Killed = (Abs[unconfPow - 3.0] < 0.01);
  Global`umRecordKillControl[
    "D07", "SuiteD",
    "Kill_Unconfined_4D_Bulk_Photon: Z4=1 yields 1/R^3 two-radius slope (R=10..20 << L=100) instead of 1/R^2",
    d07Killed,
    "two-radius slope(R=10..20)=" <> Global`umFmtReal[unconfPow, 5] <> " (4D 1/R^3 before finite-box R>>L crossover)",
    "400-mode Neumann bulk KK sum on L=100 at R=10..20 << L"
  ];

  (* D08: Neutral 6-Layer Face-to-Face Bilayer Staple (R=30..50 Two-Radius Slope > 12 from B02!) *)
  d08Killed = (resB["effPowStaple"] > 12.0 && Abs[resB["effPowSingleFace"] - 2.0] < 0.01);
  Global`umRecordKillControl[
    "D08", "SuiteD",
    "Kill_Neutral_Bilayer_Staple: +q/-q faces cancel zero mode -> steep R=30..50 Yukawa slope (from B02)",
    d08Killed,
    "staple R=30..50 slope=" <> Global`umFmtReal[resB["effPowStaple"], 2] <> " vs single-face=" <> Global`umFmtReal[resB["effPowSingleFace"], 4],
    "40-mode warped Arch2 H=8 KK force sum (two-radius slope R=30..50 from B02)"
  ];

  <|
    "shapiroEm" -> shapiroEm,
    "shapiroGw" -> shapiroGw,
    "shapiroRatio" -> shapiroRatio,
    "wkbWellPred" -> wkbWellPred,
    "wellXEmTurn700" -> wellRes["xEmTurn700"],
    "wellRevErr700" -> wellRes["revErr700"],
    "kRatioMeas" -> kRatioMeas,
    "kRatioPred" -> kRatioPred,
    "biDelayEm" -> biDelayEm,
    "biDelayGw" -> biDelayGw,
    "wkbBiPred" -> wkbBiPred,
    "biSupercritSpeed" -> biSupRes["vMeas"],
    "gertMinEigN128" -> gertMinEig,
    "gertConvMeas" -> gertConvMeas,
    "gertConvWkb" -> gertConvWkb,
    "gertEnergyDrift" -> gertEnergyDrift,
    "revEnergyRatio" -> revEnergyRatio,
    "viscEnergyRatio" -> viscEnergyRatio,
    "viscEnergyPred" -> viscEnergyPred,
    "ehDiracBiref" -> ehDirac["biref"],
    "ehEqDofFixedC1Biref" -> ehEqDofFixedC1["biref"],
    "ehEqDofMatchedSpeciesBiref" -> ehEqDofMatchedSpecies["biref"],
    "cosSupercritGrowth" -> cosSupRes["maxGrowth"],
    "unconfForcePower" -> unconfPow
  |>
];

End[];
EndPackage[];
