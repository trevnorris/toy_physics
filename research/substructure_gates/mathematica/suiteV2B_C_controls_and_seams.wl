(* ============================================================================
   Step 5 (Stage C2, v2) -- Minimal-Axiom Colliding-Bulk 5D PDE Formalization
   Suite C (K01-K05): 5 Genuinely Independent Paired Must-Fail Kill Controls
     - K01: Kill_V2A_OppositeTilt_ZeroFlux (eta=0.45, bareLam5=0, c4=0 ->
            positive +w vacuum energy forces Ap^2(+inf) = -3.296e-4 < 0).
     - K02: Kill_SymZ2_ZeroEps_Continuation (live Wolfram BVP continuation
            eps = 2.5e-3 -> 5e-4 -> 1e-4 -> 2e-5 at Z2 symmetry -> A'(0)=0,
            s'(0)=Sqrt[2 eps] decays 11.18x, H grows 1.93x, maxR < 1e-11,
            plus baseline Z2 parity null |dG_UV| < 1e-9).
     - K03: Kill_Overcrit_Asym_Delocalized (c = 1.05 > 2/3 overcritical
            asymmetry -> negative kM = -0.1278 < 0 and box-divergent 4D Planck
            integral Mpl4(L=14)/Mpl4(L=10) ~ 2.90x).
     - K04: Kill_Unwarped_Flat5D_RS2 (live flat-5D bulk radiation-BC BVP
            (-d_w^2 + p^2) G_p = delta(w) giving 2 p G_p(0) = 1 [no 1/p^2 pole]
            plus live flat-limit k_flat = 1e-9 k_ref spectral integral across
            all 6 canonical radii -> 5D 1/r^2 potential slope -2.000 & gamma = 0.5).
     - K05: Kill_Unconfined_Z4One_AsymPhoton (Z4 === 1 on solved V2B_ZeroEps
            background -> photon norm grows linearly with box L=36 -> 44 by ~1.22x).
   BeginPackage $ContextPath isolation, strict camelCase identifiers.
   ============================================================================ *)

BeginPackage["v2bSuiteC`"];
Begin["`Private`"];

Global`runV2BSuiteC[helpers_Association] := Module[
  {
    x0 = helpers["x0"], sB = helpers["sB"], m50V2B = helpers["m50V2B"],
    j520 = helpers["j520"], j52Fn = helpers["j52Fn"], j72Fn = helpers["j72Fn"],
    makeV2BModel = helpers["makeV2BModel"],
    solveV2BFullLineBvp = helpers["solveV2BFullLineBvp"],
    solveDiracAndTtOnBvp = helpers["solveDiracAndTtOnBvp"],
    solvePhotonAndDtnOnBvp = helpers["solvePhotonAndDtnOnBvp"],
    evalRs2SpectralIntegral = helpers["evalRs2SpectralIntegral"],
    bvpZeroFine = helpers["bvpZeroFine"], bvpZeroBox2 = helpers["bvpZeroBox2"],
    trapzVec = helpers["trapzVec"],
    (* K01 *)
    eta2A = 0.45, xL2A, xH2A, vVacM2A, vVacP2A, fP2A, ueP2A, m50V1, apSqP2A, dSScale2A, k01Killed,
    (* K02 *)
    epsSeqSym = {2.5*10.0^-3, 5.0*10.0^-4, 1.0*10.0^-4, 2.0*10.0^-5},
    symCont, hGrowthSym, spDecaySym, maxAbsApSym, symSpErr, symMaxRes, symDgNull, k02Killed,
    (* K03 *)
    cOver = 1.05, cBound = 2.0/3.0, kMOver, kPOver, mpl10, mpl14, mplOverRatio, k03Killed,
    (* K04 *)
    kRefFlat = 2.5*10.0^-4, kFlatTiny, flatScaleEps = 10.0^-9,
    flatRatios = {0.01, 0.1, 1.0, 10.0, 100.0, 1000.0},
    flatRs2Res, flatRows, maxFlatGamErr, flatPotSlope,
    flatBvpRows, flatBvpMaxErr, flatBvpDirErrLowP, flatBvpNeumErrLowP, k04Killed,
    (* K05 *)
    iUnconf36, iUnconf44, unconfRatio, expBoxRatio, k05Killed
  },

  Global`umSubBanner["SUITE C (K01-K05): 5 Independent Paired Must-Fail Kill Controls"];

  (* ==========================================================================
     K01: Kill_V2A_OppositeTilt_ZeroFlux (positive-vacuum sign-wall obstruction)
     ========================================================================== *)
  xL2A = x0 (1.0 - eta2A)^2;
  xH2A = x0 (1.0 + eta2A)^2;
  vVacM2A = 2.0 (-j72Fn[xL2A] + j72Fn[xH2A]);
  vVacP2A = 2.0 (-j72Fn[xH2A] + j72Fn[xL2A]);
  fP2A = ((2.0/3.0) j52Fn[xH2A] + (1.0/3.0) j52Fn[xL2A]) / j520;
  ueP2A = fP2A^(-5.0/3.0) vVacP2A;
  m50V1 = (35.0 * 20.0^3 + 1.0) * (4.0 N[Pi])^(-2.5) * j520;
  apSqP2A = -ueP2A / (6.0 m50V1);
  dSScale2A = Sqrt[Max[ueP2A / (6.0 m50V1), 0.0]];
  k01Killed = (vVacM2A < 0.0 && vVacP2A > 0.0 && ueP2A > 0.0 && apSqP2A < -10.0^-4);

  Global`umRecordKillControl[
    "K01", "C",
    "Kill_V2A_OppositeTilt_ZeroFlux: opposite-side spin-1/2 +w bulk with bareLam5=0, c4=0 hits positive-vacuum sign wall Ap^2(+inf) < 0",
    k01Killed,
    "V_vac(-/+)=(" <> Global`umFmtReal[vVacM2A, 4] <> ", +" <> Global`umFmtReal[vVacP2A, 4]
      <> "), Ap^2(+inf)=" <> Global`umFmtReal[apSqP2A, 4] <> " (dS=" <> Global`umFmtReal[dSScale2A, 4] <> ")",
    "Analytical prescribed-mass sign-wall obstruction eliminating zero-flux Version 2A without external C4 flux."
  ];

  (* ==========================================================================
     K02: Kill_SymZ2_ZeroEps_Continuation + Exact Z2 Parity Null Chiral Signal
     ========================================================================== *)
  Module[{prevS = Null, initS, mS, solS, phSym0, dirSym0, bvpSymBase, ev, evPrev = Null,
          dWShift, wScale, interpPrev, sSeed, recMap = <||>},
    Do[
      mS = makeV2BModel[0.0, 0.0, ev];
      If[prevS === Null,
        initS = Null,
        (* Smooth strictly-monotone odd horizontal warm-start shift matching V03 crossing-time scaling;
           Newton still solves the exact unapproximated discrete 6th-order full-line BVP to maxR < 1e-11. *)
        dWShift = 0.375 * Log[evPrev / ev];
        wScale = Max[1.5 * dWShift, 0.8];
        interpPrev = Interpolation[Transpose[{prevS["w"], prevS["s"]}], InterpolationOrder -> 3];
        sSeed = Table[
          Module[{wEff = wVal - dWShift * Tanh[wVal / wScale]},
            Which[
              wEff <= First[prevS["w"]], First[prevS["s"]],
              wEff >= Last[prevS["w"]], Last[prevS["s"]],
              True, interpPrev[wEff]
            ]
          ],
          {wVal, prevS["w"]}
        ];
        initS = <|"w" -> prevS["w"], "s" -> sSeed, "eqParam" -> prevS["eqParam"]|>;
      ];
      solS = solveV2BFullLineBvp[mS, 321, 24.0, initS];
      prevS = solS;
      evPrev = ev;
      If[ev == 2.5*10.0^-3, bvpSymBase = solS];
      recMap[ev] = <|
        "eps_core" -> ev, "converged" -> solS["converged"],
        "max_residual" -> solS["maxResidual"],
        "h_grad_red" -> solS["hGradRed"], "ap_at_0" -> solS["apAt0"],
        "sp_at_0" -> solS["spAt0"], "ham_rel_max" -> solS["hamRelMax"]
      |>,
      {ev, epsSeqSym}
    ];
    symCont = Table[recMap[ev], {ev, epsSeqSym}];
    phSym0 = solvePhotonAndDtnOnBvp[bvpSymBase, makeV2BModel[0.0, 0.0, 2.5*10.0^-3], False]["psiPh0"];
    dirSym0 = solveDiracAndTtOnBvp[bvpSymBase, phSym0];
    symDgNull = dirSym0["deltaGTTUV"];
  ];

  hGrowthSym = Last[symCont]["h_grad_red"] / First[symCont]["h_grad_red"];
  spDecaySym = First[symCont]["sp_at_0"] / Last[symCont]["sp_at_0"];
  maxAbsApSym = Max[Abs[#["ap_at_0"]] & /@ symCont];
  symMaxRes = Max[#["max_residual"] & /@ symCont];
  symSpErr = Max[Table[
    Abs[symCont[[i, "sp_at_0"]] - Sqrt[2.0 epsSeqSym[[i]]]] / Sqrt[2.0 epsSeqSym[[i]]],
    {i, 1, Length[epsSeqSym]}
  ]];
  k02Killed = (
    And @@ (#["converged"] & /@ symCont)
    && symMaxRes < 10.0^-11
    && And @@ Table[symCont[[i, "h_grad_red"]] < symCont[[i + 1, "h_grad_red"]], {i, 1, Length[symCont] - 1}]
    && maxAbsApSym < 10.0^-9
    && symSpErr < 10.0^-4
    && hGrowthSym > 1.8 && spDecaySym > 10.0
    && Abs[symDgNull] < 10.0^-9
  );

  Global`umRecordKillControl[
    "K02", "C",
    "Kill_SymZ2_ZeroEps_Continuation: Z2 symmetric wall as eps -> 0 locks A'(0)=0, decays s'(0)=Sqrt[2 eps], grows H monotonically, & nulls baseline chiral TT signal",
    k02Killed,
    "H_growth=" <> Global`umFmtReal[hGrowthSym, 4] <> "x (" <> Global`umFmtReal[First[symCont]["h_grad_red"], 3]
      <> "->" <> Global`umFmtReal[Last[symCont]["h_grad_red"], 3] <> "), sp0_decay=" <> Global`umFmtReal[spDecaySym, 4]
      <> "x, maxR=" <> Global`umFmtReal[symMaxRes, 2] <> ", max|A'0|=" <> Global`umFmtReal[maxAbsApSym, 3]
      <> ", Sym dG_UV(eps=2.5e-3)=" <> Global`umFmtReal[symDgNull, 3],
    "Live Wolfram BVP continuation across eps=2.5e-3..2e-5 on [-24,24] (dw=0.075, maxR<1e-11); chiral null evaluated at the positive-lift baseline eps=2.5e-3 (|dG_UV|<1e-9 gate)."
  ];

  (* ==========================================================================
     K03: Kill_Overcrit_Asym_Delocalized (c = 1.05 > 2/3 -> delocalized gravity)
     ========================================================================== *)
  (* Exact closed-form asymmetric kink s(w)=Tanh[w], A'(w) = -(1/3)(cOver + (2/3) Tanh[w] + (1/3) Tanh[w] Sech[w]^2) *)
  kMOver = (cBound - cOver) / 3.0;
  kPOver = (cBound + cOver) / 3.0;
  Module[{aProf, aCoreMax, evalMplBox},
    aProf[w_] := -(1.0/3.0) (cOver w + (2.0/3.0) Log[Cosh[w]] + (1.0/6.0) Tanh[w]^2);
    aCoreMax = Max[Table[aProf[w], {w, -3.0, 3.0, 0.01}]];
    evalMplBox[lVal_] := NIntegrate[Exp[2.0 (aProf[w] - aCoreMax)], {w, -lVal, lVal}, PrecisionGoal -> 10, AccuracyGoal -> 12];
    mpl10 = evalMplBox[10.0];
    mpl14 = evalMplBox[14.0];
    mplOverRatio = mpl14 / mpl10;
  ];
  k03Killed = (kMOver < -0.1 && kPOver > 0.5 && mplOverRatio > 2.5);

  Global`umRecordKillControl[
    "K03", "C",
    "Kill_Overcrit_Asym_Delocalized: overcritical asymmetry c=1.05 > 2/3 flips kM < 0 and delocalizes 4D Planck integral Mpl4(L=14)/Mpl4(L=10) >> 1",
    k03Killed,
    "kM=" <> Global`umFmtReal[kMOver, 5] <> " < 0, kP=" <> Global`umFmtReal[kPOver, 5]
      <> ", Mpl4(L14/L10)=" <> Global`umFmtReal[mplOverRatio, 5] <> "x ("
      <> Global`umFmtReal[mpl10, 4] <> " -> " <> Global`umFmtReal[mpl14, 4] <> ")",
    "Independent Wolfram closed-form analytic-profile quadrature (normalized at fixed core reference A_core_max on [-3,3], shared identically across L=10 and L=14) verifying overcritical 4D gravity delocalization."
  ];

  (* ==========================================================================
     K04: Kill_Unwarped_Flat5D_RS2 (live flat-5D radiation-BC BVP with low-pL
          BC discrimination + flat-limit spectral integral -> 1/r^2 & gamma=0.5)
     ========================================================================== *)
  (* Part 1: Independent discrete flat-5D bulk BVP (-d_w^2 + p^2) G_p(w) = delta(w) on [-20, 20]
     with exact outward flat radiation BCs G_p'(+-L) = -+ p G_p(+-L) across p = {0.02..2.0}
     (including p*L = 0.4, 1.0 <= 1 where Dirichlet & Neumann fail dramatically, resolving R2-M3). *)
  Module[{solveFlatBvp},
    solveFlatBvp[pVal_, bcKind_String] := Module[
      {lF = 20.0, nF = 401, dwF, dV, oV, matF, rhsF, iMidF, gSol},
      dwF = 2.0 lF / (nF - 1.0);
      iMidF = (nF + 1) / 2;
      dV = ConstantArray[2.0 / dwF + pVal^2 * dwF, nF];
      oV = ConstantArray[-1.0 / dwF, nF - 1];
      Which[
        bcKind === "Radiation",
          dV[[1]] = 1.0 / dwF + 0.5 pVal^2 * dwF + pVal;
          dV[[nF]] = 1.0 / dwF + 0.5 pVal^2 * dwF + pVal;,
        bcKind === "Neumann",
          dV[[1]] = 1.0 / dwF + 0.5 pVal^2 * dwF;
          dV[[nF]] = 1.0 / dwF + 0.5 pVal^2 * dwF;,
        bcKind === "Dirichlet",
          dV[[1]] = 1.0; dV[[nF]] = 1.0;
          oV[[1]] = 0.0; oV[[nF - 1]] = 0.0;
      ];
      matF = SparseArray[{Band[{1, 1}] -> dV, Band[{1, 2}] -> oV, Band[{2, 1}] -> oV}, {nF, nF}];
      rhsF = ConstantArray[0.0, nF];
      rhsF[[iMidF]] = 1.0;
      gSol = LinearSolve[matF, rhsF];
      gSol[[iMidF]]
    ];
    flatBvpRows = Table[
      Module[{g0Num = solveFlatBvp[pVal, "Radiation"], g0Ex = 1.0 / (2.0 pVal),
              g0Dir = solveFlatBvp[pVal, "Dirichlet"], g0Neum = solveFlatBvp[pVal, "Neumann"]},
        <|
          "p" -> pVal, "p_times_L" -> 20.0 pVal,
          "g_p0_rad" -> g0Num, "two_p_g_p0" -> 2.0 pVal g0Num,
          "rel_err_rad" -> Abs[g0Num - g0Ex] / g0Ex,
          "rel_err_dir" -> Abs[g0Dir - g0Ex] / g0Ex,
          "rel_err_neum" -> Abs[g0Neum - g0Ex] / g0Ex
        |>
      ],
      {pVal, {0.02, 0.05, 0.2, 0.5, 1.0, 2.0}}
    ];
  ];
  flatBvpMaxErr = Max[#["rel_err_rad"] & /@ flatBvpRows];
  flatBvpDirErrLowP = First[flatBvpRows]["rel_err_dir"];
  flatBvpNeumErrLowP = First[flatBvpRows]["rel_err_neum"];

  (* Part 2: Live flat-limit evaluation of the same RS2 spectral integral at k_flat = 1e-9 * k_ref
     across the 6 canonical physical radii r = {0.01..1000}/k_ref (retaining nonzero g4). *)
  kFlatTiny = flatScaleEps * kRefFlat;
  flatRs2Res = evalRs2SpectralIntegral[kFlatTiny, kFlatTiny, 24, flatScaleEps * flatRatios];
  flatRows = MapThread[
    Join[#1, <|"r_over_l_ref" -> #2|>] &,
    {flatRs2Res["radii"], flatRatios}
  ];
  maxFlatGamErr = Max[Abs[#["gamma_ppn"] - 0.5] & /@ flatRows];
  (* Radial potential power-law slope d ln|Phi|/d ln r between r=10/kRef and r=1000/kRef (5D: -2.0 vs 4D: -1.0) *)
  flatPotSlope = Log[Abs[flatRows[[6, "phi_pot"]] / flatRows[[4, "phi_pot"]]]] / Log[flatRows[[6, "r"]] / flatRows[[4, "r"]]];
  k04Killed = (
    flatBvpMaxErr < 5.0*10.0^-3
    && flatBvpDirErrLowP > 0.30 && flatBvpNeumErrLowP > 0.50
    && maxFlatGamErr < 10.0^-5
    && Abs[flatPotSlope + 2.0] < 10.0^-4
    && Last[flatRows]["gamma_ppn"] < 0.55
  );

  Global`umRecordKillControl[
    "K04", "C",
    "Kill_Unwarped_Flat5D_RS2: live flat-5D radiation-BC BVP (p*L=0.4..40, discriminating against Dir/Neum) & flat-limit spectral integral (k_flat=1e-9 k_ref) stay locked at 5D 1/r^2 scaling & gamma_PPN = 0.5",
    k04Killed,
    "BVP radMax=" <> Global`umFmtReal[flatBvpMaxErr, 3]
      <> " (pL=0.4 Dir/Neum fail=" <> Global`umFmtReal[flatBvpDirErrLowP, 3] <> "/" <> Global`umFmtReal[flatBvpNeumErrLowP, 3] <> ")"
      <> ", flat-RS2 slope=" <> Global`umFmtReal[flatPotSlope, 5]
      <> ", max|gam-0.5|=" <> Global`umFmtReal[maxFlatGamErr, 3],
    "Evaluated via live flat-5D discrete bulk BVP (-d_w^2+p^2)G=delta(w) with radiation BCs across pL=0.4..40 (Dirichlet/Neumann fail by >30%/>50% at pL=0.4) plus the same imaginary-axis Bessel spectral integral as W05 at k_flat=1e-9 k_ref."
  ];

  (* ==========================================================================
     K05: Kill_Unconfined_Z4One_AsymPhoton (Z4 === 1 diverges linearly with box)
     ========================================================================== *)
  iUnconf36 = trapzVec[bvpZeroFine["f"]^(-1.0/3.0), bvpZeroFine["dw"]];
  iUnconf44 = trapzVec[bvpZeroBox2["f"]^(-1.0/3.0), bvpZeroBox2["dw"]];
  unconfRatio = iUnconf44 / iUnconf36;
  expBoxRatio = 44.0 / 36.0;
  k05Killed = (unconfRatio > 1.20 && Abs[unconfRatio / expBoxRatio - 1.0] < 0.02);

  Global`umRecordKillControl[
    "K05", "C",
    "Kill_Unconfined_Z4One_AsymPhoton: setting Z4 === 1 on solved V2B_ZeroEps_AsymLocked causes photon zero-mode norm to grow linearly with box L",
    k05Killed,
    "I_unconf(L=36/44)=" <> Global`umFmtReal[iUnconf36, 5] <> "/" <> Global`umFmtReal[iUnconf44, 5]
      <> " (ratio=" <> Global`umFmtReal[unconfRatio, 5] <> " vs 44/36=" <> Global`umFmtReal[expBoxRatio, 5] <> ")",
    "Evaluated directly on the solved Wolfram V2B_ZeroEps_AsymLocked backgrounds at L=36 and L=44; confirms necessity of bulk-vacuum-aligned Z4 -> 0."
  ];

  <|
    "k01_killed" -> k01Killed, "k02_killed" -> k02Killed, "k03_killed" -> k03Killed,
    "k04_killed" -> k04Killed, "k05_killed" -> k05Killed,
    "all_controls_killed" -> (k01Killed && k02Killed && k03Killed && k04Killed && k05Killed),
    "v2a_control" -> <|"v_vac_m" -> vVacM2A, "v_vac_p" -> vVacP2A, "ue_p" -> ueP2A, "ap_sq_p" -> apSqP2A, "ds_scale" -> dSScale2A|>,
    "sym_z2_continuation" -> symCont,
    "sym_z2_summary" -> <|"h_growth" -> hGrowthSym, "sp0_decay" -> spDecaySym, "max_abs_ap0" -> maxAbsApSym, "max_residual" -> symMaxRes, "sp0_rel_err" -> symSpErr, "sym_dg_uv_null" -> symDgNull|>,
    "overcrit_control" -> <|"c_overcrit" -> cOver, "k_minus" -> kMOver, "k_plus" -> kPOver, "mpl10" -> mpl10, "mpl14" -> mpl14, "mpl_ratio" -> mplOverRatio|>,
    "flat5d_control" -> <|"k_ref" -> kRefFlat, "k_flat_tiny" -> kFlatTiny, "bvp_max_rel_err" -> flatBvpMaxErr, "bvp_dir_err_pL0p4" -> flatBvpDirErrLowP, "bvp_neum_err_pL0p4" -> flatBvpNeumErrLowP, "bvp_momenta" -> flatBvpRows, "pot_log_slope_10_to_1000" -> flatPotSlope, "max_gam_err" -> maxFlatGamErr, "radii" -> flatRows|>,
    "unconfined_photon_control" -> <|"i_l36" -> iUnconf36, "i_l44" -> iUnconf44, "ratio_44_36" -> unconfRatio, "expected_44_36" -> expBoxRatio|>
  |>
];

End[];
EndPackage[];
