(* ============================================================================
   Step 4 (v3) — Unified 5D Brane/Bulk Model: Master Wolfram Formalization
   Single Executable 5D Master Action -> All 4 Coupled PDEs -> Verification:
     - Suite A0 (A00-A01): Single 4-sector 5D Jordan-frame master action Weyl
                           transform, simultaneous 4-sector variations (incl.
                           radial BI Gauss law & Dirac EOMs), 4-sector Bianchi,
                           & raw 5D Christoffel derivations of spin-2 TT,
                           exact fixed-Lam5 gauge-invariant scalar SL, & 2-warp
                           anisotropic Einstein-BI equations
     - Suite A  (A02-A12): 11 zero-shortcut first-principles symbolic proofs
     - Suite B  (B01-B08): Warped Arch2 H=8 BVP, unclipped photon & Dirac SVD,
                           5D BV disk + UV zeros, EiBI, 4D/5D Palatini Newton,
                           fixed-Lam5 gauge-invariant linearized slab stability,
                           exact 2-warp anisotropic BI backreaction, & Python match
     - Suite C  (C01-C06): 6 live 1+1D wave PDEs (exact BI energy, 700-step
                           verified well-crossing reversal)
     - Suite D  (D01-D08): 8 paired MUST-FAIL kill-controls
     - Suite E  (E01-E06): 6 explicit open seams & known fails red-box scorecard
   BeginPackage $ContextPath isolation (zero Global driver leaks), strict
   camelCase identifiers (zero underscores in symbol names!).
   ============================================================================ *)

BeginPackage["umDriver`"];
Begin["`Private`"];

Module[
  {
    stripGlobal, globalBefore, globalAfter, allowedGlobalApi, leakedGlobals, namespaceCleanOk,
    scriptDir, repoRoot, resultsDir, jsonOutPath, stdoutOutPath, tStart, tElapsed,
    resA0, resA, resB, resCD,
    expectedIds, expectedSeamIds, actualIds, actualSeamIds, idSetExactOk,
    nSymPassed, nNumPassed, nKillPassed, nTotalChecks, allValid,
    scriptFiles, scriptHashes, payloadCore, canonicalStr, payloadSha256, fullPayload,
    tmpJson, tmpStdout
  },

  stripGlobal[lst_List] := Map[StringReplace[#, StartOfString ~~ "Global`" -> ""] &, lst];
  globalBefore = stripGlobal[Names["Global`*"]];

  scriptDir = DirectoryName[ExpandFileName[$InputFileName]];
  repoRoot = ExpandFileName[FileNameJoin[{scriptDir, "..", "..", ".."}]];
  resultsDir = FileNameJoin[{repoRoot, "research", "substructure_gates", "results"}];
  jsonOutPath = FileNameJoin[{resultsDir, "step4_unified_5d_mathematica_formalization_results.json"}];
  stdoutOutPath = FileNameJoin[{resultsDir, "step4_unified_5d_mathematica_formalization_stdout.txt"}];

  tStart = AbsoluteTime[];

  Get[FileNameJoin[{scriptDir, "unified_model_common.wl"}]];
  Get[FileNameJoin[{scriptDir, "suiteA0_master_action_and_coupled_pdes.wl"}]];
  Get[FileNameJoin[{scriptDir, "suiteA_symbolic_action_and_theorems.wl"}]];
  Get[FileNameJoin[{scriptDir, "suiteB_warped_arch2_h8_numerical.wl"}]];
  Get[FileNameJoin[{scriptDir, "suiteC_waves_and_controls.wl"}]];

  Global`umBanner["STEP 4 (v3): UNIFIED 5D BRANE/BULK ACTION -- WOLFRAM MATHEMATICA FORMALIZATION"];
  Global`umWriteLine["Wolfram Engine : " <> $Version];
  Global`umWriteLine["Schema Version : step4_mathematica_v3"];
  Global`umWriteLine["Single Action  : S_5D = int d^4x dw Sqrt[-gJ] [ (F(sig)/(6 kap5)) R(gJ) - (1/2)(d sig)^2 - V(sig)"];
  Global`umWriteLine["                 - F5^2/(2*5!) + Z4(sig) b^2 (1 - Sqrt[Det[I + gJ^-1 F/b]]) + psibar((i/2)Gamma^M <->D_M - Yf(sig))psi ]"];
  Global`umWriteLine["EFT Origin     : Induced 5D gravity from disordered bulk hopping grains (r0=0, A02/B03) + 5D CW slab (A12/B01)"];
  Global`umWriteLine["Suites         : A0 (Single 4-Sector Action), A (11 Zero-Shortcut Proofs), B (8 Warped/2-Warp Numerics),"];
  Global`umWriteLine["                 C (6 Wave PDEs), D (8 Paired Kill Controls), E (6 Explicit Open Seams)"];

  resA0 = Global`runSuiteA0[];
  resA = Global`runSuiteA[];
  resB = Global`runSuiteB[repoRoot];
  resCD = Global`runSuitesCAndD[resB];

  (* ==========================================================================
     SUITE E: EXPLICIT OPEN SEAMS & KNOWN FAILS RED-BOX SCORECARD
     ========================================================================== *)
  Global`umSubBanner["SUITE E: Explicit Open Seams & Known Fails Red-Box Scorecard (Honest Scope Boundary)"];

  Global`umRecordOpenSeam[
    "E01",
    "Weinberg Late-Time Cosmological Constant Fine-Tuning Wall",
    "OPEN_UNSOLVED",
    "Top 5-form F5=dC4 yields a conserved Jordan momentum q5 shifting U_E by +(1/2)q5^2 F^{-5/3} (A00/A01), and 5D Jacobson Clausius + contracted Bianchi integration yields an integration constant Lam5 (A08), while B01/B07 fix Lam5 by RS flat-slice matching; none of these solve Weinberg's late-time 1e-122 M_Pl^4 CC fine-tuning."
  ];
  Global`umRecordOpenSeam[
    "E02",
    "Open Pillar Q: Quantum Fock Quantization, Single-Click Detection & Bell Nonlocality",
    "OPEN_UNSOLVED",
    "The classical/EFT 5D PDE reproduces continuous waves, interference, and spin-1/2 Dirac fields, but does NOT derive fermionic Pauli occupation N_F in {0,1}, bosonic photon Fock occupation N_gamma in {0,1,2,...}, single-click measurement collapse, or Bell-inequality violation (Probes 33-34, 43)."
  ];
  Global`umRecordOpenSeam[
    "E03",
    "Physical Electron Mass (0.511 MeV) Identification & Radiative Protection",
    "OPEN_UNSOLVED",
    "B02 reports mD0 * stdWL / bench = 0.2529 strictly as an extra-dimensional w-width diagnostic (stdWL is not a 3D EM form factor); at Lam_slab ~ 3.46e15 GeV, bare mD0 ~ 3.47e8 GeV, so identifying and radiatively protecting the physical 0.511 MeV electron mass remains completely open."
  ];
  Global`umRecordOpenSeam[
    "E04",
    "UV Completion Above Lambda_B, Full Coupled 5D EiBI Slab, & Gertsenshtein O(h^2) Origin",
    "OPEN_EFT_BOUNDARY",
    "Flat-background 5D TT induced gravity (r0=0) is certified ghost-free on the closed EFT disk |z|<=1 (A02/B03), with nearest real Euclidean Dirac zero at z0=4.861 (qE=2.205 Lam_B) and extrapolated off-axis complex zeros at |z|~18-29 outside the EFT disk. Full coupled 5D EiBI slab solve q=g+kap R(Gamma[q]), smooth ceiling continuation, and physical background-support derivation of Gertsenshtein O(h^2) remain open."
  ];
  Global`umRecordOpenSeam[
    "E05",
    "Strong & Weak Nuclear Forces (KT-4) and 3-Generation Flavor Structure",
    "OUT_OF_SCOPE",
    "This formalization varies all 4 sectors simultaneously from one Lagrangian lMaster4Sector (A00/A01: gravity+scalar, C4, radial+magnetic BI EM, and 5D bilayer Dirac) and solves the exact 2-warp anisotropic Einstein-scalar-BI BVP (B07, using RS-matched Lam5(B0) and smooth Z4_dyn=(1-s^2/sb^2)^2 distinct from B02's linear profile), while 2A/2B/2C/C-wave tests remain modular EFT/1+1D sectors; non-Abelian SU(3)_c x SU(2)_L origin, confinement, and 3 generations remain outside scope."
  ];
  Global`umRecordOpenSeam[
    "E06",
    "Full Coupled 4+1D Nonlinear Two-Body / Draining-Mouth 0PN Free-Fall PDE",
    "OPEN_NEXT_PHASE",
    "Linearized 1PN gravity (A06), shared Master-Floor wave propagation (C01-C06), fixed-Lam5 gauge-invariant linearized slab stability (B06; finite-box graviton m1^2 is a box level on 0.989% of tail-extended iTot), and exact 2-warp anisotropic BI magnetic backreaction (B07) are verified, while a single coupled 4+1D nonlinear two-body free-fall PDE (including draining-mouth 0PN derivation) and frame-dragging PDE remain open."
  ];

  tElapsed = AbsoluteTime[] - tStart;

  allowedGlobalApi = {
    "umRecords", "umOpenSeams", "umLogLines", "umFailedCount", "umPassedCount", "umKillPassedCount",
    "umWriteLine", "umBanner", "umSubBanner", "umFileSha256", "umFmtReal",
    "umRecordTheorem", "umRecordNumeric", "umRecordKillControl", "umRecordOpenSeam",
    "umExactZeroQ", "umSanitizeJsonStrict",
    "runSuiteA0", "runSuiteA", "runSuiteB", "runSuitesCAndD"
  };
  globalAfter = stripGlobal[Names["Global`*"]];
  leakedGlobals = Complement[globalAfter, globalBefore, allowedGlobalApi];
  namespaceCleanOk = (leakedGlobals === {});

  expectedIds = {
    "A00", "A01", "A02", "A03", "A04", "A05", "A06", "A07", "A08", "A09", "A10", "A11", "A12",
    "B01", "B02", "B03", "B04", "B05", "B06", "B07", "B08",
    "C01", "C02", "C03", "C04", "C05", "C06",
    "D01", "D02", "D03", "D04", "D05", "D06", "D07", "D08"
  };
  expectedSeamIds = {"E01", "E02", "E03", "E04", "E05", "E06"};
  actualIds = Map[#["id"] &, Global`umRecords];
  actualSeamIds = Map[#["id"] &, Global`umOpenSeams];
  idSetExactOk = (actualIds === expectedIds && actualSeamIds === expectedSeamIds);

  nSymPassed = Count[Global`umRecords, r_ /; r["kind"] === "SYMBOLIC_THEOREM" && r["passed"]];
  nNumPassed = Count[Global`umRecords, r_ /; r["kind"] === "INDEPENDENT_NUMERIC" && r["passed"]];
  nKillPassed = Count[Global`umRecords, r_ /; r["kind"] === "MUST_FAIL_CONTROL" && r["passed"]];
  nTotalChecks = Length[Global`umRecords];
  allValid = (
    Global`umFailedCount == 0
    && idSetExactOk
    && namespaceCleanOk
    && nSymPassed == 13
    && nNumPassed == 14
    && nKillPassed == 8
    && Length[Global`umOpenSeams] == 6
  );

  Global`umBanner["STEP 4 (v3) MASTER SUMMARY"];
  Global`umWriteLine["  Single-Action + Symbolic (A0+A)  : " <> ToString[nSymPassed] <> " / 13 PASS_PROVED"];
  Global`umWriteLine["  Independent Numerics (Suites B+C): " <> ToString[nNumPassed] <> " / 14 PASS_VERIFIED_NUMERIC"];
  Global`umWriteLine["  Paired Kill-Controls (Suite D)   : " <> ToString[nKillPassed] <> " / 8 PASS_KILL_CONTROL"];
  Global`umWriteLine["  Explicit Open Seams (Suite E)    : " <> ToString[Length[Global`umOpenSeams]] <> " / 6 DOCUMENTED"];
  Global`umWriteLine["  Exact Expected ID-Set Verified   : " <> ToString[idSetExactOk]];
  Global`umWriteLine["  Namespace Clean (0 Global Leaks) : " <> ToString[namespaceCleanOk]];
  Global`umWriteLine["  Failed Checks                    : " <> ToString[Global`umFailedCount]];
  Global`umWriteLine["  Overall RUN_VALID                : " <> ToString[allValid]];
  Global`umWriteLine["  Wall-Clock Runtime (s)           : " <> Global`umFmtReal[tElapsed, 3]];

  scriptFiles = {
    "unified_model_common.wl",
    "suiteA0_master_action_and_coupled_pdes.wl",
    "suiteA_symbolic_action_and_theorems.wl",
    "suiteB_warped_arch2_h8_numerical.wl",
    "suiteC_waves_and_controls.wl",
    "run_unified_mathematica_formalization.wl"
  };
  scriptHashes = AssociationMap[Global`umFileSha256[FileNameJoin[{scriptDir, #}]] &, scriptFiles];

  payloadCore = Catch[
    Global`umSanitizeJsonStrict[<|
      "schema_version" -> "step4_mathematica_v3",
      "wolfram_version" -> $Version,
      "run_valid" -> allValid,
      "id_set_exact_ok" -> idSetExactOk,
      "namespace_clean_ok" -> namespaceCleanOk,
      "leaked_global_symbols" -> leakedGlobals,
      "counts" -> <|
        "symbolic_passed" -> nSymPassed,
        "numeric_passed" -> nNumPassed,
        "kill_controls_passed" -> nKillPassed,
        "total_checks" -> nTotalChecks,
        "failed" -> Global`umFailedCount,
        "open_seams_documented" -> Length[Global`umOpenSeams]
      |>,
      "script_sha256" -> scriptHashes,
      "reference_json_sha256" -> resB["refJsonSha256"],
      "records" -> Global`umRecords,
      "open_seams" -> Global`umOpenSeams,
      "suite_a0_metrics" -> resA0,
      "suite_a_metrics" -> resA,
      "suite_b_metrics" -> KeyDrop[resB, {"refJsonSha256"}],
      "suite_cd_metrics" -> resCD
    |>],
    "umJsonError"
  ];

  If[payloadCore === $Failed,
    Global`umWriteLine["FATAL: Strict JSON real/finite serialization check failed!"];
    Exit[2];
  ];

  canonicalStr = ExportString[payloadCore, "RawJSON", "Compact" -> True];
  payloadSha256 = ToLowerCase[IntegerString[Hash[canonicalStr, "SHA256"], 16, 64]];

  fullPayload = Join[payloadCore, <|
    "runtime_s" -> N[tElapsed],
    "payload_sha256" -> payloadSha256
  |>];

  Global`umWriteLine["  Persisted JSON                   : " <> jsonOutPath];
  Global`umWriteLine["  Persisted Stdout                 : " <> stdoutOutPath];
  Global`umWriteLine["  Payload SHA-256                  : " <> payloadSha256];

  If[!DirectoryQ[resultsDir], CreateDirectory[resultsDir]];
  tmpJson = jsonOutPath <> ".tmp";
  tmpStdout = stdoutOutPath <> ".tmp";
  Export[tmpJson, fullPayload, "RawJSON"];
  RenameFile[tmpJson, jsonOutPath, OverwriteTarget -> True];
  Export[tmpStdout, StringRiffle[Global`umLogLines, "\n"] <> "\n", "Text", CharacterEncoding -> "UTF-8"];
  RenameFile[tmpStdout, stdoutOutPath, OverwriteTarget -> True];

  Exit[If[allValid, 0, 1]];
];

End[];
EndPackage[];
