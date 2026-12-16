(* ============================================================================
   Step 5 (Stage C2, v3) -- Minimal-Axiom Colliding-Bulk 5D PDE Formalization
   Native Wolfram Mathematica 15.0.1 Consolidation of Probe 53 (M-G1) &
   Probe 54 (M-G2, V2B_ZeroEps_AsymLocked: bareLam5=0, c4=0, epsCore=0)
   Preserves all six frozen Stage C v4d source files and step4_* JSON/stdout
   artifacts 100% untouched (reuses unified_model_common.wl read-only).
   Suites:
     - Suite A (V01-V07): 7 exact symbolic proofs (EXACT_IDENTITY)
     - Suite B (W01-W07): 6 independent Wolfram numerics + 1 cross-engine check
     - Suite C (K01-K05): 5 genuinely independent live must-fail kill controls
     - Suite S (S01-S06): 6 explicit open seams & scope boundaries
   Strict per-ID evidence_role verification, 0 unexpected Global names (20 API),
   strict camelCase identifiers.
   ============================================================================ *)

BeginPackage["v2bDriver`"];
Begin["`Private`"];

Module[
  {
    stripGlobal, globalBefore, globalAfter, allowedGlobalApi, leakedGlobals, namespaceCleanOk,
    scriptDir, repoRoot, resultsDir, jsonOutPath, stdoutOutPath, tStart, tElapsed,
    resA, resB, resC,
    expectedIds, expectedSeamIds, actualIds, actualSeamIds, idSetExactOk,
    expectedRoleById, actualRoleById, perIdRoleExactOk,
    nSymPassed, nNumPassed, nKillPassed, nSharedControls, nTotalChecks, allValid,
    scriptFiles, scriptHashes, payloadCore, canonicalStr, payloadSha256, fullPayload,
    tmpJson, tmpStdout
  },

  stripGlobal[lst_List] := Map[StringReplace[#, StartOfString ~~ "Global`" -> ""] &, lst];
  globalBefore = stripGlobal[Names["Global`*"]];

  scriptDir = DirectoryName[ExpandFileName[$InputFileName]];
  repoRoot = ExpandFileName[FileNameJoin[{scriptDir, "..", "..", ".."}]];
  resultsDir = FileNameJoin[{repoRoot, "research", "substructure_gates", "results"}];
  jsonOutPath = FileNameJoin[{resultsDir, "step5_v2b_colliding_bulk_mathematica_results.json"}];
  stdoutOutPath = FileNameJoin[{resultsDir, "step5_v2b_colliding_bulk_mathematica_stdout.txt"}];

  tStart = AbsoluteTime[];

  (* Read-only reuse of frozen unified_model_common.wl + three new Stage C2 packages *)
  Get[FileNameJoin[{scriptDir, "unified_model_common.wl"}]];
  Get[FileNameJoin[{scriptDir, "suiteV2B_A_symbolic_action_and_theorems.wl"}]];
  Get[FileNameJoin[{scriptDir, "suiteV2B_B_numerical_bvp_and_modes.wl"}]];
  Get[FileNameJoin[{scriptDir, "suiteV2B_C_controls_and_seams.wl"}]];

  Global`umBanner["STEP 5 (STAGE C2, v3): MINIMAL-AXIOM COLLIDING-BULK 5D PDE FORMALIZATION (WOLFRAM)"];
  Global`umWriteLine["Wolfram Engine : " <> $Version];
  Global`umWriteLine["Schema Version : step5_v2b_mathematica_v3"];
  Global`umWriteLine["Consolidation  : Integrates Probe 53 (M-G1 differential gear) & Probe 54 (M-G2 V2B_ZeroEps_AsymLocked)"];
  Global`umWriteLine["                 with bareLam5 = 0, c4Flux = 0, epsCore = 0 while preserving all 6 Stage C v4d files untouched."];
  Global`umWriteLine["Master Action  : S_5D = int d^4x dw Sqrt[-gJ] [ (1/2) M50^3 F(sig) R(gJ) - (1/2)(d sig)^2 - (V_CW(sig) + V_split(sig))"];
  Global`umWriteLine["                 + Z4(sig) b^2 (1 - Sqrt[Det[I + gJ^-1 F/b]]) + psibar((i/2)Gamma^M <->D_M - Yf(sig))psi ]"];
  Global`umWriteLine["Suites         : A (V01-V07 Symbolic), B (W01-W07 Independent Numerics & Cross-Checks),"];
  Global`umWriteLine["                 C (K01-K05 Independent Kill Controls), S (S01-S06 Explicit Open Seams)"];

  resA = Global`runV2BSuiteA[];
  resB = Global`runV2BSuiteB[repoRoot];
  resC = Global`runV2BSuiteC[resB["sharedHelpers"]];

  (* ==========================================================================
     SUITE S: Explicit Open Seams and Scope Boundaries (S01-S06)
     ========================================================================== *)
  Global`umSubBanner["SUITE S: Explicit Open Seams and Scope Boundaries"];

  Global`umRecordOpenSeam[
    "S01",
    "E01 Static Flatness Equilibrium Selection & Weinberg Late-Time CC Wall",
    "OPEN_UNSOLVED",
    "V2B_ZeroEps_AsymLocked deletes bare Lambda_5, C4 flux, and explicit epsCore simultaneously, but exact static 4D flatness (H_4 = 0) still selects the equilibrium bulk splitting delta_0 via the asymmetric RS2 sum rule (fixed-tension common-scaling derivative d(H_4^2)/d(eps) = -kM kP in V05); dynamical cosmological relaxation and Weinberg's late-time vacuum-shift wall remain open."
  ];
  Global`umRecordOpenSeam[
    "S02",
    "Microscopic Three-Sector Consolidation, Wilson Mass Matching, & Bulk-Sea Degeneracy Protection",
    "OPEN_EFT_BOUNDARY",
    "The colliding-bulk action is a shared-regulator three-sector effective ledger (N_bulk=35 degenerate finer bulk sea at Lambda_B=20, N_cw=1 CW slab multiplet, N_sp=1 split multiplet) paired with vacuum-aligned Z4(s) and bilayer Yukawa M_eff(s). On finite graphs, equal scalar and Wilson-Dirac masses still leave a nonzero mass-dependent vacuum shift Gamma(m)-Gamma(m_ref), and Probe 50 vs Probe 53 use distinct Wilson mass placements (Q_50 vs Q_pasted); reconciling the continuum matching prescription, bulk-sea degeneracy protection, and non-perturbative bulk confinement Z4(s_pm)=0 remains open (finite-graph matching queued in Probe 55)."
  ];
  Global`umRecordOpenSeam[
    "S03",
    "Open Pillar Q (Quantum Fock Quantization, Single-Click Detection, & Bell Nonlocality)",
    "OPEN_UNSOLVED",
    "The classical/EFT 5D PDE and discrete grain-graph eigenvalues reproduce continuous waves, spin-1/2 Dirac fields, weak-field Euclidean metric response, and exterior thin-wall RS2 crossover, but do not derive discrete Pauli/Fock occupation, single-click collapse, or Bell-inequality violation."
  ];
  Global`umRecordOpenSeam[
    "S04",
    "Infinite-Domain Scalar SL Gap, Conformal-Distance Dirac Resonance, & Continuum Doublers",
    "OPEN_EFT_BOUNDARY",
    "W02 certifies fixed-parameter scalar SL positivity on finite Dirichlet domains [-9,9] and [-13,13], and W04 certifies a clean coupled finite-box mutually-adjoint Dirac pair with exponentially tiny edge weight (<1e-30) and fine-grid smoothness " <> Global`umFmtReal[resB["dirac_tt_fine"]["smoothnessL"], 4] <> "/" <> Global`umFmtReal[resB["dirac_tt_fine"]["smoothnessR"], 4] <> "; infinite-domain scalar spectral gaps, conformal-distance Dirac resonance widths, continuum doubler decoupling, and 0.511 MeV physical electron mass protection remain open."
  ];
  Global`umRecordOpenSeam[
    "S05",
    "M-G3 Thick-Wall Conserved-Source 4D Gamma (S/D -> -1/6), Slab-Thickness Susceptibility, & KT-4",
    "OPEN_NEXT_PHASE",
    "W05 independently verifies the asymmetric thin-wall RS2 exterior crossover and W04 confirms a box-convergent short-range chiral TT splitting (+2.017e-3), but thin-wall TT exchange does not prove 4D gamma = 1 on the actual thick wall. Establishing the full thick-wall coupled tensor + scalar conserved-source exchange amplitude A = D(q)(T_{mn}T'^{mn} - T T'/3) + S(q) T T' with S(q)/D(q) -> -1/6 (1 + gamma = (2/3 + S/D)^{-1}) for physical matter and photon profiles, alongside d(ln H)/d(Phi), extended-body screening, dynamical light-light encounters, fermionic Peierls sign, and non-Abelian KT-4 structure, remains open."
  ];
  Global`umRecordOpenSeam[
    "S06",
    "E06-2 Live 4+1D Dynamical Two-Body 0PN Free Fall & Lorentzian Grain-Graph Dynamics",
    "OPEN_NEXT_PHASE",
    "V06 formalizes Probe 53's weak-field Euclidean differential-gear bridge and W01-W05 verify the static asymmetric colliding-bulk slab and exterior RS2 crossover, but neither derives live 4+1D dynamical two-body Newtonian (0PN) free fall and Millikan hover on the warped slab or full Lorentzian causal-set graph evolution."
  ];

  tElapsed = AbsoluteTime[] - tStart;

  allowedGlobalApi = {
    "umRecords", "umOpenSeams", "umLogLines", "umFailedCount", "umPassedCount", "umKillPassedCount",
    "umWriteLine", "umBanner", "umSubBanner", "umFileSha256", "umFmtReal",
    "umRecordTheorem", "umRecordNumeric", "umRecordKillControl", "umRecordOpenSeam",
    "umExactZeroQ", "umSanitizeJsonStrict",
    "runV2BSuiteA", "runV2BSuiteB", "runV2BSuiteC"
  };
  globalAfter = stripGlobal[Names["Global`*"]];
  leakedGlobals = Complement[globalAfter, globalBefore, allowedGlobalApi];
  namespaceCleanOk = (leakedGlobals === {});

  expectedIds = {
    "V01", "V02", "V03", "V04", "V05", "V06", "V07",
    "W01", "W02", "W03", "W04", "W05", "W06", "W07",
    "K01", "K02", "K03", "K04", "K05"
  };
  expectedSeamIds = {"S01", "S02", "S03", "S04", "S05", "S06"};
  actualIds = Map[#["id"] &, Global`umRecords];
  actualSeamIds = Map[#["id"] &, Global`umOpenSeams];
  idSetExactOk = (actualIds === expectedIds && actualSeamIds === expectedSeamIds);

  (* Strict per-ID evidence_role verification (closing Stage C v4d L6) *)
  expectedRoleById = <|
    "V01" -> "EXACT_IDENTITY", "V02" -> "EXACT_IDENTITY", "V03" -> "EXACT_IDENTITY",
    "V04" -> "EXACT_IDENTITY", "V05" -> "EXACT_IDENTITY", "V06" -> "EXACT_IDENTITY",
    "V07" -> "EXACT_IDENTITY",
    "W01" -> "NUMERICAL_VERIFICATION", "W02" -> "NUMERICAL_VERIFICATION",
    "W03" -> "NUMERICAL_VERIFICATION", "W04" -> "NUMERICAL_VERIFICATION",
    "W05" -> "NUMERICAL_VERIFICATION", "W06" -> "BENCHMARK_REPRODUCTION",
    "W07" -> "NUMERICAL_VERIFICATION",
    "K01" -> "KILL_CONTROL", "K02" -> "KILL_CONTROL", "K03" -> "KILL_CONTROL",
    "K04" -> "KILL_CONTROL", "K05" -> "KILL_CONTROL"
  |>;
  actualRoleById = Association[Map[#["id"] -> #["evidence_role"] &, Global`umRecords]];
  perIdRoleExactOk = (actualRoleById === expectedRoleById)
    && AllTrue[Global`umRecords, #["shared_evidence_from"] === Null &];

  nSymPassed = Count[Global`umRecords, r_ /; r["kind"] === "SYMBOLIC_THEOREM" && r["passed"]];
  nNumPassed = Count[Global`umRecords, r_ /; r["kind"] === "INDEPENDENT_NUMERIC" && r["passed"]];
  nKillPassed = Count[Global`umRecords, r_ /; r["kind"] === "MUST_FAIL_CONTROL" && r["passed"]];
  nSharedControls = Count[Global`umRecords, r_ /; r["kind"] === "MUST_FAIL_CONTROL" && r["shared_evidence_from"] =!= Null];
  nTotalChecks = Length[Global`umRecords];

  allValid = (
    Global`umFailedCount == 0
    && idSetExactOk
    && namespaceCleanOk
    && perIdRoleExactOk
    && nSymPassed == 7
    && nNumPassed == 7
    && nKillPassed == 5
    && nSharedControls == 0
    && Length[Global`umOpenSeams] == 6
  );

  Global`umBanner["STEP 5 (STAGE C2, v3) MASTER SUMMARY"];
  Global`umWriteLine["  Symbolic Proofs (Suite A: V01-V07) : " <> ToString[nSymPassed] <> " / 7 PASS_PROVED (EXACT_IDENTITY)"];
  Global`umWriteLine["  Independent Numerics (Suite B)     : " <> ToString[nNumPassed] <> " / 7 PASS_VERIFIED_NUMERIC (incl. W06 Cross-Check & W07 Shooter)"];
  Global`umWriteLine["  Independent Kill Controls (Suite C): " <> ToString[nKillPassed] <> " / 5 PASS_KILL_CONTROL (" <> ToString[nSharedControls] <> " shared-evidence)"];
  Global`umWriteLine["  Explicit Open Seams (Suite S)      : " <> ToString[Length[Global`umOpenSeams]] <> " / 6 DOCUMENTED"];
  Global`umWriteLine["  Exact Expected ID-Set Verified     : " <> ToString[idSetExactOk]];
  Global`umWriteLine["  Strict Per-ID Role Map Verified    : " <> ToString[perIdRoleExactOk]];
  Global`umWriteLine["  Zero Unexpected Global Names(20API): " <> ToString[namespaceCleanOk]];
  Global`umWriteLine["  Failed Checks                      : " <> ToString[Global`umFailedCount]];
  Global`umWriteLine["  Overall RUN_VALID                  : " <> ToString[allValid]];
  Global`umWriteLine["  Wall-Clock Runtime (s)             : " <> Global`umFmtReal[tElapsed, 3]];

  scriptFiles = {
    "unified_model_common.wl",
    "suiteV2B_A_symbolic_action_and_theorems.wl",
    "suiteV2B_B_numerical_bvp_and_modes.wl",
    "suiteV2B_C_controls_and_seams.wl",
    "run_step5_v2b_colliding_bulk_mathematica.wl"
  };
  scriptHashes = AssociationMap[Global`umFileSha256[FileNameJoin[{scriptDir, #}]] &, scriptFiles];

  payloadCore = Catch[
    Global`umSanitizeJsonStrict[<|
      "schema_version" -> "step5_v2b_mathematica_v3",
      "wolfram_version" -> $Version,
      "run_valid" -> allValid,
      "id_set_exact_ok" -> idSetExactOk,
      "per_id_role_exact_ok" -> perIdRoleExactOk,
      "namespace_clean_ok" -> namespaceCleanOk,
      "allowed_global_api_count" -> Length[allowedGlobalApi],
      "leaked_global_symbols" -> leakedGlobals,
      "counts" -> <|
        "symbolic_passed" -> nSymPassed,
        "numeric_passed" -> nNumPassed,
        "kill_controls_passed" -> nKillPassed,
        "shared_evidence_controls" -> nSharedControls,
        "total_checks" -> nTotalChecks,
        "failed" -> Global`umFailedCount,
        "open_seams_documented" -> Length[Global`umOpenSeams]
      |>,
      "script_sha256" -> scriptHashes,
      "frozen_v4d_script_sha256" -> resB["upstream_v4d_script_sha256"],
      "upstream_ref_json_sha256" -> resB["upstream_ref_json_sha256"],
      "records" -> Global`umRecords,
      "open_seams" -> Global`umOpenSeams,
      "suite_a_metrics" -> resA,
      "suite_b_metrics" -> KeyDrop[resB, {"sharedHelpers", "upstream_v4d_script_sha256", "upstream_ref_json_sha256"}],
      "suite_c_metrics" -> resC
    |>],
    "umJsonError"
  ];

  If[payloadCore === $Failed,
    Global`umWriteLine["FATAL: Strict JSON serialization check failed."];
    Exit[2];
  ];

  canonicalStr = ExportString[payloadCore, "RawJSON", "Compact" -> True];
  payloadSha256 = ToLowerCase[IntegerString[Hash[canonicalStr, "SHA256"], 16, 64]];

  fullPayload = Join[payloadCore, <|
    "runtime_s" -> N[tElapsed],
    "payload_sha256" -> payloadSha256
  |>];

  Global`umWriteLine["  Persisted JSON                     : " <> jsonOutPath];
  Global`umWriteLine["  Persisted Stdout                   : " <> stdoutOutPath];
  Global`umWriteLine["  Payload SHA-256                    : " <> payloadSha256];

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
