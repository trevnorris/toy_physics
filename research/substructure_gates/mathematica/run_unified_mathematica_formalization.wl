(* ============================================================================
   Step 4 (v4, Stage C) -- Unified 5D Grain-to-PDE Formalization (Wolfram)
   Microscopic Grain-Axiom Single-Operator Floor -> Unified 5D 3-Warp Action
   -> Coupled Field Equations -> Independent Verification & Literature Checks:
     - Suite A0 (A00-A01): Single 3-warp 4-sector 5D Jordan-frame master action
                           Weyl transform, exact Landau-gauge [Dx,Dy] = -iqB0
                           filled guiding-center parity-doubled LLL Dirac
                           reduction (2 rho_Landau = q B0/pi carried directly
                           into action & Gauss law, j^z === 0, Aw variation &
                           d_w J^w === 0 with j^w === 0 on real/normalizable
                           bound states), unified smooth Z4=(1-s^2/sb^2)^2,
                           simultaneous 12-field variation yielding all 5
                           diagonal Einstein eqs + BI Gauss + Aw constraint +
                           Dirac + 3-warp Bianchi, spin-2 TT eq, & Giovannini
                           (2001) conformal scalar SL.
     - Suite A  (A02-A13): 12 first-principles symbolic proofs including A13
                           (Stage A raw-operator 5D Duhamel derivation of
                           5D EH, non-birefringent Maxwell, strictly convex
                           reduced CW profile G(u) proving global non-negativity
                           of non-convex triple-well V(u) >= 0, and Lorentzian
                           Maxwell branch-cut ceiling Q_unit).
     - Suite B  (B01-B09): Unified-Z4 Arch2 H=8 phenomenological BVP + physical
                           (4 pi)^{-5/2}-normalized Stage-A J_{7/2} minimal-EH
                           warped slab & SL stability, photon/Dirac SVD (with
                           stdWL as ungated w-width diagnostic consistent with
                           E03), 5D BV disk & continuum-certified unique first
                           real UV zero, EiBI, 4D/5D Palatini, fixed-Lam5 slab
                           stability, finite-slab 2-warp BI backreaction with
                           explicit exterior shear flux, full Stage A + legacy
                           Python cross-checks (B08), and independent published
                           thick-brane literature benchmarks (B09: DFGK 2000,
                           Gremm 2000, Giovannini 2001, RDS 2000 with exact
                           bidiagonal-inverse sigma_min).
     - Suite C  (C01-C06): 6 live 1+1D wave PDEs with exact [pdeX0, xEnd] WKB
                           bounds in C01 and C03 and 700-step reversal.
     - Suite D  (D01-D08): 8 paired kill-controls.
     - Suite E  (E01-E06): 6 explicit open seams & scope boundaries.
   BeginPackage $ContextPath isolation, strict camelCase identifiers.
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

  Global`umBanner["STEP 4 (v4, STAGE C): UNIFIED 5D GRAIN-TO-PDE FORMALIZATION (WOLFRAM)"];
  Global`umWriteLine["Wolfram Engine : " <> $Version];
  Global`umWriteLine["Schema Version : step4_mathematica_v4"];
  Global`umWriteLine["Grain Floor    : A13 derives 5D EH (+1:-3, M5^3>0), non-biref Maxwell (Z_EM>0), & equal-DOF CW V_CW^{StageA}"];
  Global`umWriteLine["                 from ONE operator rho(s)=exp(-a^2/s) on n_s=2 n_f (c_s=c_f, zero bare R_5/F^2; B01 solves its slab)"];
  Global`umWriteLine["Low-Energy PDE : S_5D = int d^4x dw Sqrt[-gJ] [ (F(sig)/(6 kap5)) R(gJ) - (1/2)(d sig)^2 - V_CW(sig)"];
  Global`umWriteLine["                 - F5^2/(2*5!) + Z4(sig) b^2 (1 - Sqrt[Det[I + gJ^-1 F/b]]) + psibar((i/2)Gamma^M <->D_M - Yf(sig))psi ]"];
  Global`umWriteLine["Material Laws  : Unified smooth F(sig) = 1 + alpha (1 - sig^2/sb^2)^2, Z4(sig) = (1 - sig^2/sb^2)^2 (bulk dual-Meissner"];
  Global`umWriteLine["                 confinement + BI UV completion + Arch2 H=8 hard-cutoff benchmark explicit alongside Stage-A slab)"];
  Global`umWriteLine["Suites         : A0 (3-Warp 4-Sector Action, 5/5 Einstein eqs), A (12 Proofs incl. A13 Duhamel Bridge),"];
  Global`umWriteLine["                 B (9 Numerics + Stage-A Slab + Literature), C (6 Wave PDEs), D (8 Kill Controls), E (6 Open Seams)"];

  resA0 = Global`runSuiteA0[];
  resA = Global`runSuiteA[];
  resB = Global`runSuiteB[repoRoot, resA];
  resCD = Global`runSuitesCAndD[resB];

  (* ==========================================================================
     SUITE E: Explicit Open Seams and Scope Boundaries
     ========================================================================== *)
  Global`umSubBanner["SUITE E: Explicit Open Seams and Scope Boundaries"];

  Global`umRecordOpenSeam[
    "E01",
    "Weinberg Late-Time Cosmological Constant Fine-Tuning Wall and Uniform-B0 Exterior Matching",
    "OPEN_UNSOLVED",
    "Top 5-form F5=dC4 yields conserved momentum q5 shifting U_E by +(1/2)q5^2 F^{-5/3} (A00/A01), and 5D Rindler Clausius + Bianchi yields an integration constant Lam5 (A08), while B01 fixes Lam5 by flat-slice RS matching; none of these solve Weinberg's late-time 1e-122 M_Pl^4 CC fine-tuning. In B07, a uniform infinite-extent brane magnetic field B0 produces nonzero conserved exterior shear flux J_shear(L) < 0 whose vacuum continuation grows on a decreasing RS warp unless B0 is localized in 3D or compensated by bulk/junction stress."
  ];
  Global`umRecordOpenSeam[
    "E02",
    "Open Pillar Q: Quantum Fock Quantization, Single-Click Detection, and Bell Nonlocality",
    "OPEN_UNSOLVED",
    "The classical/EFT 5D PDE reproduces continuous waves, interference, and spin-1/2 Dirac fields, but does not derive fermionic Pauli occupation N_F in {0,1}, bosonic photon Fock occupation N_gamma in {0,1,2,...}, single-click measurement collapse, or Bell-inequality violation (Probes 32-34, 43)."
  ];
  Global`umRecordOpenSeam[
    "E03",
    "Physical Electron Mass (0.511 MeV) Identification and Radiative Protection",
    "OPEN_UNSOLVED",
    "B02 reports stdWL strictly as an ungated extra-dimensional w-localization diagnostic (not a 3D EM radius); at Lam_slab ~ 3.46e15 GeV, bare tunneling mass mD0 ~ 3.5e8 GeV, so identifying and radiatively protecting the physical 0.511 MeV electron mass remains open."
  ];
  Global`umRecordOpenSeam[
    "E04",
    "UV Completion Above Cutoff, Material-Law Matching, 5D Finite-Graph Refinement, and Lorentzian Positivity",
    "OPEN_EFT_BOUNDARY",
    "Flat-background 5D TT induced gravity (r0=0) is certified ghost-free on |z|<=1 (A02/B03), with certified first real Euclidean Dirac zero at z0=4.861 (qE=2.205 Lam_B) and a sampled off-axis complex zero at |z|~29.0 outside the EFT disk. In Stage A (A13, Probe 49), the continuum proper-time proxy Maxwell cut flips sign above Q_unit=15.682 Lam^2. While B01 solves both the direct Stage-A equal-DOF J_{7/2} warped slab and the historical Arch2 H=8 hard-cutoff benchmark, deriving bulk-confining Z4(sb)=0 (motivated by Probe 28 dual-Meissner confinement rather than flat 1-loop finite-mass A13), slab F(sig)-1, and BI above B_crit=1.81 Lam^2 from one non-perturbative grain ensemble remains open, as do Stage B 5D a/ell->0 refinement, q*ell<<1 dispersion, dynamical discrete metric evolution, full coupled 5D EiBI slab solve, and Lorentzian photon reflection positivity."
  ];
  Global`umRecordOpenSeam[
    "E05",
    "Strong and Weak Nuclear Forces (KT-4) and 3-Generation Flavor Structure",
    "OUT_OF_SCOPE",
    "A00/A01 vary all 4 sectors and all 12 fields (including 3 independent diagonal warps, A0, and Aw) simultaneously from one unified-Z4 Lagrangian lMaster4Sector (recovering all 5 diagonal Einstein equations, exact Landau-gauge [Dx,Dy]=-iqB0 filled guiding-center parity-doubled LLL reduction with 2 rho_Landau = q B0/pi, j^z===0, d_w J^w===0, and j^w===0 on real/normalizable bound states), and B01/B02/B06/B07 share unclipped smooth Z4=(1-s^2/sb^2)^2 (with Max|s|/sb<=1 verified), while non-Abelian SU(3)_c x SU(2)_L origin, confinement, and 3 generations remain outside this Gravity+EM core scope."
  ];
  Global`umRecordOpenSeam[
    "E06",
    "Full Coupled 4+1D Nonlinear Two-Body / Draining-Mouth 0PN Free-Fall PDE",
    "OPEN_NEXT_PHASE",
    "Linearized 1PN gravity (A06), shared Master-Floor wave propagation (C01-C06), fixed-Lam5 gauge-invariant linearized slab stability (B06; finite-box graviton m1^2 is a box level on ~0.97% of tail-extended iTot), finite-slab 2-warp anisotropic BI backreaction (B07), and published thick-brane literature benchmarks (B09) are verified, while a single coupled 4+1D nonlinear two-body free-fall PDE (including draining-mouth 0PN derivation) and frame-dragging PDE remain open."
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
    "A00", "A01", "A02", "A03", "A04", "A05", "A06", "A07", "A08", "A09", "A10", "A11", "A12", "A13",
    "B01", "B02", "B03", "B04", "B05", "B06", "B07", "B08", "B09",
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
    && nSymPassed == 14
    && nNumPassed == 15
    && nKillPassed == 8
    && Length[Global`umOpenSeams] == 6
  );

  Global`umBanner["STEP 4 (v4, STAGE C) MASTER SUMMARY"];
  Global`umWriteLine["  Single-Action + Symbolic (A0+A)  : " <> ToString[nSymPassed] <> " / 14 PASS_PROVED"];
  Global`umWriteLine["  Independent Numerics (Suites B+C): " <> ToString[nNumPassed] <> " / 15 PASS_VERIFIED_NUMERIC"];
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
      "schema_version" -> "step4_mathematica_v4",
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
    Global`umWriteLine["FATAL: Strict JSON real/finite/symbolic serialization check failed."];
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
