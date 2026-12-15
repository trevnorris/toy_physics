(* ============================================================================
   Step 4 (v4, Stage C) -- Unified 5D Grain-to-PDE Model Formalization
   Verification Kernel, Exact-Zero Predicate, Strict JSON Serializer, & Logger
   BeginPackage $ContextPath isolation, strict camelCase identifiers.
   ============================================================================ *)

BeginPackage["umCommon`"];
Begin["`Private`"];

$HistoryLength = 0;
SetOptions[$Output, FormatType -> OutputForm];

Global`umRecords = {};
Global`umOpenSeams = {};
Global`umLogLines = {};
Global`umFailedCount = 0;
Global`umPassedCount = 0;
Global`umKillPassedCount = 0;

Global`umWriteLine[str_String] := (AppendTo[Global`umLogLines, str]; WriteString[$Output, str <> "\n"]);

Global`umBanner[title_String] := (
  Global`umWriteLine[""];
  Global`umWriteLine[StringRepeat["=", 78]];
  Global`umWriteLine[title];
  Global`umWriteLine[StringRepeat["=", 78]];
);

Global`umSubBanner[title_String] := (
  Global`umWriteLine[""];
  Global`umWriteLine[StringRepeat["-", 78]];
  Global`umWriteLine[title];
  Global`umWriteLine[StringRepeat["-", 78]];
);

Global`umFileSha256[path_String] := ToLowerCase[IntegerString[FileHash[path, "SHA256"], 16, 64]];

Global`umFmtReal[val_, digits_Integer: 6] := Module[{nv, mag, expI, mant},
  nv = N[val];
  If[!NumericQ[nv] || !FreeQ[nv, Complex | Indeterminate | DirectedInfinity] || Head[nv] =!= Real,
    Return[ToString[val, InputForm]]
  ];
  If[nv == 0.0, Return["0"]];
  mag = Abs[nv];
  If[10.0^-3 <= mag < 10.0^5,
    ToString[NumberForm[nv, {digits + 4, digits}, ExponentFunction -> (Null &)]],
    expI = Floor[Log10[mag]];
    mant = nv / 10.0^expI;
    ToString[NumberForm[mant, {digits + 2, digits}, ExponentFunction -> (Null &)]] <> "e" <> ToString[expI]
  ]
];

Global`umRecordTheorem[id_String, suite_String, claim_String, passed_, metric_String, scope_String, meta_Association: <||>] := Module[
  {ok, status, entry},
  ok = TrueQ[passed];
  status = If[ok, "PASS_PROVED", "FAIL"];
  If[ok, Global`umPassedCount++, Global`umFailedCount++];
  entry = Join[
    <|
      "id" -> id,
      "suite" -> suite,
      "kind" -> "SYMBOLIC_THEOREM",
      "evidence_role" -> "EXACT_IDENTITY",
      "shared_evidence_from" -> Null,
      "claim" -> claim,
      "status" -> status,
      "passed" -> ok,
      "metric" -> metric,
      "scope" -> scope
    |>,
    meta
  ];
  AppendTo[Global`umRecords, entry];
  Global`umWriteLine["  [" <> status <> "] " <> id <> ": " <> claim <> " | " <> metric];
  ok
];

Global`umRecordNumeric[id_String, suite_String, claim_String, passed_, metric_String, scope_String, meta_Association: <||>] := Module[
  {ok, status, entry},
  ok = TrueQ[passed];
  status = If[ok, "PASS_VERIFIED_NUMERIC", "FAIL"];
  If[ok, Global`umPassedCount++, Global`umFailedCount++];
  entry = Join[
    <|
      "id" -> id,
      "suite" -> suite,
      "kind" -> "INDEPENDENT_NUMERIC",
      "evidence_role" -> "NUMERICAL_VERIFICATION",
      "shared_evidence_from" -> Null,
      "claim" -> claim,
      "status" -> status,
      "passed" -> ok,
      "metric" -> metric,
      "scope" -> scope
    |>,
    meta
  ];
  AppendTo[Global`umRecords, entry];
  Global`umWriteLine["  [" <> status <> "] " <> id <> ": " <> claim <> " | " <> metric];
  ok
];

Global`umRecordKillControl[id_String, suite_String, claim_String, killedAsRequired_, metric_String, scope_String, meta_Association: <||>] := Module[
  {ok, status, entry},
  ok = TrueQ[killedAsRequired];
  status = If[ok, "PASS_KILL_CONTROL", "FAIL_CONTROL_SURVIVED"];
  If[ok, Global`umKillPassedCount++, Global`umFailedCount++];
  entry = Join[
    <|
      "id" -> id,
      "suite" -> suite,
      "kind" -> "MUST_FAIL_CONTROL",
      "evidence_role" -> "KILL_CONTROL",
      "shared_evidence_from" -> Null,
      "claim" -> claim,
      "status" -> status,
      "passed" -> ok,
      "metric" -> metric,
      "scope" -> scope
    |>,
    meta
  ];
  AppendTo[Global`umRecords, entry];
  Global`umWriteLine["  [" <> status <> "] " <> id <> ": " <> claim <> " | " <> metric];
  ok
];

Global`umRecordOpenSeam[id_String, title_String, statusTag_String, detail_String] := Module[{entry},
  entry = <|
    "id" -> id,
    "title" -> title,
    "status" -> statusTag,
    "detail" -> detail
  |>;
  AppendTo[Global`umOpenSeams, entry];
  Global`umWriteLine["  [OPEN_SEAM:" <> statusTag <> "] " <> id <> " -- " <> title <> ": " <> detail];
];

Global`umExactZeroQ[expr_, assum_: True] := Module[{s},
  If[ListQ[expr],
    If[Length[expr] == 0, Return[False]];
    And @@ Map[Global`umExactZeroQ[#, assum] &, expr],
    s = FullSimplify[Expand[expr], Assumptions -> assum];
    TrueQ[s === 0]
  ]
];

(* Strict JSON sanitizer: rejects complex, non-finite, or unexpected symbolic heads (incl. $Failed). *)
Global`umSanitizeJsonStrict[expr_] := Which[
  AssociationQ[expr], Map[Global`umSanitizeJsonStrict, expr],
  ListQ[expr], Map[Global`umSanitizeJsonStrict, expr],
  BooleanQ[expr] || StringQ[expr] || IntegerQ[expr] || expr === Null, expr,
  NumericQ[expr],
  Module[{nv = N[expr]},
    If[!FreeQ[nv, Complex | Indeterminate | DirectedInfinity] || Head[nv] =!= Real,
      Global`umWriteLine["ERROR: Non-real or non-finite numeric value in JSON payload: " <> ToString[nv, InputForm]];
      Throw[$Failed, "umJsonError"]
    ];
    nv
  ],
  True,
  (
    Global`umWriteLine["ERROR: Unexpected non-JSON symbolic head in payload: " <> ToString[Head[expr], InputForm]];
    Throw[$Failed, "umJsonError"]
  )
];

End[];
EndPackage[];
