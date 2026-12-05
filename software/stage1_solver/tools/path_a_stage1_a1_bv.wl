(* Independent Route A algebra. Never reads the Python form factors. *)
ClearAll["Global`*"];
$MessageList = {};
outputFile = Last[$ScriptCommandLine]; objects = <||>;
enc[x_Association] := Association[KeyValueMap[#1 -> enc[#2] &, x]];
enc[x_List] := enc /@ x;
enc[x_String] := x;
enc[x_] := ToString[x, InputForm];
emit[key_, value_] := Module[{row = enc[value]},
  AssociateTo[objects, {key -> row}]; Export[outputFile, objects, "RawJSON"];
  Print[ExportString[<|"key" -> key, "value" -> row|>, "RawJSON", "Compact" -> True]]];
emit["scope", <|"engine" -> $Version, "route" -> "A: covariant Duhamel heat trace", "Route_B" -> "separate calculation required"|>];
(* Gaussian moments are derived by differentiating (Pi/s)^(d/2). *)
gaussian = (Pi/s)^2;
mom2 = Together[-D[gaussian, s]/gaussian];
mom4 = Together[D[gaussian, {s, 2}]/gaussian];
emit["Gaussian_operands", <|"normalization" -> gaussian, "l2" -> mom2, "l4" -> mom4|>];
df = (1 - (1 + u/2) f)/(2 u);
ddf = Together[D[df, u] + D[df, f] df];
tt = alpha (1 - alpha);
dd = 2 (1 - tt - 3 xi);
gaussVertex = Expand[4 s^2 mom4 + (2 (1 - 2 alpha)^2 + 8 dd) u + dd^2 u^2];
(* Integrate a polynomial in alpha(1-alpha) by moments of f. *)
polyT = 24 + (18 - 24 ttvar - 48 xi) u + 4 (1 - ttvar - 3 xi)^2 u^2;
conformalBubble = Together[Coefficient[polyT, ttvar, 0] f - Coefficient[Expand[polyT], ttvar, 1] df + Coefficient[Expand[polyT], ttvar, 2] ddf];
conformalContact = -8 - (8 - 36 xi) u;
scalarR = Factor[(conformalBubble + conformalContact - 16 - 12 (1/6 - xi) u)/(72 u^2)];
scalarW = Factor[(f - 1 + u/6)/(2 u^2)];
ric = 2 scalarW;
rr = Factor[(scalarR /. xi -> 0) - ric/3];
re = Factor[(-4 (f - 1) - 2 u (f + df))/(6 u)];
ee = f/2; oo = (1 - f)/(2 u);
emit["Duhamel_operands", <|"conformal_vertex_square_average" -> gaussVertex,
  "conformal_bubble" -> conformalBubble, "contact" -> conformalContact,
  "TT_after_a0" -> f - 1 + xi u, "mixed_RE_remainder" -> -4 (f - 1) - 2 u (f + df),
  "connection_remainder" -> 2 (1 - f)|>];
emit["universal_BV_coefficients", <|"Ricci2" -> ric, "R2" -> rr, "R_E" -> re, "E2" -> ee, "Omega2" -> oo,
  "scalar_reconstruction_difference" -> Together[scalarR - rr - xi re - xi^2 ee - ric/3]|>];
forms = <|
 "scalar" -> <|"A1" -> 1/6 - xi, "FW" -> scalarW, "FR" -> scalarR|>,
 "Dirac" -> <|"A1" -> -(4/6 - 1), "FW" -> Factor[-2 ric + oo], "FR" -> Factor[-4 ric/3 - 4 rr - re - ee/4 + oo/6]|>,
 "Maxwell" -> <|"A1" -> 4/6 - 1 - 2/6, "FW" -> Factor[ric + ee/2 - 2 oo], "FR" -> Factor[2 ric/3 + 2 rr + re + ee/3 - oo/3]|>|>;
emit["signed_spin_form_factors", forms];
small = Sum[(-u)^j Factorial[j]/Factorial[2 j + 1], {j, 0, 11}];
asym = Sum[aa[j]/u^j, {j, 1, 9}];
poly = Expand[2 u D[asym, u] + (1 + u/2) asym - 1];
sol = First[Solve[Table[Coefficient[poly, u, -j] == 0, {j, 0, 8}], Table[aa[j], {j, 1, 9}]]];
large = asym /. sol;
Do[
 row = forms[spin];
 emit[spin <> "_limits", <|"A1" -> row["A1"],
   "FW_local" -> Coefficient[Normal[Series[row["FW"] /. f -> small, {u, 0, 3}]], u, 0],
   "FR_local" -> Coefficient[Normal[Series[row["FR"] /. f -> small, {u, 0, 3}]], u, 0],
   "FW_small" -> Series[row["FW"] /. f -> small, {u, 0, 3}],
   "FR_small" -> Series[row["FR"] /. f -> small, {u, 0, 3}],
   "FW_large_positive_u" -> Series[row["FW"] /. f -> large, {u, Infinity, 5}],
   "FR_large_positive_u" -> Series[row["FR"] /. f -> large, {u, Infinity, 5}]|>],
 {spin, {"scalar", "Dirac", "Maxwell"}}];
emit["master_large_u", <|"coefficients" -> sol, "series" -> large, "ODE_remainder" -> Together[poly /. sol]|>];
messages = $MessageList; emit["kernel_messages", <|"count" -> Length[messages], "messages" -> messages|>];
If[Length[messages] > 0, Exit[2]];
