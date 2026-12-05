(* Independent algebra on the supplied A1 equations. No Python results read. *)
ClearAll["Global`*"];
$MessageList = {};
outputFile = Last[$ScriptCommandLine];
objects = <||>;
enc[x_Association] := Association[KeyValueMap[#1 -> enc[#2] &, x]];
enc[x_List] := enc /@ x;
enc[x_String] := x;
enc[x_] := ToString[x, InputForm];
emit[key_, value_] := Module[{row = enc[value]},
  AssociateTo[objects, {key -> row}];
  Export[outputFile, objects, "RawJSON"];
  Print[ExportString[<|"key" -> key, "value" -> row|>, "RawJSON", "Compact" -> True]];
];
emit["scope", <|"engine" -> $Version, "stage_complete" -> False,
  "scope" -> "Supplied-equation audit, no form-factor or stability claim"|>];
len = {0, 1, 0, 0}; tim = {0, 0, 1, 0}; mass = {1, 0, 0, 0}; charge = {0, 0, 0, 1};
hb = mass + 2 len - tim; speed = len - tim; cutoff = -len;
dimA = hb + speed + 2 cutoff; dimB = hb + speed;
f02 = hb - tim - 2 len;
gaugeA = hb - charge - len;
dimF = gaugeA - len;
dimZ = hb - tim - 4 len - 2 dimF;
emit["dimensions", <|"A" -> dimA, "B_C" -> dimB,
  "kernel" -> dimA + 2 cutoff, "f0_squared" -> f02, "Z0" -> dimZ,
  "bulk_M_over_Lambda_literal_residual" -> mass - cutoff,
  "bulk_frequency_mass_reading_residual" -> 2 mass + 4 speed - 2 hb + 2 tim,
  "bulk_frequency_wavenumber_reading_residual" -> 2 cutoff + 4 speed - 2 hb + 2 tim,
  "candidate_Mc_over_hbarLambda_residual" -> mass + speed - hb - cutoff|>];
mat = Table[x^j, {j, 0, 2}, {x, {2, 4, 6}}];
pv = LinearSolve[mat, -{1, r, r^2}];
emit["PV_moments", <|"matrix" -> mat, "weights" -> Prepend[Factor /@ pv, 1],
  "moment_residuals" -> Simplify[mat.pv + {1, r, r^2}],
  "r0_weights" -> (Prepend[pv, 1] /. r -> 0)|>];
Do[
  win = (1 - Exp[-t])^n;
  emit["window_n" <> ToString[n], <|"series" -> Series[win, {t, 0, n + 1}],
    "a0_integrand_leading_power" -> n - 3, "a1_integrand_leading_power" -> n - 2,
    "a2_integrand_leading_power" -> n - 1|>], {n, {2, 3}}];
(* Work directly with y=kappa w and the prescribed cotangent profile. *)
cot = -Sqrt[eps/(1 + eps)] Sinh[y];
ct = (cot^2 - 1)/(cot^2 + 1); st = 2 cot/(1 + cot^2);
kap2 = (1 + eps)/ell^2;
thetaY = -2 D[cot, y]/(1 + cot^2);
thetaYY = D[thetaY, y];
assumptions = eps > 0 && ell > 0 && Element[y, Reals];
emit["wall_equations", <|"theta_y" -> thetaY,
  "EOM_residual" -> FullSimplify[kap2 thetaYY - st (eps + ct)/ell^2, assumptions],
  "first_integral_residual" -> FullSimplify[kap2 thetaY^2/2 - (eps (1 - ct) + st^2/2)/ell^2, assumptions],
  "scalar_SL_potential" -> (eps ct + 2 ct^2 - 1)/ell^2,
  "scalar_SL_asymptotic_potential" -> FullSimplify[Limit[(eps ct + 2 ct^2 - 1)/ell^2, y -> Infinity], eps > 0 && ell > 0]|>];
Do[
  moment = Sum[(-1)^j Binomial[n, j] j Log[j], {j, 1, n}];
  emit["I1_smooth_n" <> ToString[n], <|"exact" -> moment, "value" -> N[moment, 70]|>], {n, {2, 3}}];
pvMoment = Sum[({1, -3, 3, -1}[[j + 1]]) (2 j) Log[2 j], {j, 1, 3}];
emit["I1_PV_massless", <|"exact" -> pvMoment, "value" -> N[pvMoment, 70]|>];
Do[
  emit["wall_numeric_" <> ToString[e, InputForm], <|"epsilon" -> e,
    "H_eff_over_ell" -> N[2 ArcSinh[1/Sqrt[e]], 70],
    "Z_support_width_over_ell" -> N[2 ArcSinh[Sqrt[(1 + e)/e]]/Sqrt[1 + e], 70],
    "scalar_continuum_threshold_m2_ell2" -> 1 + e|>], {e, {1/10, 1/100, 1/1000}}];
messages = $MessageList;
emit["kernel_messages", <|"messages" -> messages, "count" -> Length[messages]|>];
If[Length[messages] > 0, Exit[2]];
