(* Fresh updated-parent dimensional audit. No Python results are read. *)
ClearAll["Global`*"];
out = Last[$ScriptCommandLine]; objects = <||>;
enc[x_Association] := Association[KeyValueMap[#1 -> enc[#2] &, x]];
enc[x_List] := enc /@ x; enc[x_String] := x; enc[x_] := ToString[x, InputForm];
emit[key_, value_] := Module[{row = enc[value]}, AssociateTo[objects, {key -> row}]; Export[out, objects, "RawJSON"]; Print[ExportString[<|"key" -> key, "value" -> row|>, "RawJSON", "Compact" -> True]]];
{mass, len, tim, charge} = IdentityMatrix[4];
hb = mass + 2 len - tim; speed = len - tim; cutoff = -len;
density4 = hb - tim - 3 len; density5 = hb - tim - 4 len;
phi4 = mass/2 + len/2 - tim; phi5 = mass/2 - tim;
ferm4 = -3 len/2; ferm5 = -2 len; gauge = hb - charge - len;
field = gauge - len; mu = hb - 2 charge - speed;
z0 = density5 - 2 field; f02 = mass - 2 tim;
kinetics4 = {hb + speed + 4 cutoff, hb + speed - 4 len, 2 ferm4 + hb + speed - len, 2 phi4 - 2 len, 2 phi4 - 4 len - 2 cutoff, (hb + speed)/2 + phi4 + 2 ferm4, 2 field - mu};
kinetics5 = {f02 - 2 len, 2 phi5 - 2 len, z0 + 2 field, 2 ferm5 + hb + speed - len, 2 ferm5 + hb + speed + cutoff};
dimensionless = {2 len + 2 cutoff, charge + (mu + speed - hb)/2, len + cutoff, tim + speed + cutoff};
emit["dimensions", <|"basis" -> {"M", "L", "T", "Q"}, "density4" -> density4, "density5" -> density5, "four_dimensional_operands" -> kinetics4, "five_dimensional_operands" -> kinetics5, "four_dimensional_residuals" -> (# - density4 & /@ kinetics4), "five_dimensional_residuals" -> (# - density5 & /@ kinetics5), "dimensionless_residuals" -> dimensionless, "bulk_frequency_residual" -> 2 speed + 2 cutoff + 2 tim|>];
(* Factorization follows directly from the supplied ground state, with y=kappa*w. *)
aa = eps/(1 + eps); b = (1 - aa Sinh[y]^2)/(1 + aa Sinh[y]^2);
super = -D[b, y]/b; potential = D[b, {y, 2}]/b;
emit["localized_operator", <|"b" -> b, "superpotential_over_kappa" -> Factor[super], "V_over_kappa2" -> Factor[potential], "factorization_residual" -> Simplify[super^2 - D[super,y] - potential], "zero_mode_residual" -> Simplify[-D[b,{y,2}]+potential b]|>];
messages = $MessageList; emit["kernel_messages", <|"count" -> Length[messages], "messages" -> messages|>];
If[Length[messages] > 0, Exit[2]];
