(* Algebraic reuse of clean independent Wolfram single-mass integrals.
   No numerical PV or P2 integral is replayed. *)
ClearAll["Global`*"];
{source,out}=Take[$ScriptCommandLine,-2];saved=Import[source,"RawJSON"];objects=<||>;
enc[x_Association]:=Association[KeyValueMap[#1->enc[#2]&,x]];
enc[x_List]:=enc/@x;enc[x_String]:=x;enc[x_]:=ToString[x,InputForm];
emit[key_,value_]:=Module[{row=enc[value]},AssociateTo[objects,{key->row}];Export[out,objects,"RawJSON"];Print[ExportString[<|"key"->key,"value"->row|>,"RawJSON","Compact"->True]]];
jzero=Integrate[1/(3 Pi^2 (1+v)^3),{v,1,Infinity}];
emit["massless_common_IR_limit",<|"J_0plus"->jzero,"meaning"->"Limit from positive M includes both u=M exp(+t) and u=M exp(-t) branches. The covariant mass-independent boundary cancels in the PV sum. The pointwise M=0 frequency-first integral alone loses one infrared boundary contribution."|>];
Do[
 coefficients={1,-pair[[2]]^2/(pair[[2]]^2-pair[[1]]^2),pair[[1]]^2/(pair[[2]]^2-pair[[1]]^2)};
 operands={N[jzero,100],ToExpression[saved["single_mass_"<>ToString[pair[[1]]]]["unsubtracted_frequency_first_J"]],ToExpression[saved["single_mass_"<>ToString[pair[[2]]]]["unsubtracted_frequency_first_J"]]};
 value=coefficients.operands;
 emit["PV_"<>ToString[pair[[1]]]<>"_"<>ToString[pair[[2]]],<|"coefficients"->coefficients,"reused_operands"->operands,"speed_coefficient"->value,"g_bound_one_loop"->Sqrt[10^-15/Abs[value]]|>],
{pair,{{20,40},{40,80},{80,160},{160,320}}}];
messages=$MessageList;emit["kernel_messages",<|"count"->Length[messages],"messages"->messages|>];If[Length[messages]>0,Exit[2]];
