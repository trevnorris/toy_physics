(* First independent PV verification for the three positive physical masses.
   The completed mass-zero PV cases are not evaluated again. *)
ClearAll["Global`*"];
out=Last[$ScriptCommandLine];objects=<||>;
enc[x_Association]:=Association[KeyValueMap[#1->enc[#2]&,x]];
enc[x_List]:=enc/@x;enc[x_String]:=x;enc[x_]:=ToString[x,InputForm];
emit[key_,value_]:=Module[{row=enc[value]},AssociateTo[objects,{key->row}];Export[out,objects,"RawJSON"];Print[ExportString[<|"key"->key,"value"->row|>,"RawJSON","Compact"->True]]];
(* u=r^2=M exp(t); the two branches t and -t are identical. *)
emit["change_of_variable",<|"radial_integral"->"J(M)=1/(12 Pi^2) integral_0^infinity du/u (v-1)/(v (v+1)^2), v=sqrt(1+u+M^2/u)","transformed"->"J(M)=1/(6 Pi^2) integral_0^infinity dt (v-1)/(v (v+1)^2), v=sqrt(1+2 M cosh(t)), M>0", "covariant_single_species_boundary"->1/(48 Pi^2),"PV_cancellation"->"The mass-independent covariant term cancels by sum C=0 before a final speed is assigned.","no_replayed_mass_zero_PV"->True|>];
jj=<||>;
Do[
 ff[tt_?NumericQ]:=Module[{vv=Sqrt[1+2 mm Cosh[tt]]},2 mm Cosh[tt]/(vv (vv+1)^3)/(6 Pi^2)];
 value=NIntegrate[ff[tt],{tt,0,1,4,16,Infinity},WorkingPrecision->100,AccuracyGoal->45,PrecisionGoal->35,MinRecursion->2,MaxRecursion->30,Method->{"GlobalAdaptive","SymbolicProcessing"->0}];
 emit["single_mass_"<>ToString[mm,InputForm],<|"mass"->mm,"unsubtracted_frequency_first_J"->value|>];AssociateTo[jj,{ToString[mm,InputForm]->value}];
 messages=$MessageList;If[Length[messages]>0,emit["kernel_messages",<|"count"->Length[messages],"messages"->messages|>];Exit[2]],
{mm,{1/10,1,10,20,40,80,160,320}}];
Do[
 coeff={1,-(pair[[2]]^2-mm^2)/(pair[[2]]^2-pair[[1]]^2),(pair[[1]]^2-mm^2)/(pair[[2]]^2-pair[[1]]^2)};
 values=Lookup[jj,ToString[#,InputForm]& /@ {mm,pair[[1]],pair[[2]]}];result=coeff.values;
 emit["mass_"<>ToString[mm,InputForm]<>"_PV_"<>ToString[pair[[1]]]<>"_"<>ToString[pair[[2]]],<|"mass"->mm,"PV_masses"->pair,"weights"->coeff,"zeroth_moment"->Total[coeff],"second_moment"->coeff.({mm,pair[[1]],pair[[2]]}^2),"speed_coefficient"->result,"g_bound_one_loop"->Sqrt[10^-15/Abs[result]]|>],
{mm,{1/10,1,10}},{pair,{{20,40},{40,80},{80,160},{160,320}}}];
messages=$MessageList;emit["kernel_messages",<|"count"->Length[messages],"messages"->messages|>];If[Length[messages]>0,Exit[2]];
