ClearAll["Global`*"];
source=$ScriptCommandLine[[-3]];pilotpath=$ScriptCommandLine[[-2]];out=Last[$ScriptCommandLine];data=Import[source,"RawJSON"];pilot=Import[pilotpath,"RawJSON"];objects=<||>;wp=110;
enc[x_Association]:=Association[KeyValueMap[#1->enc[#2]&,x]];enc[x_List]:=enc/@x;enc[x_String]:=x;enc[x_]:=ToString[x,InputForm];
emit[key_,value_]:=Module[{row=enc[value]},AssociateTo[objects,{key->row}];Export[out,objects,"RawJSON"];Print[ExportString[<|"key"->key,"value"->row|>,"RawJSON","Compact"->True]]];
decimal[str_String]:=Module[{parts=StringSplit[str,RegularExpression["[eE]"]],mant,sign,places,exponent},mant=First[parts];sign=If[StringStartsQ[mant,"-"],-1,1];places=If[StringContainsQ[mant,"."],StringLength[Last[StringSplit[mant,"."]]],0];exponent=If[Length[parts]==2,ToExpression[Last[parts]],0];sign FromDigits[StringDelete[mant,{".","-","+"}]]10^(exponent-places)];
int2=Integrate[k^2(c-b Log[k^2]),{k,0,dd},Assumptions->dd>0];int4=Integrate[k^4(c-b Log[k^2]),{k,0,dd},Assumptions->dd>0];int44=Integrate[k^4(c-b Log[k^2])^2,{k,0,dd},Assumptions->dd>0];
emit["independent_integrals",<|"quadratic_log"->int2,"quartic_log"->int4,"quartic_log_squared"->int44|>];delta=10^-6;
Do[
 A=decimal[pilot["mesh"<>ToString[mesh]<>"_Einstein"]["A"][name]];
 Do[
  rr=N[10^(-1+3ir/16),wp];corr={};errors={};
  Do[
   row=data["mesh"<>ToString[mesh]<>"_"<>name<>"_ch"<>ToString[ch]<>"_operands"];bb=decimal[row["log_coefficient_b"]];cc=decimal[row["constant_c"]];rem=decimal[row["curvature_remainder_bound_per_q"]];ctail=decimal[row["constant_omitted_KK_upper"]];eta=decimal[row["inverse_denominator_fraction_upper"]];fac=If[ch==0,4,6];dfac=If[ch==0,2,6];
   primitive=N[int2/.{c->cc,b->bb,dd->delta},wp];m1=N[int4/.{c->Abs[cc],b->Abs[bb],dd->delta},wp];m2=N[int44/.{c->Abs[cc]+ctail+rem delta^2,b->Abs[bb],dd->delta},wp];
   AppendTo[corr,2fac rr primitive/(Pi A^2)];AppendTo[errors,2fac/(Pi A^2)(rr(ctail delta^3/3+rem delta^5/5+dfac m2/(Abs[A](1-eta)))+rr^3 m1/6)],{ch,{0,1}}];
  answer=N[{A(2corr[[1]]+corr[[2]])/3,A(corr[[1]]-corr[[2]])/3},wp];bounds=N[{Abs[A](2errors[[1]]+errors[[2]])/3,Abs[A](errors[[1]]+errors[[2]])/3},wp];key="mesh"<>ToString[mesh]<>"_"<>name<>"_r"<>ToString[ir];saved=data[key];
  emit[key<>"_operands",<|"correction"->answer,"origin_component_error_bound"->bounds,"saved_correction"->saved["Phi_Psi_origin_correction"],"saved_bound"->saved["origin_component_error_upper"]|>];
  emit[key<>"_comparison",<|"correction_difference"->answer-N[decimal/@saved["Phi_Psi_origin_correction"],wp],"bound_difference"->bounds-N[decimal/@saved["origin_component_error_upper"],wp]|>],{ir,0,16}],{mesh,{32768,65536}},{name,pilot["scope"]["populations"]}];
messages=$MessageList;emit["kernel_messages",<|"count"->Length[messages],"messages"->messages|>];If[Length[messages]>0,Exit[2]];
