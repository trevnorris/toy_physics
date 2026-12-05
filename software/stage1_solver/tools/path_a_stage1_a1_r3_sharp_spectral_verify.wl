ClearAll["Global`*"];
source=$ScriptCommandLine[[-3]];gridpath=$ScriptCommandLine[[-2]];out=Last[$ScriptCommandLine];data=Import[source,"RawJSON"];grid=Import[gridpath,"RawJSON"];objects=<||>;wp=110;
enc[x_Association]:=Association[KeyValueMap[#1->enc[#2]&,x]];enc[x_List]:=enc/@x;enc[x_String]:=x;enc[x_]:=ToString[x,InputForm];
emit[key_,value_]:=Module[{row=enc[value]},AssociateTo[objects,{key->row}];Export[out,objects,"RawJSON"];Print[ExportString[<|"key"->key,"value"->row|>,"RawJSON","Compact"->True]]];
decimal[str_String]:=Module[{parts=StringSplit[str,RegularExpression["[eE]"]],mant,sign,places,exponent},mant=First[parts];sign=If[StringStartsQ[mant,"-"],-1,1];places=If[StringContainsQ[mant,"."],StringLength[Last[StringSplit[mant,"."]]],0];exponent=If[Length[parts]==2,ToExpression[Last[parts]],0];sign FromDigits[StringDelete[mant,{".","-","+"}]]10^(exponent-places)];
mass=decimal[data["scope"]["base_mass_over_kappa"]]^2;
emit["scope",<|"source"->source,"grid"->gridpath,"working_precision"->wp,"indices"->{0,48,56,72,96},"route"->"Independent direct ExpIntegralE quadrature with exact threshold subdivisions; all open square-root thresholds summed separately. Input eigenvalues are the same saved finite-mesh estimates, not exact continuum eigenvalues."|>];
Do[
 modes=decimal/@grid["Richardson_N"<>ToString[mesh]]["positive_lambda_over_kappa2"]+mass;
 Do[
  key="mesh"<>ToString[mesh]<>"_q"<>ToString[index];row=data[key<>"_masters"];ss=decimal[row["s_over_kappa2"]];sc=If[ss>64,Sqrt[ss]/2,1];top=Min[sc,16];
  nodes=Sort[DeleteDuplicates[Join[{0,top},Select[{1/4,1/2,1,2,4,8,12},#<top&],Select[sc Sqrt[1-4#/ss]&/@Select[Take[modes,40],4#<ss&],0<#<top&]]]];
  values=Table[Sum[NIntegrate[(y/sc)^(2ell)Exp[-N[ss/4,wp]]Re[ExpIntegralE[1,N[rr,wp]-N[ss,wp](1-(y/N[sc,wp])^2)/4]]/N[sc,wp],Evaluate[Join[{y},N[nodes,wp]]],WorkingPrecision->wp,AccuracyGoal->45,PrecisionGoal->45,MaxRecursion->50,Method->{"GlobalAdaptive","SymbolicProcessing"->0}],{rr,Take[modes,40]}],{ell,0,2}];
  im=Table[N[Pi Sum[If[4rr<ss,(1-4rr/ss)^((2ell+1)/2),0],{rr,modes}]/(2ell+1),wp],{ell,0,2}];
  emit[key<>"_operands",<|"s"->ss,"real_moments_scaled"->values,"imaginary_moments"->im,"saved_real"->row["real_moments_scaled_by_exp_minus_s4"]["40"],"saved_imaginary"->row["imaginary_moments_all_open_thresholds"],"real_truncated_y_bound"->row["real_quadrature_truncation_bound_scaled_l0"]|>];
  emit[key<>"_comparison",<|"real_differences"->values-N[decimal/@row["real_moments_scaled_by_exp_minus_s4"]["40"],wp],"imaginary_differences"->im-N[decimal/@row["imaginary_moments_all_open_thresholds"],wp]|>];
  messages=$MessageList;If[Length[messages]>0,emit["kernel_messages",<|"count"->Length[messages],"messages"->messages|>];Exit[2]],
 {index,{0,48,56,72,96}}],{mesh,{32768,65536}}];
emit["coverage",<|"mesh_point_pairs"->10,"master_moments_per_pair"->6|>];messages=$MessageList;emit["kernel_messages",<|"count"->Length[messages],"messages"->messages|>];If[Length[messages]>0,Exit[2]];
